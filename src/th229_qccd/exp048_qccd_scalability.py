"""EXP-048: resource-constrained multi-zone QCCD scaling, 229Th3+ nuclear qubits."""
from __future__ import annotations
import argparse,csv,json,math
from dataclasses import asdict,dataclass,replace
from functools import lru_cache
from pathlib import Path
import numpy as np
from scipy.constants import h,k as k_B
from .exp045_reference_comparison import TH,valid,probability,transport,avg_metrics
from .exp046_environmental_noise import Settings,evaluate,ion_env,phase_covariance,two_gate,thermal_nbar
from .exp022_entanglement import TARGET
from .exp047_logical_qec import physical_noise,syndrome_duration

SPECIES="229Th3+"
ENCODING="nuclear ground/isomer; active control manifold"
SIZES=(2,4,8,16,32)

@dataclass(frozen=True)
class Architecture:
    n:int=8
    compute_zones:int=2
    lasers:int=2
    detectors:int=2
    depth:int=4
    shuttle_edge_s:float=20.3e-6
    junction_s:float=20e-6
    merge_s:float=.0001
    split_s:float=.0001
    cooling_s:float=.001
    cooling_rate_s:float=2000.
    cooling_target:float=.05
    readout_s:float=.001
    split_merge_kick:float=.05
    junction_kick:float=.1
    cooling_loss:float=.001
    cooling_contrast:float=.999
    readout_flip:float=.01
    prep_flip:float=.005
    crosstalk_angle_rad:float=.05
    storage_idle_loss_scale:float=1.
    recool:bool=True
    cooling_location:str="remote"
    edge_kick_scale:float=1.
    def __post_init__(self):
        for k,lo in (("n",2),("compute_zones",1),("lasers",1),("detectors",1),("depth",1)):
            v=getattr(self,k)
            if isinstance(v,bool) or not isinstance(v,int) or v<lo:raise ValueError(k+" invalid")
        if self.n%2 or self.compute_zones>self.n//2:raise ValueError("even n and no more than n/2 compute zones required")
        for k in ("shuttle_edge_s","merge_s","split_s","readout_s"):valid(k,getattr(self,k),strict=True)
        for k in ("junction_s","cooling_s","cooling_rate_s","cooling_target","split_merge_kick",
                  "junction_kick","storage_idle_loss_scale","edge_kick_scale"):valid(k,getattr(self,k))
        for k in ("cooling_loss","cooling_contrast","readout_flip","prep_flip"):probability(k,getattr(self,k))
        if not math.isfinite(self.crosstalk_angle_rad):raise ValueError("invalid crosstalk")
        if not isinstance(self.recool,bool):raise ValueError("recool must be bool")
        if self.cooling_location not in ("remote","compute"):raise ValueError("invalid cooling location")

def graph(a):
    """Linear junction spine, independent storage wells, compute/cool/readout zones."""
    g={}
    def edge(x,y):
        g.setdefault(x,[]).append(y);g.setdefault(y,[]).append(x)
    for i in range(a.n//2):
        j=f"J{i}";edge(j,f"S{i}")
        if i:edge(f"J{i-1}",j)
    sites=np.linspace(0,a.n//2-1,a.compute_zones,dtype=int)
    if a.compute_zones==1:sites=np.array([(a.n//2-1)//2])
    for i,s in enumerate(sites):
        for prefix in ("C","K","M"):edge(f"J{int(s)}",f"{prefix}{i}")
    return g

def path(g,start,end):
    if start not in g or end not in g:raise ValueError("invalid endpoint")
    queue=[(start,)];seen={start}
    for v in queue:
        if v[-1]==end:return v
        for u in g[v[-1]]:
            if u not in seen:seen.add(u);queue.append((*v,u))
    raise ValueError("disconnected zones")

def home(q):return f"S{q//2}"

def workload(n,depth):
    """Initial/final H, alternating near/offset/distant perfect matching MS."""
    if isinstance(n,bool) or not isinstance(n,int) or n<2 or n%2 or isinstance(depth,bool) or not isinstance(depth,int) or depth<1:
        raise ValueError("invalid workload")
    layers=[[("H",(i,)) for i in range(n)]]
    for d in range(depth):
        if d%3==0:pairs=[(i,i+1) for i in range(0,n,2)]
        elif d%3==1:pairs=[(i,(i+1)%n) for i in range(1,n,2)]
        else:pairs=[(i,i+n//2) for i in range(n//2)]
        layers.append([("MS",v) for v in pairs])
    layers.append([("H",(i,)) for i in range(n)])
    return layers

class Calendar:
    """Conservative append-only reservation, no backfilling into earlier gaps."""
    def __init__(self,free=None):
        self.free={} if free is None else dict(free);self.events=[]
    def event(self,kind,qs,start,duration,resources,layer,**meta):
        resources=tuple(dict.fromkeys(resources))
        start=max([start]+[self.free.get(r,0.) for r in resources]);end=start+duration
        for r in resources:self.free[r]=end
        self.events.append({"kind":kind,"ions":list(qs),"start_s":start,"end_s":end,
                            "resources":list(resources),"layer":layer,**meta})
        return end
    def choose(self,prefix,n,ready):
        return min((f"{prefix}{i}" for i in range(n)),key=lambda name:(max(ready,self.free.get(name,0.)),name))

def move(cal,a,g,qs,start,origin,dest,layer):
    route=path(g,origin,dest);edges=len(route)-1
    junctions=sum(x.startswith("J") for x in route)
    locks=[f"node:{x}" for x in route]+["edge:"+"-".join(sorted((x,y))) for x,y in zip(route,route[1:])]
    return cal.event("move",qs,start,edges*a.shuttle_edge_s+junctions*a.junction_s,locks,layer,
                     origin=origin,destination=dest,route=list(route),edges=edges,junctions=junctions)

def compute_job(cal,a,g,kind,qs,ready,zone,layer,ms_s,h_s):
    C,K=f"C{zone}",f"K{zone}";lease=f"lease:{C}"
    t=max(ready,cal.free.get(lease,0.))
    begin=t
    # Arrive as individual labels in independent wells; only merge pair after arrival.
    for q in qs:t=move(cal,a,g,[q],t,home(q),C,layer)
    if kind=="MS":
        t=cal.event("merge",qs,t,a.merge_s,[f"node:{C}"],layer,zone=C)
        if a.recool and a.cooling_s>0:
            zone_cool=K if a.cooling_location=="remote" else C
            if zone_cool==K:t=move(cal,a,g,qs,t,C,K,layer)
            t=cal.event("cool",qs,t,a.cooling_s,[f"node:{zone_cool}",f"cooler:{zone_cool}"],layer,zone=zone_cool)
            if zone_cool==K:t=move(cal,a,g,qs,t,K,C,layer)
    laser=cal.choose("laser:",a.lasers,t)
    t=cal.event(kind,qs,t,ms_s if kind=="MS" else h_s,[f"node:{C}",laser],layer,zone=C)
    if kind=="MS":t=cal.event("split",qs,t,a.split_s,[f"node:{C}"],layer,zone=C)
    for q in qs:t=move(cal,a,g,[q],t,C,home(q),layer)
    cal.free[lease]=t
    # Lease reservations are separate from physical events, not double counted.
    cal.events.append({"kind":"lease","ions":[],"start_s":begin,"end_s":t,"resources":[lease],"layer":layer,"zone":C})
    return t

def plan(a,ms_s,h_s):
    valid("MS duration",ms_s,strict=True);valid("H duration",h_s,strict=True)
    g=graph(a);cal=Calendar();ready=0.
    for layer,jobs in enumerate(workload(a.n,a.depth)):
        ends=[]
        for kind,qs in jobs:
            candidates=[]
            for zone in range(a.compute_zones):
                trial=Calendar(cal.free)
                end=compute_job(trial,a,g,kind,qs,ready,zone,layer,ms_s,h_s)
                candidates.append((end,zone,trial))
            end,_,best=min(candidates,key=lambda row:(row[0],row[1]))
            cal.free=best.free;cal.events.extend(best.events);ends.append(end)
        ready=max(ends) # layer barrier; conservative compiler
    gate_finish=ready;layer=a.depth+2
    for q in range(a.n):
        options=[]
        for zone in range(a.compute_zones):
            trial=Calendar(cal.free);M=f"M{zone}";lease=f"lease:{M}"
            begin=max(ready,trial.free.get(lease,0.))
            t=move(trial,a,g,[q],begin,home(q),M,layer)
            detector=trial.choose("detector:",a.detectors,t)
            t=trial.event("readout",[q],t,a.readout_s,[f"node:{M}",detector],layer,zone=M)
            # Measured ion returns home; measurement lease remains occupied
            # until departure. No logical noise accrued after readout.
            t=move(trial,a,g,[q],t,M,home(q),layer)
            trial.free[lease]=t
            trial.events.append({"kind":"lease","ions":[],"start_s":begin,"end_s":t,"resources":[lease],"layer":layer,"zone":M})
            options.append((t,zone,trial))
        _,_,best=min(options,key=lambda row:(row[0],row[1]))
        cal.free=best.free;cal.events.extend(best.events)
    return {"events":sorted(cal.events,key=lambda e:(e["start_s"],e["end_s"],e["kind"])),
            "gate_finish_s":gate_finish,"makespan_s":max(cal.free.values())}

def audit(a,planned):
    """Independent verification of exclusive resources, ion continuity and capacity."""
    events=planned["events"];byres={};byion={q:[] for q in range(a.n)};g=graph(a)
    for event in events:
        if event["end_s"]<event["start_s"]:raise ValueError("negative duration")
        if event["kind"]=="move":
            route=path(g,event["origin"],event["destination"])
            locks={f"node:{x}" for x in route}|{"edge:"+"-".join(sorted((x,y))) for x,y in zip(route,route[1:])}
            if list(route)!=event["route"] or locks!=set(event["resources"]):raise ValueError("invalid route reservation")
            if len(route)-1!=event["edges"] or sum(x.startswith("J") for x in route)!=event["junctions"]:raise ValueError("invalid route accounting")
        elif event["kind"] in ("H","MS"):
            if f"node:{event['zone']}" not in event["resources"] or len([r for r in event["resources"] if r.startswith("laser:")])!=1:
                raise ValueError("missing compute resource")
        elif event["kind"]=="readout":
            if f"node:{event['zone']}" not in event["resources"] or len([r for r in event["resources"] if r.startswith("detector:")])!=1:
                raise ValueError("missing measurement resource")
        for r in event["resources"]:byres.setdefault(r,[]).append(event)
        for q in event["ions"]:
            if q not in byion:raise ValueError("unknown ion")
            byion[q].append(event)
    for r,es in [*byres.items(),*[(f"ion:{q}",es) for q,es in byion.items()]]:
        ordered=sorted(es,key=lambda e:e["start_s"])
        for x,y in zip(ordered,ordered[1:]):
            if x["end_s"]>y["start_s"]+1e-12:raise ValueError("overlap "+r)
    changes=[]
    for q,es in byion.items():
        loc=home(q);seen_measure=0;seq=[]
        for e in sorted(es,key=lambda x:x["start_s"]):
            if e["kind"]=="move":
                if e["origin"]!=loc:raise ValueError("discontinuous ion route")
                changes.extend([(e["start_s"],0,e["origin"],-1),(e["end_s"],1,e["destination"],1)])
                loc=e["destination"]
            else:
                if loc!=e.get("zone"):raise ValueError("operation in wrong zone")
                if e["kind"] in ("H","MS"):seq.append((e["layer"],e["kind"],tuple(e["ions"])))
                if e["kind"]=="readout":seen_measure+=1
        if seen_measure!=1 or loc!=home(q):raise ValueError("incomplete ion lifecycle")
        expected=[(i,k,tuple(qs)) for i,L in enumerate(workload(a.n,a.depth)) for k,qs in L if q in qs]
        if seq!=expected:raise ValueError("wrong gate workload")
    occ={home(i):2 for i in range(0,a.n,2)}
    peak=dict(occ)
    # Group simultaneous deltas; an arriving ion may depart at same boundary.
    grouped={}
    for t,_,z,d in changes:grouped[t,z]=grouped.get((t,z),0)+d
    for (t,z),delta in sorted(grouped.items()):
        occ[z]=occ.get(z,0)+delta;peak[z]=max(peak.get(z,0),occ[z])
        capacity=1 if z.startswith("M") else 2
        if not 0<=occ[z]<=capacity:raise ValueError("zone capacity "+z)
    if any(v!=(2 if z.startswith("S") else 0) for z,v in occ.items()):raise ValueError("final occupancy")
    return {"resource_count":len(byres),"peak_zone_occupancy":peak,"all_checks_passed":True}

def overlapping_gates(events):
    gs=[e for e in events if e["kind"] in ("H","MS")]
    out={}
    for i,e in enumerate(gs):
        overlaps=[max(0.,min(e["end_s"],f["end_s"])-max(e["start_s"],f["start_s"])) for j,f in enumerate(gs) if j!=i]
        out[id(e)]=sum(overlaps)/(e["end_s"]-e["start_s"])
    return out

def gate_peak(events):
    points=[]
    for e in events:
        if e["kind"] in ("H","MS"):
            points.extend([(e["start_s"],1),(e["end_s"],-1)])
    num=peak=0
    for _,change in sorted(points):
        num+=change;peak=max(peak,num)
    return peak

@lru_cache(None)
def baseline(p):
    b=evaluate(p)
    ion,e=ion_env(p);_,_,tr=transport(ion,e)
    return b,ion,e,tr

def ms_quality(p,nbar):
    # Invert Bose occupation to effective (thermalized) mode temperature.
    temp=0. if nbar==0 else h*p.trap_hz/(k_B*math.log1p(1/nbar))
    ch,t,motion=two_gate(replace(p,mode_temperature_K=temp))
    m=avg_metrics(TARGET,ch)
    return m,motion,t

def idle_quality(p,t,storage,a):
    ion,_=ion_env(p);b=math.exp(-t/ion.t1_s)
    # Single-site phase covariance; known deterministic phase assumed corrected.
    c=math.sqrt(b)*math.exp(-phase_covariance(t,p)[0,0]/2)
    survival=math.exp(-ion.idle_loss_s*t*(a.storage_idle_loss_scale if storage else 1.))
    return (3+b+2*c)/6,survival

def pauli_probability(f,d):
    return min(1.,max(0.,(d+1)/d*(1-f)))

def evaluate_schedule(a,p,planned,seed=229,runs=2000):
    """Thermal bookkeeping plus sampled Pauli frames, no exponentially sized state."""
    if isinstance(runs,bool) or not isinstance(runs,int) or runs<2:raise ValueError("runs must be integer >=2")
    if isinstance(seed,bool) or not isinstance(seed,int) or seed<0:raise ValueError("invalid seed")
    audit_result=audit(a,planned);b,ion,env,tr=baseline(p)
    hrate=env.heating_th_quanta_s;kick=tr["motion_excess"]*a.edge_kick_scale
    nbar=np.full(a.n,env.nbar);last=np.zeros(a.n);loc=[home(q) for q in range(a.n)]
    consumed=np.zeros(a.n,bool);rng=np.random.default_rng(seed)
    state=np.zeros((runs,a.n),dtype=np.uint8);lost=np.zeros(runs,bool);spam_bad=np.zeros(runs,bool)
    storage_s=active_s=0.;log_product=0.;has_zero=False;log_surv=0.;surv_zero=False
    peak_nbar=float(nbar.max());gate_records=[];move_events=0;ion_edges=0;ion_junctions=0;ion_moves=0;cool_count=0
    crosstalk=overlapping_gates(planned["events"])
    def multiply(value,survival):
        nonlocal log_product,has_zero,log_surv,surv_zero
        value=min(1.,max(0.,value));survival=min(1.,max(0.,survival))
        if value:log_product+=math.log(value)
        else:has_zero=True
        if survival:log_surv+=math.log(survival)
        else:surv_zero=True
    def noise(qs,f,s,d):
        # Gate/idle uniform conditional Pauli proxy, leakage fails whole shot.
        lost[:]|=rng.random(runs)>=s
        prob=pauli_probability(f,d)
        if len(qs)==1:
            err=rng.integers(1,4,runs,dtype=np.uint8)*(rng.random(runs)<prob)
            state[:,qs[0]]^=err
        else:
            err=rng.integers(1,16,runs,dtype=np.uint8)*(rng.random(runs)<prob)
            state[:,qs[0]]^=err&3;state[:,qs[1]]^=err>>2
        multiply(f*s,s)
    def idle(q,t):
        nonlocal storage_s,active_s
        if t<=0 or consumed[q]:return
        storage=loc[q].startswith("S")
        if storage:storage_s+=t
        else:active_s+=t
        nbar[q]+=hrate*t;f,s=idle_quality(p,t,storage,a);noise([q],f,s,2)
    # preparation error in known ground state, separated from gate identity
    # proxy; all ions start prepared in home wells, not a physical reset.
    for q in range(a.n):
        spam_bad[:]|=rng.random(runs)<a.prep_flip
        multiply(1-a.prep_flip,1.)
    for e in planned["events"]:
        kind=e["kind"]
        if kind=="lease":continue
        qs=e["ions"];t=e["end_s"]-e["start_s"]
        # End times for all operations involving a given ion are nonoverlap.
        for q in qs:
            idle(q,max(0.,e["start_s"]-last[q]))
            last[q]=e["end_s"]
        if kind=="move":
            move_events+=1;ion_moves+=len(qs);ion_edges+=len(qs)*e["edges"];ion_junctions+=len(qs)*e["junctions"]
            for q in qs:
                if not consumed[q]:
                    # Treat route duration as active even if departure is S.
                    active_s+=t;nbar[q]+=hrate*t+e["edges"]*kick+e["junctions"]*a.junction_kick
                    f,s=idle_quality(p,t,False,a);noise([q],f,s,2)
                loc[q]=e["destination"]
        elif kind in ("merge","split"):
            for q in qs:
                idle(q,t);nbar[q]+=a.split_merge_kick
        elif kind=="cool":
            cool_count+=1
            for q in qs:
                active_s+=t
                if a.cooling_rate_s:
                    steady=a.cooling_target+hrate/a.cooling_rate_s
                    nbar[q]=steady+(nbar[q]-steady)*math.exp(-a.cooling_rate_s*t)
                else:nbar[q]+=hrate*t
                f,s=idle_quality(p,t,False,a)
                # Multiply the coherence term in average fidelity by cooling contrast.
                c=math.sqrt(math.exp(-t/ion.t1_s))*math.exp(-phase_covariance(t,p)[0,0]/2)
                f-=c*(1-a.cooling_contrast)/3
                noise([q],f,s*(1-a.cooling_loss),2)
        elif kind in ("H","MS"):
            active_s+=len(qs)*t
            pre=float(np.mean(nbar[qs]));overlap=crosstalk[id(e)]
            if kind=="H":
                # Hadamard as a Clifford with full carrier X-duration/error proxy.
                f=b["X_conditional"];s=b["X_survival"];d=2;motion=None
                q=qs[0];v=state[:,q].copy();state[:,q]=((v&1)<<1)|(v>>1)
            else:
                m,motion,_=ms_quality(p,pre);f=m["conditional_fidelity"];s=m["survival"];d=4
                # Conjugate by exp(i*pi*XX/4); anti-commuting Paulis gain XX.
                q,r=qs;anti=((state[:,q]>>1)^(state[:,r]>>1))&1
                state[:,q]^=anti;state[:,r]^=anti
            noise(qs,f,s,d)
            # Parallel-drive disturbance proxy per ion. Overlap measured in
            # actual schedule; independent phase flips, not coherent crosstalk.
            pc=math.sin(a.crosstalk_angle_rad/2)**2
            pc=1-math.exp(-pc*overlap)
            for q in qs:
                state[:,q]^=2*(rng.random(runs)<pc).astype(np.uint8)
                multiply(1-2*pc/3,1.)
                nbar[q]+=hrate*t
            gate_records.append({"layer":e["layer"],"kind":kind,"zone":e["zone"],"ions":" ".join(map(str,qs)),
                 "start_s":e["start_s"],"end_s":e["end_s"],"nbar_before":pre,"nbar_after":float(np.mean(nbar[qs])),
                 "conditional_fidelity":f,"survival":s,"unconditional_fidelity":f*s,"unconditional_with_parallel_proxy":f*s*(1-2*pc/3)**len(qs),"overlap_load":overlap,
                 "parallel_phase_flip_per_ion":pc,"eta_rms_heated":motion["eta_rms_heated"] if motion is not None else None,
                 "ld_screen_pass":motion["eta_rms_below_0p3"] if motion is not None else None})
        elif kind=="readout":
            q=qs[0];idle(q,t)
            spam_bad[:]|=rng.random(runs)<a.readout_flip; multiply(1-a.readout_flip,1.)
            consumed[q]=True
        peak_nbar=max(peak_nbar,float(nbar.max()))
    good=~lost;identity=good&~np.any(state!=0,axis=1)
    ok=identity&~spam_bad
    # Distinguish the independent Favg product proxy from MC residual identity.
    gates=[e for e in planned["events"] if e["kind"] in ("H","MS")]
    ms=[r for r in gate_records if r["kind"]=="MS"]
    fmean=lambda k:float(np.mean([r[k] for r in gate_records]))
    metrics={"n":a.n,"compute_zones":a.compute_zones,"lasers":a.lasers,"detectors":a.detectors,"depth":a.depth,
        "execution_s":planned["makespan_s"],"gate_finish_s":planned["gate_finish_s"],"H_count":sum(e["kind"]=="H" for e in gates),
        "MS_count":len(ms),"parallel_peak":gate_peak(planned["events"]),"gate_busy_s":sum(e["end_s"]-e["start_s"] for e in gates),
        "laser_utilization":sum(e["end_s"]-e["start_s"] for e in gates)/(a.lasers*planned["makespan_s"]),
        "transport_events":move_events,"ion_transfers":ion_moves,"ion_edge_traversals":ion_edges,"ion_junction_traversals":ion_junctions,
        "transport_busy_s":sum(e["end_s"]-e["start_s"] for e in planned["events"] if e["kind"]=="move"),
        "cooling_operations":cool_count,"storage_ion_seconds":storage_s,"active_ion_seconds":active_s,
        "peak_nbar":peak_nbar,"mean_final_nbar_at_readout":float(nbar.mean()),"mean_ms_nbar":float(np.mean([r["nbar_before"] for r in ms])),
        "ms_ld_screen_pass_fraction":sum(r["ld_screen_pass"] for r in ms)/len(ms),
        "mean_gate_conditional_fidelity":fmean("conditional_fidelity"),"mean_gate_unconditional_fidelity":fmean("unconditional_fidelity"),
        "mean_gate_unconditional_with_parallel_proxy":fmean("unconditional_with_parallel_proxy"),
        "product_Favg_spam_proxy":0. if has_zero else math.exp(log_product),
        "log_product_Favg_spam_proxy":None if has_zero else log_product,
        "product_survival":0. if surv_zero else math.exp(log_surv),"log_product_survival":None if surv_zero else log_surv,
        "mc_retention":float(good.mean()),"mc_residual_identity":float(identity.mean()),
        "mc_identity_with_spam":float(ok.mean()),"mc_standard_error":float(math.sqrt(ok.mean()*(1-ok.mean())/runs)),
        "mean_parallel_overlap_load":float(np.mean([r["overlap_load"] for r in gate_records])),
        "audit":audit_result}
    return metrics,gate_records

def resource_estimate(n_logical,p):
    qec,_=physical_noise()
    # EXP-047 lower bound: each block needs 7 data + 1 ancilla,
    # 24 CX and 6 H per syndrome round; logical schedule parallelized
    # by blocks only if all compute/routing resources are available.
    return {"logical_qubits":n_logical,"data_ions":7*n_logical,"ancilla_ions":n_logical,
      "total_ions":8*n_logical,"syndrome_CX_per_round":24*n_logical,
      "syndrome_H_per_round":6*n_logical,"optimistic_all_block_parallel_round_s":syndrome_duration(qec),
      "serialized_block_round_s":n_logical*syndrome_duration(qec)}

def csv_write(path,rows):
    with path.open("w",newline="",encoding="utf-8") as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)

def run(output_dir=Path("results/EXP-048"),runs=2000,seed=229,depth=4,sizes=SIZES):
    if isinstance(runs,bool) or not isinstance(runs,int) or runs<2:raise ValueError("runs invalid")
    if isinstance(seed,bool) or not isinstance(seed,int) or seed<0:raise ValueError("seed invalid")
    if not sizes or len(set(sizes))!=len(sizes):raise ValueError("sizes invalid")
    dest=Path(output_dir);dest.mkdir(parents=True,exist_ok=True)
    p=Settings();base,_,_,_=baseline(p);results=[];gate_rows=[];summary={}
    for n in sizes:
        configurations={
          "serial":Architecture(n,1,1,1,depth),
          "parallel":Architecture(n,min(4,n//2),min(4,n//2),min(4,n//2),depth),
          "laser_limited":Architecture(n,min(4,n//2),1,min(4,n//2),depth),
          "parallel_no_recool":Architecture(n,min(4,n//2),min(4,n//2),min(4,n//2),depth,recool=False),
          "parallel_in_zone_recool":Architecture(n,min(4,n//2),min(4,n//2),min(4,n//2),depth,cooling_location="compute"),
          "parallel_optimized_motion":Architecture(n,min(4,n//2),min(4,n//2),min(4,n//2),depth,cooling_location="compute",
                                                  edge_kick_scale=.01,junction_kick=.001,split_merge_kick=.005),
          "parallel_hypothetical_storage":Architecture(n,min(4,n//2),min(4,n//2),min(4,n//2),depth,storage_idle_loss_scale=0.)}
        bycase={}
        for name,a in configurations.items():
            planned=plan(a,base["MS_duration_s"],TH.pi_s)
            m,gates=evaluate_schedule(a,p,planned,seed+n,runs)
            bycase[name]={"architecture":asdict(a),"metrics":m}
            results.append({"case":name,**{k:v for k,v in m.items() if k!="audit"}})
            gate_rows.extend({"n":n,"case":name,**row} for row in gates)
            if name=="parallel":
                # Full trace for every size under the parallel policy.
                (dest/f"parallel_schedule_{n}.json").write_text(json.dumps(planned,indent=2,allow_nan=False),encoding="utf-8")
        for name,c in bycase.items():
            m=c["metrics"];m["speedup_vs_serial"]=bycase["serial"]["metrics"]["execution_s"]/m["execution_s"]
        summary[str(n)]=bycase
    for row in results:row["speedup_vs_serial"]=summary[str(row["n"])][row["case"]]["metrics"]["speedup_vs_serial"]
    qec=[resource_estimate(n,p) for n in sizes]
    output={"species":SPECIES,"encoding":ENCODING,"status":"conservative scheduling plus thermal/Pauli proxy; not hardware or fault-tolerance proof",
            "environment":asdict(p),"inherited_nominal":base,"runs":runs,"seed":seed,"cases":summary,"qec_resource_lower_bounds":qec}
    (dest/"scalability_summary.json").write_text(json.dumps(output,indent=2,allow_nan=False),encoding="utf-8")
    csv_write(dest/"scalability_metrics.csv",results);csv_write(dest/"gate_motion_and_quality.csv",gate_rows);csv_write(dest/"qec_resource_estimates.csv",qec)
    print("EXP-048: 229Th3+ QCCD multi-zone scheduling and scaling")
    print("Parallel vs serial end-to-end scheduled execution (same circuit):")
    for n in sizes:
        a=summary[str(n)]["serial"]["metrics"];b=summary[str(n)]["parallel"]["metrics"]
        print(f"N={n:2d} serial={a['execution_s']:.6f}s parallel={b['execution_s']:.6f}s speedup={b['speedup_vs_serial']:.3f} peak={b['parallel_peak']} transfers={b['ion_transfers']} LD-screen={b['ms_ld_screen_pass_fraction']:.3f} log-product={b['log_product_Favg_spam_proxy']}")
    print("All schedules passed resource, continuity and zone-capacity audit.")
    print("Fidelity products and Pauli samples are model proxies, not application success or measured hardware.")
    return output

if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--output-dir",type=Path,default=Path("results/EXP-048"))
    cli.add_argument("--runs",type=int,default=2000);cli.add_argument("--seed",type=int,default=229);cli.add_argument("--depth",type=int,default=4)
    args=cli.parse_args();run(args.output_dir,args.runs,args.seed,args.depth)
