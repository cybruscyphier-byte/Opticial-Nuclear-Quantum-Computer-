"""EXP-049: integrated 229Th3+ workflows, EPC reuse, cooling and reset accounting."""
from __future__ import annotations
import argparse,csv,json,math
from dataclasses import asdict,dataclass,replace
from functools import lru_cache
from pathlib import Path
import numpy as np
from scipy.constants import h,k as k_B
from scipy.linalg import expm
from .exp016_spam import Reset,initialize
from .exp022_entanglement import I,X,HAD,TARGET
from .exp025_teleportation import Protocol,pauli_weights,teleport_channel
from .exp026_resource_bank import Bank,ResourceModel
from .exp039_advanced_rb import unitary,superop,local_pair_channel
from .exp040_epc_workload import transfer_map
from .exp041_analog import Analog,coupling,ops,dynamics,vec,unvec
from .exp042_annealing import Anneal,matrices,generators,ground_indices,classical_energies,xbasis,schedule
from .exp044_network_operations import NetworkOps,simulate as network_simulate,REFERENCE
from .exp030_purification import werner
from .exp045_reference_comparison import TH,valid,probability,local_noise,single_channels,transport
from .exp046_environmental_noise import Settings,ion_env,phase_covariance,dephasing_channel,two_gate

SPECIES="229Th3+"
ENCODING="nuclear ground/isomer"
GROUND=np.diag([1.,0.,0.,0.]).astype(complex)

@dataclass(frozen=True)
class Cooling:
    name:str="direct_proxy"
    duration_s:float=.002
    rate_s:float=2000.
    target_nbar:float=.05
    contrast:float=.998
    loss:float=.002
    def __post_init__(self):
        if self.name not in ("direct_proxy","sympathetic_proxy"):raise ValueError("unknown cooler")
        for k in ("duration_s","rate_s","target_nbar"):valid(k,getattr(self,k))
        for k in ("contrast","loss"):probability(k,getattr(self,k))

DIRECT=Cooling()
SYMPATHETIC=Cooling("sympathetic_proxy",.006,800.,.05,.9998,.0002)

@dataclass(frozen=True)
class Configuration:
    sites:int=2
    jobs:int=4
    mode:str="epc"
    cooling:Cooling=DIRECT
    environment:Settings=Settings()
    reset:Reset=Reset()
    reset_ready_prob:float=.99
    repump_prob:float=.99
    reset_attempts:int=2
    ready_nbar:float=.5
    initial_nbar:float=2.
    bank_capacity:int=6
    workers:int=4
    deadline_s:float=1.5
    max_age_s:float=1.1
    min_quality:float=.95
    commit_s:float=.01
    local_transport_s:float=.0002
    local_transport_kick:float=.1
    analog_s:float=.04
    anneal_s:float=.12
    anneal_steps:int=18
    network_ticks:int=240
    network_enabled:bool=True
    interface_enabled:bool=True
    interface_success:float=.9
    interface_depolarization:float=.02
    readout_s:float=.002
    readout_flip:float=.01
    ideal:bool=False
    def __post_init__(self):
        for k,lo in (("sites",1),("jobs",1),("reset_attempts",1),("bank_capacity",2),("workers",1),("anneal_steps",3),("network_ticks",1)):
            v=getattr(self,k)
            if isinstance(v,bool) or not isinstance(v,int) or v<lo:raise ValueError(k+" invalid")
        if self.mode not in ("epc","stationary") or self.mode=="epc" and self.sites<2:raise ValueError("invalid carrier policy")
        if self.anneal_steps%3:raise ValueError("anneal steps must be multiple of 3")
        if not isinstance(self.cooling,Cooling) or not isinstance(self.environment,Settings) or not isinstance(self.reset,Reset):raise ValueError("invalid model")
        for k in ("deadline_s","max_age_s","ready_nbar","initial_nbar","commit_s","local_transport_s","local_transport_kick","readout_s"):
            valid(k,getattr(self,k))
        for k in ("analog_s","anneal_s"):valid(k,getattr(self,k),strict=True)
        for k in ("reset_ready_prob","repump_prob","min_quality","interface_success","interface_depolarization","readout_flip"):
            probability(k,getattr(self,k))
        for k in ("network_enabled","interface_enabled","ideal"):
            if not isinstance(getattr(self,k),bool):raise ValueError(k+" must be bool")

def cooled(nbar,heating,cool):
    valid("nbar",nbar);valid("heating",heating)
    if cool.rate_s==0:return nbar+heating*cool.duration_s
    eq=cool.target_nbar+heating/cool.rate_s
    return eq+(nbar-eq)*math.exp(-cool.rate_s*cool.duration_s)

def reset_characterization(p):
    # EXP-016 initial worst logical isomer, outside absorbing (repump
    # handled separately as an assumed readiness probability here).
    r=initialize(p);g,e,m,l=np.diag(r).real
    # All residual intermediate/outside weight is treated as not ready.
    live=g+m
    return {"ground":float(g),"isomer":float(m),"outside_or_intermediate":float(e+l),
            "logical_survival":float(live),"conditional_ground":float(g/live) if live else 0.}

def passive_wait(t1_s,target=.99):
    valid("T1",t1_s,strict=True)
    if not 0<target<1:raise ValueError("target outside (0,1)")
    return -t1_s*math.log1p(-target)

@lru_cache(None)
def resource_model(c):
    return ResourceModel(Bank(protocol=replace(Protocol(),commit_s=c.commit_s),capacity=c.bank_capacity,
                              workers=c.workers,commit_workers=2,minimum_quality=c.min_quality))

def apply(ch,r):return (ch@r.ravel()).reshape(4,4)
def pure_apply(u,r):return u@r@u.conj().T

def idle_map(p,t,contrast=1.,extra_loss=0.,ideal=False):
    if ideal:return np.eye(16,dtype=complex)
    ion,e=ion_env(p)
    l=local_noise(ion,e,t,contrast=contrast,extra_survival=1-extra_loss)
    return dephasing_channel(phase_covariance(t,p))@local_pair_channel(l,l)

def temperature(nbar,f):
    return 0. if nbar==0 else h*f/(k_B*math.log1p(1/nbar))

@lru_cache(None)
def analog_model(c):
    p=c.environment;ion,e=ion_env(p)
    a=Analog(ions=2,trap_hz=p.trap_hz,carrier_pi_s=TH.pi_s,field_hz=2.,
        duration_s=c.analog_s,segments=1,nbar=e.nbar,heating_quanta_s=0. if c.ideal else e.heating_th_quanta_s,
        nuclear_decay_s_inv=0. if c.ideal else 1/ion.t1_s,dephasing_s_inv=0. if c.ideal else p.markov_rate_s,
        electronic_loss_s_inv=0. if c.ideal else ion.idle_loss_s,
        scattering_loss_s_inv=0. if c.ideal else max(0.,ion.ms_loss_s-ion.idle_loss_s))
    d=coupling(a);h,L,loss=dynamics(a,d,ops(2))
    return a,expm(L.toarray()*a.duration_s)*math.exp(-loss*a.duration_s),expm(-1j*h*a.duration_s)

@lru_cache(None)
def anneal_model(c):
    p=c.environment;ion,e=ion_env(p)
    a=Analog(ions=2,trap_hz=p.trap_hz,carrier_pi_s=TH.pi_s,field_hz=0.,
        duration_s=c.anneal_s,segments=3,nbar=e.nbar,heating_quanta_s=0. if c.ideal else e.heating_th_quanta_s,
        nuclear_decay_s_inv=0. if c.ideal else 1/ion.t1_s,dephasing_s_inv=0. if c.ideal else p.markov_rate_s,
        electronic_loss_s_inv=0. if c.ideal else ion.idle_loss_s,
        scattering_loss_s_inv=0. if c.ideal else max(0.,ion.ms_loss_s-ion.idle_loss_s))
    cfg=Anneal(analog=a,bias_hz=(.30,-.20),steps=c.anneal_steps,profile="cosine")
    d,o,driver,problem,interaction,xs=matrices(cfg)
    idle,A,B,_=generators(cfg,d,o,driver,problem,interaction,xs)
    dt=a.duration_s/c.anneal_steps;sub=c.anneal_steps//3
    maps=[];ideal=[]
    for k in range(3):
        L=np.eye(16,dtype=complex);U=np.eye(4,dtype=complex)
        for j in range(k*sub,(k+1)*sub):
            s=schedule((j+.5)/c.anneal_steps,"cosine")
            L=expm((idle+(1-s)*A+s*B).toarray()*dt)@L
            U=expm(-1j*((1-s)*driver+s*problem)*dt)@U
        maps.append(L*math.exp(-2*(a.electronic_loss_s_inv+a.scattering_loss_s_inv)*dt*sub));ideal.append(U)
    en=classical_energies(d["J_rad_s"],cfg.bias_hz);inds=ground_indices(en);xb=xbasis(2)
    project=xb[:,inds]@xb[:,inds].conj().T
    return a,maps,ideal,project

def state_metrics(r,ref):
    s=float(np.clip(np.trace(r).real,0,1))
    f=float(np.clip(np.trace(ref@r).real,0,s))
    return {"survival":s,"unconditional_fidelity":f,"conditional_fidelity":f/s if s>1e-15 else None}

@dataclass
class Carrier:
    status:str="dirty"
    nbar:float=2.
    stamp:float=0.
    ready_at:float=0.
    pending_success:bool=False
    uses:int=0

class Engine:
    def __init__(self,c,seed):
        self.c=c;self.seed=seed;self.rng=np.random.default_rng(seed)
        self.model=resource_model(c);self.p=c.environment;self.ion,self.env=ion_env(self.p)
        self.heat=0. if c.ideal else self.env.heating_th_quanta_s
        self.now=0.;self.maintenance_free=0.;self.credit=0.;self.bank=[];self.serial=0
        self.sites=[Carrier(nbar=c.initial_nbar) for _ in range(c.sites)]
        self.active=None;self.rho=None;self.ref=None;self.events=[]
        self.count={k:0 for k in ("attempts","true_heralds","false_heralds","expired","quality_discarded",
            "consumed","commit_failures","handoffs","reuses","reset_attempts","reset_failures","reset_successes",
            "quarantined","network_pairs_consumed","network_attempts","network_failures","cool_live_operations","motion_screens_checked","motion_screen_failures")}
        self.used=set();self.peak=0;self.wait_s=0.;self.reset_busy_s=0.;self.cool_busy_s=0.
        self.network_s=0.;self.live_cool_s=0.;self.transport_s=0.
        self.reset_info=reset_characterization(c.reset)
    def log(self,kind,**kw):
        self.events.append({"kind":kind,"time_s":self.now,"active":self.active,**kw})
    def update_sites(self):
        for i,s in enumerate(self.sites):
            if s.status=="pending" and self.now+1e-12>=s.ready_at:
                s.status="ready" if s.pending_success else "quarantine"
                if not s.pending_success:self.count["quarantined"]+=1
                self.log("maintenance_complete",site=i,outcome=s.status,nbar=self.motion(i))
    def motion(self,i,t=None):
        s=self.sites[i];t=self.now if t is None else t
        if t<s.stamp-1e-9:raise RuntimeError("carrier state not yet available")
        return s.nbar+self.heat*max(0.,t-s.stamp)
    def set_motion(self,i,nbar,t=None):
        self.sites[i].nbar=nbar;self.sites[i].stamp=self.now if t is None else t
    def recycle(self,i):
        if i==self.active or self.sites[i].status in ("live","pending"):raise RuntimeError("cannot reset live or pending carrier")
        s=self.sites[i];t=max(self.now,self.maintenance_free)
        nbar=self.motion(i,t);success=False
        for k in range(self.c.reset_attempts):
            start=t;self.count["reset_attempts"]+=1
            t+=self.c.reset.duration_s;self.reset_busy_s+=self.c.reset.duration_s
            nbar+=self.heat*self.c.reset.duration_s
            before=nbar;nbar=cooled(nbar,self.heat,self.c.cooling)
            t+=self.c.cooling.duration_s;self.cool_busy_s+=self.c.cooling.duration_s
            self.maintenance_free=t
            # Two ions; independent readiness flags and assumed repumping
            # from unavailable states. Conditional residual isomer not flagged.
            q=(self.c.reset_ready_prob*self.c.repump_prob*self.reset_info["logical_survival"])**2
            success=(self.c.ideal or self.rng.random()<q) and nbar<=self.c.ready_nbar
            self.count["reset_successes" if success else "reset_failures"]+=1
            self.log("reset_and_cool_scheduled",site=i,start_s=start,end_s=t,attempt=k+1,
                nbar_before=before,nbar_after=nbar,accepted=bool(success),conditional_ground=1. if self.c.ideal else self.reset_info["conditional_ground"])
            if success:break
        s.status="pending";s.ready_at=t;s.pending_success=bool(success)
        self.set_motion(i,nbar,t)
    def prune(self,t):
        keep=[]
        for b in self.bank:
            age=t-b["born"]
            if age>self.c.max_age_s+1e-12:self.count["expired"]+=1
            elif not self.c.ideal and self.model.quality(max(0,int(math.ceil(age/self.model.slot_s-1e-12))))<self.c.min_quality:
                self.count["quality_discarded"]+=1
            else:keep.append(b)
        self.bank=keep
    def generate(self,start,duration,enabled):
        if self.c.mode!="epc" or not enabled:
            self.credit=0.;self.prune(start+duration);return
        # Partial generation credit accumulates only across consecutive enabled
        # intervals. Interrupted generation is discarded, never counted as herald.
        end=start+duration;tick=start+(self.model.slot_s-self.credit)
        while tick<=end+1e-12:
            self.prune(tick)
            num=min(self.c.workers,self.c.bank_capacity-len(self.bank))
            for _ in range(num):
                self.count["attempts"]+=1
                u=self.rng.random()
                if self.c.ideal or u<self.model.true:
                    true=True
                elif u<self.model.herald:true=False
                else:continue
                self.count["true_heralds" if true else "false_heralds"]+=1
                self.bank.append({"id":self.serial,"born":tick,"true":true});self.serial+=1
            self.peak=max(self.peak,len(self.bank));tick+=self.model.slot_s
        self.credit=max(0.,min(self.model.slot_s,end-(tick-self.model.slot_s)))
        self.prune(end)
    def advance(self,t,idle=False,generate=True,reason=""):
        valid("duration",t);start=self.now
        if idle and self.active is not None and t:
            self.rho=apply(idle_map(self.p,t,ideal=self.c.ideal),self.rho)
        self.generate(start,t,generate);self.now=start+t;self.update_sites()
        if reason:self.log(reason,start_s=start,end_s=self.now)
    def available(self,exclude=None):
        self.update_sites()
        return [i for i,s in enumerate(self.sites) if i!=exclude and s.status=="ready"]
    def acquire(self):
        start=self.now
        while not self.available():
            pending=[s.ready_at for s in self.sites if s.status=="pending"]
            if not pending or self.now-start>=self.c.deadline_s:return False
            self.advance(min(max(0.,min(pending)-self.now),self.c.deadline_s-(self.now-start)),reason="wait_for_prepared_site")
        i=self.available()[0];s=self.sites[i]
        if s.uses:self.count["reuses"]+=1
        s.uses+=1;s.status="live";self.active=i
        g=1. if self.c.ideal else self.reset_info["conditional_ground"]
        self.rho=np.diag([g*g,g*(1-g),g*(1-g),(1-g)**2]).astype(complex)
        self.ref=GROUND.copy();self.log("job_prepared",site=i,nbar=self.motion(i),conditional_ground=g)
        return True
    def retire(self):
        if self.active is None:raise RuntimeError("no live state")
        old=self.active;self.active=None;self.sites[old].status="dirty"
        self.recycle(old)
    def live_cool(self):
        if self.active is None:raise RuntimeError("live carrier required")
        if self.maintenance_free>self.now:
            dt=self.maintenance_free-self.now;self.wait_s+=dt;self.advance(dt,idle=True,reason="wait_shared_cooler")
        i=self.active;before=self.motion(i);cool=self.c.cooling
        prior=state_metrics(self.rho,self.ref)
        self.rho=apply(idle_map(self.p,cool.duration_s,cool.contrast,cool.loss,self.c.ideal),self.rho)
        after=cooled(before,self.heat,cool)
        self.maintenance_free=self.now+cool.duration_s
        self.live_cool_s+=cool.duration_s;self.cool_busy_s+=cool.duration_s;self.count["cool_live_operations"]+=1
        self.advance(cool.duration_s,reason="live_recooling")
        self.set_motion(i,after)
        self.log("live_cooling_result",site=i,nbar_before=before,nbar_after=after,
                 survival_before=prior["survival"],survival_after=state_metrics(self.rho,self.ref)["survival"],
                 conditional_fidelity_before=prior["conditional_fidelity"],conditional_fidelity_after=state_metrics(self.rho,self.ref)["conditional_fidelity"])
    def handoff(self):
        if self.c.mode=="stationary":return True
        if self.active is None:raise RuntimeError("live source required")
        start=self.now
        # Source remains live until irrevocable two-pair commitment.
        while True:
            self.prune(self.now)
            available=self.available(self.active)
            # Test resource age and quality at the future commit completion
            # using public timestamps, not latent true/false labels.
            eligible=[b for b in self.bank if self.now+self.c.commit_s-b["born"]<=self.c.max_age_s+1e-12 and
                (self.c.ideal or self.model.quality(max(0,int(math.ceil((self.now+self.c.commit_s-b["born"])/self.model.slot_s-1e-12))))>=self.c.min_quality)]
            if available and len(eligible)>=2:break
            remaining=self.c.deadline_s-(self.now-start)
            if remaining<=1e-12:
                self.log("handoff_precommit_timeout");return False
            dt=min(remaining,self.model.slot_s);self.wait_s+=dt
            self.advance(dt,idle=True,reason="wait_bell_or_carrier")
        src=self.active;dst=available[0]
        chosen=sorted(eligible,key=lambda b:b["born"],reverse=True)[:2];ids=[b["id"] for b in chosen]
        for b in chosen:
            if b["id"] in self.used:raise RuntimeError("double use")
            self.used.add(b["id"]);self.bank.remove(b);self.count["consumed"]+=1
        self.sites[dst].status="reserved"
        self.advance(self.c.commit_s,idle=True,generate=False,reason="bell_commit")
        flags=[];weights=[]
        for b in chosen:
            age=max(0,int(math.ceil((self.now-b["born"])/self.model.slot_s-1e-12)))
            protocol=self.model.config.protocol
            flag=not self.c.ideal and ((not b["true"] and self.rng.random()>=protocol.false_resource_output_fraction) or self.rng.random()<protocol.postcommit_erasure)
            flags.append(bool(flag))
            w=np.array([1.,0,0,0]) if self.c.ideal else self.model.weights(age) if b["true"] else np.full(4,.25)
            # Residual preparation error of a destination ion is an additional
            # symmetric depolarization proxy (separate from optical link model).
            weights.append(pauli_weights(w,depolarize=0. if self.c.ideal else 1-self.reset_info["conditional_ground"]))
        self.log("handoff_commit",source=src,destination=dst,ids=ids,flags=flags)
        # The source was consumed by Bell measurement regardless of outcome.
        self.active=None;self.sites[src].status="dirty";self.recycle(src)
        if any(flags):
            self.count["commit_failures"]+=1;self.sites[dst].status="dirty";self.recycle(dst)
            self.rho*=0;return False
        self.rho=apply(transfer_map(weights),self.rho)
        s=self.sites[dst]
        if s.uses:self.count["reuses"]+=1
        s.uses+=1;s.status="live";self.active=dst;self.count["handoffs"]+=1
        self.log("handoff_complete",source=src,destination=dst,ids=ids,survival=state_metrics(self.rho,self.ref)["survival"])
        return True
    def route_to_compute(self):
        # Single prescribed round-trip transport proxy used consistently
        # before each active segment; no assertion of a physical waveform.
        self.advance(self.c.local_transport_s,idle=True,reason="local_transport")
        i=self.active;self.set_motion(i,self.motion(i)+self.c.local_transport_kick)
        self.transport_s+=self.c.local_transport_s
    def gate(self,kind):
        self.route_to_compute();self.live_cool()
        i=self.active;nbar=self.motion(i);p=self.p
        screen=None
        if kind=="MS":
            ch,t,details=two_gate(replace(p,mode_temperature_K=temperature(nbar,p.trap_hz)))
            u=TARGET;screen=details["eta_rms_below_0p3"]
            if self.c.ideal:ch=unitary(u)
            self.rho=apply(ch,self.rho)
        elif kind in ("H","X"):
            # EXP-045 pulse-area channel on first ion, spectator idle.
            x,hch=single_channels(self.ion,self.env,TH.pi_s)
            t=TH.pi_s/2 if kind=="H" else TH.pi_s
            u=np.kron(HAD if kind=="H" else X,I)
            ch=dephasing_channel(phase_covariance(t,p))@local_pair_channel(hch if kind=="H" else x,local_noise(self.ion,self.env,t))
            self.rho=apply(unitary(u) if self.c.ideal else ch,self.rho)
        elif kind=="analog":
            a,L,u=analog_model(self.c);t=a.duration_s
            screen=coupling(replace(a,nbar=nbar))["elimination_indicator_ok"]
            self.rho=unvec(L@vec(self.rho),4)
            # Additional static/OU phase only (Markov already in generator).
            if not self.c.ideal:self.rho=apply(dephasing_channel(phase_covariance(t,replace(p,markov_rate_s=0))),self.rho)
        elif kind.startswith("anneal"):
            segment=int(kind[-1]);a,maps,ideals,_=anneal_model(self.c)
            u=ideals[segment];t=a.duration_s/3
            screen=coupling(replace(a,nbar=nbar,duration_s=t,field_hz=4.))["elimination_indicator_ok"]
            self.rho=unvec(maps[segment]@vec(self.rho),4)
            if not self.c.ideal:self.rho=apply(dephasing_channel(phase_covariance(t,replace(p,markov_rate_s=0))),self.rho)
        else:raise ValueError("unknown segment")
        if screen is not None:
            self.count["motion_screens_checked"]+=1
            self.count["motion_screen_failures"]+=int(not screen)
        self.ref=pure_apply(u,self.ref);self.advance(t,reason="compute_"+kind)
        self.log("compute_result",operation=kind,nbar_before=nbar,nbar_after=self.motion(i),motion_screen=screen,
                 **state_metrics(self.rho,self.ref))
    def network(self,job):
        if not self.c.network_enabled:return "local_only"
        if not self.c.interface_enabled:
            self.log("network_blocked",reason="Th-to-network interface not provided");return "interface_blocked"
        # EXP-044 performs a single finite authenticated remote teleportation
        # transaction on demand; no pre-distributed inter-job inventory claimed.
        nc=NetworkOps(target_deliveries=1,ticks=self.c.network_ticks)
        if self.c.ideal:
            dt=nc.generation_overhead_s+2*nc.one_way_s+nc.delivery_s+nc.one_way_s
            net={"completed":True,"wall_s":dt,"quantum_link_attempts":1,"delivered_count":1,
                 "deliveries":[{"pair_id":0,"bell_fidelity":1.,"task":"teleport"}]}
        else:net=network_simulate(nc,self.seed*1009+job)
        self.count["network_attempts"]+=net["quantum_link_attempts"]
        self.network_s+=net["wall_s"];self.advance(net["wall_s"],idle=True,reason="remote_resource_and_feedforward")
        if not net["completed"]:
            self.count["network_failures"]+=1;self.log("network_timeout");return "network_timeout"
        self.count["network_pairs_consumed"]+=net["delivered_count"]
        item=net["deliveries"][0]
        self.log("network_pair_consumed",pair_id=f"{job}:{item['pair_id']}",bell_fidelity=item["bell_fidelity"])
        if not self.c.ideal and self.rng.random()>=self.c.interface_success:
            self.count["network_failures"]+=1;self.rho*=0;return "interface_erasure"
        # EXP-044 reports only Bell fidelity; approximate with Werner
        # weights, explicitly separate hypothetical Th-to-Yb interface.
        w=werner(item["bell_fidelity"])
        if not self.c.ideal:w=pauli_weights(w,depolarize=self.c.interface_depolarization)
        self.rho=apply(local_pair_channel(np.eye(4,dtype=complex),superop(lambda r:teleport_channel(r,w),2)),self.rho)
        return "network_complete"
    def readout(self,job_type,network_done):
        # Terminal measurement proxy: no actual outcome observed. If one
        # qubit migrated to Yb, conservatively apply Th idle proxy to both
        # during readout time; not calibrated cross-species detector.
        self.advance(self.c.readout_s,idle=True,reason="terminal_readout")
        f=state_metrics(self.rho,self.ref)
        flip=0. if self.c.ideal else self.c.readout_flip
        # Exact independent assignment flips on computational or X-basis
        # outcomes. For digital/analogue target use state fidelity separately.
        u=xbasis(2) if job_type=="anneal" else np.eye(4)
        pop=np.diag(u.conj().T@self.rho@u).real
        A=np.kron([[1-flip,flip],[flip,1-flip]],[[1-flip,flip],[flip,1-flip]])
        reported=A@pop
        if job_type=="anneal":
            _,_,_,project=anneal_model(self.c)
            inds=np.flatnonzero(np.diag(u.conj().T@project@u).real>.5)
            f["unconditional_ground_probability"]=float(np.clip(np.trace(project@self.rho).real,0,1))
            f["ideal_ground_probability"]=float(np.trace(project@self.ref).real)
            f["reported_ground_probability"]=float(np.clip(reported[inds].sum(),0,1))
        else:f.update(unconditional_ground_probability=None,ideal_ground_probability=None,reported_ground_probability=None)
        # Digitally retained state metrics count all lost probability; output
        # classification is a separate distribution, not multiplied into F.
        return {**f,"reported_probabilities":[float(max(0.,x)) for x in reported]}
    def check(self):
        if len(self.bank)>self.c.bank_capacity:raise RuntimeError("bank capacity")
        if self.count["true_heralds"]+self.count["false_heralds"]!=self.count["consumed"]+self.count["expired"]+self.count["quality_discarded"]+len(self.bank):raise RuntimeError("bank conservation")
        if len(self.used)!=self.count["consumed"]:raise RuntimeError("resource reuse")
        if sum(s.status=="live" for s in self.sites)!=(self.active is not None):raise RuntimeError("live ownership mismatch")
    def run(self):
        # Initial preparation of all finite sites; one maintenance lane.
        # Stationary case uses one site; extra sites are not prepared.
        for i in range(self.c.sites if self.c.mode=="epc" else 1):self.recycle(i)
        jobs=[]
        for j in range(self.c.jobs):
            job_type="digital_analog" if j%2==0 else "anneal";t=self.now
            if not self.acquire():
                jobs.append({"job":j,"type":job_type,"outcome":"no_prepared_carrier","elapsed_s":self.now-t,"survival":0.,"unconditional_fidelity":0.,"conditional_fidelity":None,
                            "unconditional_ground_probability":None,"ideal_ground_probability":None,"reported_ground_probability":None,"reported_probabilities":None})
                continue
            groups=(("MS","H"),("analog",),("X",)) if job_type=="digital_analog" else (("anneal0",),("anneal1",),("anneal2",))
            status="local_complete"
            for k,group in enumerate(groups):
                for kind in group:self.gate(kind)
                if k<2 and not self.handoff():
                    status="handoff_abort";break
            if status=="local_complete":
                status=self.network(j)
            if status in ("local_only","network_complete"):
                f=self.readout(job_type,status=="network_complete")
            else:f={"survival":0.,"unconditional_fidelity":0.,"conditional_fidelity":None,
                    "unconditional_ground_probability":None,"ideal_ground_probability":None,"reported_ground_probability":None,"reported_probabilities":None}
            if self.active is not None:self.retire()
            jobs.append({"job":j,"type":job_type,"outcome":status,"elapsed_s":self.now-t,**f})
            self.check()
        # Finish scheduled reset/cooling before reporting reusable inventory.
        if self.maintenance_free>self.now:self.advance(self.maintenance_free-self.now,generate=False,reason="drain_maintenance")
        self.check()
        completed=sum(r["outcome"] in ("network_complete","local_only") for r in jobs)
        return {"jobs":jobs,"events":self.events,"counts":dict(self.count),"wall_s":self.now,"wait_s":self.wait_s,
            "reset_busy_s":self.reset_busy_s,"cool_busy_s":self.cool_busy_s,"network_s":self.network_s,
            "live_cool_s":self.live_cool_s,"transport_s":self.transport_s,"bank_remaining":len(self.bank),
            "peak_bank":self.peak,"ready_sites":sum(s.status=="ready" for s in self.sites),
            "site_uses":[s.uses for s in self.sites],"completed_jobs":completed,
            "completion_fraction":completed/self.c.jobs,"mean_unconditional_fidelity":float(np.mean([r["unconditional_fidelity"] for r in jobs])),
            "mean_survival":float(np.mean([r["survival"] for r in jobs])),
            "fidelity_weighted_throughput_hz":sum(r["unconditional_fidelity"] for r in jobs)/self.now if self.now else 0.,
            "completion_throughput_hz":completed/self.now if self.now else 0.}

def simulate(c=Configuration(),seed=229):
    if isinstance(seed,bool) or not isinstance(seed,int) or seed<0:raise ValueError("invalid seed")
    return Engine(c,seed).run()

def aggregate(trials):
    keys=("wall_s","wait_s","reset_busy_s","cool_busy_s","network_s","live_cool_s","transport_s",
          "completion_fraction","mean_unconditional_fidelity","mean_survival","fidelity_weighted_throughput_hz","completion_throughput_hz")
    result={k:float(np.mean([r[k] for r in trials])) for k in keys}
    result["mean_conditional_fidelity_survival_weighted"]=result["mean_unconditional_fidelity"]/result["mean_survival"] if result["mean_survival"] else None
    for k in trials[0]["counts"]:result["mean_"+k]=float(np.mean([r["counts"][k] for r in trials]))
    for job_type in ("digital_analog","anneal"):
        j=[r for trial in trials for r in trial["jobs"] if r["type"]==job_type]
        if j:
            result[job_type+"_mean_unconditional_fidelity"]=float(np.mean([r["unconditional_fidelity"] for r in j]))
            if job_type=="anneal":
                result["anneal_mean_unconditional_ground_probability"]=float(np.mean([r["unconditional_ground_probability"] or 0 for r in j]))
    result["fidelity_sem"]=float(np.std([r["mean_unconditional_fidelity"] for r in trials],ddof=1)/math.sqrt(len(trials)))
    return result

def run(output_dir=Path("results/EXP-049"),trials=24,seed=229,jobs=4):
    if isinstance(trials,bool) or not isinstance(trials,int) or trials<2:raise ValueError("trials invalid")
    if isinstance(seed,bool) or not isinstance(seed,int) or seed<0:raise ValueError("seed invalid")
    base=Configuration(jobs=jobs);dest=Path(output_dir);dest.mkdir(parents=True,exist_ok=True)
    cases={"epc_direct":base,"epc_sympathetic":replace(base,cooling=SYMPATHETIC),
           "stationary_direct":replace(base,sites=1,mode="stationary"),
           "epc_three_sites":replace(base,sites=3),
           "ideal_epc":replace(base,ideal=True),
           "interface_unavailable":replace(base,interface_enabled=False),
           "local_only":replace(base,network_enabled=False),
           "reset_stress":replace(base,reset_ready_prob=.5,repump_prob=.5)}
    result={};rows=[];jobrows=[]
    for name,c in cases.items():
        ts=[simulate(c,seed+i) for i in range(trials)]
        result[name]={"configuration":asdict(c),"aggregate":aggregate(ts),"example_trace":ts[0]}
        for i,t in enumerate(ts):
            rows.append({"case":name,"trial":i,**{k:v for k,v in t.items() if k not in ("jobs","events","counts","site_uses")},**t["counts"]})
            jobrows.extend({"case":name,"trial":i,**{k:v for k,v in j.items() if k!="reported_probabilities"}} for j in t["jobs"])
    summary={"species":SPECIES,"encoding":ENCODING,"network_memory_reference":REFERENCE,
      "status":"integrated theoretical workflow, interface and reset assumptions are not experimentally validated",
      "trials":trials,"seed":seed,"jobs_per_trial":jobs,"passive_reset_99_percent_s":passive_wait(TH.t1_s),
      "reset_characterization":reset_characterization(base.reset),"cases":result}
    (dest/"integrated_workflow_summary.json").write_text(json.dumps(summary,indent=2,allow_nan=False),encoding="utf-8")
    for name,r in (("workflow_trials.csv",rows),("workflow_jobs.csv",jobrows)):
        with (dest/name).open("w",encoding="utf-8",newline="") as f:
            w=csv.DictWriter(f,fieldnames=list(r[0]));w.writeheader();w.writerows(r)
    print("EXP-049: 229Th3+ digital/analogue/annealing + finite EPC and network workflows")
    for name,d in result.items():
        q=d["aggregate"]
        print(f"{name:24s} complete={q['completion_fraction']:.3f} F_uncond={q['mean_unconditional_fidelity']:.6g} survival={q['mean_survival']:.6g} jobs/s={q['completion_throughput_hz']:.3g} mean handoffs={q['mean_handoffs']:.3g} mean resets={q['mean_reset_attempts']:.3g}")
    print(f"Passive nuclear relaxation to 99% ground population: {summary['passive_reset_99_percent_s']:.3f}s; not active reset.")
    print("Cooling preserves logical information only under assumed disturbance channel. Live carrier never reset. No physical Th/Yb interface established.")
    return summary

if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir",type=Path,default=Path("results/EXP-049"))
    parser.add_argument("--trials",type=int,default=24);parser.add_argument("--seed",type=int,default=229);parser.add_argument("--jobs",type=int,default=4)
    a=parser.parse_args();run(a.output_dir,a.trials,a.seed,a.jobs)
