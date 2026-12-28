import csv,json,math,copy
from dataclasses import replace
import numpy as np
import pytest
from th229_qccd import exp048_qccd_scalability as m

@pytest.mark.parametrize("kwargs",[{"n":1},{"n":3},{"n":True},{"compute_zones":0},{"compute_zones":5},
    {"lasers":0},{"detectors":0},{"depth":0},{"depth":1.5},{"recool":1},{"cooling_location":"invalid"}])
def test_invalid_architecture(kwargs):
    with pytest.raises(ValueError):m.Architecture(**kwargs)

@pytest.mark.parametrize("field",["shuttle_edge_s","merge_s","split_s","readout_s"])
@pytest.mark.parametrize("v",[0,-1,math.nan])
def test_positive_duration(field,v):
    with pytest.raises(ValueError):replace(m.Architecture(),**{field:v})

@pytest.mark.parametrize("field",["junction_s","cooling_s","cooling_rate_s","cooling_target","split_merge_kick","junction_kick",
                                "storage_idle_loss_scale","edge_kick_scale"])
def test_nonnegative(field):
    with pytest.raises(ValueError):replace(m.Architecture(),**{field:-1})

@pytest.mark.parametrize("field",["cooling_loss","cooling_contrast","readout_flip","prep_flip"])
def test_probability(field):
    with pytest.raises(ValueError):replace(m.Architecture(),**{field:1.1})

def test_species():
    assert m.SPECIES=="229Th3+" and m.TH.charge_e==3

@pytest.mark.parametrize("n",m.SIZES)
def test_matching_workload(n):
    p=m.workload(n,4)
    assert len(p)==6
    for layer,L in enumerate(p):
        ions=[i for _,qs in L for i in qs]
        assert sorted(ions)==list(range(n))
        assert len(L)==(n if layer in (0,5) else n//2)

@pytest.mark.parametrize("n,d",[(3,4),(0,4),(2,0),(True,4),(2,1.5)])
def test_invalid_workload(n,d):
    with pytest.raises(ValueError):m.workload(n,d)

def test_path_connects_and_is_reversible():
    a=m.Architecture();g=m.graph(a);p=m.path(g,"S0","C1")
    assert p[0]=="S0" and p[-1]=="C1"
    assert m.path(g,"C1","S0")==p[::-1]
    assert all(y in g[x] for x,y in zip(p,p[1:]))

def test_invalid_path():
    with pytest.raises(ValueError):m.path(m.graph(m.Architecture()),"missing","C0")

def test_calendar_locks():
    c=m.Calendar()
    a=c.event("x",[],0,1,["r1"],0)
    b=c.event("y",[],0,2,["r1","r2"],0)
    d=c.event("z",[],0,.5,["r3"],0)
    assert (a,b,d)==(1,3,.5)

@pytest.mark.parametrize("n",m.SIZES)
def test_resource_audit_all_sizes(n):
    a=m.Architecture(n,min(4,n//2),min(4,n//2),min(4,n//2),depth=2)
    planned=m.plan(a,.03,.004);r=m.audit(a,planned)
    assert r["all_checks_passed"]
    assert all(v<=(1 if k.startswith("M") else 2) for k,v in r["peak_zone_occupancy"].items())
    assert 1<=m.gate_peak(planned["events"])<=a.lasers

def test_parallel_speedup_small():
    serial=m.Architecture(8,1,1,1,depth=2)
    parallel=replace(serial,compute_zones=4,lasers=4,detectors=4)
    a=m.plan(serial,.03,.004);b=m.plan(parallel,.03,.004)
    assert b["makespan_s"]<a["makespan_s"]
    assert m.gate_peak(a["events"])==1
    assert m.gate_peak(b["events"])>1

def test_laser_limit():
    a=m.Architecture(8,4,1,4,depth=2)
    assert m.gate_peak(m.plan(a,.03,.004)["events"])==1

def test_cooling_routes_and_in_zone():
    a=m.Architecture(4,2,2,2,depth=1)
    r=m.plan(a,.03,.004);b=m.plan(replace(a,cooling_location="compute"),.03,.004)
    assert m.audit(a,r)["all_checks_passed"]
    assert any(e["kind"]=="cool" and e["zone"].startswith("K") for e in r["events"])
    assert all(e["zone"].startswith("C") for e in b["events"] if e["kind"]=="cool")
    assert sum(e["kind"]=="move" for e in r["events"])>sum(e["kind"]=="move" for e in b["events"])

def test_no_recool_has_no_cool_events():
    a=m.Architecture(2,1,1,1,depth=1,recool=False)
    assert not any(e["kind"]=="cool" for e in m.plan(a,.03,.004)["events"])

def test_audit_detects_collision():
    a=m.Architecture(2,1,1,1,depth=1)
    plan=m.plan(a,.03,.004);bad=copy.deepcopy(plan)
    e=next(x for x in bad["events"] if x["kind"]=="H")
    bad["events"].append(copy.deepcopy(e))
    with pytest.raises(ValueError):m.audit(a,bad)

def test_audit_detects_wrong_route():
    a=m.Architecture(2,1,1,1,depth=1);p=m.plan(a,.03,.004)
    e=next(x for x in p["events"] if x["kind"]=="move")
    e["origin"]="wrong"
    with pytest.raises(ValueError):m.audit(a,p)

def test_audit_detects_missing_terminal_readout():
    a=m.Architecture(2,1,1,1,depth=1);p=m.plan(a,.03,.004)
    p["events"]=[e for e in p["events"] if e["kind"]!="readout"]
    with pytest.raises(ValueError):m.audit(a,p)

def test_overlap_calculation():
    gs=[dict(kind="H",start_s=0.,end_s=1.),dict(kind="MS",start_s=.5,end_s=1.5)]
    r=m.overlapping_gates(gs)
    assert r[id(gs[0])]==pytest.approx(.5)
    assert r[id(gs[1])]==pytest.approx(.5)
    assert m.gate_peak(gs)==2

def test_idle_quality_limit():
    p=m.Settings();a=m.Architecture()
    assert m.idle_quality(p,0,True,a)==pytest.approx((1,1))
    f,s=m.idle_quality(p,.1,True,a)
    f2,s2=m.idle_quality(p,.1,True,replace(a,storage_idle_loss_scale=0))
    assert f==f2 and s2==1 and s<1

def test_ms_thermal_validity():
    q=m.Settings();_,a,_=m.ms_quality(q,.05);_,b,_=m.ms_quality(q,20)
    assert a["eta_rms_below_0p3"] and not b["eta_rms_below_0p3"]

def test_pauli_probability_mapping():
    assert m.pauli_probability(1.,2)==0
    assert m.pauli_probability(.9,2)==pytest.approx(.15)
    assert m.pauli_probability(.9,4)==pytest.approx(.125)

def eval_small(a,p=m.Settings(),seed=229):
    b,*_=m.baseline(p)
    planned=m.plan(a,b["MS_duration_s"],m.TH.pi_s)
    return m.evaluate_schedule(a,p,planned,seed,40)

def test_metrics_and_gate_count():
    a=m.Architecture(4,2,2,2,depth=2)
    r,rows=eval_small(a)
    assert r["H_count"]==8 and r["MS_count"]==4
    assert len(rows)==12 and r["parallel_peak"]<=2
    assert r["transport_events"]>0 and r["ion_edge_traversals"]>=r["ion_transfers"]
    assert r["cooling_operations"]==4
    assert 0<=r["mc_residual_identity"]<=r["mc_retention"]<=1
    assert r["mc_identity_with_spam"]<=r["mc_residual_identity"]
    assert 0<r["product_Favg_spam_proxy"]<=r["product_survival"]<=1
    assert r["log_product_Favg_spam_proxy"]==pytest.approx(math.log(r["product_Favg_spam_proxy"]))

def test_recooling_effect():
    a=m.Architecture(4,2,2,2,depth=2,cooling_location="compute")
    r,_=eval_small(a);b,_=eval_small(replace(a,recool=False))
    assert r["mean_ms_nbar"]<b["mean_ms_nbar"]
    assert r["cooling_operations"]>0 and b["cooling_operations"]==0

def test_hypothetical_storage_survival():
    a=m.Architecture(4,1,1,1,depth=2)
    r,_=eval_small(a);b,_=eval_small(replace(a,storage_idle_loss_scale=0))
    assert r["execution_s"]==b["execution_s"]
    assert r["storage_ion_seconds"]==b["storage_ion_seconds"]>0
    assert b["product_survival"]>r["product_survival"]

def test_reproducibility():
    a=m.Architecture(2,1,1,1,depth=1)
    assert eval_small(a)==eval_small(a)

def test_qec_resource_estimate():
    x=m.resource_estimate(32,m.Settings())
    assert x["data_ions"]==224 and x["ancilla_ions"]==32 and x["total_ions"]==256
    assert x["syndrome_CX_per_round"]==768
    assert x["serialized_block_round_s"]==pytest.approx(32*x["optimistic_all_block_parallel_round_s"])

@pytest.mark.parametrize("runs",[0,1,True,1.5])
def test_bad_run_count(tmp_path,runs):
    with pytest.raises(ValueError):m.run(tmp_path,runs=runs,sizes=(2,))

def test_outputs(tmp_path):
    s=m.run(tmp_path,runs=10,depth=1,sizes=(2,4))
    assert s["species"]==m.SPECIES and set(s["cases"])=={"2","4"}
    assert len(s["cases"]["2"])==7
    assert json.loads((tmp_path/"scalability_summary.json").read_text())["seed"]==229
    assert (tmp_path/"parallel_schedule_4.json").is_file()
    with (tmp_path/"scalability_metrics.csv").open() as f:assert len(list(csv.DictReader(f)))==14

def test_audit_detects_missing_path_lock():
    a=m.Architecture(2,1,1,1,depth=1);p=m.plan(a,.03,.004)
    e=next(x for x in p["events"] if x["kind"]=="move")
    e["resources"].pop()
    with pytest.raises(ValueError):m.audit(a,p)

def test_audit_detects_missing_laser_reservation():
    a=m.Architecture(2,1,1,1,depth=1);p=m.plan(a,.03,.004)
    e=next(x for x in p["events"] if x["kind"]=="H")
    e["resources"]=[r for r in e["resources"] if not r.startswith("laser:")]
    with pytest.raises(ValueError):m.audit(a,p)
