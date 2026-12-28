import csv
import json
import math
import hashlib
from pathlib import Path
import pytest
from th229_qccd.exp050_release_audit import (
    NAMES,SUMMARIES,CORE,CHECKLIST,SPECIES,inventory,coverage,comparison,
    loss_budget,budgets,checks,headline,uncertainty,compare_inventory,
    load_json,number,probability,positive,equal,run,
)

def write_summary(root,n,obj,alt=False):
    dirname=f"EXP-{n:03}"+("-final" if alt else "")
    p=root/"results"/dirname/SUMMARIES[n]
    p.parent.mkdir(parents=True,exist_ok=True)
    p.write_text(json.dumps(obj),encoding="utf-8")
    return p

def create_sources(root):
    for n,name in enumerate(NAMES,1):
        module=f"exp{n:03}_{name}"
        for p in (root/"src"/"th229_qccd"/(module+".py"),root/"tests"/("test_"+module+".py")):
            p.parent.mkdir(parents=True,exist_ok=True);p.write_text("# fixture, not executed\n")

def fixture_data():
    profile=dict(T1_s=2000.,pi_s=.004,ms_s=.028,ramsey_1e_s=.2,echo_1e_s=.4,
                 X={"unconditional_fidelity":.97},MS={"unconditional_fidelity":.45})
    q={k:0 for k in ("true_heralds","false_heralds","consumed","expired","quality_discarded","reset_attempts","reset_successes","reset_failures")}
    trace=dict(counts=q,events=[],bank_remaining=0)
    def workflow(f,s,c):
        return dict(aggregate=dict(mean_unconditional_fidelity=f,mean_survival=s,completion_fraction=c,
                                   mean_network_pairs_consumed=0.),example_trace=trace)
    cases={k:workflow(.015,.03,.8) for k in ("epc_direct","epc_sympathetic","epc_three_sites","local_only","reset_stress")}
    cases.update(stationary_direct=workflow(.03,.05,.9),ideal_epc=workflow(1.,1.,1.),interface_unavailable=workflow(0.,0.,0.))
    return {
        41:{"cases":{"inherited_physical":{"final":{"unconditional_target_fidelity":.3,"survival":.5}}}},
        42:{"cases":{"inherited_physical":{"final":{"unconditional_ground_probability":.1,"survival":.5}}}},
        44:{"cases":{"direct":{"summary":{"mean_teleport_fidelity":.95}}}},
        45:{"cases":{"equal_carrier_duration":{"profiles":{SPECIES:profile,"40Ca+":dict(profile,T1_s=1.2)}}},
            "ions":[{"name":SPECIES,"driven_loss_s":6.7,"ms_loss_s":11.7}]},
        46:{"nominal":{"X_Favg":.97,"MS_Favg":.45,"transport_corrected_Favg":.996,"intrinsic_T1_s":2000.}},
        47:{"comparison":[{"case":"th046_nominal_proxy","encoded_joint_failure":1.,"matched_uncoded_joint_failure":1.,"native_uncoded_joint_failure":.94}]},
        48:{"cases":{str(n):{"parallel":{"metrics":{"audit":{"all_checks_passed":True},"execution_s":1.,"ms_ld_screen_pass_fraction":0.}}} for n in (2,4,8,16,32)}},
        49:{"passive_reset_99_percent_s":2000.*math.log(100),"cases":cases}
    }

def check_by_id(data,name):
    return next(x for x in checks(data) if x["id"]==name)

def test_manifest_complete():
    assert len(NAMES)==49 and len(CHECKLIST)==27
    assert set(CORE)<=SUMMARIES.keys()
    assert SUMMARIES[49]=="integrated_workflow_summary.json"

def test_missing_inventory(tmp_path):
    rows,data=inventory(tmp_path)
    assert len(rows)==49 and not data
    assert not any(x["source_present"] or x["test_present"] for x in rows)

def test_manifest_bytes(tmp_path):
    create_sources(tmp_path)
    p=write_summary(tmp_path,49,{"status":"theoretical"})
    rows,data=inventory(tmp_path)
    assert all(x["source_present"] and x["test_present"] for x in rows)
    assert rows[48]["summary_sha256"]==hashlib.sha256(p.read_bytes()).hexdigest()
    assert data[49]["status"]=="theoretical"

def test_fallback(tmp_path):
    write_summary(tmp_path,28,{"status":"fallback"},True)
    rows,data=inventory(tmp_path)
    assert data[28]["status"]=="fallback" and "fallback" in rows[27]["note"]
    write_summary(tmp_path,28,{"status":"primary"})
    assert inventory(tmp_path)[1][28]["status"]=="primary"

@pytest.mark.parametrize("bad",['{','[]','{"x": NaN}','{"x": Infinity}','{"x": 1e999}','{"x":1,"x":2}'])
def test_invalid_json(tmp_path,bad):
    p=tmp_path/"bad.json";p.write_text(bad)
    with pytest.raises(ValueError):load_json(p)

def test_invalid_summary(tmp_path):
    write_summary(tmp_path,49,{"species":"not thorium"})
    rows,data=inventory(tmp_path)
    assert 49 not in data and rows[48]["summary_status"]=="invalid_summary"

def test_older_summary_without_species(tmp_path):
    write_summary(tmp_path,14,{"model_status":"theoretical"})
    assert inventory(tmp_path)[0][13]["summary_status"]=="parsed"

def test_ambiguous_early_summary(tmp_path):
    p=tmp_path/"results"/"EXP-001";p.mkdir(parents=True)
    for f in ("a_summary.json","b_summary.json"):(p/f).write_text("{}")
    rows,data=inventory(tmp_path)
    assert 1 not in data and "ambiguous" in rows[0]["note"]

@pytest.mark.parametrize("x",[None,True,False,float("nan"),float("inf"),"1"])
def test_not_numeric(x):
    assert not number(x) and not probability(x) and not positive(x)

@pytest.mark.parametrize("x",[0,.2,1])
def test_probability(x):
    assert probability(x)
    assert number(x)

@pytest.mark.parametrize("x",[-1,1.01])
def test_bad_probability(x):
    assert not probability(x)

def test_equal():
    assert equal(.1+.2,.3) and not equal(None,0) and not equal(True,1)

@pytest.mark.parametrize("duration,ions,target",[(0,1,.99),(-1,1,.99),(.1,0,.99),(.1,True,.99),(.1,1.5,.99),(.1,1,0),(.1,1,1.1),(.1,1,float("nan"))])
def test_bad_budget(duration,ions,target):
    with pytest.raises(ValueError):loss_budget(duration,ions,target)

@pytest.mark.parametrize("ions",[1,2,4])
@pytest.mark.parametrize("target",[.95,.99,.999,1.])
def test_budget_roundtrip(ions,target):
    rate=loss_budget(.028,ions,target)
    assert math.exp(-rate*ions*.028)==pytest.approx(target)

def test_budget_scaling():
    assert loss_budget(.028,2,.99)==pytest.approx(loss_budget(.028,1,.99)/2)
    assert loss_budget(.028,1,.999)<loss_budget(.028,1,.99)

def test_budgets_missing():
    assert len(budgets({}))==6
    assert all(x["max_independent_loss_rate_per_ion_s"] is None for x in budgets({}))

def test_budget_ratio():
    b=budgets(fixture_data())
    assert all(x["model_reduction_factor_needed"]>0 for x in b)

def test_comparison():
    rows=comparison(fixture_data())
    assert len(rows)==32
    x=next(r for r in rows if r["metric"]=="intrinsic T1")
    assert x["modeled_numeric_advantage"]=="Th"
    assert all(r["modeled_numeric_advantage"]=="unavailable" for r in rows if r["metric"]=="Logical error rate")

def test_coverage_missing(tmp_path):
    rows,_=inventory(tmp_path)
    c=coverage(rows)
    assert len(c)==27
    assert all(r["hardware_status"]=="not_established" for r in c)
    assert all(r["evidence_status"]=="missing_source_inventory" for r in c)

def test_coverage_present(tmp_path):
    create_sources(tmp_path);rows,_=inventory(tmp_path)
    assert all(r["evidence_status"]=="complete_source_inventory" for r in coverage(rows))

def test_nominal_check_distinguishes_targets():
    ch=checks(fixture_data())
    assert sum(r["kind"]=="integrity" for r in ch)==25
    assert all(r["status"]=="met" for r in ch if r["kind"]=="integrity")
    assert sum(r["status"]=="not_met" for r in ch if r["kind"]=="illustrative_target")==6

def test_unavailable_checks():
    assert all(r["status"]=="unavailable" for r in checks({}))

@pytest.mark.parametrize("f,s,c",[(.9,.1,1),(.1,.8,.3),(-.2,.3,.5),(1.3,1,1),("bad",.5,.8)])
def test_impossible_workflow(f,s,c):
    d=fixture_data()
    d[49]["cases"]["epc_direct"]["aggregate"].update(mean_unconditional_fidelity=f,mean_survival=s,completion_fraction=c)
    assert check_by_id(d,"workflow_bounds_epc_direct")["status"]=="not_met"

def test_absent_interface():
    d=fixture_data();d[49]["cases"]["interface_unavailable"]["aggregate"]["mean_network_pairs_consumed"]=1
    assert check_by_id(d,"absent_interface")["status"]=="not_met"

def test_ideal_not_perfect():
    d=fixture_data();d[49]["cases"]["ideal_epc"]["aggregate"]["mean_unconditional_fidelity"]=.99
    assert check_by_id(d,"ideal_workflow")["status"]=="not_met"

def test_bad_pair_trace():
    d=fixture_data();d[49]["cases"]["epc_direct"]["example_trace"]["events"].append({"kind":"handoff_commit","ids":[1,1]})
    assert check_by_id(d,"resource_trace_epc_direct")["status"]=="not_met"

def test_reset_live_trace():
    d=fixture_data();d[49]["cases"]["epc_direct"]["example_trace"]["events"].append({"kind":"reset_and_cool_scheduled","site":0,"active":0,"start_s":0,"end_s":1})
    assert check_by_id(d,"resource_trace_epc_direct")["status"]=="not_met"

def test_qec_equal_is_not_suppression():
    assert check_by_id(fixture_data(),"qec_suppression")["status"]=="not_met"

def test_reset_consistency():
    d=fixture_data();d[49]["passive_reset_99_percent_s"]=1
    assert check_by_id(d,"passive_reset_consistency")["status"]=="not_met"

def test_headline_missing():
    assert all(r["value"] is None for r in headline({}))

def test_uncertainty_missing():
    assert len(uncertainty({}))==11

def test_baseline_change(tmp_path):
    create_sources(tmp_path);a,_=inventory(tmp_path)
    write_summary(tmp_path,49,{"status":"example"});b,_=inventory(tmp_path)
    change=compare_inventory(b,a)
    assert len(change)==1 and change[0]["status"]=="newly_available"
    assert compare_inventory(a,a)==[]

def test_complete_output(tmp_path):
    create_sources(tmp_path)
    for n,v in fixture_data().items():write_summary(tmp_path,n,v)
    out=tmp_path/"out";r=run(tmp_path,out)
    assert r["audit_outcome"]=="simulation_evidence_consistent"
    assert r["hardware_readiness"]=="not_established"
    assert r["test_execution"]=="not_run_by_audit"
    assert len(list(out.iterdir()))==10
    assert json.loads((out/"release_audit.json").read_text())==r
    with (out/"experiment_inventory.csv").open() as f:assert len(list(csv.DictReader(f)))==49
    assert run(tmp_path,out,baseline=out/"release_audit.json")["baseline_changes"]==[]

def test_incomplete_output(tmp_path):
    r=run(tmp_path)
    assert r["audit_outcome"]=="incomplete_evidence"
    assert r["counts"]["target_unavailable"]==7

def test_contradiction_output(tmp_path):
    d=fixture_data();d[49]["cases"]["ideal_epc"]["aggregate"]["mean_survival"]=.1
    for n,v in d.items():write_summary(tmp_path,n,v)
    assert run(tmp_path)["audit_outcome"]=="integrity_issue"

def test_invalid_summary_not_ignored(tmp_path):
    write_summary(tmp_path,49,{"species":"not Th"})
    assert run(tmp_path)["audit_outcome"]=="integrity_issue"

def test_baseline_wrong_schema(tmp_path):
    p=tmp_path/"baseline.json";p.write_text("{}")
    with pytest.raises(ValueError):run(tmp_path,baseline=p)
