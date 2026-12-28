"""EXP-050: reproducible evidence and readiness audit for the 229Th3+ simulator."""
from __future__ import annotations
import argparse
import csv
import hashlib
import json
import math
import platform
import sys
from pathlib import Path
from importlib.metadata import version, PackageNotFoundError

SPECIES = "229Th3+"
SCHEMA_VERSION = 1
NAMES = (
    "constants", "hyperfine", "coherence", "clock_pair", "rabi", "motional",
    "cooling", "two_colour", "electron_bridge", "resonance", "rabi_balance",
    "polarization", "three_level", "branching", "laser_noise", "spam",
    "single_qubit", "coherence", "storage", "benchmarking", "sidebands",
    "entanglement", "photonic", "receiver", "teleportation", "resource_bank",
    "register_handoff", "adaptive_handoff", "phase_mitigation", "purification",
    "encoded_handoff", "temporal_qec", "syndrome_circuit", "flag_ancilla",
    "circuit_temporal", "lifetime_scheduler", "transport", "chain_junction",
    "advanced_rb", "epc_workload", "analog", "annealing", "network_migration",
    "network_operations", "reference_comparison", "environmental_noise",
    "logical_qec", "qccd_scalability", "integrated_workflows",
)
# Some early console-only experiments do not produce a known summary.
SUMMARIES = {
    5:"rabi_summary.json", 6:"motional_summary.json", 7:"cooling_summary.json",
    **{n: f"{name}_summary.json" for n,name in enumerate(
        ("branching","laser_noise","spam","single_qubit","coherence","storage",
         "rb","sideband","entanglement","photonic","receiver","teleportation",
         "bank","register","adaptive","phase","purification","encoded",
         "temporal_qec","syndrome_circuit","flag_ancilla","circuit_temporal",
         "lifetime_scheduler","transport","chain_junction","advanced_rb",
         "epc_workload","analog","annealing","network_migration","network_operations",
         "reference_comparison","environment","logical_qec","scalability","integrated_workflow"),14)}
}
CORE = (41,42,44,45,46,47,48,49)
# The checklist distinguishes modeled coverage from physical validation. These
# are source-review annotations, not assertions that all cited tests passed.
CHECKLIST = (
("1a","Qubit basis, encoding, energy, frequency",(1,2,4,9,10,12),"modeled","Nuclear ground/isomer and hyperfine candidates; verify chosen levels and spectroscopy."),
("1b","Magnetic, electric and temperature sensitivity",(4,6,18,21,46),"partial","Calibrate species field susceptibilities, trap and temperature response."),
("1c","Initialization, control, readout and interactions",(13,14,16,17,22),"partial","Microscopic optical pumping, repump, readout and nuclear entangling control."),
("2a","T1 population decay, environmental cases and reference",(3,14,18,19,45,46),"partial","Measure active and storage lifetime, field-dependent relaxation; independently verify references."),
("2b","Ramsey, echo, T2*, field and laser fluctuations",(15,18,29,45,46),"modeled","Acquire matched noise spectra and experimental coherence distributions."),
("2c","Bloch vector, idle stability, purity and rotation errors",(15,17,18,19),"modeled","Tomography, amplitude/phase calibration and repeatability."),
("3","X/Y/Z/H, arbitrary/repeated gates and fidelity",(15,17,20,39,45),"modeled","Leakage-aware process tomography and matched RB on physical qubits."),
("4a","Two-qubit evolution, MS, Bell preparation and rate",(21,22,39,45,46),"partial","Demonstrate two nuclear ions entangle; measure duty-cycle generation rate."),
("4b","Motional, coupling, laser phase and neighbor crosstalk",(22,39,46,48),"partial","Map observed correlated noise and spectator effects."),
("5a","Harmonic motion, heating and electric field noise",(6,7,21,37,38,46),"modeled","Measure electric noise spectrum and modes for each zone."),
("5b","Carrier, red/blue sidebands, Lamb-Dicke and temperature",(6,8,21,22,38),"modeled","Validate sideband coupling, cutoff convergence and nonthermal regimes physically."),
("6a","Transport, repeated shuttling and internal preservation",(37,39,48),"partial","Physical waveforms and internal state before/after each path."),
("6b","Chain split/merge/reorder, junction, changing modes",(38,48),"partial","Calibrate electrode waveforms, multimode spin-motion dynamics."),
("6c","Storage, compute, measurement and recooling zones",(16,19,37,38,48,49),"partial","Demonstrate zone-wise live-state recooling without state disturbance."),
("7","SPAM 0/1, basis rotation, readout confusion and disturbance",(16,17,39,45,46),"partial","Real measurement instrument, leakage classification and neighbor backaction."),
("8","Single/two-qubit, interleaved, simultaneous, transport/storage RB",(20,39,45),"modeled","Measured RB under matched protocol; leakage and SPAM fit uncertainty."),
("9a","Lindblad/noise, intensity/phase/detuning and emission",(13,14,15,17,18,21,22,46),"modeled","Identify physical noise channels, correlations and drift."),
("9b","Uncertainty, stress, correlated noise and long duration",(18,19,29,36,46,49),"partial","Assumed ranges are not confidence intervals; measure distributions and tails."),
("10a","2/4/8/16/32 qubits, timing and parallel capacity",(27,28,40,48),"partial","Scalable physical routing, multi-job scheduler, control hardware capacity."),
("10b","Transport overhead, crosstalk, accumulated error and QEC resources",(36,38,39,47,48),"partial","No full 32-ion density matrix or error-corrected computer demonstrated."),
("11","Bit/phase errors, syndromes, leakage, logical vs physical error",(31,32,33,34,35,36,47),"partial","Nominal logical suppression not established; larger codes and fault tolerance unproven."),
("12","Matched reference comparison and uncertainty",(45,46,47,48,49),"partial","No matched experimental data; no comparable Ca logical-error estimate."),
("EPC","EPC finite resource, state transfer, rolling handoff/reuse",(23,24,25,26,27,28,29,30,40,43,44,49),"partial","No cloning; measured transfer/reset fidelity and latency required."),
("ANA","Analogue quantum simulation",(41,49),"partial","Effective interactions and motion screens; verify sideband Hamiltonian physically."),
("ANN","Annealing: schedule, Ising gaps and ground-state success",(42,49),"partial","Small instances; no quantum advantage or optimization speedup claim."),
("NET","Distributed networking, migration, EQCP/EQP/EQCMP, inventory",(23,24,25,26,30,43,44,49),"partial","Network reference memory distinct from Th; conversion interface and secure implementation unvalidated."),
("RESET","Motional cooling vs nuclear reset, repump and live-state refresh",(6,7,16,19,37,38,40,49),"partial","Live-state handoff before reset; calibrate cooler, nuclear reset and leakage recovery."),
)
PLAN = (
(1,"Spectroscopy and trapping","Single-ion 229Th3+ confinement, selected nuclear/hyperfine levels and line calibration","Measured resonance, state lifetime and uncertainties; stable confinement","1a,1b,2a"),
(2,"Initialization, motion and cooling","Nuclear-state preparation and leakage repump; motional thermometry; internal-state-preserving cooling","Confusion matrix, nbar, reset success/time, live-state disturbance and heating spectrum","1c,5a,5b,7,RESET"),
(3,"Coherent control and protected storage","Ramsey/echo, storage shelving and return, laser noise, leakage-aware single-qubit gates","Measured T1/T2*, echo, and unconditional/conditional gate fidelity; repetition across days","2b,2c,3,8,9a,9b"),
(4,"Two-ion gates and crosstalk","Demonstrate nuclear Bell preparation, MS/sideband dynamics and simultaneous control","Bell fidelity, unconditional gate fidelity, survival, duration, spectator map, uncertainty","4a,4b"),
(5,"QCCD transport and real reuse","Shuttle, split, merge, reorder, junction, recool, then test internal state and later gates","Path-specific motion and process fidelity, timing, repeated cycles, state handoff before reset","6a,6b,6c,EPC"),
(6,"Networking interface","Verify photonic transduction/receiver for actual Th encoding or specified transducer","Herald statistics, conditional and unconditional teleportation fidelity, latency and resource accounting","NET"),
(7,"Error correction and scaling","Compare encoded and uncoded workload with leakage, resets and syndrome overhead","Statistically supported logical suppression with matched workload and repeated rounds; resource feasibility","10a,10b,11"),
(8,"Integrated service demonstrations","Digital, analogue, annealing and optional networking under common measured resource model","End-to-end fidelity, survival, completion, time, opex-independent reproducibility; matched reference protocols","12,ANA,ANN,EPC,NET"),
)

def digest(path):
    h=hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024*1024), b""):h.update(block)
    return h.hexdigest()

def unique_pairs(pairs):
    result={}
    for key,value in pairs:
        if key in result:raise ValueError(f"duplicate JSON key {key}")
        result[key]=value
    return result

def invalid_constant(value):
    raise ValueError(f"nonfinite JSON constant {value}")

def finite_float(value):
    x=float(value)
    if not math.isfinite(x):raise ValueError("nonfinite JSON number")
    return x

def load_json(path):
    obj=json.loads(path.read_text(encoding="utf-8-sig"),object_pairs_hook=unique_pairs,parse_constant=invalid_constant,parse_float=finite_float)
    if not isinstance(obj,dict):raise ValueError("summary must be a JSON object")
    return obj

def path_field(root,p):
    return str(p.relative_to(root).as_posix())

def inventory(root):
    root=Path(root).resolve()
    rows=[];data={}
    for n,name in enumerate(NAMES,1):
        eid=f"EXP-{n:03}";module=f"exp{n:03}_{name}"
        source=root/"src"/"th229_qccd"/(module+".py")
        test=root/"tests"/("test_"+module+".py")
        directory=root/"results"/eid
        files=sorted(directory.glob("*summary.json"))
        expected=SUMMARIES.get(n)
        # Use the known filename when available; do not select arbitrarily.
        primary=directory/expected if expected else None
        summary=primary if primary is not None and primary.is_file() else None
        note=""
        if summary is None and n==28:
            alternate=root/"results"/"EXP-028-final"/"adaptive_summary.json"
            if alternate.is_file():
                summary=alternate;note="EXP-028-final fallback; primary missing"
        if summary is None and expected is None and len(files)==1:summary=files[0]
        if summary is None and len(files)>1:note="ambiguous summaries; none selected"
        elif summary is None and files and expected:note="expected summary missing; unexpected names ignored"
        status="missing_summary";sha="";result_status=""
        if summary:
            try:
                sha=digest(summary);obj=load_json(summary)
                if obj.get("species",SPECIES)!=SPECIES:
                    raise ValueError("explicit species differs from 229Th3+")
                status="parsed";data[n]=obj
                result_status=str(obj.get("status",obj.get("model_status","not declared")))
            except (OSError,ValueError,UnicodeError) as e:
                status="invalid_summary";note=str(e)
        rows.append(dict(experiment=eid,module=module,source=path_field(root,source),
             source_present=source.is_file(),source_sha256=digest(source) if source.is_file() else "",
             test=path_field(root,test),test_present=test.is_file(),
             test_sha256=digest(test) if test.is_file() else "",summary=path_field(root,summary) if summary else "",
             summary_status=status,summary_sha256=sha,declared_model_status=result_status,note=note))
    return rows,data

def at(data,n,*keys):
    value=data.get(n)
    for key in keys:
        if not isinstance(value,dict) or key not in value:return None
        value=value[key]
    return value

def number(value):
    return isinstance(value,(int,float)) and not isinstance(value,bool) and math.isfinite(value)

def probability(value):
    return number(value) and 0 <= value <= 1+1e-9

def positive(value):
    return number(value) and value>0

def equal(a,b,tol=1e-8):
    return number(a) and number(b) and math.isclose(a,b,abs_tol=tol,rel_tol=tol)

def coverage(rows):
    result=[]
    for id_,label,ids,level,gap in CHECKLIST:
        refs=[rows[n-1] for n in ids]
        present=[r["experiment"] for r in refs if r["source_present"] and r["test_present"]]
        parsed=[r["experiment"] for r in refs if r["summary_status"]=="parsed"]
        result.append(dict(id=id_,requirement=label,design_scope=level,experiments=";".join(r["experiment"] for r in refs),
              source_and_test_present=";".join(present),parsed_summary=";".join(parsed),
              evidence_status="complete_source_inventory" if len(present)==len(refs) else "partial_source_inventory" if present else "missing_source_inventory",
              hardware_status="not_established",remaining_validation=gap))
    return result

def comparison(data):
    specs=(
       ("intrinsic T1","s",("T1_s",),"larger","Different encodings; literature values carried forward from EXP-045."),
       ("operational population 1/e","s",("active_population_1e_s",),"larger","Active control loss proxy, not intrinsic T1."),
       ("Ramsey 1/e","s",("ramsey_1e_s",),"larger","Unconditional coherence proxy."),
       ("Echo 1/e","s",("echo_1e_s",),"larger","Assumed noise and pulse conditions."),
       ("X average fidelity","fraction",("X","unconditional_fidelity"),"larger","Includes leakage/loss."),
       ("MS average fidelity","fraction",("MS","unconditional_fidelity"),"larger","Includes leakage/loss."),
       ("Bell target fidelity","fraction",("bell_unconditional_fidelity",),"larger","Not average gate fidelity."),
       ("Preparation error","fraction",("prep_error",),"smaller","Same assumed error, not measured."),
       ("Measurement error","fraction",("measurement_error",),"smaller","Same assumed error, not measured."),
       ("SPAM identity error","fraction",("spam_identity_error",),"smaller","Assumed composition."),
       ("Heating","quanta/s",("heating_quanta_s",),"smaller","Same electric-field spectrum; distinct mass/charge."),
       ("Transport corrected Favg","fraction",("transport","phase_corrected","unconditional_fidelity"),"larger","Assumed common waveform/phase correction."),
       ("Carrier pi duration","s",("pi_s",),"smaller","Equal-duration or native-speed assumption."),
       ("MS duration","s",("ms_s",),"smaller","Mode-dependent model."),
       ("Transport overhead","s",("transport","total_overhead_s"),"smaller","Single prescribed transport and recooling proxy."),
       ("Logical error rate","fraction",("logical_error_rate",),"smaller","No matched Ca code result; do not substitute EXP-047 workload failure."),
    )
    rows=[]
    for scenario in ("equal_carrier_duration","illustrative_native_speed"):
        for label,unit,keys,better,note in specs:
            a=at(data,45,"cases",scenario,"profiles","229Th3+",*keys)
            b=at(data,45,"cases",scenario,"profiles","40Ca+",*keys)
            a=a if number(a) else None;b=b if number(b) else None
            outcome="unavailable"
            if a is not None and b is not None:
                outcome="equal" if equal(a,b) else "Th" if (a>b)==(better=="larger") else "Ca"
            rows.append(dict(scenario=scenario,metric=label,unit=unit,th229=a,ca40=b,preferred_direction=better,
                            modeled_numeric_advantage=outcome,source="EXP-045",qualification=note))
    return rows

def loss_budget(duration_s,ions,target_survival):
    """Necessary per-ion independent exponential loss ceiling; not sufficient for fidelity."""
    if not positive(duration_s) or not isinstance(ions,int) or isinstance(ions,bool) or ions<1:
        raise ValueError("invalid duration or ion count")
    if not number(target_survival) or not 0<target_survival<=1:
        raise ValueError("target survival outside (0,1]")
    return -math.log(target_survival)/(ions*duration_s)

def budgets(data):
    rows=[]
    for gate,ions,dk,lk in (("X",1,"pi_s","driven_loss_s"),("MS",2,"ms_s","ms_loss_s")):
        duration=at(data,45,"cases","equal_carrier_duration","profiles",SPECIES,dk)
        ion_list=at(data,45,"ions")
        ion=next((i for i in ion_list if isinstance(i,dict) and i.get("name")==SPECIES),{}) if isinstance(ion_list,list) else {}
        model_rate=ion.get(lk)
        for target in (.95,.99,.999):
            maximum=loss_budget(duration,ions,target) if positive(duration) else None
            rows.append(dict(gate=gate,ions=ions,duration_s=duration if positive(duration) else None,target_survival=target,
                max_independent_loss_rate_per_ion_s=maximum,model_loss_rate_per_ion_s=model_rate if number(model_rate) else None,
                model_reduction_factor_needed=model_rate/maximum if number(model_rate) and maximum else None,
                qualification="Loss-only necessary condition; excludes all other gate errors."))
    return rows

def checks(data):
    rows=[]
    # An integrity result is separate from an engineering performance target.
    def put(id_,kind,source,values,predicate,criterion):
        if any(v is None for v in values):status="unavailable"
        else:
            try:status="met" if predicate(*values) else "not_met"
            except (TypeError,ValueError,KeyError,ArithmeticError):status="not_met"
        rows.append(dict(id=id_,kind=kind,source=source,values=["structured artifact inspected" if isinstance(v,(dict,list)) else v for v in values],status=status,criterion=criterion))
    def get(n,*k):return at(data,n,*k)
    for case in ("epc_direct","epc_sympathetic","stationary_direct","epc_three_sites","ideal_epc","interface_unavailable","local_only","reset_stress"):
        p=("cases",case,"aggregate")
        vals=[get(49,*p,k) for k in ("mean_unconditional_fidelity","mean_survival","completion_fraction")]
        put("workflow_bounds_"+case,"integrity","EXP-049",vals,
            lambda f,s,c:all(probability(x) for x in (f,s,c)) and f<=s+1e-9 and s<=c+1e-9,
            "0 <= unconditional fidelity <= survival <= completion <= 1")
    def trace_valid(trace):
        if not isinstance(trace,dict):return False
        q=trace["counts"];events=trace["events"]
        ids=[i for e in events if e["kind"]=="handoff_commit" for i in e["ids"]]
        resets=[e for e in events if e["kind"]=="reset_and_cool_scheduled"]
        lane=sorted(resets+[e for e in events if e["kind"]=="live_recooling"],key=lambda e:e["start_s"])
        return (q["true_heralds"]+q["false_heralds"]==q["consumed"]+q["expired"]+q["quality_discarded"]+trace["bank_remaining"]
            and len(ids)==len(set(ids))==q["consumed"]
            and q["reset_attempts"]==q["reset_successes"]+q["reset_failures"]
            and all(e["site"]!=e["active"] for e in resets)
            and all(e["end_s"]>=e["start_s"] for e in lane)
            and all(a["end_s"]<=b["start_s"]+1e-10 for a,b in zip(lane,lane[1:])))
    for case in ("epc_direct","ideal_epc","reset_stress"):
        put("resource_trace_"+case,"integrity","EXP-049",[get(49,"cases",case,"example_trace")],
            trace_valid,"Example trace: unique pair consumption, conservation, reset ownership and exclusive maintenance")
    put("ideal_workflow","integrity","EXP-049",[get(49,"cases","ideal_epc","aggregate",k) for k in ("completion_fraction","mean_unconditional_fidelity","mean_survival")],
        lambda *v:all(equal(x,1) for x in v),"Ideal completion, unconditional fidelity and survival are one")
    put("absent_interface","integrity","EXP-049",[get(49,"cases","interface_unavailable","aggregate",k) for k in ("completion_fraction","mean_network_pairs_consumed")],
        lambda *v:all(equal(x,0) for x in v),"No completion or network pair consumption without interface")
    for n in ("2","4","8","16","32"):
        pre=("cases",n,"parallel","metrics")
        put("schedule_"+n,"integrity","EXP-048",[get(48,*pre,"audit","all_checks_passed"),get(48,*pre,"execution_s")],
            lambda a,t:a is True and positive(t),"Recorded schedule audit passes with positive execution time")
    for id_,metric in (("single_gate","X_Favg"),("two_gate","MS_Favg"),("transport","transport_corrected_Favg")):
        v=get(46,"nominal",metric);put(id_+"_range","integrity","EXP-046",[v],probability,"Probability in [0,1]")
        put(id_+"_target","illustrative_target","EXP-046",[v],lambda x:probability(x) and x>=.99,"Unconditional Favg >= 0.99 (chosen screening target, not a fault-tolerance threshold)")
    for n,metric in ((41,"unconditional_target_fidelity"),(42,"unconditional_ground_probability")):
        pre=("cases","inherited_physical","final")
        put("survival_bound_"+str(n),"integrity",f"EXP-{n:03}",[get(n,*pre,metric),get(n,*pre,"survival")],
            lambda f,s:probability(f) and probability(s) and f<=s+1e-9,"Unconditional metric bounded by retained population")
    wait=get(49,"passive_reset_99_percent_s");t1=get(46,"nominal","intrinsic_T1_s")
    put("passive_reset_consistency","integrity","EXP-046/049",[wait,t1],lambda w,t:positive(t) and equal(w,-t*math.log(.01)),
        "Passive reset time equals T1 ln(100); not active preparation")
    q=get(47,"comparison")
    q=next((r for r in q if isinstance(r,dict) and r.get("case")=="th046_nominal_proxy"),{}) if isinstance(q,list) else {}
    v=[q.get("encoded_joint_failure"),q.get("matched_uncoded_joint_failure"),q.get("native_uncoded_joint_failure")]
    put("qec_bounds","integrity","EXP-047",v,lambda *x:all(probability(t) for t in x),"All workload joint failure probabilities are in [0,1]")
    put("qec_suppression","illustrative_target","EXP-047",v,
        lambda a,b,c:all(probability(x) for x in (a,b,c)) and a<b and a<c,"Encoded joint failure strictly below both uncoded comparisons (point estimate only)")
    put("workflow_target","illustrative_target","EXP-049",[get(49,"cases","epc_direct","aggregate","mean_unconditional_fidelity")],
        lambda x:probability(x) and x>=.99,"End-to-end mean unconditional fidelity >= 0.99 (illustrative)")
    put("epc_vs_stationary","illustrative_target","EXP-049",[get(49,"cases",c,"aggregate","mean_unconditional_fidelity") for c in ("epc_direct","stationary_direct")],
        lambda a,b:probability(a) and probability(b) and a>b,"EPC fidelity strictly improves on stationary comparator; point estimate only")
    put("motion_screen_32","illustrative_target","EXP-048",[get(48,"cases","32","parallel","metrics","ms_ld_screen_pass_fraction")],
        lambda x:equal(x,1),"All nominal 32-ion MS events pass the Lamb-Dicke screen")
    return rows

def headline(data):
    selections=(
        ("Th intrinsic T1","s",46,("nominal","intrinsic_T1_s")),
        ("Th active Ramsey 1/e","s",46,("nominal","active_ramsey_s")),
        ("Th active echo 1/e","s",46,("nominal","active_echo_s")),
        ("Th X unconditional Favg","fraction",46,("nominal","X_Favg")),
        ("Th MS unconditional Favg","fraction",46,("nominal","MS_Favg")),
        ("Th MS surviving population","fraction",46,("nominal","MS_survival")),
        ("Analogue unconditional target fidelity","fraction",41,("cases","inherited_physical","final","unconditional_target_fidelity")),
        ("Annealing unconditional ground probability","fraction",42,("cases","inherited_physical","final","unconditional_ground_probability")),
        ("Reference-network direct mean teleport fidelity","fraction",44,("cases","direct","summary","mean_teleport_fidelity")),
        ("32-ion schedule speedup","ratio",48,("cases","32","parallel","metrics","speedup_vs_serial")),
        ("32-ion nominal motional screen pass fraction","fraction",48,("cases","32","parallel","metrics","ms_ld_screen_pass_fraction")),
        ("EPC completed fraction","fraction",49,("cases","epc_direct","aggregate","completion_fraction")),
        ("EPC unconditional fidelity","fraction",49,("cases","epc_direct","aggregate","mean_unconditional_fidelity")),
        ("EPC retained population","fraction",49,("cases","epc_direct","aggregate","mean_survival")),
        ("Stationary unconditional fidelity","fraction",49,("cases","stationary_direct","aggregate","mean_unconditional_fidelity")),
        ("Passive nuclear reset to 99%","s",49,("passive_reset_99_percent_s",)),
    )
    return [dict(metric=name,unit=unit,source=f"EXP-{n:03}",value=v if number(v:=at(data,n,*keys)) else None) for name,unit,n,keys in selections]

def uncertainty(data):
    rows=[]
    for metric in ("active_ramsey_s","active_echo_s","X_Favg","MS_Favg","MS_survival","transport_corrected_Favg","heating_quanta_s"):
        q=at(data,46,"quantiles_all_samples",metric)
        q=q if isinstance(q,dict) else {}
        rows.append(dict(metric=metric,source="EXP-046",**{k:q.get(k) if number(q.get(k)) else None for k in ("minimum","p05","median","p95","maximum")},
            qualification="Sampled assumed parameter ranges; not experimentally calibrated confidence intervals"))
    for case in ("epc_direct","epc_sympathetic","stationary_direct","epc_three_sites"):
        rows.append(dict(metric=case+"_unconditional_fidelity",source="EXP-049",minimum=None,p05=None,median=None,p95=None,maximum=None,
            trial_mean=at(data,49,"cases",case,"aggregate","mean_unconditional_fidelity"),
            monte_carlo_sem=at(data,49,"cases",case,"aggregate","fidelity_sem"),
            qualification="Monte Carlo SEM measures simulation sampling variation only"))
    return rows

def compare_inventory(current,previous):
    if not isinstance(previous,list):raise ValueError("baseline inventory not a list")
    old={r["experiment"]:r for r in previous}
    if len(old)!=len(previous):raise ValueError("duplicate baseline experiment")
    changes=[]
    for r in current:
        before=old.get(r["experiment"],{})
        for field in ("source_sha256","test_sha256","summary_sha256"):
            a,b=before.get(field,""),r[field]
            if a!=b:
                changes.append(dict(experiment=r["experiment"],artifact=field,previous_sha256=a,current_sha256=b,
                    status="changed" if a and b else "newly_available" if b else "now_missing"))
    return changes

def write_csv(path,rows):
    # Union of dictionary keys preserves columns even when some evidence missing.
    fields=list(dict.fromkeys(k for row in rows for k in row))
    with path.open("w",encoding="utf-8",newline="") as f:
        w=csv.DictWriter(f,fieldnames=fields);w.writeheader()
        for row in rows:
            w.writerow({k:json.dumps(v,ensure_ascii=False,allow_nan=False) if isinstance(v,(list,dict)) else v for k,v in row.items()})

def versions():
    out={"python":platform.python_version()}
    for name in ("numpy","scipy","qutip","pytest","pandas","matplotlib"):
        try:out[name]=version(name)
        except PackageNotFoundError:out[name]=None
    return out

def display(value):
    if value is None:return "unavailable"
    if isinstance(value,float):return f"{value:.6g}"
    return str(value).replace("|","/").replace("\n"," ")

def render(report):
    counts=report["counts"];lines=[
        "# EXP-050 — 229Th3+ nuclear-qubit QCCD/EPC research release audit",
        "",
        "**Simulation evidence assessment only. Physical hardware readiness is NOT established.**",
        "",
        f"Prior source/test pairs found: {counts['source_test_pairs']} / 49; parsed summaries: {counts['parsed_summaries']} / 49.",
        "Some experiments only print results; absence of a summary is not necessarily a failed run.",
        "A source/test file or JSON artifact is not proof that a test suite ran. This audit reads saved results; it does not rerun prior simulations.",
        f"Integrity checks: {counts['integrity_met']} met, {counts['integrity_not_met']} not met, {counts['integrity_unavailable']} unavailable.",
        f"Illustrative performance screens: {counts['target_met']} met, {counts['target_not_met']} not met, {counts['target_unavailable']} unavailable.",
        f"Audit outcome: **{report['audit_outcome']}**. Hardware readiness: **not established**.",
        "",
        "## Key numerical evidence",
        "| Metric | Value | Unit | Source |","|---|---:|---|---|"]
    for r in report["headline"]:lines.append(f"| {r['metric']} | {display(r['value'])} | {r['unit']} | {r['source']} |")
    lines += ["","## Matched comparison (EXP-045, equal carrier duration)",
              "| Metric | 229Th3+ | 40Ca+ | Unit | Modeled advantage |","|---|---:|---:|---|---|"]
    for r in report["comparison"]:
        if r["scenario"]=="equal_carrier_duration":
            lines.append(f"| {r['metric']} | {display(r['th229'])} | {display(r['ca40'])} | {r['unit']} | {r['modeled_numeric_advantage']} |")
    lines += ["","Comparison is conditional on the modeled parameters; different intrinsic lifetimes do not establish hardware superiority.",
              "See CSV for the second, illustrative native-speed comparison and qualification for each metric.",
              "Logical workload error is not directly comparable with a reference single physical gate error.",
              "", "## Verification checklist",
              "| Item | Scope | Source evidence | Hardware | Remaining validation |","|---|---|---|---|---|"]
    for r in report["coverage"]:
        lines.append(f"| {r['id']} {r['requirement']} | {r['design_scope']} | {r['evidence_status']} | not established | {r['remaining_validation']} |")
    lines+=["","## Unmet or unavailable checks"]
    for r in report["checks"]:
        if r["status"]!="met":lines.append(f"- {r['id']} ({r['kind']}, {r['source']}): {r['status']} — {r['criterion']}.")
    lines+=["","## Validation sequence (not an instruction to construct hardware)",
            "The plan identifies evidence to acquire using an appropriately equipped, authorized laboratory.",
            "| Stage | Workstream | Evidence required |","|---|---|---|"]
    for r in report["validation_plan"]:
        lines.append(f"| {r['stage']} | {r['workstream']} | {r['acceptance_evidence']} |")
    lines+=["","## Release caveats",
            "- Nuclear T1 is not active computational coherence; long lifetime does not establish gate quality.",
            "- EXP-045/046 inherited estimates and assumed environmental noise, loss, and control parameters; no new measured values are introduced here.",
            "- The networking reference uses a distinct memory species and hypothetical interface.",
            "- Cooling motion, nuclear reset and live-state reuse are different operations; no automatic quantum-state improvement by transfer.",
            "- Nominal EXP-047 QEC, EXP-048 motion and EXP-049 integrated results may fail performance screens even if the software is consistent.",
            "- EXP-046 sweep quantiles and EXP-049 Monte Carlo SEM are simulation uncertainty only.",
            "- The per-ion loss budget is a necessary loss-only bound, not a gate fidelity prediction or fault-tolerance threshold.",
            "- Experimental verification, matched reference runs, source review of all assumptions, and verified hardware are outstanding.",
            "- SHA-256 records file bytes, not authorship, measured provenance, or numerical correctness. Regenerated outputs may legitimately differ.",
            "- EXP-001–012 have console-log evidence in the historical conversation; this audit only claims what it can inspect in the supplied project root.",
            "- The audit recognizes only the saved summary fields it explicitly checks; it cannot validate every upstream equation or detect all stale or fabricated results.",""]
    return "\n".join(lines)

def run(root=Path("."),output_dir=None,baseline=None):
    root=Path(root).resolve()
    out=Path(output_dir) if output_dir is not None else root/"results"/"EXP-050"
    rows,data=inventory(root);cov=coverage(rows);cmp=comparison(data);ch=checks(data)
    counts=dict(source_test_pairs=sum(r["source_present"] and r["test_present"] for r in rows),
                parsed_summaries=sum(r["summary_status"]=="parsed" for r in rows),
                invalid_summaries=sum(r["summary_status"]=="invalid_summary" for r in rows),
                core_summaries_available=sum(n in data for n in CORE))
    for kind,prefix in (("integrity","integrity"),("illustrative_target","target")):
        for status in ("met","not_met","unavailable"):
            counts[prefix+"_"+status]=sum(r["kind"]==kind and r["status"]==status for r in ch)
    if counts["invalid_summaries"] or counts["integrity_not_met"]:outcome="integrity_issue"
    elif counts["source_test_pairs"]<49 or counts["core_summaries_available"]<len(CORE) or counts["integrity_unavailable"]:
        outcome="incomplete_evidence"
    else:outcome="simulation_evidence_consistent"
    plan=[dict(stage=i,workstream=work,scope=scope,acceptance_evidence=evidence,checklist_ids=ids,
               hardware_status="not_established") for i,work,scope,evidence,ids in PLAN]
    changes=None
    if baseline is not None:
        before=load_json(Path(baseline))
        if before.get("schema_version")!=SCHEMA_VERSION or before.get("species")!=SPECIES:
            raise ValueError("baseline schema/species mismatch")
        changes=compare_inventory(rows,before.get("inventory"))
    report=dict(schema_version=SCHEMA_VERSION,species=SPECIES,encoding="nuclear ground/isomer",
        audit_outcome=outcome,hardware_readiness="not_established",test_execution="not_run_by_audit",
        counts=counts,inventory=rows,coverage=cov,comparison=cmp,checks=ch,headline=headline(data),
        uncertainty=uncertainty(data),loss_budget=budgets(data),validation_plan=plan,
        baseline_changes=changes,software_versions=versions())
    out.mkdir(parents=True,exist_ok=True)
    (out/"release_audit.json").write_text(json.dumps(report,indent=2,allow_nan=False),encoding="utf-8")
    (out/"release_audit.md").write_text(render(report),encoding="utf-8")
    for filename,key in (("experiment_inventory.csv","inventory"),("checklist_coverage.csv","coverage"),
                         ("performance_comparison.csv","comparison"),("readiness_checks.csv","checks"),
                         ("headline_metrics.csv","headline"),("uncertainty.csv","uncertainty"),
                         ("leakage_budget.csv","loss_budget"),("hardware_validation_plan.csv","validation_plan")):
        write_csv(out/filename,report[key])
    print("EXP-050: 229Th3+ nuclear-qubit QCCD/EPC simulation release audit")
    print(f"Prior source/test pairs: {counts['source_test_pairs']}/49; parsed summaries: {counts['parsed_summaries']}/49")
    print(f"Core summaries: {counts['core_summaries_available']}/{len(CORE)}")
    print(f"Integrity: {counts['integrity_met']} met, {counts['integrity_not_met']} not met, {counts['integrity_unavailable']} unavailable")
    print(f"Illustrative targets: {counts['target_met']} met, {counts['target_not_met']} not met, {counts['target_unavailable']} unavailable")
    for r in report["headline"]:print(f"{r['metric']}: {display(r['value'])} {r['unit']}")
    print(f"Audit outcome: {outcome}")
    print("Hardware readiness: NOT ESTABLISHED. Audit does not execute prior tests.")
    print(f"Saved audit files in {out}")
    return report

if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root",type=Path,default=Path("."),help="Project root containing src, tests and results")
    parser.add_argument("--output-dir",type=Path,default=None)
    parser.add_argument("--baseline",type=Path,default=None,help="Prior EXP-050 release_audit.json for byte-level artifact change comparison")
    parser.add_argument("--strict",action="store_true",help="Exit nonzero for incomplete or inconsistent evidence, not unmet performance screens")
    a=parser.parse_args()
    r=run(a.root,a.output_dir,a.baseline)
    if r["audit_outcome"]=="integrity_issue" or a.strict and r["audit_outcome"]!="simulation_evidence_consistent":
        sys.exit(1)
