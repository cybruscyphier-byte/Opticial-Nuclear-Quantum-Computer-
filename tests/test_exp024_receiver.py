from dataclasses import replace
import json

import numpy as np
import pytest
from scipy.integrate import quad_vec
from scipy.linalg import expm

from th229_qccd.exp023_photonic import Branch, amplitude_generator, S, C, output_channel
from th229_qccd.exp024_receiver import (
    Link, Transfer, overlap_window, cascaded_generator, capture_amplitudes,
    emitted_probability, optimal_capture_probability, branch_result, evaluate,
    wavepacket, run,
)


@pytest.mark.parametrize("field",["emission_s","capture_s"])
@pytest.mark.parametrize("value",[0,-1,float("inf"),float("nan")])
def test_bad_duration(field,value):
    with pytest.raises(ValueError): replace(Link(),**{field:value})


@pytest.mark.parametrize("field",["start_offset_s","phase_rad"])
@pytest.mark.parametrize("value",[float("inf"),-float("inf"),float("nan")])
def test_invalid_finite(field,value):
    with pytest.raises(ValueError): replace(Link(),**{field:value})


@pytest.mark.parametrize("field",["transmission","residual_ion_overlap"])
@pytest.mark.parametrize("value",[-.01,1.01,float("inf"),float("nan")])
def test_bad_probability(field,value):
    cls=Link if field=="transmission" else Transfer
    with pytest.raises(ValueError): cls(**{field:value})


@pytest.mark.parametrize("value",[-.01,float("inf"),float("nan")])
def test_bad_flight(value):
    with pytest.raises(ValueError): Link(flight_s=value)


@pytest.mark.parametrize("field",["source","receiver"])
def test_bad_branch(field):
    with pytest.raises(ValueError): Link(**{field:None})


@pytest.mark.parametrize("field",["rail0","rail1"])
def test_bad_rail(field):
    with pytest.raises(ValueError): Transfer(**{field:None})


def test_bad_correction():
    with pytest.raises(ValueError): Transfer(phase_correction_rad=np.nan)


@pytest.mark.parametrize("offset,expected",[(0,(0,.04)),(-.01,(0,.03)),(.01,(.01,.04)),(.05,(.05,.05)),(-.05,(0,0))])
def test_overlap(offset,expected):
    assert overlap_window(Link(start_offset_s=offset))==pytest.approx(expected)


def test_generator_cascades_only_forward():
    m=cascaded_generator(Link())
    assert m.shape==(6,6)
    assert np.count_nonzero(m[:3,3:])==0
    assert np.count_nonzero(m[3:,:3])==1
    assert m[3+C,C]==pytest.approx(-Branch().kappa_external_s)


def test_lossless_passivity():
    m=cascaded_generator(Link())
    assert np.linalg.eigvalsh(m+m.conj().T).max()<=1e-8


@pytest.mark.parametrize("offset",[-.01,0,.012])
@pytest.mark.parametrize("carrier",[0,37.])
def test_exact_cascade_matches_independent_complex_quadrature(offset,carrier):
    base=Link()
    b=replace(base.source,output_offset_hz=carrier,drive_phase_rad=.37)
    r=replace(base.receiver,drive_phase_rad=-.19,excited_detuning_hz=100.)
    l=replace(base,source=b,receiver=r,start_offset_s=offset,transmission=.6,phase_rad=.42)
    start,stop=overlap_window(l)
    ms=amplitude_generator(b)-2j*np.pi*carrier*np.eye(3)
    mr=amplitude_generator(r)
    def integrand(t):
        f=np.sqrt(b.kappa_external_s*b.collection_efficiency*l.transmission)*np.exp(1j*l.phase_rad)*expm(ms*t)[C,S]
        return -np.sqrt(r.kappa_external_s*r.collection_efficiency)*f*expm(mr*(offset+l.capture_s-t))[:,C]
    expected=quad_vec(integrand,start,stop,epsabs=1e-9,epsrel=1e-8)[0]
    assert np.allclose(capture_amplitudes(l),expected,atol=1e-8)


@pytest.mark.parametrize("phase",[0.,.31,-1.])
def test_matched_template_is_norm_bound(phase):
    r=replace(Branch(),drive_phase_rad=phase,excited_detuning_hz=128.,collection_efficiency=.7)
    mr=amplitude_generator(r)
    T=.04
    def norm_integrand(t):
        kernel=-np.sqrt(r.kappa_external_s*r.collection_efficiency)*expm(mr*(T-t))[S,C]
        return abs(kernel)**2
    expected=quad_vec(norm_integrand,0,T,epsabs=1e-9)[0]
    assert optimal_capture_probability(r,T)==pytest.approx(expected,abs=1e-8)
    assert 0<expected<1


def test_nominal_regression():
    b=branch_result()
    assert b["emitted_probability"]==pytest.approx(.7370689761857906,abs=1e-8)
    assert b["actual_capture_probability"]==pytest.approx(.22437355,abs=1e-6)
    assert b["matched_shape_upper_bound"]==pytest.approx(.54327067,abs=1e-6)


@pytest.mark.parametrize("eta",[0.,.1,.5,1.])
def test_transmission_scales_probability(eta):
    b=branch_result(Link(transmission=eta))
    assert b["actual_capture_probability"]==pytest.approx(eta*branch_result()["actual_capture_probability"],abs=1e-10)


@pytest.mark.parametrize("side",["source","receiver"])
def test_collection_scales_probability(side):
    l=Link()
    r=branch_result(replace(l,**{side:replace(getattr(l,side),collection_efficiency=.25)}))
    assert r["actual_capture_probability"]==pytest.approx(.25*branch_result()["actual_capture_probability"])


@pytest.mark.parametrize("side",["source","receiver"])
@pytest.mark.parametrize("field",["drive_hz","cavity_g_hz","kappa_external_s"])
def test_no_mapping_without_coupling(side,field):
    l=Link()
    b=branch_result(replace(l,**{side:replace(getattr(l,side),**{field:0.})}))
    assert b["actual_capture_probability"]==pytest.approx(0.,abs=1e-12)


@pytest.mark.parametrize("offset",[-.05,.05])
def test_no_temporal_overlap(offset):
    assert np.all(capture_amplitudes(Link(start_offset_s=offset))==0)


def test_synchronized_flight_only_adds_latency():
    l=Link(flight_s=.002)
    assert capture_amplitudes(l)==pytest.approx(capture_amplitudes())
    assert branch_result(l)["attempt_duration_s"]==pytest.approx(.042)


def test_early_window_counts_prealignment():
    assert branch_result(Link(start_offset_s=-.01))["attempt_duration_s"]==pytest.approx(.05)


def test_carrier_offset_suppresses_capture():
    assert branch_result(Link(source=replace(Branch(),output_offset_hz=50.)))["actual_capture_probability"]<.001


def test_common_carrier_shift_invariant():
    b=replace(Branch(),output_offset_hz=50.)
    assert capture_amplitudes(Link(source=b,receiver=b))==pytest.approx(capture_amplitudes())


def test_early_window_can_improve_capture():
    assert branch_result(Link(start_offset_s=-.01))["actual_capture_probability"]>branch_result()["actual_capture_probability"]


def test_short_auxiliary_lifetime_stress():
    l=Link(receiver=replace(Branch(),excited_loss_s=1e9))
    assert branch_result(l)["actual_capture_probability"]<1e-8


def test_success_gram_and_reference_state():
    u=evaluate()
    assert np.linalg.eigvalsh(u["gram"]).min()>=-1e-12
    rho=u["reference_state"]
    assert np.trace(rho)==pytest.approx(1.)
    assert np.linalg.eigvalsh(rho).min()>=-1e-12
    assert u["metrics"]["survival_weighted_conditional_fidelity"]==pytest.approx(1.)
    assert u["metrics"]["conditional_reference_negativity"]==pytest.approx(.5)


def test_loss_is_not_identity_channel():
    r=evaluate()
    assert r["metrics"]["unconditional_average_fidelity"]==pytest.approx(r["metrics"]["mean_success"])
    out=output_channel(np.eye(2)/2,r["gram"])
    assert out[2,2]==pytest.approx(1-r["metrics"]["mean_success"])


def test_residual_ion_information_destroys_entanglement():
    m=evaluate(Transfer(residual_ion_overlap=0.))["metrics"]
    assert m["conditional_reference_negativity"]==0.
    assert m["survival_weighted_conditional_fidelity"]==pytest.approx(2/3)


def test_phase_correction():
    link=Link(phase_rad=.3)
    a=evaluate(Transfer(Link(),link))["metrics"]
    b=evaluate(Transfer(Link(),link,phase_correction_rad=-.3))["metrics"]
    assert a["mean_success"]==pytest.approx(b["mean_success"])
    assert a["survival_weighted_conditional_fidelity"]<1.
    assert b["survival_weighted_conditional_fidelity"]==pytest.approx(1.)


def test_asymmetric_loss_reduces_fidelity():
    m=evaluate(Transfer(Link(),Link(transmission=.25)))["metrics"]
    assert m["survival_weighted_conditional_fidelity"]<1.
    assert m["branch_success_imbalance"]>0.


def test_both_rails_lost_has_undefined_conditional_fidelity():
    m=evaluate(Transfer(Link(transmission=0),Link(transmission=0)))["metrics"]
    assert m["mean_success"]==0
    assert m["survival_weighted_conditional_fidelity"] is None


def test_wavepacket_sample_integrates_to_capture():
    l=Link()
    rows=wavepacket(l,4001)
    t=np.array([r["arrival_time_s"] for r in rows])
    f=np.array([complex(r["incident_real"],r["incident_imag"]) for r in rows])
    u=np.array([complex(r["optimal_mode_real"],r["optimal_mode_imag"]) for r in rows])
    # trapezoid explicitly for compatibility with NumPy 1.x and 2.x
    z=f*u.conj()
    integral=np.sum((z[:-1]+z[1:])*np.diff(t)/2)
    p=abs(integral)**2*optimal_capture_probability(l.receiver,l.capture_s)
    assert p==pytest.approx(branch_result(l)["actual_capture_probability"],abs=1e-7)


@pytest.mark.parametrize("points",[0,1,1.5,True])
def test_invalid_points(points):
    with pytest.raises(ValueError): wavepacket(points=points)


def test_output_files(tmp_path):
    result=run(tmp_path)
    assert len(result["cases"])==18
    assert len(result["timing_and_drive_sweep"])==91
    assert result["best_grid_case"]["actual_capture_probability"]>result["cases"]["nominal_direct"]["mean_success"]
    assert set(p.name for p in tmp_path.iterdir())=={"receiver_summary.json","receiver_metrics.csv","timing_drive_sweep.csv","receiver_wavepackets.csv"}
    saved=json.loads((tmp_path/"receiver_summary.json").read_text())
    assert saved["cases"]["no_temporal_overlap"]["survival_weighted_conditional_fidelity"] is None
