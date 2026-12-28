import math
from dataclasses import replace

import numpy as np
import pytest

from th229_qccd import exp017_single_qubit as m
from th229_qccd.exp014_branching import gate_metrics as previous_metrics
from th229_qccd.exp015_laser_noise import shot_channel

P = m.Parameters()
IDEAL = replace(P, gamma_p=0., gamma_s=0., gamma_phi=0.)


@pytest.mark.parametrize("name, target", [
    ("X",m.X), ("Y",m.Y), ("Z_virtual",m.Z), ("H",m.H),
    ("Rx_pi_2",(m.I-1j*m.X)/math.sqrt(2)),
    ("Ry_pi_2",(m.I-1j*m.Y)/math.sqrt(2)),
])
def test_ideal_targets_up_to_global_phase(name,target):
    u=m.ideal_sequence(m.gate_library()[name])
    assert abs(np.trace(target.conj().T @ u))/2 == pytest.approx(1,abs=1e-12)


@pytest.mark.parametrize("name", list(m.gate_library()))
def test_coherent_limit_fidelity(name):
    seq=m.gate_library()[name]
    metrics=m.gate_metrics(m.sequence_channel(seq,IDEAL),m.ideal_sequence(seq))
    assert metrics["average_fidelity"] == pytest.approx(1,abs=2e-6)


@pytest.mark.parametrize("angle", [0.,.21,-.21,math.pi,-math.pi,2*math.pi])
def test_arbitrary_signed_rotations(angle):
    r=m.ry(angle)
    out=m.apply_channel(m.rotation_channel(r,IDEAL),m.projector(m.ket(m.G)))
    ideal=np.array([math.cos(angle/2),math.sin(angle/2)])
    assert np.vdot(ideal,out[np.ix_(m.CODE,m.CODE)] @ ideal).real == pytest.approx(1,abs=2e-6)


def test_negative_intermediate_detuning_corrects_axis_sign():
    r=m.rx(math.pi/2)
    p=replace(IDEAL,one_photon_detuning_hz=-IDEAL.one_photon_detuning_hz)
    assert m.gate_metrics(m.rotation_channel(r,p),m.ideal_rotation(r))["average_fidelity"] == pytest.approx(1,abs=2e-6)


def test_euler_order():
    a,b,c=.4,.5,.7
    target=m.ideal_rotation(m.rz(c)) @ m.ideal_rotation(m.ry(b)) @ m.ideal_rotation(m.rz(a))
    assert np.allclose(m.ideal_sequence(m.euler_sequence(a,b,c)),target)


def test_duration_not_recalibrated():
    assert m.pulse_duration(m.rx(math.pi/2)) == pytest.approx(P.pulse_s/2)
    assert m.pulse_duration(m.rx(-math.pi),control=m.Control(duration_error=.05)) == pytest.approx(P.pulse_s*1.05)
    assert m.pulse_duration(m.rz(2.)) == 0


def test_virtual_z_preserves_populations():
    psi=(m.ket(m.G)+m.ket(m.M))/math.sqrt(2)
    rho=m.apply_channel(m.virtual_z_channel(math.pi/2),m.projector(psi))
    assert rho[m.G,m.G].real == pytest.approx(.5)
    assert rho[m.M,m.M].real == pytest.approx(.5)
    assert rho[m.G,m.M] == pytest.approx(-.5j)


def test_x_channel_matches_previous_experiment():
    c=m.rotation_channel(m.rx(math.pi))
    assert np.allclose(c,shot_channel(),atol=1e-10,rtol=1e-9)
    assert m.gate_metrics(c,m.X)["average_fidelity"] == pytest.approx(previous_metrics()["average_x_fidelity"],abs=2e-7)


@pytest.mark.parametrize("name",["X","Y","H","arbitrary_euler"])
def test_channel_trace_preserving_and_completely_positive(name):
    c=m.sequence_channel(m.gate_library()[name])
    assert np.allclose(m.vec(np.eye(m.N)) @ c,m.vec(np.eye(m.N)),atol=1e-7)
    # Build Choi matrix from all matrix units; no postselection.
    j=np.empty((m.N*m.N,m.N*m.N),complex)
    for a in range(m.N):
        for b in range(m.N):
            u=np.zeros((m.N,m.N),complex); u[a,b]=1
            j[a*m.N:(a+1)*m.N,b*m.N:(b+1)*m.N]=m.apply_channel(c,u)
    assert np.allclose(j,j.conj().T,atol=1e-7)
    assert np.linalg.eigvalsh((j+j.conj().T)/2).min() >= -1e-7


def test_loss_remains_absorbing():
    rho=m.projector(m.ket(m.LOSS))
    assert np.allclose(m.apply_channel(m.sequence_channel(m.gate_library()["H"]),rho),rho,atol=1e-8)


def test_fidelity_is_leakage_inclusive():
    c=np.zeros((m.N*m.N,m.N*m.N),complex)
    for j in range(m.N):
        c+=np.kron(m.transition(m.LOSS,j).conj(),m.transition(m.LOSS,j))
    metrics=m.gate_metrics(c,m.I)
    assert metrics["average_fidelity"] == 0
    assert metrics["average_leakage"] == 1
    assert metrics["survival_weighted_conditional_fidelity"] is None


def test_six_state_average_matches_haar_integral_for_nonunitary_channel():
    c=m.rotation_channel(m.rx(math.pi))
    # Haar identity: (Tr of projected target-composed Liouville + survival sum)/(d(d+1)).
    u=m.X
    composed=m.unitary_channel(u.conj().T)
    sub=np.array([a+b*m.N for b in m.CODE for a in m.CODE])
    s=composed @ c[np.ix_(sub,sub)]
    expected=(np.trace(s)+np.vdot(m.vec(m.I),s @ m.vec(m.I)))/6
    assert m.gate_metrics(c,u)["average_fidelity"] == pytest.approx(expected.real,abs=1e-8)


@pytest.mark.parametrize("control",[
    m.Control(duration_error=.05),
    m.Control(shot=m.Shot(phase_330_rad=.2)),
    m.Control(shot=m.Shot(detuning_error_hz=50)),
    m.Control(extra_dephasing_s=20),
])
def test_errors_reduce_baseline_x_fidelity(control):
    r=m.rx(math.pi)
    base=m.gate_metrics(m.rotation_channel(r),m.X)["average_fidelity"]
    actual=m.gate_metrics(m.rotation_channel(r,control=control),m.X)["average_fidelity"]
    assert actual < base


def test_repeated_gate_zero_identity():
    assert m.repeated_gate(m.gate_library()["X"],0)["average_fidelity"] == pytest.approx(1)


def test_repeated_gate_accumulates_errors():
    seq=m.gate_library()["X"]
    assert m.repeated_gate(seq,16)["average_fidelity"] < m.repeated_gate(seq,1)["average_fidelity"]


def test_repeated_h_coherent_limit():
    assert m.repeated_gate(m.gate_library()["H"],8,IDEAL)["average_fidelity"] == pytest.approx(1,abs=3e-6)


def test_bloch_x_rotation_sign_and_purity():
    r=m.rx(math.pi/2)
    rho=m.apply_channel(m.rotation_channel(r,IDEAL),m.projector(m.ket(m.G)))
    b=m.bloch_metrics(rho)
    assert b["bloch_conditional"] == pytest.approx([0,-1,0],abs=2e-6)
    assert b["conditional_logical_purity"] == pytest.approx(1,abs=2e-6)


def test_bloch_leaked_state_not_renormalized():
    b=m.bloch_metrics(m.projector(m.ket(m.LOSS)))
    assert b["logical_survival"] == 0
    assert b["bloch_conditional"] is None
    assert b["conditional_logical_purity"] is None


@pytest.mark.parametrize("axis,psi",[
    ("X",(m.ket(m.G)+m.ket(m.M))/math.sqrt(2)),
    ("Y",(m.ket(m.G)+1j*m.ket(m.M))/math.sqrt(2)),
    ("Z",m.ket(m.G))
])
def test_basis_readout(axis,psi):
    b=m.basis_readout(axis,psi,IDEAL)
    assert b["true_zero"] == pytest.approx(1,abs=2e-6)
    assert sum(b["reports_0_1_reject"]) == pytest.approx(1,abs=2e-6)
    assert b["reports_0_1_reject"][0] > .98


@pytest.mark.parametrize("angle",[float("nan"),float("inf"),-float("inf")])
def test_invalid_angle(angle):
    with pytest.raises(ValueError): m.rx(angle)


@pytest.mark.parametrize("error",[-1,-2,float("nan"),float("inf")])
def test_invalid_duration_error(error):
    with pytest.raises(ValueError): m.Control(duration_error=error)


@pytest.mark.parametrize("steps",[0,1.5,True])
def test_invalid_steps(steps):
    with pytest.raises(ValueError): m.rotation_channel(m.rx(.2),steps=steps)


@pytest.mark.parametrize("n",[-1,1.5,True])
def test_invalid_repetitions(n):
    with pytest.raises(ValueError): m.repeated_gate((),n)


def test_invalid_basis():
    with pytest.raises(ValueError): m.basis_readout("bad",m.ket(m.G))


def test_output_files(tmp_path):
    s=m.run(tmp_path)
    assert len(s["scenarios"])==8
    assert len(s["bloch"])==41
    assert len(s["repetition"])==12
    assert set(s["basis_readout"])=={"X","Y","Z"}
    for name in ("single_qubit_summary.json","gate_sweep.csv","bloch_trace.csv"):
        assert (tmp_path/name).stat().st_size>0
