# EXP-008 add-on — Two-colour electron-bridge motional model

> **Archive note** · Use the [current installation guide](../../README.md#quick-start) for this combined repository. The original add-on commands and verification counts below are historical.

This add-on provides a **theoretical kinematics and motional-coupling model** for a proposed
\(^{229}\mathrm{Th}^{3+}\) nuclear-qubit QCCD system.

It calculates:
- photon energies for nominal 269.66 nm and 329.91 nm wavelengths;
- effective wave-vector magnitude for a specified two-photon momentum pathway;
- projection of the effective wave vector onto a trap-mode axis;
- zero-point motion, Lamb–Dicke parameter, and thermal RMS Lamb–Dicke parameter;
- first-order Doppler shift for a specified velocity projection.

## Scientific scope and cautions

The default pathway in this add-on is **two absorbed photons**, so
\(\vec{k}_{\rm eff}=\vec{k}_1+\vec{k}_2\). The magnitude depends on the angle between
the beams. The trap-mode coupling depends separately on the angle between
\(\vec{k}_{\rm eff}\) and the motional axis.

This is a theoretical geometry/kinematics model, **not** a simulation of the full
electron-bridge excitation dynamics, and not an experimental demonstration.
The nominal wavelengths and pathway must be checked against the exact level scheme
and operating conditions before interpreting the model as a validated experimental design.
The energy sum is a consistency calculation, not proof of resonance.

The trap frequency, ion mass approximation, thermal occupations, and beam geometry
are model inputs. They are not claims of measured operating parameters.

## Install / run from the main project folder

Extract the ZIP into the root of your existing `thorium229-qccd-nuclear-qubit` project.
The add-on places the module in `src/th229_qccd/` and its tests in `tests/`.

From the project root, run:

```powershell
..\.venv\Scripts\python.exe -m th229_qccd.exp008_two_colour
..\.venv\Scripts\python.exe -m pytest tests/test_exp008_two_colour.py -q
..\.venv\Scripts\python.exe -m pytest -q
```

If the project uses a different virtual-environment location, adjust the Python path
accordingly. The add-on does not overwrite EXP-001 through EXP-007.
