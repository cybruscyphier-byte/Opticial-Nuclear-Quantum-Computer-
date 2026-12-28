# Thorium-229 simulations: EXP-003 through EXP-013

22 chart panels on 11 figures. PNG (230 dpi), vector SVG, per-figure plotted data CSV, summary JSON, and a vector PDF atlas are provided.

## Provenance
The attached add-ons contained code and documentation, not precomputed result tables. I regenerated the plotted model outputs. Versions: EXP-003 original + population fix + direction fix (in that order), EXP-004–009 original, EXP-010 corrected-v2, EXP-011–012 original, EXP-013 corrected. Modules are copied unmodified into src/ for reproducibility.

## Reproduce
Install Python 3 with numpy, scipy, pandas and matplotlib, then run:
```
python generate_graphs.py regenerated
```
QuTiP was not installed. EXP-003, EXP-006 and EXP-007 use their explicitly supplied analytical equations, not finite-dimensional QuTiP trajectories. EXP-005 integrates the supplied density-matrix equation using SciPy; EXP-009 uses the exact closed-form solution for equal logical-state leakage. EXP-004, 008, 010–013 invoke the original model functions directly. EXP-013 probability conservation was checked (maximum absolute deviation < 1e-4). No original QuTiP test suite was run and external literature was not independently verified.

## Interpretation
These are theoretical models using literature anchors and illustrative sweep settings, not experimental measurements or validated gate fidelities. The 2% benchmark in EXP-013 is a comparison, not an imposed result. EXP-010 residuals are central values within substantial optical prediction uncertainties.
