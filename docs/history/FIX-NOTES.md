# EXP-003 population convention fix

The QuTiP state is the equal superposition `|+> = (|0>+|1>)/sqrt(2)`.
Its initial isomer population is therefore 0.5. Under amplitude damping to
`|0>`, the correct population model is `P1(t)=0.5*exp(-t/T1)`.
The normalized coherence still follows `C(t)=exp(-t/T2)`.

This patch corrects the analytic population trace and adds a regression test.
The previously printed T1, T2, and coherence values are unchanged.
