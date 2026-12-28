# EXP-003 correction: amplitude-damping direction

The chosen basis is |0> = nuclear ground and |1> = nuclear isomer. Amplitude decay must map |1> to |0>. The previous code used QuTiP's `sigmam()` which maps in the opposite direction under this basis convention. It is replaced with the explicit operator `basis(2,0) * basis(2,1).dag()` which is |0><1|. The coherence equations and reported T1/T2 formulas are unchanged. The QuTiP comparison test should now show decreasing isomer population from 0.5.
