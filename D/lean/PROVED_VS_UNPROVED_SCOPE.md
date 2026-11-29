# Scope of the Lean 4 evidence

| What the packaged file formalizes | What remains outside formalization |
| --- | --- |
| **Paper D — `Probe.lean`.** `probe_min` and `probe_max` prove two scalar half-angle inequalities used in the proof of the one-plaquette comparison (`thm:plaq`), given inputs $s,c\in[0,1]$. `probe_vertex` proves the identity $F=7T-D$ for the 24 pair terms formed from eight vectors in any real inner-product space (the algebra in the $d=4$ vertex lemma, `lem:vertex`). | The identification with the Riemannian Hessian (`lem:hess`), the actual plaquette spectral decomposition and its application to that Hessian, assembly on a finite torus, the global parity obstruction, the componentwise Bochner/Langevin gap (`thm:Gprime` and `cor:gap`), the von Mises–Fisher gap on $S^3$, and the Bessel-quotient variational ceiling. |

The packaged probe contains zero `sorry`. Compilation and standard axioms establish the Lean statements
in the probe. Correspondence between those statements and the manuscript claims still requires
a mathematical check, including the table transcription and the hypotheses behind the algebra.
Independent human mathematical verification is pending.
