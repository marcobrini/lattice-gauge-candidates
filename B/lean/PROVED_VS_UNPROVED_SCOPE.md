# Scope of the Lean 4 evidence

| What the packaged file formalizes | What remains outside formalization |
| --- | --- |
| **Paper B — `ProbeB.lean`.** For the explicitly encoded $\Sigma_{32}$ table, the probe checks that the squares are distinct, $F=32$, $E=64$, $V=33$, and each distinct edge occurs in two faces. It also proves the integer calculation $33-64+32=1$. The finite incidence checks use kernel evaluation. | The surface homeomorphism to $\mathbb{RP}^2$ (including the required topology beyond incidence counts), Haar sewing, Frobenius–Schur character values, covariance signs and asymptotics, the $\Sigma_8$ and $\Sigma_{40}$ constructions, and the $G_2$ and $\mathrm{SU}(3)$ computations. |

The packaged probe contains zero `sorry`. Compilation and standard axioms establish the Lean statements
in the probe. Correspondence between those statements and the manuscript claims still requires
a mathematical check, including the table transcription and the hypotheses behind the algebra.
Independent human mathematical verification is pending.
