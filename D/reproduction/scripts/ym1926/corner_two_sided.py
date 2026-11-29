"""ym1926: two-sided corner inequality on one plaquette, own q formula (FD-verified engine):
   |q(Z)| <= 3|Z|^2 - C(Z)/2,  C = |Z1-Z2|^2+|Z2-Z3|^2+|Z3-Z4|^2+|Z4-Ad(P)Z1|^2.
The lower side is ym135 Lemma C; the upper side is Lemma C applied to -P (Prop N)."""
import sys; sys.path.insert(0, "scripts/ym1926")
import numpy as np
from hoff_ascent import rot
rng = np.random.default_rng(5); worst_lo = worst_hi = np.inf
def remainder_mats(P):
    w0, u = P[0], P[1:]
    ux = np.array([[0, -u[2], u[1]], [u[2], 0, -u[0]], [-u[1], u[0], 0]])
    K = w0*np.eye(3) - ux; Q = np.zeros((12, 12))
    for i in range(4):
        for j in range(i+1, 4):
            Q[3*i:3*i+3, 3*j:3*j+3] = K; Q[3*j:3*j+3, 3*i:3*i+3] = K.T
    R = rot(P); I = np.eye(3); D = np.zeros((4, 12, 3))
    for k, (a, b) in enumerate([(0, 1), (1, 2), (2, 3)]):
        D[k][3*a:3*a+3] = I; D[k][3*b:3*b+3] = -I
    D[3][9:12] = I; D[3][0:3] = -R.T          # Z4 - Ad(P) Z1
    C = sum(Dk @ Dk.T for Dk in D)
    return Q, C
for t in range(2000):
    P = rng.normal(size=4); P /= np.linalg.norm(P)
    Q, C = remainder_mats(P)
    worst_hi = min(worst_hi, np.linalg.eigvalsh(3*np.eye(12) - C/2 - Q).min())
    worst_lo = min(worst_lo, np.linalg.eigvalsh(3*np.eye(12) - C/2 + Q).min())
    Q2, C2 = remainder_mats(-P)
    assert np.allclose(Q2, -Q) and np.allclose(C2, C)
print(f"2000 random plaquettes: min eig of 3I - C/2 - q = {worst_hi:.3e}; of 3I - C/2 + q = {worst_lo:.3e}; q(-P) = -q(P), C(-P) = C(P) exactly")
