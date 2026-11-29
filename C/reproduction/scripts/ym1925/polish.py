"""Newton-polish a critical point (min-norm lstsq steps, gauge zero modes handled by SVD
truncation) and report spectrum data. usage: polish.py in.npy out.npy"""
import sys, json
import numpy as np
sys.path.insert(0, __file__.rsplit('/', 1)[0])
from su2d import *


def hessian(U, h=1e-6):
    g0 = grad(U)
    n = g0.size
    H = np.empty((n, n))
    for j in range(n):
        e = np.zeros(n); e[j] = h
        E = e.reshape(g0.shape)
        H[:, j] = (grad(retract(U, E)) - grad(retract(U, -E))).ravel()/(2*h)
    return 0.5*(H + H.T)


def polish(U, steps=6, rc=1e-7):
    for s in range(steps):
        g = grad(U)
        H = hessian(U)
        w, V = np.linalg.eigh(H)
        keep = np.abs(w) > rc*np.abs(w).max()
        c = V.T @ g.ravel()
        dx = -(V[:, keep] @ (c[keep]/w[keep]))
        U = retract(U, dx.reshape(g.shape))
        print('step', s, '|g|', np.sqrt((grad(U)**2).sum()), flush=True)
    return U, w


if __name__ == '__main__':
    U = np.load(sys.argv[1])
    U, _ = polish(U)
    H = hessian(U)
    w = np.linalg.eigvalsh(H)
    tol = 1e-6*np.abs(w).max()
    th = angles(U)
    out = dict(W=action(U), gnorm=float(np.sqrt((grad(U)**2).sum())), index=int((w < -tol).sum()),
               zeros=int((np.abs(w) <= tol).sum()), lam_min=float(w[0]),
               smallest_abs_nonzero=float(np.min(np.abs(w[np.abs(w) > tol]))),
               maxangle=float(max(v.max() for v in th.values())),
               stab_sv=[float(x) for x in stabiliser_sv(U, 3)], D=U.shape[0], L=U.shape[1])
    out['maxangle_over_radius'] = out['maxangle']/(2*np.pi/out['L']**2)
    print(json.dumps(out))
    np.save(sys.argv[2], U)
    json.dump(out, open(sys.argv[2].replace('.npy', '.json'), 'w'), indent=1)
