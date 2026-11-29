"""ym656: independent incidence, Fourier, quaternion and rational checks.

Floating tests diagnose conventions, not universal inequalities.  All terminal
certificate comparisons use Fraction. No predecessor code is imported.
"""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
import json
import math
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
SITES = list(product(range(3), repeat=4))
INDEX = {x: i for i, x in enumerate(SITES)}
PAIRS = list(combinations(range(4), 2))


def shift(x, mu):
    y = list(x)
    y[mu] = (y[mu] + 1) % 3
    return tuple(y)


FACES = np.array([[4*INDEX[x]+mu, 4*INDEX[shift(x, mu)]+nu,
                   4*INDEX[shift(x, nu)]+mu, 4*INDEX[x]+nu]
                  for x in SITES for mu, nu in PAIRS])


def qm(a, b):
    a, b = np.broadcast_arrays(a, b)
    return np.concatenate(((a[..., :1]*b[..., :1] -
                            np.sum(a[..., 1:]*b[..., 1:], axis=-1, keepdims=True)),
                           a[..., :1]*b[..., 1:] + b[..., :1]*a[..., 1:]
                           + np.cross(a[..., 1:], b[..., 1:])), axis=-1)


def qc(a):
    return a*np.array([1., -1., -1., -1.])


def expq(a):
    t = np.linalg.norm(a, axis=-1, keepdims=True)
    return np.concatenate((np.cos(t), np.sinc(t/np.pi)*a), axis=-1)


def adj(h):
    basis = np.concatenate((np.zeros((3, 1)), np.eye(3)), axis=1)
    return qm(qm(h, basis), qc(h))[:, 1:].T


def plaquettes(u):
    v = u.reshape(324, 4)[FACES]
    return qm(qm(qm(v[:, 0], v[:, 1]), qc(v[:, 2])), qc(v[:, 3]))


def rational_budget():
    eps, M, R = F(1, 528), F(13, 48), F(14, 25)
    s = eps + 4*M*M/81
    radius_bound = F(11, 21) + 3*eps + M/9
    assert radius_bound < R
    k = 4*(F(433, 500)*(1-R*R/2)-R/2)**2
    q = F(22, 25)
    assert k-6*s > q*q
    sigma = q-5*s
    C, B = F(113, 50), F(221, 10)*eps
    assert C*C > F(51, 10) and F(221, 10)**2 > 486
    poly = lambda e: C*e*e-sigma*e+B
    small = F(3, 50)
    assert poly(small) < 0 and poly(M) < 0
    assert poly(small) == -F(6164369, 5346000000)
    assert poly(M) == -F(14309399, 615859200)
    # A convex polynomial is negative between two points where it is negative.
    # The curvature estimate says poly(E)>=0, and E<=M, hence E<small.
    R1 = F(27, 50)
    assert F(11, 21)+3*eps+small/9 < R1
    s1 = eps+4*small*small/81
    k1 = 4*(F(433, 500)*(1-R1*R1/2)-R1/2)**2
    q1 = F(93, 100)
    assert k1-6*s1 > q1*q1 and q1 > 5*s1
    lower = (1-s1*s1)*(q1-5*s1)**2-18*s1
    margin = lower-F(441, 40)*small
    assert margin > F(14, 100)
    # Exact maximum of sqrt(1+5t)+sqrt(12(1-t)) by weighted Cauchy.
    assert F(1, 5)+1 == F(6, 5)
    assert (5+12)*F(6, 5) == F(102, 5)
    # Recompute the predecessor's global tree budget independently.
    cs = []
    for x in product((-1, 0, 1), repeat=4):
        for mu in range(4):
            a = sum(x[j] != 0 for j in range(mu))
            b = sum(x[j] != 0 for j in range(mu+1, 4))
            cs.append(F(13, 4)*b+F(15, 2)*a*(x[mu] == 1))
    assert sum(c*c for c in cs) == F(81117, 4) < 143**2
    return {name: str(value) for name, value in locals().items()
            if isinstance(value, F)}


def incidence_tests(rng):
    pairs = Counter(tuple(sorted(p)) for face in FACES
                    for p in combinations(face, 2))
    degree = Counter(FACES.ravel())
    assert len(FACES) == 486 and len(pairs) == 2916
    assert set(pairs.values()) == {1} and set(degree.values()) == {6}
    trials = [np.ones(324), np.eye(324)[0]]
    v = np.zeros(324); v[FACES[0]] = 1; trials.append(v)
    for power in (1, 3, 8):
        trials.extend(np.abs(rng.normal(size=(30, 324)))**power)
    max_ratio = 0
    for x in trials:
        x = x/np.linalg.norm(x)
        t = sum(x**4)
        q = np.sum(x[FACES]**2, axis=1)
        r = (np.sum(x[FACES], axis=1)**2-q)/2
        quartic = sum(np.sum(x[FACES], axis=1)**4)
        assert sum(q*q) <= 1+5*t+1e-12
        assert sum(r*r) <= 3*(1-t)+1e-12
        assert quartic <= 102/5+1e-12
        max_ratio = max(max_ratio, quartic)
    return dict(faces=486, distinct_pairs=2916, degree=6,
                trials=len(trials), largest_sample_quartic=max_ratio)


def symbols(h, p):
    r = [adj(v) for v in h]
    a = [np.exp(1j*p[j])*r[j]-np.eye(3) for j in range(4)]
    c = np.zeros((18, 12), complex)
    s = np.zeros_like(c)
    for n, (mu, nu) in enumerate(PAIRS):
        z = slice(3*n, 3*n+3)
        comm = qm(qm(qm(h[mu], h[nu]), qc(h[mu])), qc(h[nu]))
        rp = adj(comm)
        c[z, 3*mu:3*mu+3] = -a[nu]
        c[z, 3*nu:3*nu+3] = a[mu]
        # Direct prefix transports for left velocities b: U=exp(b) H.
        s[z, 3*mu:3*mu+3] = np.eye(3)-rp@r[nu]*np.exp(1j*p[nu])
        s[z, 3*nu:3*nu+3] = r[mu]*np.exp(1j*p[mu])-rp
    g = -np.vstack(a)
    return r, a, c, s, g


def spectral_tests(rng):
    max_bochner = max_inverse = max_defect = 0.0
    samples = [(0.,)*4, (math.pi/6, 0, 0, 0),
               (.13, -.27, .41, -.49), (math.pi/6,)*4]
    out = []
    for theta in samples:
        h = expq(np.array([[0., 0., t] for t in theta]))
        floor = math.inf
        for pp in product((-1, 0, 1), repeat=4):
            if pp == (0,)*4:
                continue
            p = np.array(pp)*2*np.pi/3
            _, a, c, s, g = symbols(h, p)
            delta = sum(x.conj().T@x for x in a)
            err = np.linalg.norm(c.conj().T@c+g@g.conj().T-np.kron(np.eye(4), delta))
            max_bochner = max(max_bochner, err)
            inv = np.kron(np.eye(4), np.linalg.inv(delta))@c.conj().T
            x = rng.normal(size=12)+1j*rng.normal(size=12)
            x -= g@np.linalg.solve(g.conj().T@g, g.conj().T@x)
            max_inverse = max(max_inverse, np.linalg.norm(inv@c@x-x))
            floor = min(floor, np.linalg.eigvalsh(delta)[0])
        charged_floor = 4*(sum(math.sin(t)**2 for t in theta)+
                             min(math.sin(math.pi/3-abs(t))**2-math.sin(t)**2
                                 for t in theta))
        expected = min(3, charged_floor)
        assert abs(floor-expected) < 2e-14
        out.append(dict(theta=theta, min_lambda=floor, inverse_norm=1/math.sqrt(floor)))
    # Noncommuting fit: independently check the Bochner defect and S-C bound.
    for i in range(5):
        hv = rng.normal(size=(4, 3))
        hv *= .4/np.maximum(1, np.linalg.norm(hv, axis=1, keepdims=True))
        h = expq(hv)
        curv = [qm(qm(qm(h[m], h[n]), qc(h[m])), qc(h[n])) for m, n in PAIRS]
        sin_delta = max(np.linalg.norm(q[1:]) for q in curv)
        for pp in product((-1, 0, 1), repeat=4):
            p = np.array(pp)*2*np.pi/3
            _, a, c, s, g = symbols(h, p)
            delta = sum(x.conj().T@x for x in a)
            defect = c.conj().T@c+g@g.conj().T-np.kron(np.eye(4), delta)
            assert np.linalg.norm(defect, 2) <= 6*sin_delta+1e-13
            assert np.linalg.norm(s-c, 2) <= 2*math.sqrt(6)*sin_delta+1e-13
            max_defect = max(max_defect, np.linalg.norm(defect, 2))
    assert max_bochner < 2e-13 and max_inverse < 5e-14
    return dict(flat_samples=out, max_flat_bochner_error=max_bochner,
                max_inverse_error=max_inverse, nonflat_samples=405,
                largest_nonflat_defect=max_defect)


def quaternion_tests(rng):
    rows = []
    for scale in (.001, .06, .27):
        h = expq(rng.normal(size=(4, 3))*.17)
        a = rng.normal(size=(81, 4, 3))
        a -= a.mean(axis=0, keepdims=True)
        a *= scale/np.linalg.norm(a)
        u0 = np.broadcast_to(h, (81, 4, 4))
        p0 = plaquettes(u0)
        p1 = plaquettes(qm(u0, expq(a)))
        # Exact product derivative, including inverse-link derivative order.
        aa = np.concatenate((np.zeros((81, 4, 1)), a), axis=-1)
        du = qm(u0, aa).reshape(324, 4)
        uv = u0.reshape(324, 4)[FACES]
        dv = du[FACES]
        uv = [uv[:, 0], uv[:, 1], qc(uv[:, 2]), qc(uv[:, 3])]
        dv = [dv[:, 0], dv[:, 1], qc(dv[:, 2]), qc(dv[:, 3])]
        dp = np.zeros((486, 4))
        for j in range(4):
            terms = [dv[k] if k == j else uv[k] for k in range(4)]
            dp += qm(qm(qm(*terms[:2]), terms[2]), terms[3])
        assert np.linalg.norm(dp.reshape(81, 6, 4).mean(axis=0)) < 1e-16
        # Compare actual derivative to direct Fourier S in left frames.
        b = np.einsum('mij,xmj->xmi', np.array([adj(v) for v in h]), a)
        bhat = np.fft.fftn(b.reshape(3, 3, 3, 3, 4, 3), axes=(0, 1, 2, 3), norm='ortho')
        transported = qm(dp, qc(p0))[:, 1:].reshape(3, 3, 3, 3, 6, 3)
        dhat = np.fft.fftn(transported, axes=(0, 1, 2, 3), norm='ortho')
        max_fourier = 0
        for pp in product(range(3), repeat=4):
            p = np.array(pp)*2*np.pi/3
            *_, s, g = symbols(h, p)
            max_fourier = max(max_fourier, np.linalg.norm(s@bhat[pp].ravel()-dhat[pp].ravel()))
        assert max_fourier < 2e-15, (scale, max_fourier)
        rem = p1-p0-dp
        bound = math.sqrt(51/10)*scale**2
        assert np.linalg.norm(rem) <= bound+1e-14
        # Removing the six orientation means kills p0 and preserves dp.
        projection = lambda v: (v.reshape(81, 6, 4)-v.reshape(81, 6, 4).mean(axis=0)).reshape(486, 4)
        assert np.linalg.norm(dp) <= np.linalg.norm(projection(p1))+bound+1e-14
        rows.append(dict(E=scale, remainder=float(np.linalg.norm(rem)), bound=bound,
                         max_fourier_derivative_error=max_fourier))
    return rows


def chart_tests(rng):
    """Independent centered-tree/seam control near the sign-choice boundary."""
    rows = []
    for sample in range(8):
        theta = np.array([math.pi/6 + (sample-3)*1e-4, .29, -.39, .17])
        hv = np.zeros((4, 3)); hv[:, 2] = theta
        hv[:, :2] = rng.normal(size=(4, 2))*1e-5
        h = expq(hv)
        u = qm(np.broadcast_to(h, (81, 4, 4)), expq(rng.normal(size=(81, 4, 3))*1e-5))
        # Add arbitrary central seams before an arbitrary periodic gauge.
        for x in SITES:
            for mu in range(4):
                if x[mu] == 1 and (sample >> mu) & 1:
                    u[INDEX[x], mu] *= -1
        gauge = expq(rng.normal(size=(81, 3)))
        for x in SITES:
            for mu in range(4):
                u[INDEX[x], mu] = qm(qm(gauge[INDEX[x]], u[INDEX[x], mu]),
                                     qc(gauge[INDEX[shift(x, mu)]]))
        original_faces = plaquettes(u)
        eps = max(np.arctan2(np.linalg.norm(original_faces[:, 1:], axis=1), original_faces[:, 0]))
        assert eps < 1/528
        loops = []
        for mu in range(4):
            x = (0,)*4; p = np.array([1., 0, 0, 0])
            for _ in range(3):
                p = qm(p, u[INDEX[x], mu]); x = shift(x, mu)
            loops.append(p)
        signs = [1 if p[0] >= 0 else -1 for p in loops]
        for x in SITES:
            for mu in range(4):
                if x[mu] == 1:
                    u[INDEX[x], mu] *= signs[mu]
        assert np.max(np.abs(plaquettes(u)-original_faces)) < 1e-14
        loops = [p*s for p, s in zip(loops, signs)]
        roots = []
        for p in loops:
            t = math.atan2(np.linalg.norm(p[1:]), p[0])
            roots.append(expq(p[1:]/np.linalg.norm(p[1:])*t/3))
        roots = np.array(roots)
        fitted_g = []
        centered = []
        for x in SITES:
            xx = tuple(-1 if z == 2 else z for z in x); centered.append(xx)
            pos = [0]*4; t = np.array([1., 0, 0, 0]); k = t.copy()
            for mu, step in enumerate(xx):
                if step == 1:
                    t = qm(t, u[INDEX[tuple(pos)], mu]); pos[mu] = 1
                    k = qm(k, roots[mu])
                elif step == -1:
                    pos[mu] = 2; t = qm(t, qc(u[INDEX[tuple(pos)], mu]))
                    k = qm(k, qc(roots[mu]))
            fitted_g.append(qm(qc(k), t))
        fitted_g = np.array(fitted_g)
        maximum_excess = -math.inf
        energy = 0
        for x, xx in zip(SITES, centered):
            for mu in range(4):
                v = qm(qm(fitted_g[INDEX[x]], u[INDEX[x], mu]), qc(fitted_g[INDEX[shift(x, mu)]]))
                residual = qm(qc(roots[mu]), v)
                d = math.atan2(np.linalg.norm(residual[1:]), residual[0])
                a = sum(xx[j] != 0 for j in range(mu))
                b = sum(xx[j] != 0 for j in range(mu+1, 4))
                ce = 13*b/4+15*a*(xx[mu] == 1)/2
                maximum_excess = max(maximum_excess, d-ce*eps)
                energy += d*d
        assert maximum_excess < 5e-14
        assert energy <= (81117/4)*eps**2+1e-20
        rows.append(dict(epsilon=float(eps), E=math.sqrt(energy),
                         max_link_bound_excess=maximum_excess, seam_signs=signs))
    return rows


def slice_hessian_test(rng):
    """Direct product Hessian versus its bound on an exact Fourier slice."""
    hv = np.array([[.0001, 0., .539], [0., .0001, -.29],
                   [.0001, -.0001, .2], [.00005, .0001, -.1]])
    h = expq(hv)
    b = rng.normal(size=(3, 3, 3, 3, 4, 3))
    bhat = np.fft.fftn(b, axes=(0, 1, 2, 3), norm='ortho')
    bhat[0, 0, 0, 0] = 0
    inverse_error = 0
    for pp in product(range(3), repeat=4):
        if pp == (0,)*4:
            continue
        _, aa, c, s, g = symbols(h, np.array(pp)*2*np.pi/3)
        proj = np.eye(12)-g@np.linalg.solve(g.conj().T@g, g.conj().T)
        v = proj@bhat[pp].ravel()
        bhat[pp] = v.reshape(4, 3)
        inv = np.linalg.solve(proj@s.conj().T@s@proj+np.eye(12)-proj,
                              proj@s.conj().T)
        inverse_error = max(inverse_error, np.linalg.norm(inv@s@v-v))
    b = np.fft.ifftn(bhat, axes=(0, 1, 2, 3), norm='ortho')
    assert np.max(np.abs(b.imag)) < 2e-15
    b = b.real.reshape(81, 4, 3)
    a = np.einsum('mji,xmj->xmi', np.array([adj(v) for v in h]), b)
    a *= .06/np.linalg.norm(a)
    u = np.broadcast_to(h, (81, 4, 4))
    az = np.concatenate((np.zeros((81, 4, 1)), a), axis=-1)
    du = qm(u, az)
    ddu = -np.sum(a*a, axis=-1, keepdims=True)*u
    fields = []
    for arr in (u, du, ddu):
        v = arr.reshape(324, 4)[FACES]
        fields.append([v[:, 0], v[:, 1], qc(v[:, 2]), qc(v[:, 3])])
    psecond = np.zeros((486, 4))
    for i in range(4):
        terms = [fields[2 if j == i else 0][j] for j in range(4)]
        psecond += qm(qm(qm(*terms[:2]), terms[2]), terms[3])
    for i, j in PAIRS:
        terms = [fields[1 if k in (i, j) else 0][k] for k in range(4)]
        psecond += 2*qm(qm(qm(*terms[:2]), terms[2]), terms[3])
    hessian = -sum(psecond[:, 0])
    pl = plaquettes(u)
    s0 = max(np.linalg.norm(pl[:, 1:], axis=1))
    radius = max(np.linalg.norm(hv, axis=1))
    k = 4*math.sin(math.pi/3-radius)**2
    lower = (1-s0*s0)*(math.sqrt(k-6*s0)-2*math.sqrt(6)*s0)**2-18*s0
    assert hessian >= lower*.06**2
    assert inverse_error < 1e-13
    return dict(E=.06, direct_hessian=float(hessian),
                bound=lower*.06**2, nonflat_inverse_error=inverse_error)


def main():
    rng = np.random.default_rng(656)
    result = dict(status='PASS', rational=rational_budget(),
                  incidence=incidence_tests(rng), spectral=spectral_tests(rng),
                  quaternion=quaternion_tests(rng), chart=chart_tests(rng),
                  slice_hessian=slice_hessian_test(rng))
    dest = ROOT/'verification/ym656/checks.json'
    dest.write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps(result, indent=2))


if __name__ == '__main__':
    main()
