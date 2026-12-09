#!/usr/bin/env python3
"""Spectral Emergence II (Track A, corrected): realise D(kappa) as a genuine KO-dim-6
real finite spectral triple on the algebra C^4 (points a1,a2,b1,b2 = 0,1,2,3) using a
bimodule (Krajewski) description: every basis vector is a vertex (left idx i, right idx j),
pi(a)=diag(a_i), pi°(b)=diag(b_j), J = swap(x <-> xbar) o conj, xbar = (j,i).
"""
import numpy as np
from scipy.optimize import minimize

rng = np.random.default_rng(20261209)
ok = True


def check(name, cond, info=""):
    global ok
    print(("PASS  " if cond else "FAIL  ") + name, info)
    ok &= bool(cond)


comm = lambda X, Y: X @ Y - Y @ X
cplx = lambda n: rng.normal(size=n) + 1j * rng.normal(size=n)

# ---- vertices: toy sites 1..4 and their conjugates
GOOD = [(0, 0), (0, 1), (2, 0), (3, 0)]  # 1=(a1,a1) 2=(a1,a2) 3=(b1,a1) 4=(b2,a1)
BAD = [(0, 0), (0, 1), (2, 2), (2, 3)]   # vertex 3 purely in sector B: no shared index with 1


def setup(part):
    V = part + [(j, i) for (i, j) in part]
    return np.array([v[0] for v in V]), np.array([v[1] for v in V])


def pi(a, L): return np.diag(np.asarray(a, complex)[L])
def pio(b, R): return np.diag(np.asarray(b, complex)[R])


def D4(k, yA=1.2, yB=0.7):
    return np.array([[0, yA, k, 0], [yA, 0, 0, 0], [k, 0, 0, yB], [0, 0, yB, 0]], complex)


def blk(p, q):
    Z = np.zeros((4, 4), complex)
    return np.vstack([np.hstack([p, Z]), np.hstack([Z, q])])


D8 = lambda k, yA=1.2, yB=0.7: blk(D4(k, yA, yB), D4(k, yA, yB).conj())
S = np.block([[np.zeros((4, 4)), np.eye(4)], [np.eye(4), np.zeros((4, 4))]])
Jop = lambda M: S @ M.conj() @ S  # J M J^-1


def oneres(D, L, R, n=40):
    m = 0.0
    for _ in range(n):
        a, b = cplx(4), cplx(4)
        m = max(m, np.linalg.norm(comm(comm(D, pi(a, L)), pio(b, R)), 2))
    return m


L, R = setup(GOOD)
Lb, Rb = setup(BAD)

# ---- 1. axioms of a real triple, KO-dim 6
check("1a J^2 = +1", np.allclose(S @ S, np.eye(8)))
e = max(np.abs(Jop(pi(a, L).conj().T) - pio(a, R)).max() for a in [cplx(4) for _ in range(50)])
check("1b J pi(a)* J^-1 = pi°(a) (right action = index-swapped left action)", e < 1e-14, f"{e:.1e}")
check("1c order-zero [pi(a), pi°(b)] = 0",
      max(np.linalg.norm(comm(pi(cplx(4), L), pio(cplx(4), R))) for _ in range(50)) < 1e-12)
for k in (0.0, 0.5, 1.3):
    check(f"1d J D = D J (kappa={k})", np.allclose(Jop(D8(k)), D8(k)))
g4 = np.diag([-1, 1, 1, -1]).astype(complex)  # bipartite colouring of the path 2-1-3-4
g8 = blk(g4, -g4)
check("1e grading: g^2=1, g=g*, {g,D}=0 for all kappa",
      np.allclose(g8 @ g8, np.eye(8)) and all(
          np.linalg.norm(g8 @ D8(k) + D8(k) @ g8) < 1e-12 for k in (0.0, 0.5, 1.3)))
check("1f KO-6 sign: J g = - g J", np.allclose(Jop(g8), -g8))
a_, b_ = cplx(4), cplx(4)
check("1g' [g, pi(a)] = [g, pi°(b)] = 0",
      np.linalg.norm(comm(g8, pi(a_, L))) + np.linalg.norm(comm(g8, pio(b_, R))) < 1e-12)

# ---- 2. order-one: link allowed iff vertices 1 and 3 share an algebra index
print("\n  order-one residual (max over 40 random a,b):")
for k in (0.0, 0.5, 1.3):
    print(f"    GOOD labelling kappa={k}: {oneres(D8(k), L, R):.2e}     "
          f"BAD labelling kappa={k}: {oneres(D8(k), Lb, Rb):.2e}")
check("2a GOOD labelling: order-one holds for ALL kappa", max(oneres(D8(k), L, R) for k in (0, .5, 1.3)) < 1e-12)
check("2b BAD labelling (vertex 3 purely sector B): order-one forbids kappa != 0",
      oneres(D8(0.5), Lb, Rb) > 1.0 and oneres(D8(0.0), Lb, Rb) < 1e-12)
# brute-force allowed edge set = pairs of vertices sharing a left or right index (Krajewski rule)
bad_rule = 0
for x in range(8):
    for y in range(x + 1, 8):
        Dxy = np.zeros((8, 8), complex)
        Dxy[x, y] = Dxy[y, x] = 1.0
        allowed = oneres(Dxy, L, R, 30) < 1e-10
        rule = (L[x] == L[y]) or (R[x] == R[y])
        bad_rule += allowed != rule
check("2c brute-force order-one allowed edges == 'share a left or right index' (all 28 pairs)", bad_rule == 0)

# ---- 3. spectral distance in the REAL triple lives on the algebra points
def cnorm(a, k, yA=1.2, yB=0.7):
    return np.linalg.norm(comm(D8(k, yA, yB), pi(a, L)), 2)


def dist(i, j, k):
    best = 0.0
    for t in range(4):
        x0 = rng.normal(size=4) * 0.1
        r = minimize(lambda a: -(a[j] - a[i]), x0, method="SLSQP",
                     constraints=[{"type": "ineq", "fun": lambda a: 1 - cnorm(a, k)}],
                     options={"maxiter": 500, "ftol": 1e-12})
        if r.success or cnorm(r.x, k) <= 1 + 1e-6:
            best = max(best, -r.fun)
    return best


a_inf = np.array([0, 0, 1e3, 1e3])
check("3a kappa=0: a=(0,0,c,c) has zero commutator, so d(a1,b1)=infinity", cnorm(a_inf, 0.0) < 1e-12)
for k in (0.5, 1.3):
    d = dist(0, 2, k)
    check(f"3b kappa={k}: d(a1,b1) = 1/kappa", abs(d - 1 / k) < 5e-3, f"{d:.4f} vs {1/k:.4f}")

# ---- 4. spectrum equals the toy's, doubled
ev = np.sort(np.linalg.eigvalsh(D8(0.5)))
et = np.sort(np.repeat(np.linalg.eigvalsh(D4(0.5)), 2))
check("4  spectrum of D8 = toy spectrum, each eigenvalue doubled", np.abs(ev - et).max() < 1e-12)

# ---- 5. no-go: fluctuations (1st order, J-copy, CCvS 2nd order) never create the link
supp = np.abs(D8(0.0)) > 0
worst = 0.0
for _ in range(200):
    A1 = np.zeros((8, 8), complex)
    A1o = np.zeros((8, 8), complex)
    A2 = np.zeros((8, 8), complex)
    for _ in range(4):
        a, b = cplx(4), cplx(4)
        A1 += pi(a, L) @ comm(D8(0.0), pi(b, L))
        A1o += pio(a, R) @ comm(D8(0.0), pio(b, R))
    for _ in range(4):
        a, b = cplx(4), cplx(4)
        A2 += pio(a, R) @ comm(A1, pio(b, R))
    for M in (A1, A1o, A2):
        worst = max(worst, np.abs(M[~supp]).max())
check("5a fluctuations of D0 (kappa=0): max entry outside supp(D0), orders 1, J-copy, 2", worst < 1e-13, f"{worst:.1e}")
check("5b link entries (1,3),(1bar,3bar) exactly zero in every fluctuation", worst == 0.0 or worst < 1e-13)

print("\nALL CHECKS PASSED" if ok else "\nSOME CHECKS FAILED")
