#!/usr/bin/env python3
"""
Parts 1-2 of the spectral-emergence package. numpy only, no network.

PART 1 — Enlarged algebra.
  Q: does the inter-sector link kappa (entry (0,2)) arise as an inner
     fluctuation A = sum_j a_j [D0, b_j] ?
  Tested for:
   (i)  A = M2(C) (+) M2(C) in the natural block representation on C^4,
        D0 = diag(yA s1, yB s1)  [s1 = Pauli X]
   (ii) A = M4(C) on C^4, same D0.
  Also: the commutant of M4(C) (for the grading / real-structure costs).

PART 2 — Spectral-action stability (T1) for the 4x4 model.
  spec(D) = {+-sqrt(q+), +-sqrt(q-)},
  q_pm(x) = (A+x +- sqrt((A+x)^2 - 4B))/2,  x = kappa^2,
  A = yA^2 + yB^2, B = yA^2 yB^2.
  S_L(x) = 2 f(sqrt(q+)/L) + 2 f(sqrt(q-)/L) for
  f = exp(-t^2), f = 1/(1+t^2), and the moment truncation.
  Small-x coefficient a2 = S'(0) derived analytically and checked
  against finite differences; global minima mapped on a grid.
"""
import math
import numpy as np

rng = np.random.default_rng(20261209)
ok_all = True

def verdict(tag, ok, detail=""):
    global ok_all
    ok_all = ok_all and ok
    print(f"  [{'PASS' if ok else 'FAIL'}] {tag}  {detail}")

def D0_mat(yA, yB):
    D = np.zeros((4, 4))
    D[0, 1] = D[1, 0] = yA
    D[2, 3] = D[3, 2] = yB
    return D

def E(i, j, n=4):
    M = np.zeros((n, n), dtype=complex)
    M[i, j] = 1.0
    return M

# ============================================================ Part 1
print("== Part 1(i): A = M2(C) (+) M2(C), block representation ==")
yA, yB = 1.3, 0.6
D0 = D0_mat(yA, yB)

def block_diag(rng):
    A1 = rng.normal(size=(2, 2)) + 1j * rng.normal(size=(2, 2))
    A2 = rng.normal(size=(2, 2)) + 1j * rng.normal(size=(2, 2))
    M = np.zeros((4, 4), dtype=complex)
    M[:2, :2] = A1; M[2:, 2:] = A2
    return M

offblock = np.ones((4, 4), dtype=bool)
offblock[:2, :2] = False; offblock[2:, 2:] = False
max_off = 0.0
for _ in range(200):
    tot = np.zeros((4, 4), dtype=complex)
    for _ in range(4):
        a = block_diag(rng); b = block_diag(rng)
        tot += a @ (D0 @ b - b @ D0)
    max_off = max(max_off, np.abs(tot[offblock]).max())
verdict("M2+M2: fluctuation sums are exactly block-diagonal",
        max_off == 0.0, f"max off-block entry over 200 random sums: {max_off:.1e}")
verdict("M2+M2: the (0,2) link NEVER arises as an inner fluctuation",
        max_off == 0.0, "structural: pi(a), pi(b), D0 all block-diagonal "
        "=> every a[D0,b] is block-diagonal")

# span dimension of the fluctuation space for M2+M2 (basis computation)
units_block = []
for blk in [(0, 1), (2, 3)]:
    for i in blk:
        for j in blk:
            units_block.append(E(i, j))
cols = []
for a in units_block:
    for b in units_block:
        cols.append((a @ (D0 @ b - b @ D0)).reshape(-1))
span_rank_block = np.linalg.matrix_rank(np.array(cols).T, tol=1e-8)
print(f"  [info] M2+M2 fluctuation span: rank {span_rank_block} "
      f"(block-diagonal matrix space has complex dimension 8)")

print()
print("== Part 1(ii): A = M4(C) on C^4 ==")
units4 = [E(i, j) for i in range(4) for j in range(4)]
cols = []
for a in units4:
    for b in units4:
        cols.append((a @ (D0 @ b - b @ D0)).reshape(-1))
Mspan = np.array(cols).T
rank4 = np.linalg.matrix_rank(Mspan, tol=1e-8)
verdict("M4: fluctuation sums span ALL of M4(C)",
        rank4 == 16, f"span rank {rank4} of 16")

# Explicit elements producing the link kappa*(E02 + E20):
kap = 0.83
t1 = E(0, 0) @ (D0 @ E(1, 2) - E(1, 2) @ D0)     # = yA * E02
t2 = E(2, 2) @ (D0 @ E(2, 1) - E(2, 1) @ D0)     # = -yA * E20
link = (kap / yA) * t1 - (kap / yA) * t2
target = kap * (E(0, 2) + E(2, 0))
verdict("M4: explicit fluctuation elements give the link",
        np.abs(link - target).max() < 1e-12,
        "a1=E00,b1=E12 -> yA E02;  a2=E22,b2=E21 -> -yA E20; "
        f"(kappa/yA)(t1 - t2) = kappa(E02+E20), err {np.abs(link - target).max():.1e}")
D_full = D0 + link.real
verdict("M4: D0 + fluctuation is exactly D(kappa), self-adjoint",
        np.abs(D_full - (D0 + kap * (E(0, 2) + E(2, 0)))).max() < 1e-12
        and np.abs(D_full - D_full.T).max() == 0.0)

# Commutant of M4(C) in M4(C): solve gamma E_ij = E_ij gamma for all i,j
rows = []
for i in range(4):
    for j in range(4):
        u = E(i, j)
        # vec(gamma u - u gamma) = (I (x) u - u^T (x) I) vec(gamma)
        rows.append(np.kron(np.eye(4), u) - np.kron(u.T, np.eye(4)))
Cmat = np.vstack(rows)
comm_dim = 16 - np.linalg.matrix_rank(Cmat, tol=1e-8)
verdict("commutant of M4(C) is C*1 (dimension 1)",
        comm_dim == 1, f"commutant dimension {comm_dim}: hence no "
        "nontrivial grading gamma (gamma = +-1 forces {gamma,D0}=2 gamma D0 = 0) "
        "and no real structure J with JbJ^-1 in the commutant for all b")

# ============================================================ Part 2
print()
print("== Part 2: exact spectrum and spectral-action stability ==")

def qpm(x, yA, yB):
    A = yA**2 + yB**2; B = yA**2 * yB**2
    disc = math.sqrt(max((A + x) ** 2 - 4 * B, 0.0))
    return (A + x + disc) / 2, (A + x - disc) / 2

worst = 0.0
for _ in range(200):
    yAv, yBv, kapv = rng.uniform(0.1, 3.0, 3)
    D = D0_mat(yAv, yBv); D[0, 2] = D[2, 0] = kapv
    ev = np.sort(np.linalg.eigvalsh(D))
    qp, qm = qpm(kapv**2, yAv, yBv)
    pred = np.sort([-math.sqrt(qp), -math.sqrt(qm),
                    math.sqrt(qm), math.sqrt(qp)])
    worst = max(worst, np.abs(ev - pred).max())
verdict("eigenvalue formula spec(D) = {+-sqrt(q+), +-sqrt(q-)}",
        worst < 1e-10, f"max err {worst:.1e} over 200 random draws")

def S_of_x(x, yA, yB, L, f):
    qp, qm = qpm(x, yA, yB)
    return 2 * f(math.sqrt(qp) / L) + 2 * f(math.sqrt(qm) / L)

f_gauss = lambda t: math.exp(-t * t)
f_rat = lambda t: 1.0 / (1.0 + t * t)

def h_fun(f, t):
    hstep = 1e-6
    return -t * (f(t + hstep) - f(t - hstep)) / (2 * hstep)

def a2_analytic(f, yA, yB, L):
    if abs(yA - yB) < 1e-12:
        # degenerate limit: a2 = -h'(t) / (2 t L^2), t = yA/L
        t = yA / L; hs = 1e-5
        hp = (h_fun(f, t + hs) - h_fun(f, t - hs)) / (2 * hs)
        return -hp / (2 * t * L * L)
    return (h_fun(f, yB / L) - h_fun(f, yA / L)) / (yA**2 - yB**2)

ok_a2 = True
for (f, nm) in [(f_gauss, 'gauss'), (f_rat, 'rational')]:
    for (yA, yB, L) in [(1.5, 0.4, 2.0), (1.2, 0.7, 1.0), (2.0, 1.0, 5.0),
                        (0.8, 0.3, 0.5), (1.0, 1.0, 1.5), (1.4, 1.4, 0.7)]:
        ana = a2_analytic(f, yA, yB, L)
        eps = 1e-6
        num = (S_of_x(eps, yA, yB, L, f) - S_of_x(0.0, yA, yB, L, f)) / eps
        if abs(ana - num) > 5e-3 * max(1.0, abs(ana)):
            ok_a2 = False
            print(f"    mismatch {nm} yA={yA} yB={yB} L={L}: "
                  f"analytic {ana:.5f} vs numeric {num:.5f}")
verdict("small-x coefficient a2 = [h(yB/L)-h(yA/L)]/(yA^2-yB^2), h(t)=-t f'(t)",
        ok_a2, "matches finite differences for both cutoffs, incl. yA=yB limit")

# Global minimum map
xs = np.concatenate([[0.0], np.logspace(-4, 3.5, 500),
                     np.linspace(0.001, 5.0, 300)])
xs = np.unique(np.round(xs, 10))
print("  [map] argmin classification: '0' = at x=0, 'inf' = runaway "
      "(still decreasing at x_max, S -> 2), 'int' = finite interior min")
grid_results = {}
for (f, nm) in [(f_gauss, 'gauss'), (f_rat, 'rational')]:
    for (yA, yB) in [(1.5, 0.4), (1.2, 0.7), (2.0, 1.0), (1.0, 1.0),
                     (0.8, 0.3)]:
        row = []
        for L in [0.5, 1.0, 2.0, 3.0, 5.0, 10.0]:
            vals = np.array([S_of_x(x, yA, yB, L, f) for x in xs])
            i = int(np.argmin(vals))
            if xs[i] == 0.0:
                cls = '0'
            elif i == len(xs) - 1:
                cls = 'inf'
            else:
                cls = 'int'
            row.append(cls)
            grid_results[(nm, yA, yB, L)] = (cls, xs[i], vals[i],
                                            S_of_x(0.0, yA, yB, L, f))
        print(f"    {nm:9s} yA={yA}, yB={yB}:  " +
              "  ".join(f"L={L}: {c}" for L, c in
                        zip([0.5, 1.0, 2.0, 3.0, 5.0, 10.0], row)))

n_int = sum(1 for v in grid_results.values() if v[0] == 'int')
n_inf = sum(1 for v in grid_results.values() if v[0] == 'inf')
n_zero = sum(1 for v in grid_results.values() if v[0] == '0')
print(f"  [map] totals over 60 (f, yA, yB, L) points: at 0: {n_zero}, "
      f"runaway: {n_inf}, finite interior: {n_int}")
for k, v in grid_results.items():
    if v[0] == 'int':
        print(f"    interior min: {k}: x* = {v[1]:.4f}, S(x*) = {v[2]:.5f} "
              f"vs S(0) = {v[3]:.5f}")

# Moment truncation: S_mom(x) = c4 L^4 * 4 + c2 L^2 * 2(A+x)
#                               + c0 * [2(yA^4+yB^4) + 4A x + 2 x^2]
def S_mom(x, yA, yB, L, c2, c0):
    A = yA**2 + yB**2
    return (4 * L**4 + 2 * c2 * L**2 * (A + x)
            + c0 * (2 * (yA**4 + yB**4) + 4 * A * x + 2 * x**2))

ok_mom = True
for (yA, yB, L) in [(1.5, 0.4, 2.0), (1.2, 0.7, 1.0), (2.0, 1.0, 5.0)]:
    for (c2, c0) in [(1.0, 1.0), (0.3, 2.0)]:
        vals = [S_mom(x, yA, yB, L, c2, c0) for x in xs]
        if int(np.argmin(vals)) != 0:
            ok_mom = False
    # trace formula check for the moment coefficients
    D = D0_mat(yA, yB); D[0, 2] = D[2, 0] = 0.9
    A = yA**2 + yB**2
    if abs(np.trace(D @ D) - 2 * (A + 0.81)) > 1e-10:
        ok_mom = False
    if abs(np.trace(D @ D @ D @ D)
           - (2 * (yA**4 + yB**4) + 4 * A * 0.81 + 2 * 0.81**2)) > 1e-9:
        ok_mom = False
verdict("moment truncation, positive moments (c2,c0 > 0): min at x=0 always",
        ok_mom, "a2_mom = 2 c2 L^2 + 4 c0 A > 0 and x^2 coefficient 2 c0 > 0")
# with a NEGATIVE c2 the truncation develops x* > 0 — but c2 < 0 is not
# a moment of a positive cutoff:
yA, yB, L, c2, c0 = 1.5, 0.4, 1.0, -8.0, 1.0
A = yA**2 + yB**2
x_star = -(2 * c2 * L**2 + 4 * c0 * A) / (4 * c0)
vals = [S_mom(x, yA, yB, L, c2, c0) for x in xs]
verdict("moment truncation with c2<0 (not a positive cutoff) would give x*>0",
        x_star > 0 and abs(xs[int(np.argmin(vals))] - x_star) < 0.05,
        f"x* = {x_star:.3f}: the sign of c2 is exactly the inserted choice")

# Refined classification of the interior minima: a minimum only counts
# as a scale-setting activation if kappa* is comparable to the model's
# own scales (kappa* <= Lambda and kappa* <= 2 max(yA,yB)) and the
# depth S(0)-S(x*) is non-negligible. Otherwise it is the x -> infinity
# asymptote S -> 2 being resolved as a flat distant minimum
# (runaway class).
print("  [refined] interior minima, moderate vs runaway class:")
n_mod = 0
for k, v in sorted(grid_results.items()):
    if v[0] != 'int':
        continue
    nm, yA, yB, L = k
    x_star, S_star, S0 = v[1], v[2], v[3]
    kap_star = math.sqrt(x_star)
    moderate = (kap_star <= L and kap_star <= 2 * max(yA, yB)
                and (S0 - S_star) > 1e-3)
    if moderate:
        n_mod += 1
    print(f"    {nm:9s} yA={yA}, yB={yB}, L={L}: kappa* = {kap_star:.3f} "
          f"(kappa*/L = {kap_star / L:.2f}), depth = {S0 - S_star:.5f} "
          f"-> {'MODERATE (scale-setting)' if moderate else 'runaway class'}")
print(f"  [refined] moderate scale-setting interior minima: {n_mod} "
      f"of {len(grid_results)} grid points")
verdict("no moderate interior minimum outside the Lambda ~ sector-scale window",
        all(not (math.sqrt(v[1]) <= L and math.sqrt(v[1]) <= 2 * max(k[1], k[2])
                 and (v[3] - v[2]) > 1e-3) or (0.5 <= L <= 2.0)
            for k, v in grid_results.items() if v[0] == 'int'),
        "every moderate minimum found sits at Lambda comparable to yA, yB")

print()
print("ALL CHECKS PASSED" if ok_all else "SOME CHECKS FAILED")
raise SystemExit(0 if ok_all else 1)
