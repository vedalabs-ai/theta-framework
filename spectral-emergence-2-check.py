#!/usr/bin/env python3
"""
spectral-emergence-2-check.py -- verification round 2 + the gamma attempt.

TASK 1: verify the remaining external results (from
~/workspace/user/files/solid_mathematical_foundations_for_spectral_emergence.md
and Steps_towards_theory.txt) with our own computation:
  (a) Theorem 6 / gamma-stabilisation: reproduce the 5-case table
      (a2, S(0), and with gamma = -a2/2: x*, kappa*, d=1/kappa*,
      gain J(0)-J(x*)), and check the theorem's logic on a grid.
  (b) Theorem 5 / Schur intertwiner: commutant of diag(U,U), U in SU(2),
      is exactly {kappa * 1_2}; D_int traces and eigenvalues.
  (c) T3 degenerate case yA = yB = 1, Lambda = 2, gauss: a2 = -0.292050
      and the split q_pm(x) = y^2 + x/2 +- sqrt(x (y^2 + x/4)).
  (d) Order-one exploration on C^4: support patterns of [D0, pi(a)]
      and [V, pi(a)]; the naive double-commutator expression does NOT
      vanish even for D0 alone -> the naive C^4 test is not a filter.

TASK 2: the gamma attempt. Couple the two mechanisms:
  F_total[p, s] = F_KMS[p, s] + w * S_Lambda(s),
  F_KMS = c2L2 * Tr(rho D^2) + c0 * Tr(rho D^4) - T * S_vN(p),  c0 = 1,
  and ask whether joint minimisation over (p, s) selects a finite
  s* > 0 with NO free weight w. Also Attempt B: replace the truncated
  polynomial by the exact state-weighted spectral action
  F_B[p, s] = Tr(rho(p) f(D(s)^2/Lambda^2)) - T * S_vN(p).

numpy + scipy only, no network.
"""
import math
import numpy as np
from scipy.optimize import minimize, minimize_scalar

rng = np.random.default_rng(20261210)
ok_all = True

def verdict(tag, ok, detail=""):
    global ok_all
    ok_all = ok_all and ok
    print(f"  [{'PASS' if ok else 'FAIL'}] {tag}  {detail}")

# ------------------------------------------------------------------
# shared: the single-link 4x4 operator and its exact spectrum
# ------------------------------------------------------------------
def D_link(yA, yB, kap):
    D = np.zeros((4, 4))
    D[0, 1] = D[1, 0] = yA
    D[2, 3] = D[3, 2] = yB
    D[0, 2] = D[2, 0] = kap
    return D

def qpm(x, yA, yB):
    A = yA**2 + yB**2
    B = yA**2 * yB**2
    disc = math.sqrt(max((A + x) ** 2 - 4 * B, 0.0))
    return (A + x + disc) / 2, (A + x - disc) / 2

f_gauss = lambda t: math.exp(-t * t)
f_rat = lambda t: 1.0 / (1.0 + t * t)
CUT = {"gauss": f_gauss, "rat": f_rat}

def S_of_x(x, yA, yB, L, f):
    qp, qm = qpm(x, yA, yB)
    return 2 * f(math.sqrt(qp) / L) + 2 * f(math.sqrt(qm) / L)

def h_fun(f, t):
    hs = 1e-6
    return -t * (f(t + hs) - f(t - hs)) / (2 * hs)

def a2_analytic(f, yA, yB, L):
    if abs(yA - yB) < 1e-12:
        t = yA / L
        hs = 1e-5
        hp = (h_fun(f, t + hs) - h_fun(f, t - hs)) / (2 * hs)
        return -hp / (2 * t * L * L)
    return (h_fun(f, yB / L) - h_fun(f, yA / L)) / (yA**2 - yB**2)

# ==================================================================
print("== Task 1(a): Theorem 6 gamma-stabilisation table ==")
# (yA, yB, Lambda, cutoff, S(0), a2, gamma, x*, kappa*, d, gain) external:
EXT = [
    (1.5, 0.4, 1.0, "gauss", 1.9151, -0.09646, 0.04823, 0.4501, 0.6709, 1.4905, 0.0099),
    (1.2, 0.7, 1.0, "gauss", 1.6991, -0.08629, 0.04315, 0.2876, 0.5363, 1.8647, 0.0058),
    (2.0, 1.0, 2.0, "gauss", 2.2934, -0.11545, 0.05773, 2.4711, 1.5720, 0.6361, 0.0637),
    (1.5, 0.4, 1.0, "rat",   2.3395, -0.09006, 0.04503, 1.5616, 1.2496, 0.8002, 0.0291),
    (1.2, 0.7, 1.0, "rat",   2.1620, -0.04455, 0.02227, 1.5059, 1.2272, 0.8149, 0.0139),
]
worst = {"S0": 0.0, "a2": 0.0, "x*": 0.0, "kap*": 0.0, "d": 0.0, "gain": 0.0}
for (yA, yB, L, cn, S0e, a2e, ge, xe, ke, de, gaine) in EXT:
    f = CUT[cn]
    S0 = S_of_x(0.0, yA, yB, L, f)
    a2 = a2_analytic(f, yA, yB, L)
    gam = -a2 / 2.0
    res = minimize_scalar(lambda x: S_of_x(x, yA, yB, L, f) + gam * x,
                          bounds=(0.0, 25.0), method="bounded",
                          options={"xatol": 1e-10})
    xs = res.x
    ks = math.sqrt(xs)
    gain = S0 - res.fun
    # independent fine scan to confirm the minimum is global on [0, 25]
    grid = np.concatenate([[0.0], np.logspace(-5, math.log10(25.0), 4000)])
    vals = [S_of_x(x, yA, yB, L, f) + gam * x for x in grid]
    scan_min = min(vals)
    print(f"    {cn:6s} yA={yA} yB={yB} L={L}: S(0)={S0:.4f} (ext {S0e}), "
          f"a2={a2:+.5f} (ext {a2e:+.5f}), gamma={gam:.5f}, x*={xs:.4f} "
          f"(ext {xe}), kappa*={ks:.4f} (ext {ke}), d={1/ks:.4f} (ext {de}), "
          f"gain={gain:+.4f} (ext {gaine:+.4f}), scan confirms global: "
          f"{res.fun <= scan_min + 1e-6}")
    worst["S0"] = max(worst["S0"], abs(S0 - S0e))
    worst["a2"] = max(worst["a2"], abs(a2 - a2e))
    worst["x*"] = max(worst["x*"], abs(xs - xe))
    worst["kap*"] = max(worst["kap*"], abs(ks - ke))
    worst["d"] = max(worst["d"], abs(1 / ks - de))
    worst["gain"] = max(worst["gain"], abs(gain - gaine))
verdict("(a) 5-case gamma table reproduced",
        worst["S0"] < 5e-4 and worst["a2"] < 5e-4 and worst["x*"] < 2e-3
        and worst["kap*"] < 2e-3 and worst["d"] < 2e-3
        and worst["gain"] < 5e-4,
        "max |ours - external|: " +
        ", ".join(f"{k} {v:.1e}" for k, v in worst.items()))

print("  [info] (a) theorem logic on a grid: J'(0+) = a2 + gamma, "
      "J'(x) -> gamma > 0, interior min exists")
ok_logic = True
for (yA, yB, L, cn) in [(1.5, 0.4, 1.0, "gauss"), (1.2, 0.7, 1.0, "rat"),
                        (2.0, 1.0, 2.0, "gauss"), (0.8, 0.3, 2.0, "gauss")]:
    f = CUT[cn]
    a2 = a2_analytic(f, yA, yB, L)
    if a2 >= 0:
        continue
    for frac in (0.1, 0.25, 0.5, 0.75, 0.9):
        gam = frac * (-a2)
        # J'(0+): analytic S'(0) = a2, so J'(0+) = a2 + gam < 0 required
        if not (a2 + gam < 0):
            ok_logic = False
        # J'(x) at large x: finite difference of S plus gamma
        xL, hx = 1.0e5, 1.0
        Sp = (S_of_x(xL + hx, yA, yB, L, f)
              - S_of_x(xL - hx, yA, yB, L, f)) / (2 * hx)
        if not (Sp + gam > 0):
            ok_logic = False
        # J grows linearly: J(x) - gamma*x -> S(inf) = 2
        if abs(S_of_x(1.0e4, yA, yB, L, f) - 2.0) > 0.05:
            ok_logic = False
        # interior minimum exists and beats x = 0
        r_ = minimize_scalar(lambda x: S_of_x(x, yA, yB, L, f) + gam * x,
                             bounds=(0.0, 100.0), method="bounded")
        if not (r_.x > 0 and r_.fun < S_of_x(0.0, yA, yB, L, f)):
            ok_logic = False
    # control: gamma > -a2 gives J'(0+) > 0 (no initial decrease)
    if not (a2 + 1.5 * (-a2) > 0):
        ok_logic = False
verdict("(a) theorem logic: 0<gamma<-a2 => J'(0+)<0, J'->gamma>0, "
        "finite interior min; gamma>-a2 => J'(0+)>0", ok_logic)

# ==================================================================
print()
print("== Task 1(b): Schur intertwiner (Theorem 5) ==")
s1 = np.array([[0, 1], [1, 0]], dtype=complex)
s2 = np.array([[0, -1j], [1j, 0]], dtype=complex)
s3 = np.array([[1, 0], [0, -1]], dtype=complex)
rows = []
for U in (s1, s2, s3):
    # vec(U T - T U) = (I (x) U - U^T (x) I) vec(T), column stacking
    rows.append(np.kron(np.eye(2), U) - np.kron(U.T, np.eye(2)))
Msys = np.vstack(rows)
sv = np.linalg.svd(Msys, compute_uv=False)
rank = int(np.sum(sv > 1e-10))
nullity = 4 - rank
_, _, Vh = np.linalg.svd(Msys)
nullvec = Vh[-1].conj()
T_null = nullvec.reshape((2, 2), order="F")
T_null = T_null / T_null[0, 0]  # normalise T[0,0] = 1
verdict("(b) commutant of {sigma1, sigma2, sigma3} has complex dim 1",
        nullity == 1, f"rank {rank} of 4, nullity {nullity}")
verdict("(b) the commutant is exactly {kappa * 1_2}",
        np.abs(T_null - np.eye(2)).max() < 1e-8,
        f"null vector reshaped = diag({T_null[0,0]:.3f}, {T_null[1,1]:.3f}), "
        f"off-diag {abs(T_null[0,1]):.1e}, {abs(T_null[1,0]):.1e}")

# random SU(2) elements: kappa*1_2 commutes; a generic T does not
def random_su2(rng):
    z = rng.normal(size=(2, 2)) + 1j * rng.normal(size=(2, 2))
    q, r_ = np.linalg.qr(z)
    q = q * np.exp(-1j * np.angle(np.linalg.det(q)) / 2)
    return q

max_comm_k, min_comm_rand = 0.0, 1e9
for _ in range(200):
    U = random_su2(rng)
    max_comm_k = max(max_comm_k,
                     np.abs(U @ (0.7 * np.eye(2)) - (0.7 * np.eye(2)) @ U).max())
    Tr_ = rng.normal(size=(2, 2)) + 1j * rng.normal(size=(2, 2))
    min_comm_rand = min(min_comm_rand,
                        np.abs(U @ Tr_ - Tr_ @ U).max())
verdict("(b) kappa*1_2 commutes with random SU(2); generic T does not",
        max_comm_k < 1e-12 and min_comm_rand > 1e-3,
        f"max |[U, 0.7*1_2]| = {max_comm_k:.1e} over 200 draws; smallest "
        f"|[U, T_random]| seen = {min_comm_rand:.2e} (generically nonzero)")
print("  [note] (b) self-adjointness: Delta D = [[0, T], [T^dag, 0]] is "
      "self-adjoint for EVERY T; the external proof's line 'T^dag = T' is "
      "not the operative step. The intertwiner condition gives T = kappa*1_2,"
      " kappa in C; the phase of kappa is removed by rephasing sector B "
      "(diag(1_2, e^{i phi} 1_2) preserves D_0), leaving ONE real parameter "
      "|kappa|. The external conclusion (one real coupling) stands, its "
      "one-line justification is imprecise.")

# D_int traces and eigenvalues
yA, yB, kap = 1.2, 0.7, 0.5
Dint = np.zeros((4, 4))
Dint[:2, :2] = yA * np.array([[0, 1], [1, 0]])
Dint[2:, 2:] = yB * np.array([[0, 1], [1, 0]])
Dint[:2, 2:] = kap * np.eye(2)
Dint[2:, :2] = kap * np.eye(2)
tr2 = np.trace(Dint @ Dint).real
ev = np.sort(np.linalg.eigvalsh(Dint))
verdict("(b) D_int: Tr(D^2) = 2(yA^2 + yB^2 + 2 kappa^2)",
        abs(tr2 - 2 * (yA**2 + yB**2 + 2 * kap**2)) < 1e-12,
        f"Tr(D^2) = {tr2:.6f}, expected 4.860000")
verdict("(b) D_int eigenvalues at (1.2, 0.7, 0.5) = +-1.509017, +-0.390983",
        np.abs(ev - [-1.509017, -0.390983, 0.390983, 1.509017]).max() < 1e-5,
        f"got {np.round(ev, 6)}")

# ==================================================================
print()
print("== Task 1(c): T3 degenerate case yA = yB = 1, Lambda = 2, gauss ==")
a2_deg = a2_analytic(f_gauss, 1.0, 1.0, 2.0)
eps = 1e-6
a2_deg_num = (S_of_x(eps, 1.0, 1.0, 2.0, f_gauss)
              - S_of_x(0.0, 1.0, 1.0, 2.0, f_gauss)) / eps
verdict("(c) degenerate a2 = -0.292050",
        abs(a2_deg - (-0.292050)) < 1e-5 and abs(a2_deg_num - a2_deg) < 1e-3,
        f"analytic {a2_deg:.6f}, finite-difference {a2_deg_num:.6f}, "
        f"external -0.292050")
ok_split = True
for x in (0.0, 0.01, 0.3, 1.0, 4.0):
    qp, qm = qpm(x, 1.0, 1.0)
    root = math.sqrt(x * (1.0 + x / 4))
    if abs(qp - (1.0 + x / 2 + root)) > 1e-12 or \
       abs(qm - (1.0 + x / 2 - root)) > 1e-12:
        ok_split = False
    ev2 = np.sort(np.linalg.eigvalsh(D_link(1.0, 1.0, math.sqrt(x))) ** 2)
    if np.abs(ev2 - [qm, qm, qp, qp]).max() > 1e-10:
        ok_split = False
verdict("(c) split q_pm(x) = y^2 + x/2 +- sqrt(x (y^2 + x/4)) at y = 1",
        ok_split, "matches q_pm and the squared eigenvalues of D(kappa)")

# ==================================================================
print()
print("== Task 1(d): order-one exploration on C^4 (support patterns) ==")
yA, yB = 1.2, 0.7
D0 = D_link(yA, yB, 0.0)
supp_D0, supp_V = set(), set()
for _ in range(50):
    a = np.diag(rng.normal(size=4) + 1j * rng.normal(size=4))
    cD = D0 @ a - a @ D0
    supp_D0 |= {(i, j) for i in range(4) for j in range(4)
                if abs(cD[i, j]) > 1e-10}
    T = rng.normal(size=(2, 2)) + 1j * rng.normal(size=(2, 2))
    V = np.zeros((4, 4), dtype=complex)
    V[:2, 2:] = T
    V[2:, :2] = T.conj().T
    cV = V @ a - a @ V
    supp_V |= {(i, j) for i in range(4) for j in range(4)
               if abs(cV[i, j]) > 1e-10}
exp_D0 = {(0, 1), (1, 0), (2, 3), (3, 2)}
exp_V = {(0, 2), (0, 3), (1, 2), (1, 3), (2, 0), (2, 1), (3, 0), (3, 1)}
verdict("(d) supp [D0, pi(a)] = intra-block links only",
        supp_D0 == exp_D0, f"got {sorted(supp_D0)}")
verdict("(d) supp [V, pi(a)] = all 8 cross-block entries for generic T",
        supp_V == exp_V, f"got {sorted(supp_V)}")

# the naive double commutator [[D, pi(a)], pi(b)] with diagonal a, b is
# nonzero EVEN FOR D0 ALONE (no link): the naive C^4 expression cannot
# distinguish linked from unlinked, hence is not an order-one filter.
max_dd = 0.0
for _ in range(50):
    a = np.diag(rng.normal(size=4))
    b = np.diag(rng.normal(size=4))
    c0 = D0 @ a - a @ D0
    max_dd = max(max_dd, np.linalg.norm(c0 @ b - b @ c0))
verdict("(d) naive [[D0, pi(a)], pi(b)] is NONZERO for D0 alone",
        max_dd > 0.1,
        f"max norm over 50 real diagonal draws = {max_dd:.3f} (external "
        f"exploration: 7.140 with its own draws) -> the naive C^4 + "
        f"conjugation-J test does not vanish on the unlinked operator, so "
        f"it cannot act as an order-one filter: INCONCLUSIVE line, as "
        f"the external text itself concludes")

# ==================================================================
print()
print("== Task 2: the gamma attempt ==")
print("  F_total[p, s] = F_KMS[p, s] + w * S_Lambda(s),  c0 = 1,")
print("  F_KMS = r * Tr(rho D^2) + Tr(rho D^4) - T * S_vN(p),")
print("  Tr(rho D^2) = (1-p) yA^2 + p yB^2 + s/2,")
print("  Tr(rho D^4) = (1-p) yA^4 + p yB^4 + (s/2)(yA^2+yB^2)")
print("                + (1-p) s yA^2 + p s yB^2 + s^2/2.")

def S_vN(p):
    p = min(max(p, 1e-15), 1 - 1e-15)
    return -((1 - p) * math.log(1 - p) + p * math.log(p)) + math.log(2.0)

def F_KMS(p, s, T, yA, yB, r):
    t2 = (1 - p) * yA**2 + p * yB**2 + 0.5 * s
    t4 = ((1 - p) * yA**4 + p * yB**4 + 0.5 * s * (yA**2 + yB**2)
          + (1 - p) * s * yA**2 + p * s * yB**2 + 0.5 * s**2)
    return r * t2 + t4 - T * S_vN(p)

def joint_min(F, starts_p=(0.05, 0.3, 0.5, 0.7, 0.95), starts_s=(0.0, 0.1, 0.5)):
    best = None
    for p0 in starts_p:
        for s0 in starts_s:
            res = minimize(lambda x: F(x[0], x[1]), [p0, s0],
                           bounds=[(1e-9, 1 - 1e-9), (0.0, 50.0)],
                           method="L-BFGS-B")
            if best is None or res.fun < best.fun:
                best = res
    return best.x[0], best.x[1], best.fun

yA, yB, r_fire, L_S = 1.5, 0.4, -5.0, 1.0
mu0 = 1.5 * yA**2 + 0.5 * yB**2 + r_fire / 2.0
Dy = yA**2 - yB**2
print(f"  [A] firing regime yA={yA}, yB={yB}, r={r_fire}: mu0={mu0:.3f}, "
      f"Delta_y={Dy:.2f}, p_c={mu0 / Dy:.3f} < 1/2; S_Lambda at Lambda={L_S}, "
      f"gauss; a2 there = {a2_analytic(f_gauss, yA, yB, L_S):+.5f}")
print("  [A] joint minima (p*, s*) vs T and w:")
tableA = {}
for Tv in (0.05, 1.0, 5.0, 20.0, 60.0):
    row = []
    for w in (0.0, 0.5, 1.0, 2.0, 5.0):
        F = lambda p, s: F_KMS(p, s, Tv, yA, yB, r_fire) \
            + w * S_of_x(s, yA, yB, L_S, f_gauss)
        p_, s_, _ = joint_min(F)
        tableA[(Tv, w)] = (p_, s_)
        row.append(f"w={w}: ({p_:.3f}, {s_:.4f})")
    print(f"    T={Tv:6.2f}: " + "  ".join(row))
verdict("(A) baseline w=0 reproduces the verified firing example",
        tableA[(0.05, 0.0)][1] < 1e-4 and abs(tableA[(60.0, 0.0)][1] - 0.044) < 0.01
        and abs(tableA[(60.0, 0.0)][0] - 0.478) < 0.01,
        f"T=0.05: s*={tableA[(0.05, 0.0)][1]:.2e}; T=60: p*={tableA[(60.0, 0.0)][0]:.3f}, "
        f"s*={tableA[(60.0, 0.0)][1]:.4f} (v1 note: 0, 0.478, 0.044)")
s_w0 = tableA[(60.0, 0.0)][1]
s_w5 = tableA[(60.0, 5.0)][1]
verdict("(A) s* is finite for every w (the s^2/2 term coerces), "
        "but s* MOVES with w",
        all(v[1] < 50.0 for v in tableA.values()) and abs(s_w5 - s_w0) > 0.005,
        f"at T=60: s*(w=0)={s_w0:.4f} vs s*(w=5)={s_w5:.4f}: the selected "
        f"scale is a function of the free weight w")

print("  [A] control regime r = -4.2 (p_c = "
      f"{(1.5 * yA**2 + 0.5 * yB**2 - 2.1) / Dy:.3f} > 1/2): pure KMS can "
      "never fire thermally; does w create activation?")
r_ctl = -4.2
for w in (0.0, 1.0, 2.0, 5.0, 10.0):
    F = lambda p, s: F_KMS(p, s, 60.0, yA, yB, r_ctl) \
        + w * S_of_x(s, yA, yB, L_S, f_gauss)
    p_, s_, _ = joint_min(F)
    print(f"    w={w:5.1f}: T=60 joint min (p*, s*) = ({p_:.3f}, {s_:.4f})")
    if w == 0.0:
        s_ctl0 = s_
    if w == 10.0:
        s_ctl10 = s_
verdict("(A) in the control regime w is LOAD-BEARING: large w switches "
        "activation on where the KMS law alone forbids it",
        s_ctl0 < 1e-4 and s_ctl10 > 0.01,
        f"s*(w=0)={s_ctl0:.2e} vs s*(w=10)={s_ctl10:.4f} at T=60: whether "
        f"the model activates at all depends on the free weight")

print()
print("  [B] Attempt B: exact state-weighted spectral action,")
print("      F_B[p, s] = Tr(rho(p) f(D(s)^2/Lambda^2)) - T * S_vN(p),")
print("      no moment truncation, no added weight: the only "
      "coefficient is T (the state temperature, as in Theorem 4).")

def Tr_rho_f(p, s, yA, yB, L, f):
    D = D_link(yA, yB, math.sqrt(max(s, 0.0)))
    ev, V = np.linalg.eigh(D)
    fv = np.array([f(abs(lam) / L) for lam in ev])
    M = (V * fv) @ V.T
    rho_diag = np.array([(1 - p) / 2, (1 - p) / 2, p / 2, p / 2])
    return float(np.sum(rho_diag * np.diag(M)))

def F_B(p, s, T, yA, yB, L, f):
    return Tr_rho_f(p, s, yA, yB, L, f) - T * S_vN(p)

print("  [B] joint minima (p*, s*) [s capped at 400; 'inf' = boundary]:")
any_interior_B = False
for (yAv, yBv) in ((1.5, 0.4), (1.2, 0.7)):
    for L in (1.0, 2.0):
        for Tv in (0.02, 0.05, 0.1, 0.2, 0.5, 1.0):
            best = None
            for p0 in (0.1, 0.5, 0.9):
                for s0 in (0.0, 0.3, 2.0):
                    res = minimize(
                        lambda x: F_B(x[0], x[1], Tv, yAv, yBv, L, f_gauss),
                        [p0, s0], bounds=[(1e-9, 1 - 1e-9), (0.0, 400.0)],
                        method="L-BFGS-B")
                    if best is None or res.fun < best.fun:
                        best = res
            p_, s_ = best.x
            cls = ("boundary s->inf" if s_ > 399.0 else
                   ("interior" if s_ > 1e-6 else "s*=0"))
            if cls == "interior":
                any_interior_B = True
            print(f"    yA={yAv} yB={yBv} L={L} T={Tv:4.2f}: "
                  f"p*={p_:.3f}, s*={s_:.4f} [{cls}]")
verdict("(B) exact state-weighted action: report (see note) -- interior "
        "finite s*>0 selected somewhere on the grid",
        any_interior_B,
        "True iff at least one grid point has a genuine interior minimum; "
        "the full table is printed above either way")

print("  [B] characterisation of the Lambda=2 interior minima "
      "(cap-robustness and depths), and of the one Lambda=1 point:")
def joint_min_B(T, yA, yB, L, cap):
    best = None
    for p0 in (0.1, 0.5, 0.9):
        for s0 in (0.0, 0.3, 2.0, 20.0):
            res = minimize(lambda x: F_B(x[0], x[1], T, yA, yB, L, f_gauss),
                           [p0, s0], bounds=[(1e-9, 1 - 1e-9), (0.0, cap)],
                           method="L-BFGS-B")
            if best is None or res.fun < best.fun:
                best = res
    return best

ok_Bchar = True
for (yAv, yBv, Tv) in ((1.5, 0.4, 0.2), (1.2, 0.7, 0.05)):
    b400 = joint_min_B(Tv, yAv, yBv, 2.0, 400.0)
    b5000 = joint_min_B(Tv, yAv, yBv, 2.0, 5000.0)
    p_, s_ = b5000.x
    d0 = F_B(p_, 0.0, Tv, yAv, yBv, 2.0, f_gauss) - b5000.fun
    dasy = F_B(p_, 5000.0, Tv, yAv, yBv, 2.0, f_gauss) - b5000.fun
    stable = abs(b5000.x[1] - b400.x[1]) / b5000.x[1] < 0.02
    ok_Bchar = ok_Bchar and stable and d0 > 0.1 and dasy > 0.005
    print(f"    yA={yAv} yB={yBv} L=2 T={Tv}: s*(cap 400)={b400.x[1]:.3f}, "
          f"s*(cap 5000)={s_:.3f}, kappa*/Lambda={math.sqrt(s_) / 2:.2f}, "
          f"depth vs s=0: {d0:+.4f}, vs s->inf asymptote: {dasy:+.4f}")
b1 = joint_min_B(1.0, 1.2, 0.7, 1.0, 400.0)
d1 = F_B(b1.x[0], 0.0, 1.0, 1.2, 0.7, 1.0, f_gauss) - b1.fun
ok_Bchar = ok_Bchar and d1 < 0.005
print(f"    yA=1.2 yB=0.7 L=1 T=1.0: s*={b1.x[1]:.3f}, depth vs s=0: "
      f"{d1:+.5f} (negligible)")
verdict("(B) Lambda=2 minima are genuine, cap-independent interior minima "
        "at a SUPRA-cutoff scale (kappa*/Lambda ~ 2.2, depth vs asymptote "
        "~0.011); the single Lambda=1 interior point is negligibly shallow",
        ok_Bchar)

print()
print("ALL CHECKS PASSED" if ok_all else "SOME CHECKS FAILED -- see above")
raise SystemExit(0 if ok_all else 1)
