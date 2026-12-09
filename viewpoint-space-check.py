#!/usr/bin/env python3
"""
viewpoint-space-check.py — verification for viewpoint-space-note.md

Model: A = M2(C) + M2(C), H = C^4, D(k) = [[yA s1, k I],[k I, yB s1]].
Spectral distance between pure states computed by a cutting-plane SDP
(primal form of the dual formula of D'Andrea–Martinetti, ref [8] of Note I):
  d = 1 / min { ||[D,a]|| : a hermitian, L(a) = 1 },
where the norm constraint is enforced by Kelley cuts from eigenvectors.
The LP relaxation also yields a rigorous upper bracket (reported in tests).

Checks:
  1. Commutant element (s1,s1) has exactly zero commutator -> cross/intra
     distances are infinite between different leaves n1 != m1.
  2. k = 0: element (I,0) has zero commutator, L = 1 -> cross distance infinite.
  3. Intra-sector Phi-hat: dominant sector = 2y (exact); non-dominant sector:
     balanced regime and boundary regime closed forms vs SDP.
  4. Intra-sector distance is chordal within a leaf (linear in |n-n'|).
  5. Cross-sector identical states: d = 1/k exactly (SDP vs formula).
  6. Cross-sector general matched pairs: SDP vs max(1/k, Psi_family).
  7. Equal scales yA = yB: d_cross = max(1/k, |n-m|/(2y)).
  8. Minimum cross distance = 1/k (random matched pairs all >= 1/k).
  9. Family norm formula (characteristic polynomial) vs direct norm.
 10. Limits of Psi (antipodal equatorial): k->0 gives (yA+yB)/(2 yA yB);
     k->infty gives 1/max(yA,yB).
 11. Bracketing (observed): antipodal cross distance lies between the two
     sectors' antipodal intra-sector distances.
Prints ALL CHECKS PASSED if every check succeeds.
"""
import numpy as np
from scipy.optimize import linprog, differential_evolution

S1 = np.array([[0, 1], [1, 0]], dtype=complex)
S2 = np.array([[0, -1j], [1j, 0]], dtype=complex)
S3 = np.array([[1, 0], [0, -1]], dtype=complex)
PAULI = [S1, S2, S3]
I2 = np.eye(2, dtype=complex)

FAILURES = []

def check(name, cond, detail=""):
    status = "ok" if cond else "FAIL"
    print(f"  [{status}] {name} {detail}")
    if not cond:
        FAILURES.append(name)

def build_D(yA, yB, k):
    D = np.zeros((4, 4), dtype=complex)
    D[:2, :2] = yA * S1
    D[2:, 2:] = yB * S1
    D[:2, 2:] = k * I2
    D[2:, :2] = k * I2
    return D

def comm(v, D):
    """v = (w, x1,x2,x3, y1,y2,y3): a = (x.Pauli, w I + y.Pauli). Returns [D,a]."""
    w = v[0]; x = v[1:4]; y = v[4:7]
    alpha = sum(x[i] * PAULI[i] for i in range(3))
    beta = w * I2 + sum(y[i] * PAULI[i] for i in range(3))
    a = np.zeros((4, 4), dtype=complex)
    a[:2, :2] = alpha; a[2:, 2:] = beta
    return D @ a - a @ D

def dist_sdp(cvec, D, iters=300, tol=1e-12):
    """Spectral distance for the linear functional L(a) = cvec . v(a).
    Returns (lo, hi) bracket: lo = 1/||C(a_LP)|| <= d <= 1/tau_LP = hi."""
    c = np.asarray(cvec, float)
    B = [comm(e, D) for e in np.eye(7)]
    iB = [1j * b for b in B]
    def cutvec(u):
        return np.array([np.real(u.conj() @ (iB[j] @ u)) for j in range(7)])
    rng = np.random.default_rng(1)
    U = [np.eye(4)[i].astype(complex) for i in range(4)]
    for _ in range(12):
        u = rng.normal(size=4) + 1j * rng.normal(size=4)
        U.append(u / np.linalg.norm(u))
    cuts = [cutvec(u) for u in U]
    a_sol = None; tau_lp = None
    for _ in range(iters):
        G = np.array(cuts); nc = G.shape[0]
        A_ub = np.zeros((2 * nc, 8)); b_ub = np.zeros(2 * nc)
        A_ub[:nc, :7] = G;  A_ub[:nc, 7] = -1.0
        A_ub[nc:, :7] = -G; A_ub[nc:, 7] = -1.0
        A_eq = np.zeros((1, 8)); A_eq[0, :7] = c
        res = linprog(np.array([0, 0, 0, 0, 0, 0, 0, 1.0]),
                      A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=np.array([1.0]),
                      bounds=[(None, None)] * 7 + [(0, None)], method='highs')
        a_sol = res.x[:7]; tau_lp = res.x[7]
        M = sum(a_sol[j] * iB[j] for j in range(7))
        ev, evec = np.linalg.eigh(M)
        if np.max(np.abs(ev)) - tau_lp < tol:
            break
        cuts.append(cutvec(evec[:, np.argmax(np.abs(ev))]))
    M = sum(a_sol[j] * iB[j] for j in range(7))
    tau_true = np.max(np.abs(np.linalg.eigvalsh(M)))
    return 1.0 / tau_true, 1.0 / tau_lp

def c_cross(n, m):
    c = np.zeros(7); c[0] = -1.0
    c[1:4] = np.asarray(n, float); c[4:7] = -np.asarray(m, float)
    return c

def c_intra_A(dv):
    c = np.zeros(7); c[1:4] = np.asarray(dv, float); return c

def c_intra_B(dv):
    c = np.zeros(7); c[4:7] = np.asarray(dv, float); return c

def pair_from(n1, delta):
    """Unit vectors n, m with n1 = m1 and n.m = delta (feasible range)."""
    rp = np.sqrt(1 - n1 * n1)
    n = np.array([n1, 0.0, rp])
    c = (delta - n1 * n1) / rp
    s_ = np.sqrt(max(0.0, rp * rp - c * c))
    m = np.array([n1, s_, c])
    return n, m

# ---- closed forms -------------------------------------------------------
def phi_hat(y_own, y_other, k, regime):
    if regime == 'own':
        return 2 * y_own
    if regime == 'bal':
        return np.sqrt(4 * y_own**2 + k**2 * (1 - y_own / y_other)**2)
    if regime == 'bnd':
        return 2 * y_other * (k**2 - y_own * y_other) / (k**2 + y_other**2)
    raise ValueError(regime)

def fam_norm(yA, yB, k, mu, s1v, w):
    """||[D,a]|| on the cross-sector extremal family (t = |x_perp| = 1),
    from the biquadratic characteristic polynomial
    lam^4 - B lam^2 + (pq + k^2 T)^2 = 0."""
    p = 2 * yA; q = 2 * yB * mu; u = mu - 1.0
    s_sq = s1v**2 + u**2
    Bq = p * p + q * q + 2 * k * k * (w * w + s_sq)
    T = s_sq - w * w
    Z = p * q + k * k * T
    lam2 = (Bq + np.sqrt(max(Bq * Bq - 4 * Z * Z, 0.0))) / 2
    return np.sqrt(lam2)

def psi_family(yA, yB, k, n1, delta, seeds=3):
    h = np.sqrt(max(0.0, (1 - delta) / 2))
    g = np.sqrt(max(0.0, (1 + delta) / 2 - n1 * n1))
    def neg(z):
        mu, s1v, w = z
        L = -w - n1 * s1v + np.sqrt(h * h * (mu + 1)**2 + g * g * (mu - 1)**2)
        return -L / fam_norm(yA, yB, k, mu, s1v, w)
    best = np.inf
    for seed in range(seeds):
        r = differential_evolution(neg, [(-2, 5), (-3, 3), (-3, 3)],
                                   seed=seed, tol=1e-12, polish=True)
        best = min(best, r.fun)
    return -best

# =========================================================================
print("1. Commutant / leaf infinitude")
D = build_D(1.3, 0.9, 0.7)
v = np.array([0.0, 1.0, 0, 0, 1.0, 0, 0])  # a = (sigma1, sigma1)
nrm = np.linalg.norm(comm(v, D), 2)
check("||[D,(s1,s1)]|| = 0 exactly", nrm < 1e-14, f"(norm={nrm:.2e})")
# L(t*(s1,s1)) = t*(n1-m1), norm 0 -> d = infinity for n1 != m1 (explicit family)
print("     -> for n1 != m1, L = t*(n1-m1) is unbounded at zero Lipschitz cost: d = +inf")

print("2. kappa = 0 cross infinitude")
D0 = build_D(1.3, 0.9, 0.0)
# a = (I, 0): v has alpha = 0, beta = 0 is wrong encoding; build directly:
aI = np.zeros((4, 4), dtype=complex); aI[:2, :2] = I2
nrm0 = np.linalg.norm(D0 @ aI - aI @ D0, 2)
check("||[D(0),(I,0)]|| = 0, L = 1", nrm0 < 1e-14, f"(norm={nrm0:.2e})")

print("3. Intra-sector Phi-hat vs SDP")
for (yA, yB, k, regime, sector) in [
        (1.2, 0.7, 0.5, 'own', 'A'), (1.2, 0.7, 3.0, 'own', 'A'),
        (0.7, 1.2, 0.5, 'own', 'B'), (0.7, 1.2, 2.49, 'own', 'B'),
        (0.7, 1.2, 0.5, 'bal', 'A'), (0.7, 1.2, 2.0, 'bal', 'A'),
        (0.7, 1.2, 5.0, 'bnd', 'A'), (0.7, 1.2, 8.0, 'bnd', 'A')]:
    D = build_D(yA, yB, k)
    cf = c_intra_A((0, 1, 0)) if sector == 'A' else c_intra_B((0, 1, 0))
    lo, hi = dist_sdp(cf, D)
    y_own, y_other = (yA, yB) if sector == 'A' else (yB, yA)
    phi = phi_hat(y_own, y_other, k, regime)
    check(f"sector {sector} ({yA},{yB},k={k},{regime})",
          abs(lo - 1.0 / phi) < 2e-5 and abs(hi - lo) < 1e-4,
          f"(SDP={lo:.7f}, formula={1.0/phi:.7f})")

print("4. Intra-sector chordality within a leaf")
D = build_D(0.7, 1.2, 2.49)
lo1, _ = dist_sdp(c_intra_A((0, 1, 0)), D)
lo2, _ = dist_sdp(c_intra_A((0, 1, 1)), D)
check("d(chord sqrt2)/d(chord 1) = sqrt2",
      abs(lo2 / lo1 - np.sqrt(2)) < 1e-4, f"(ratio={lo2/lo1:.7f})")

print("5. Cross-sector identical states: d = 1/k")
for (yA, yB, k, n1) in [(1.2, 0.7, 0.5, 0.0), (0.7, 1.2, 2.49, 0.6),
                        (2.0, 0.5, 1.3, -0.28), (0.9, 1.7, 0.8, 0.0)]:
    n, m = pair_from(n1, 1.0)
    lo, hi = dist_sdp(c_cross(n, m), build_D(yA, yB, k))
    check(f"({yA},{yB},k={k},n1={n1})", abs(lo - 1.0 / k) < 2e-5,
          f"(SDP={lo:.7f}, 1/k={1.0/k:.7f})")

print("6. Cross-sector general matched pairs: SDP vs max(1/k, Psi)")
special = None
n2 = np.array([-0.195, -0.812, -0.551]); n2 = n2 / np.linalg.norm(n2)
m2 = np.array([n2[0], 0.212, 0.958])
m2[1:] = m2[1:] / np.linalg.norm(m2[1:]) * np.sqrt(1 - n2[0]**2)
special = (1.308, 1.396, 2.49, n2, m2)
cases = [(0.7, 1.2, 2.49, 0.0, 0.0), (0.7, 1.2, 3.0, 0.3, -0.2),
         (0.7, 1.2, 2.49, 0.0, -1.0), (1.3, 1.4, 2.49, 0.0, -1.0),
         (0.7, 1.2, 2.49, 0.6, -0.28), (2.0, 0.5, 1.7, 0.2, 0.1),
         (1.0, 1.0, 2.0, 0.0, -0.5)]
for (yA, yB, k, n1, delta) in cases:
    n, m = pair_from(n1, delta)
    lo, hi = dist_sdp(c_cross(n, m), build_D(yA, yB, k))
    pred = max(1.0 / k, psi_family(yA, yB, k, n1, delta))
    check(f"({yA},{yB},k={k},n1={n1},delta={delta})",
          abs(lo - pred) < 5e-4, f"(SDP={lo:.7f}, formula={pred:.7f})")
yA, yB, k, n, m = special
lo, hi = dist_sdp(c_cross(n, m), build_D(yA, yB, k))
pred = max(1.0 / k, psi_family(yA, yB, k, float(n[0]), float(n @ m)))
check(f"generic pair ({yA},{yB},k={k})", abs(lo - pred) < 5e-4,
      f"(SDP={lo:.7f}, formula={pred:.7f})")

print("7. Equal scales: d_cross = max(1/k, |n-m|/(2y))")
for (k, tdeg) in [(2.0, 90), (2.0, 180), (4.0, 30)]:
    t = np.radians(tdeg)
    n = np.array([0, 0, 1.0]); m = np.array([0, np.sin(t), np.cos(t)])
    lo, hi = dist_sdp(c_cross(n, m), build_D(1.0, 1.0, k))
    pred = max(1.0 / k, np.linalg.norm(n - m) / 2.0)
    check(f"k={k}, angle={tdeg}", abs(lo - pred) < 2e-5,
          f"(SDP={lo:.7f}, formula={pred:.7f})")

print("8. Minimum cross distance = 1/k")
rng = np.random.default_rng(7)
ok = True
for trial in range(3):
    yA, yB, k = rng.uniform(0.4, 2.2, 3)
    n1 = rng.uniform(-0.8, 0.8)
    delta = rng.uniform(2 * n1 * n1 - 1, 1.0)
    n, m = pair_from(n1, delta)
    lo, hi = dist_sdp(c_cross(n, m), build_D(yA, yB, k))
    ok = ok and (lo >= 1.0 / k - 1e-6)
    print(f"     trial{trial}: d={lo:.6f} >= 1/k={1.0/k:.6f}")
check("all random matched pairs have d >= 1/k", ok)

print("9. Family norm formula vs direct norm")
rng = np.random.default_rng(3)
ok = True
for trial in range(5):
    yA, yB, k = rng.uniform(0.3, 2.5, 3)
    mu = rng.uniform(-1.5, 3.5); s1v = rng.uniform(-2, 2); w = rng.uniform(-2, 2)
    nf = fam_norm(yA, yB, k, mu, s1v, w)
    x = np.array([0, 0, 1.0]); y = np.array([s1v, 0, mu])
    nc_ = np.linalg.norm(comm(np.concatenate([[w], x, y]), build_D(yA, yB, k)), 2)
    ok = ok and abs(nf - nc_) < 1e-9
check("characteristic-polynomial norm = direct norm (5 random)", ok)

print("10. Psi limits (antipodal equatorial, yA=0.7, yB=1.2)")
# Balanced branch (s1 = w = 0) at small k: formal k->0 value (yA+yB)/(2 yA yB).
# (The full Psi is dominated by the 1/k branch as k->0; see note S3.4.)
def psi_bal(yA, yB, k, n1, delta):
    h = np.sqrt(max(0.0, (1 - delta) / 2))
    g = np.sqrt(max(0.0, (1 + delta) / 2 - n1 * n1))
    def neg(z):
        mu = z[0]
        L = np.sqrt(h * h * (mu + 1)**2 + g * g * (mu - 1)**2)
        return -L / fam_norm(yA, yB, k, mu, 0.0, 0.0)
    r = differential_evolution(neg, [(-2, 5)], seed=0, tol=1e-12, polish=True)
    return -r.fun
psi0 = psi_bal(0.7, 1.2, 0.02, 0.0, -1.0)
lim0 = (0.7 + 1.2) / (2 * 0.7 * 1.2)
check("balanced branch (k->0) = (yA+yB)/(2 yA yB)", abs(psi0 - lim0) < 3e-2,
      f"(Psi_bal(0.02)={psi0:.6f}, limit={lim0:.6f})")
lo, hi = dist_sdp(c_cross((0, 0, 1), (0, 0, -1)), build_D(0.7, 1.2, 50.0))
check("Psi(k->inf) = 1/max(yA,yB)", abs(lo - 1 / 1.2) < 1e-3,
      f"(SDP(k=50)={lo:.6f}, limit={1/1.2:.6f})")

print("11. Bracketing of the antipodal cross distance")
D = build_D(0.7, 1.2, 2.49)
dA, _ = dist_sdp(c_intra_A((0, 0, 2)), D)
dB, _ = dist_sdp(c_intra_B((0, 0, 2)), D)
dX, _ = dist_sdp(c_cross((0, 0, 1), (0, 0, -1)), D)
check("d_B <= d_cross <= d_A (antipodal equatorial)",
      dB - 1e-6 <= dX <= dA + 1e-6,
      f"(d_B={dB:.6f}, d_cross={dX:.6f}, d_A={dA:.6f})")

print()
if FAILURES:
    print("FAILED CHECKS:", FAILURES)
    raise SystemExit(1)
print("ALL CHECKS PASSED")
