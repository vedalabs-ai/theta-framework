#!/usr/bin/env python3
"""
Verification of the uploaded external work (~/workspace/user/files/:
Turning_it_into_theory.txt, additional_work.txt) — Part 0 of the
spectral-emergence package. numpy + scipy + sympy, no network.

Claims tested:
 (a) Exact state-weighted traces Tr(rho D^2), Tr(rho D^4) for the 4x4
     D(kappa) with a SINGLE mixing entry at (0,2) [the uploaded matrix],
     rho = diag((1-p)/2, (1-p)/2, p/2, p/2). Also tests the FIRST
     uploaded script's different "exact" Tr(rho D^4) formula.
 (b) The variational threshold law s_*(p) = max(0, Delta_y p - mu_0)
     from F = c2 L^2 Tr(rho D^2) + c0 Tr(rho D^4) - T S_vN, and the
     two "obstruction" inequalities as stated in the upload, PLUS the
     corrected sign of the second one.
 (c) Inner-fluctuation obstruction for A = C^4 (diagonal): support of
     [D0, pi(a)] and of fluctuation sums (incl. the J-conjugate copy).
 (d) Spectral-distance claims on the 4-point geometry (kappa = 0 and
     kappa != 0), by direct numerical optimisation of the Connes
     distance formula.
 (e) The Higgs-number scheme discrepancy (164.27 uploaded vs 162.18
     ours) and the uploaded scheme's lambda(Lambda) needed for
     m_H = 125.25 GeV. (Record-keeping only; not a target.)

A claim FAILing here is a RESULT, not a script error: the script
prints the verdict per claim and exits 0 if it ran to completion.
"""
import math
import numpy as np
from scipy.optimize import minimize, root_scalar
import sympy as sp

rng = np.random.default_rng(20261208)
results = {}

def verdict(tag, ok, detail=""):
    results[tag] = ok
    print(f"  [{'PASS' if ok else 'FAIL'}] {tag}  {detail}")

# ============================================================ (a)
print("== (a) State-weighted traces, D(kappa) with link at (0,2) ==")

def D_link02(yA, yB, kap):
    D = np.zeros((4, 4))
    D[0, 1] = D[1, 0] = yA
    D[2, 3] = D[3, 2] = yB
    D[0, 2] = D[2, 0] = kap
    return D

def rho_p(p):
    return np.diag([(1 - p) / 2, (1 - p) / 2, p / 2, p / 2])

worst2 = worst4 = 0.0
for _ in range(200):
    yA, yB, kap, p = rng.uniform(0.2, 2.5, 4)
    p = rng.uniform(0.0, 1.0)
    D = D_link02(yA, yB, kap)
    s = kap ** 2
    r = rho_p(p)
    t2 = np.trace(r @ D @ D)
    t4 = np.trace(r @ D @ D @ D @ D)
    f2 = (1 - p) * yA**2 + p * yB**2 + 0.5 * s
    f4 = ((1 - p) * yA**4 + p * yB**4 + 0.5 * s * (yA**2 + yB**2)
          + (1 - p) * s * yA**2 + p * s * yB**2 + 0.5 * s**2)
    worst2 = max(worst2, abs(t2 - f2))
    worst4 = max(worst4, abs(t4 - f4))
verdict("(a) Tr(rho D^2) formula (200 random draws)",
        worst2 < 1e-10, f"max err {worst2:.2e}")
verdict("(a) Tr(rho D^4) formula incl. cross-term -(yA^2-yB^2) p s",
        worst4 < 1e-9, f"max err {worst4:.2e}")

# the FIRST uploaded script's "exact" Tr(rho D^4) at its own test point
yA, yB, kap, p = 1.2, 0.7, 0.5, 0.3
D = D_link02(yA, yB, kap); s = kap ** 2
actual = np.trace(rho_p(p) @ D @ D @ D @ D)
first_script = (1 - p) * yA**4 + p * yB**4 + 0.5 * s * (yA**2 + yB**2) + 0.5 * s**2
verdict("(a) FIRST uploaded script's Tr(rho D^4) formula is wrong",
        abs(actual - first_script) > 0.1,
        f"actual {actual:.4f} vs first-script formula {first_script:.4f}")

# cross-term isolated: the coefficient of s in Tr(rho D^4) is affine in p
# with slope yB^2 - yA^2 = -Delta_y (the bilinear coupling -Delta_y * p * s).
yA, yB = 1.5, 0.4
def s_coeff(pp, h=0.01):
    Dh = D_link02(yA, yB, math.sqrt(h))
    D0v = D_link02(yA, yB, 0.0)
    t_h = np.trace(rho_p(pp) @ Dh @ Dh @ Dh @ Dh)
    t_0 = np.trace(rho_p(pp) @ D0v @ D0v @ D0v @ D0v)
    return (t_h - t_0) / h - h / 2        # subtract the s^2/2 contribution
slope = (s_coeff(0.8) - s_coeff(0.2)) / 0.6
verdict("(a) cross-term: d/dp [s-coefficient of Tr(rho D^4)] = -(yA^2-yB^2)",
        abs(slope - (yB**2 - yA**2)) < 1e-6,
        f"numeric slope {slope:.6f}, predicted {yB**2 - yA**2:.6f}")

# ============================================================ (b)
print()
print("== (b) Variational threshold law and the obstruction claim ==")
ps_, ss_, yA_, yB_, c2_, c0_ = sp.symbols('p s yA yB c2 c0', real=True)
tr2 = (1 - ps_) * yA_**2 + ps_ * yB_**2 + ss_ / 2
tr4 = ((1 - ps_) * yA_**4 + ps_ * yB_**4 + ss_ * (yA_**2 + yB_**2) / 2
       + (1 - ps_) * ss_ * yA_**2 + ps_ * ss_ * yB_**2 + ss_**2 / 2)
F_s = c2_ * tr2 + c0_ * tr4          # entropy term is s-independent
dFds = sp.expand(sp.diff(F_s, ss_))
s_star = sp.solve(sp.Eq(dFds, 0), ss_)[0]
Delta = yA_**2 - yB_**2
mu0 = sp.Rational(3, 2) * yA_**2 + sp.Rational(1, 2) * yB_**2 + c2_ / (2 * c0_)
verdict("(b) symbolic s_*(p) = Delta_y p - mu_0",
        sp.simplify(s_star - (Delta * ps_ - mu0)) == 0,
        f"s_* = {s_star}")

# numeric: for fixed p, F(s) minimised at max(0, Delta p - mu0) (c0 > 0)
def F_of_s(sv, pv, yAv, yBv, c2v, c0v=1.0):
    t2 = (1 - pv) * yAv**2 + pv * yBv**2 + 0.5 * sv
    t4 = ((1 - pv) * yAv**4 + pv * yBv**4 + 0.5 * sv * (yAv**2 + yBv**2)
          + (1 - pv) * sv * yAv**2 + pv * sv * yBv**2 + 0.5 * sv**2)
    return c2v * t2 + c0v * t4

ok_num = True
for _ in range(60):
    yAv, yBv = rng.uniform(0.3, 2.0, 2)
    if yAv < yBv:
        yAv, yBv = yBv, yAv          # Delta_y > 0 regime
    c2v = rng.uniform(-12.0, 2.0)
    pv = rng.uniform(0.0, 1.0)
    muv = 1.5 * yAv**2 + 0.5 * yBv**2 + c2v / 2.0
    pred = max(0.0, (yAv**2 - yBv**2) * pv - muv)
    res = minimize(lambda sv: F_of_s(sv[0], pv, yAv, yBv, c2v),
                   [0.3], bounds=[(0.0, 50.0)], method='L-BFGS-B')
    if abs(res.x[0] - pred) > 1e-4:
        ok_num = False
verdict("(b) numeric minimisation over s>=0 matches max(0, Delta p - mu0)",
        ok_num, "(60 random draws, c0=1>0)")

# The two inequalities.  r := c2 L^2 / c0, c0 = 1.  E_A, E_B are the
# s=0 sector energies: F(p,0) = (1-p) E_A + p E_B - T S(p).
def energies(yAv, yBv, rv):
    return rv * yAv**2 + yAv**4, rv * yBv**2 + yBv**4   # c0 = 1

def pc_val(yAv, yBv, rv):
    muv = 1.5 * yAv**2 + 0.5 * yBv**2 + rv / 2.0
    return muv / (yAv**2 - yBv**2)

test_pts = [(1.5, 0.4, r) for r in np.linspace(-8, 2, 41)] + \
           [(2.0, 0.9, r) for r in np.linspace(-10, 2, 41)] + \
           [(1.1, 1.0, r) for r in np.linspace(-8, 2, 41)]
ok_pc = ok_EB_stated = ok_EB_corrected = True
for (yAv, yBv, rv) in test_pts:
    S = yAv**2 + yBv**2
    EA, EB = energies(yAv, yBv, rv)
    if (pc_val(yAv, yBv, rv) < 1) != (rv < -(yAv**2 + 3 * yBv**2)):
        ok_pc = False
    if (EB > EA) != (rv > -S):        # as STATED in the upload/task
        ok_EB_stated = False
    if (EB > EA) != (rv < -S):        # corrected sign
        ok_EB_corrected = False
verdict("(b) p_c < 1  <=>  r < -(yA^2 + 3 yB^2)", ok_pc)
verdict("(b) upload's 'E_B > E_A <=> r > -(yA^2+yB^2)'", ok_EB_stated,
        "<-- as stated; expected to FAIL (sign error)")
verdict("(b) corrected 'E_B > E_A <=> r < -(yA^2+yB^2)'", ok_EB_corrected)

# Explicit counterexample to the claimed incompatibility: dormant
# ground state (E_A < E_B, so p -> 0 as T -> 0) AND p_c < 1 at once.
yAv, yBv, rv = 1.5, 0.4, -3.775
EA, EB = energies(yAv, yBv, rv)
verdict("(b) claimed incompatibility is FALSE (counterexample)",
        (EA < EB) and (pc_val(yAv, yBv, rv) < 1),
        f"E_A={EA:.3f} < E_B={EB:.3f} (dormant) and p_c={pc_val(yAv, yBv, rv):.3f} < 1")

# Corrected reachability: from p=0, heating raises p only toward 1/2
# (at s=0), so thermal activation needs p_c < 1/2 <=> r < -2(yA^2+yB^2).
ok_reach = True
for (yAv, yBv, rv) in test_pts:
    if (pc_val(yAv, yBv, rv) < 0.5) != (rv < -2 * (yAv**2 + yBv**2)):
        ok_reach = False
verdict("(b) corrected thermal-reachability: p_c < 1/2 <=> r < -2(yA^2+yB^2)",
        ok_reach)

# And when p_c < 1/2, joint minimisation at high T really gives s_* > 0:
def F_joint(x, Tv, yAv, yBv, c2v, c0v=1.0):
    pv, sv = x
    t2 = (1 - pv) * yAv**2 + pv * yBv**2 + 0.5 * sv
    t4 = ((1 - pv) * yAv**4 + pv * yBv**4 + 0.5 * sv * (yAv**2 + yBv**2)
          + (1 - pv) * sv * yAv**2 + pv * sv * yBv**2 + 0.5 * sv**2)
    SvN = -((1 - pv) * math.log(max(1 - pv, 1e-15))
            + pv * math.log(max(pv, 1e-15))) + math.log(2.0)
    return c2v * t2 + c0v * t4 - Tv * SvN

yAv, yBv, rv = 1.5, 0.4, -5.0     # p_c = 0.457 < 1/2, dormant ground state
best = None
for p0 in np.linspace(0.05, 0.95, 10):
    res = minimize(F_joint, [p0, 0.2], args=(60.0, yAv, yBv, rv),
                   bounds=[(1e-6, 1 - 1e-6), (0.0, 20.0)])
    if best is None or res.fun < best.fun:
        best = res
verdict("(b) with p_c<1/2, high-T joint minimum has s_*>0 (activation reachable)",
        best.x[1] > 1e-3, f"p_*={best.x[0]:.3f}, s_*={best.x[1]:.3f} at T=60")
res0 = minimize(F_joint, [0.3, 0.0], args=(0.05, yAv, yBv, rv),
                bounds=[(1e-6, 1 - 1e-6), (0.0, 20.0)])
verdict("(b) same parameters at low T stay dormant (s_*=0)",
        res0.x[1] < 1e-6, f"p_*={res0.x[0]:.4f}, s_*={res0.x[1]:.2e} at T=0.05")

# ============================================================ (c)
print()
print("== (c) Inner-fluctuation obstruction for A = C^4 ==")
def D0_mat(yA, yB):
    D = np.zeros((4, 4))
    D[0, 1] = D[1, 0] = yA
    D[2, 3] = D[3, 2] = yB
    return D

yA, yB = 1.3, 0.6
D0 = D0_mat(yA, yB)
max_link = 0.0
max_offsupport = 0.0
support = np.zeros((4, 4), dtype=bool)
support[0, 1] = support[1, 0] = support[2, 3] = support[3, 2] = True
for _ in range(300):
    a = np.diag(rng.normal(size=4))
    b = np.diag(rng.normal(size=4))
    comm = D0 @ b - b @ D0
    max_offsupport = max(max_offsupport, np.abs(comm[~support]).max())
    # fluctuation sum with several terms, incl. J-copy (entrywise conj)
    tot = np.zeros((4, 4), dtype=complex)
    for _ in range(5):
        aa = np.diag(rng.normal(size=4) + 1j * rng.normal(size=4))
        bb = np.diag(rng.normal(size=4) + 1j * rng.normal(size=4))
        cc = D0 @ bb - bb @ D0
        term = aa @ cc
        tot += term + np.conj(term)      # A + J A J^{-1}, J = conjugation
    max_link = max(max_link, abs(tot[0, 2]), abs(tot[2, 0]))
verdict("(c) [D0, pi(a)] supported only on the two existing links",
        max_offsupport == 0.0, f"max off-support entry {max_offsupport:.1e}")
verdict("(c) fluctuation sums (+J copy) never create the (0,2) link",
        max_link == 0.0, f"max |(0,2)| over 300 random sums {max_link:.1e}")

# ============================================================ (d)
print()
print("== (d) Spectral distance on the 4-point geometry ==")
def comm_norm(a, D):
    M = D * (a[None, :] - a[:, None])     # [D, pi(a)]_ij = D_ij (a_j - a_i)
    return np.linalg.norm(M, 2)

def spectral_distance(i, j, D, trials=14):
    best = 0.0
    for t in range(trials):
        a0 = rng.normal(size=4); a0[0] = 0.0
        cons = [{'type': 'ineq', 'fun': lambda a: 1.0 - comm_norm(a, D)}]
        res = minimize(lambda a: -(a[j] - a[i]), a0, method='SLSQP',
                       constraints=cons,
                       options={'maxiter': 400, 'ftol': 1e-12})
        if res.success or res.fun < 0:
            best = max(best, -(res.fun))
    return best

yA, yB = 1.2, 0.7
# kappa = 0: a constant on each component has zero commutator, any gap
a_test = np.array([0.0, 0.0, 1.0, 1.0]) * 1e6
verdict("(d) kappa=0: cross-component distance infinite",
        comm_norm(a_test, D0_mat(yA, yB)) == 0.0,
        "a=(0,0,1,1)*1e6 has ||[D,pi(a)]|| = 0 exactly, gap = 1e6 arbitrary")

for kap in [0.5, 1.3]:
    D = D0_mat(yA, yB); D[0, 2] = D[2, 0] = kap
    d13 = spectral_distance(1, 3, D)     # points 2 and 4 (1-indexed)
    d02 = spectral_distance(0, 2, D)     # the linked pair (points 1,3)
    d03 = spectral_distance(0, 3, D)
    upper13 = 1 / yA + 1 / kap + 1 / yB
    verdict(f"(d) kappa={kap}: cross-pair lower bound d >= 1/kappa",
            min(d13, d02, d03) >= 1 / kap - 2e-3,
            f"d(2,4)={d13:.4f}, d(1,3)={d02:.4f}, d(1,4)={d03:.4f}, 1/kappa={1/kap:.4f}")
    verdict(f"(d) kappa={kap}: d(2,4) <= 1/yA + 1/kappa + 1/yB",
            d13 <= upper13 + 2e-3, f"d(2,4)={d13:.4f} <= {upper13:.4f}")
    verdict(f"(d) kappa={kap}: d(linked pair 1,3) = 1/kappa exactly",
            abs(d02 - 1 / kap) < 2e-3, f"d={d02:.4f}")

# ============================================================ (e)
print()
print("== (e) Higgs scheme discrepancy (record-keeping only) ==")
pi2 = 16 * math.pi ** 2

def uploaded_scheme(lam_gut, integrator):
    """The uploaded run_sm_rge_calibrated, verbatim equations:
    SM-normalised g1 (41/6), inputs at M_t, up-run of (g,yt) only,
    then down-run of (g,yt,lam) together; m_H from lambda(M_t)."""
    t_low, t_high, N = math.log(172.76), math.log(1e17), 10000
    def deriv(st):
        g1, g2, g3, yt, lam = st
        return np.array([
            (41.0 / 6.0) * g1**3 / pi2,
            (-19.0 / 6.0) * g2**3 / pi2,
            -7.0 * g3**3 / pi2,
            yt * (4.5 * yt**2 - 8 * g3**2 - 2.25 * g2**2
                  - (17.0 / 12.0) * g1**2) / pi2,
            (24 * lam**2 + 12 * lam * yt**2 - 6 * yt**4
             - 3 * lam * (3 * g2**2 + g1**2)
             + 0.375 * (2 * g2**4 + (g2**2 + g1**2)**2)) / pi2])
    def step(st, dt):
        if integrator == 'euler':
            return st + deriv(st) * dt
        k1 = deriv(st); k2 = deriv(st + k1 * dt / 2)
        k3 = deriv(st + k2 * dt / 2); k4 = deriv(st + k3 * dt)
        return st + dt * (k1 + 2 * k2 + 2 * k3 + k4) / 6
    st = np.array([0.3583, 0.6478, 1.1666, 0.9369, 0.0])
    dt = (t_high - t_low) / N
    for _ in range(N):
        st = step(st, dt)
    st[4] = lam_gut
    for _ in range(N):
        st = step(st, -dt)
    return math.sqrt(max(0.0, 2 * st[4])) * 246.22, st[4]

m_eu, _ = uploaded_scheme(0.402, 'euler')
verdict("(e) uploaded Euler scheme reproduces their 164.27 GeV",
        abs(m_eu - 164.27) < 0.15, f"got {m_eu:.2f} GeV")
m_rk, _ = uploaded_scheme(0.402, 'rk4')
print(f"  [info] same scheme, RK4 instead of Euler: m_H = {m_rk:.2f} GeV")
lam_needed = root_scalar(lambda lg: uploaded_scheme(lg, 'euler')[0] - 125.25,
                         bracket=[-0.05, 0.05]).root
verdict("(e) uploaded scheme needs lambda(Lambda) ~= -0.0295 for 125.25 GeV",
        abs(lam_needed - (-0.02948)) < 5e-4, f"got {lam_needed:.5f}")
m_zero, _ = uploaded_scheme(0.0, 'euler')
verdict("(e) uploaded scheme: lambda(Lambda)=0 gives 133.88 GeV",
        abs(m_zero - 133.88) < 0.15, f"got {m_zero:.2f} GeV")

# Our scheme (sm-theta-test-check.py): GUT-normalised g1, inputs at M_Z,
# RK4 throughout, Lambda = 1e17 the g2=g3 crossing, m_H at M_Z.
def our_step(vals, dt):
    g1, g2, g3, yt, lam = vals
    def d(g1, g2, g3, yt, lam):
        f = 1 / (16 * math.pi ** 2)
        return (f * (41 / 10) * g1**3, f * (-19 / 6) * g2**3, f * (-7) * g3**3,
                yt * f * ((9 / 2) * yt**2 - (17 / 20) * g1**2
                          - (9 / 4) * g2**2 - 8 * g3**2),
                f * (24 * lam**2 - 6 * yt**4 + 12 * lam * yt**2
                     - (9 / 5) * g1**2 * lam - 9 * g2**2 * lam
                     + (27 / 200) * g1**4 + (9 / 20) * g1**2 * g2**2
                     + (9 / 8) * g2**4))
    k1 = d(*vals)
    k2 = d(*[v + k * dt / 2 for v, k in zip(vals, k1)])
    k3 = d(*[v + k * dt / 2 for v, k in zip(vals, k2)])
    k4 = d(*[v + k * dt for v, k in zip(vals, k3)])
    return tuple(v + dt / 6 * (a + 2 * b + 2 * c + e)
                 for v, a, b, c, e in zip(vals, k1, k2, k3, k4))

def our_run(mu0, mu1, vals, n=20000):
    dt = (math.log(mu1) - math.log(mu0)) / n
    for _ in range(n):
        vals = our_step(vals, dt)
    return vals

MZ = 91.1876
up = our_run(MZ, 1e17, (0.461, 0.652, 1.218, 0.936, 0.129))
down = our_run(1e17, MZ, (up[0], up[1], up[2], up[3], 0.402))
m_ours = math.sqrt(2 * down[4]) * 246.22
verdict("(e) our scheme reproduces 162.18 GeV",
        abs(m_ours - 162.18) < 0.1, f"got {m_ours:.2f} GeV")
print(f"  [info] scheme gap at lambda=0.402: uploaded {m_eu:.2f} vs ours "
      f"{m_ours:.2f}. Uploaded-scheme-with-RK4 gives {m_rk:.2f} GeV, so the "
      f"integrator is NOT the cause (Euler vs RK4: {abs(m_rk - m_eu):.2f} GeV). "
      f"The gap comes from the scheme itself: inputs at M_t with SM-normalised "
      f"g1 and m_H read at M_t after a separate up/down procedure, vs our "
      f"inputs at M_Z with GUT-normalised g1, Lambda at the g2=g3 crossing, "
      f"and m_H read at M_Z.")

print()
print("== Part 0 verdict summary ==")
for k, v in results.items():
    print(f"  {k}: {'PASS' if v else 'FAIL'}")
print("SCRIPT COMPLETED")
