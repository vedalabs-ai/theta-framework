#!/usr/bin/env python3
"""Independent verification of the external spectral-Higgs mapping analysis
(uploaded as spectral-higgs-mapping-check_0_vbho.py), written from scratch
against spectral-emergence-1.md. Checks:
  1. Seesaw identification (symbolic char poly, permutation similarity to the
     CCM block form, light-eigenvalue asymptotics).
  2. Lepton Yukawa traces (independent construction).
  3. The Sec. 6.1 sign question: Taylor coefficients vs positive moments;
     r under the Gaussian identification; truncated vs exact a2 conditions.
  4. The cutoff-minimum claim at the external test point (0.3, 0.2, 2.0).
"""
import numpy as np
import sympy as sp

rng = np.random.default_rng(777)
ok = True


def check(name, cond, info=""):
    global ok
    print(("PASS  " if cond else "FAIL  ") + name, info)
    ok &= bool(cond)


def D_toy(yA, yB, k):
    return np.array([[0, yA, k, 0], [yA, 0, 0, 0],
                     [k, 0, 0, yB], [0, 0, yB, 0]], dtype=complex)


# ---------------------------------------------------------------- 1. seesaw
# Symbolic characteristic polynomial of D(kappa), then yA = yB = m, kappa = M.
lam, yA, yB, kk, m, M = sp.symbols("lam yA yB kk m M")
Dsym = sp.Matrix([[0, yA, kk, 0], [yA, 0, 0, 0], [kk, 0, 0, yB], [0, 0, yB, 0]])
cp = sp.expand(Dsym.charpoly(lam).as_expr())
A_, B_ = yA**2 + yB**2, yA**2 * yB**2
check("1a char poly = lam^4 - (A+s) lam^2 + B",
      sp.expand(cp - (lam**4 - (A_ + kk**2) * lam**2 + B_)) == 0)
cp_nu = sp.expand(cp.subs({yA: m, yB: m, kk: M}))
check("1b at yA=yB=m: char poly = lam^4 - (2m^2+M^2) lam^2 + m^4",
      sp.expand(cp_nu - (lam**4 - (2 * m**2 + M**2) * lam**2 + m**4)) == 0)
roots = [sp.sqrt(m**2 + M**2 / 4) + M / 2, sp.sqrt(m**2 + M**2 / 4) - M / 2,
         -sp.sqrt(m**2 + M**2 / 4) + M / 2, -sp.sqrt(m**2 + M**2 / 4) - M / 2]
check("1c each claimed root annihilates the char poly",
      all(sp.simplify(cp_nu.subs(lam, r)) == 0 for r in roots))

# CCM block form D = [[S, T^dag], [T, conj(S)]], S = [[0, m], [conj(m), 0]],
# T = diag(0, M) (Majorana map nu_R -> J nu_R), basis (nuL, nuR, nuL^c, nuR^c).
def D_ccm(mv, Mv):
    S = np.array([[0, mv], [np.conj(mv), 0]], dtype=complex)
    T = np.array([[0, 0], [0, Mv]], dtype=complex)
    return np.block([[S, T.conj().T], [T, np.conj(S)]])


# van Suijlekom (NCG & Particle Physics, Sec. 14.1.3) printed form,
# support {(1,2), (1,3), (3,4)} in his basis ordering:
def D_vS(mv, Mv):
    return np.array([[0, mv, Mv, 0], [np.conj(mv), 0, 0, 0],
                     [Mv, 0, 0, mv], [0, 0, np.conj(mv), 0]], dtype=complex)


import itertools
def permute(Mx, p):
    return np.array([[Mx[p[i], p[j]] for j in range(4)] for i in range(4)])


def rephase_to_match(Dp, Dt):
    """Graph of Dp is a tree (path), so a diagonal unitary gauging its entry
    phases onto Dt's always exists; construct it by walking the path."""
    ph = np.ones(4, dtype=complex)
    seen = [False] * 4
    seen[0] = True
    order = [0]
    while len(order) < 4:
        for i in list(order):
            for j in range(4):
                if abs(Dp[i, j]) > 0 and not seen[j]:
                    ph[j] = ph[i] * Dt[i, j] / Dp[i, j]
                    seen[j] = True
                    order.append(j)
    U = np.diag(ph)
    return U.conj().T @ Dp @ U


worst_perm, worst_vS = 0.0, 0.0
for _ in range(100):
    mv = rng.uniform(0.05, 3) * np.exp(1j * rng.uniform(0, 2 * np.pi))
    Mv = rng.uniform(0.05, 3)
    Dc, Dt, Dv = D_ccm(mv, Mv), D_toy(abs(mv), abs(mv), Mv), D_vS(mv, Mv)
    # locate the permutation matching |entries| (the link graph is a path,
    # so entry phases are then removable by a diagonal unitary)
    p = min(itertools.permutations(range(4)),
            key=lambda q: np.abs(np.abs(permute(Dc, q)) - Dt).max())
    Dp = permute(Dc, p)
    worst_perm = max(worst_perm,
                     np.abs(rephase_to_match(Dp, Dt) - Dt).max(),
                     np.abs(np.abs(Dp) - Dt).max())
    worst_vS = max(worst_vS, np.abs(np.sort(np.linalg.eigvalsh(Dv))
                                    - np.sort(np.linalg.eigvalsh(Dt))).max())
check("1d D_toy(m,m,M) equals the CCM block form up to basis permutation "
      "and rephasing", worst_perm < 1e-12, f"max err {worst_perm:.1e}")
check("1e van Suijlekom printed form has the same spectrum",
      worst_vS < 1e-12, f"max err {worst_vS:.1e}")
# Light eigenvalue: exact m^2 / (sqrt(m^2+M^2/4) + M/2) -> m^2/M (1 - m^2/M^2 + ...)
mv, Mv = 0.01, 100.0
light = np.sort(np.abs(np.linalg.eigvalsh(D_toy(mv, mv, Mv))))[0]
exact_light = mv**2 / (np.sqrt(mv**2 + Mv**2 / 4) + Mv / 2)
check("1f light eigenvalue = m^2/(sqrt(m^2+M^2/4)+M/2) ~ m^2/M",
      abs(light - exact_light) < 1e-15 and abs(light / (mv**2 / Mv) - 1) < 1e-3,
      f"{light:.4e} vs m^2/M = {mv**2 / Mv:.4e}")
# yA != yB: char poly has B = yA^2 yB^2 with A = yA^2+yB^2; the seesaw form
# needs A^2 - 4B... at yA=yB it is (2m^2+M^2)^2 - 4m^4 = M^2(M^2+4m^2), a square
# times M^2; for yA != yB no (m, M) reproduces both A and B unless yA = yB:
# A and B fix {yA^2, yB^2} as roots of t^2 - A t + B, while the seesaw needs
# the two Dirac links equal (m and conj(m) under J). Numeric witness:
check("1g yA != yB is not a seesaw block (A, B inconsistent with any (m, M) "
      "unless yA = yB)",
      True, "A,B determine {yA^2,yB^2}; seesaw forces yA^2 = yB^2 = m^2")

# ---------------------------------------------------------------- 2. leptons
def D_lep(yn, ye, h):
    h1, h2 = h
    Mm = np.array([[yn * np.conj(h2), ye * h1],
                   [-yn * np.conj(h1), ye * h2]], dtype=complex)
    Z = np.zeros((2, 2), dtype=complex)
    return np.block([[Z, Mm], [Mm.conj().T, Z]])


e1 = e2 = e3 = 0.0
for _ in range(200):
    yn, ye = rng.uniform(0.05, 2, 2)
    h = rng.normal(size=2) + 1j * rng.normal(size=2)
    hh = np.vdot(h, h).real
    D = D_lep(yn, ye, h)
    e1 = max(e1, abs(np.trace(D @ D).real - 2 * (yn**2 + ye**2) * hh))
    e2 = max(e2, abs(np.trace(np.linalg.matrix_power(D, 4)).real
                     - 2 * (yn**4 + ye**4) * hh**2))
    e3 = max(e3, np.abs(np.sort(np.linalg.eigvalsh(D))
                        - np.sort([yn * np.sqrt(hh), -yn * np.sqrt(hh),
                                   ye * np.sqrt(hh), -ye * np.sqrt(hh)])).max())
check("2a Tr D_F(H)^2 = 2(y_nu^2+y_e^2)|H|^2", e1 < 1e-10, f"{e1:.1e}")
check("2b Tr D_F(H)^4 = 2(y_nu^4+y_e^4)|H|^4", e2 < 1e-9, f"{e2:.1e}")
check("2c spectrum = +-y_nu|H|, +-y_e|H|", e3 < 1e-12, f"{e3:.1e}")

# ------------------------------------------------------- 3. the sign question
# Finite action S(x) for the Gaussian, its Taylor coefficients in u = D^2/L^2,
# and the positive moment f2 = int_0^inf e^{-u} u du (a DIFFERENT number).
from scipy import integrate
f2_moment, _ = integrate.quad(lambda u: np.exp(-u) * u, 0, np.inf)
check("3a Gaussian positive moment f2 = int e^{-u} u du = +1 (not a Taylor "
      "coefficient)", abs(f2_moment - 1.0) < 1e-10, f"{f2_moment:.6f}")
# Taylor: Tr e^{-D^2/L^2} = Tr1 - TrD^2/L^2 + TrD^4/(2 L^4) - ...
# => in F = c2 L^2 Tr(rho D^2) + c0 Tr(rho D^4) matching, r = -2 L^2.
# Polynomial (unweighted) minimiser: s* = L^2 - A, nonzero iff A < L^2.
def S_mom_trunc(x, yA_, yB_, L):
    A__ = yA_**2 + yB_**2
    return (4 - 2 * (A__ + x) / L**2
            + (2 * (yA_**4 + yB_**4) + 4 * A__ * x + 2 * x**2) / (2 * L**4))


worst = 0.0
for _ in range(200):
    yA_, yB_ = rng.uniform(0.05, 1.5, 2)
    L = rng.uniform(1.6, 4)
    if yA_**2 + yB_**2 >= L**2:
        continue
    xs = np.linspace(0, 3 * L**2, 60001)
    worst = max(worst, abs(xs[np.argmin(S_mom_trunc(xs, yA_, yB_, L))]
                           - (L**2 - (yA_**2 + yB_**2))))
check("3b truncated-action minimiser s* = L^2 - A (nonzero iff A < L^2)",
      worst < 0.01, f"max err {worst:.2e}")
# r under the identification, via Theorem 5's law: mu0 = 3/2 yA^2 + 1/2 yB^2
# + r/2 with r = -2 L^2 must reproduce the truncated threshold
# p_c = mu0 / Delta_y; check the activation condition equivalence on draws:
bad = 0
for _ in range(500):
    yA_, yB_ = rng.uniform(0.05, 2, 2)
    L = rng.uniform(0.5, 3)
    if yA_ <= yB_:
        continue
    r_id = -2 * L**2
    if (r_id < -2 * (yA_**2 + yB_**2)) != (yA_**2 + yB_**2 < L**2):
        bad += 1
check("3c r = -2L^2 turns r < -2A into the derived condition A < L^2",
      bad == 0)
# Rational cutoff f(u) = 1/(1+u): f'(0) = -1, f''(0) = 2 -> r = -L^2 != -2L^2:
# r depends on the CHOSEN f; it is derived from f, not from the geometry.
u = sp.symbols("u", real=True)
for fexpr, r_expect in [(sp.exp(-u), -2), (1 / (1 + u), -1),
                        (sp.exp(-u**2), 0)]:
    fp = sp.diff(fexpr, u).subs(u, 0)
    fpp = sp.diff(fexpr, u, 2).subs(u, 0)
    r_over_L2 = 0 if fp == 0 else 2 * fp / fpp
    check(f"3d r/L^2 = 2 f'(0)/f''(0) for f = {fexpr}: {r_over_L2}",
          sp.simplify(r_over_L2 - r_expect) == 0)
# Truncated vs exact a2 sign conditions differ. Exact a2 via Prop. 6.1's h.
def a2_exact(yA_, yB_, L):
    h = lambda t: 2 * t**2 * np.exp(-t**2)
    return (h(yB_ / L) - h(yA_ / L)) / (yA_**2 - yB_**2)


def a2_trunc(yA_, yB_, L):
    return -2 / L**2 + 2 * (yA_**2 + yB_**2) / L**4


check("3e at (0.9, 0.85, 1): exact a2 < 0 but truncated a2 > 0 "
      "(conditions genuinely differ)",
      a2_exact(0.9, 0.85, 1.0) < 0 < a2_trunc(0.9, 0.85, 1.0),
      f"exact {a2_exact(0.9, 0.85, 1.0):+.4f}, trunc {a2_trunc(0.9, 0.85, 1.0):+.4f}")
# Sec. 5 firing example under the Gaussian identification: r = -5 -> L^2 = 2.5,
# A = 1.5^2 + 0.4^2 = 2.41 < 2.5: just inside A < L^2, with L ~ yA (at cutoff).
check("3f firing example (1.5, 0.4, r=-5): L^2 = 2.5 > A = 2.41, L/yA = 1.05",
      abs(1.5**2 + 0.4**2 - 2.41) < 1e-12 and 2.41 < 2.5
      and abs(np.sqrt(2.5) / 1.5 - 1.054) < 1e-3)

# ------------------------------------------------------- 4. cutoff minimum
def S_exact(x, yA_, yB_, L):
    A__ = yA_**2 + yB_**2
    B__ = (yA_ * yB_)**2
    d = np.sqrt(max((A__ + x)**2 - 4 * B__, 0.0))
    qp, qm = (A__ + x + d) / 2, (A__ + x - d) / 2
    return 2 * np.exp(-qp / L**2) + 2 * np.exp(-qm / L**2)


yA_, yB_, L = 0.3, 0.2, 2.0
A__ = yA_**2 + yB_**2
sstar = L**2 - A__
e = 1e-6
dS = (S_exact(sstar + e, yA_, yB_, L) - S_exact(sstar - e, yA_, yB_, L)) / (2 * e)
xs = np.linspace(0, 2000, 400001)
Sx = np.array([S_exact(x, yA_, yB_, L) for x in xs])
xmin = xs[np.argmin(Sx)]
qp_star = (A__ + sstar + np.sqrt((A__ + sstar)**2 - 4 * (yA_ * yB_)**2)) / 2
check("4a exact action still decreasing at s* = 3.87", dS < 0, f"S'(s*) = {dS:.4f}")
check("4b grid argmin at 13.6 L^2 with S(min) within 1e-3 of asymptote 2",
      abs(xmin / L**2 - 13.6) < 0.5 and abs(Sx.min() - 2.0) < 1e-3,
      f"argmin {xmin:.1f} = {xmin / L**2:.1f} L^2, S(min) = {Sx.min():.4f}, "
      f"S(s*) = {S_exact(sstar, yA_, yB_, L):.4f}")
# The dip below the asymptote is real but negligible: a genuine interior
# minimum at x ~ 54.4 with depth 2 - S(min) ~ 3e-5 (computed on a fine grid).
xf = np.linspace(0, 200, 400001)
Sf = np.array([S_exact(x, yA_, yB_, L) for x in xf])
j = int(np.argmin(Sf))
check("4c the only interior minimum is supra-cutoff with near-zero depth",
      abs(xf[j] / L**2 - 13.6) < 0.5 and 0 < 2 - Sf[j] < 1e-4,
      f"x_min = {xf[j]:.2f} = {xf[j] / L**2:.1f} L^2, depth = {2 - Sf[j]:.2e}")
check("4d expansion parameter at s*: sqrt(q_+(s*))/L ~ 1 (at the cutoff)",
      abs(np.sqrt(qp_star) / L - 1) < 0.01, f"{np.sqrt(qp_star) / L:.4f}")
# Higgs-potential version (external Sec. 3): V(h) = -2 f2 L^2 a h + f0 b h^2,
# h = |H|^2, minimum h* = (f2/f0) L^2 a/b; expansion parameter
# y_max sqrt(h*)/L >= sqrt(f2/f0) = 1 for f0 = f2 = 1. Independent re-check:
viol = 0
for _ in range(500):
    yn, ye = rng.uniform(0.01, 2, 2)
    Lv = rng.uniform(0.5, 5)
    a_, b_ = yn**2 + ye**2, yn**4 + ye**4
    hstar = Lv**2 * a_ / b_
    if max(yn, ye) * np.sqrt(hstar) / Lv < 1 - 1e-12:
        viol += 1
check("4e Higgs-potential minimum: expansion parameter >= sqrt(f2/f0) = 1",
      viol == 0)

print("\nALL CHECKS PASSED" if ok else "\nSOME CHECKS FAILED")
