#!/usr/bin/env python3
"""
matrix-model-bridge-check.py

Verification script for matrix-model-bridge-note.md.

Question: does the four-point model's Dirac operator D(kappa)
(spectral-emergence-1.md, Secs. 1-2) appear in a matrix model, via the
Dirac-type operator

    Dfrak = sum_mu Gamma^mu [X_mu, .]      on  C^S (x) M_N(C),

for a two-stack background X_mu = diag(a_mu 1_2, b_mu 1_2) in M_4(C)?

Checks
------
S1  (symbolic) For a general diagonal background X = diag(p1,p2,p3,p4),
    ad_X(E_ij) = (p_i - p_j) E_ij for all 16 matrix units: the commutator
    operator is DIAGONAL in the matrix-unit basis whenever the background
    commutes. Hence spec(ad_X) = {p_i - p_j} exactly.
S2  (symbolic) Spinor block: (u sigma1 + v sigma2)^2 = (u^2+v^2) 1_2, and
    det(lI - (u sigma1 + v sigma2)) = l^2 - (u^2+v^2).
S3  (symbolic) det(lI - D(kappa)) = l^4 - (A+s) l^2 + B  (the note's
    Theorem 1, re-derived here for the comparison).
N1  (numeric, d=1) Two-stack spectrum of ad_X and ad_X^2: multiplicities
    {0 x8, +Dlt x4, -Dlt x4} and {0 x8, Dlt^2 x8}; kernel = intra-stack
    ordered pairs (8), inter-stack masses all |Dlt|.
N2  (numeric, d=2) Dfrak^2 = 1_2 (x) (ad_X1^2 + ad_X2^2) (cross term
    vanishes for commuting backgrounds); spec(Dfrak^2) = {0 x16,
    |Dx|^2 x16}; spec(Dfrak) = {0 x16, +|Dx| x8, -|Dx| x8}.
N3  (numeric) Unequal stacks (3+1), d=1: zero multiplicity 3^2+1 = 10,
    inter multiplicity 2*3*1 = 6 at |Dlt|.
N4  (numeric) Split stacks X = diag(a+yA, a-yA, b+yB, b-yB): the 16 ad
    eigenvalues are exactly the pairwise differences; intra values
    {0 x4, +-2yA, +-2yB}; inter absolute values |Dlt +- yA +- yB| each x2.
    NO pair (u,v) of absolute ad eigenvalues satisfies the D(kappa)
    identities u^2+v^2 = A+s and u^2 v^2 = B (three separations tested):
    spec D(kappa) is not contained in, nor a rescaling of, the split-stack
    commutator spectrum.
N5  (numeric) Noncommuting control: for [X1,X2] != 0 the cross term
    Gamma^12 (x) ad_[X1,X2] is nonzero and Dfrak^2 != 1 (x) (ad1^2+ad2^2):
    the clean pairwise-difference spectrum is a commuting-background
    phenomenon.
N6  (numeric) Even with X := D(kappa) itself as a d=1 background,
    spec(ad_X) = pairwise differences of spec D(kappa), not spec D(kappa).
N7  (numeric) Dictionary bookkeeping: inter-stack mass m = |Dx| is
    monotone in the separation, m -> 0 at coincidence and m -> infinity
    as |Dx| -> infinity (decoupling); under kappa = 1/|Dx| the model's
    distance 1/|kappa| equals |Dx| identically.

Prints ALL CHECKS PASSED on success; exits nonzero otherwise.
"""

import sys
import numpy as np
import sympy as sp

rng = np.random.default_rng(20261209)
TOL = 1e-8
fails = []


def check(name, cond, detail=""):
    print(("PASS  " if cond else "FAIL  ") + name + (f"  [{detail}]" if detail else ""))
    if not cond:
        fails.append(name)


def ad_matrix(X):
    """Matrix of M |-> [X, M] in the vec (column-stacking) basis."""
    n = X.shape[0]
    return np.kron(np.eye(n), X) - np.kron(X.T, np.eye(n))


def multiset_eq(vals, expected_with_mult, tol=1e-7):
    """vals: array; expected_with_mult: dict value -> multiplicity."""
    got = {}
    for v in np.real(vals):
        key = None
        for e in expected_with_mult:
            if abs(v - e) < 1e-6:
                key = e
                break
        if key is None:
            return False, f"unexpected eigenvalue {v}"
        got[key] = got.get(key, 0) + 1
    if got != expected_with_mult:
        return False, f"multiplicities {got} != {expected_with_mult}"
    return True, ""


# ----------------------------------------------------------------------
# S1: ad_X is diagonal in the matrix-unit basis (symbolic, general diag)
# ----------------------------------------------------------------------
p = sp.symbols("p1 p2 p3 p4")
Xsym = sp.diag(*p)
ok = True
for i in range(4):
    for j in range(4):
        E = sp.zeros(4, 4)
        E[i, j] = 1
        comm = Xsym * E - E * Xsym
        if sp.simplify(comm - (p[i] - p[j]) * E) != sp.zeros(4, 4):
            ok = False
check("S1 ad_X(E_ij) = (p_i - p_j) E_ij for all 16 units (symbolic)", ok)

# ----------------------------------------------------------------------
# S2: spinor block identities (symbolic)
# ----------------------------------------------------------------------
u, v, lam = sp.symbols("u v lam")
s1 = sp.Matrix([[0, 1], [1, 0]])
s2 = sp.Matrix([[0, -sp.I], [sp.I, 0]])
M = u * s1 + v * s2
check("S2a (u s1 + v s2)^2 = (u^2+v^2) 1_2 (symbolic)",
      sp.simplify(M * M - (u**2 + v**2) * sp.eye(2)) == sp.zeros(2, 2))
check("S2b det(lI - (u s1 + v s2)) = l^2 - (u^2+v^2) (symbolic)",
      sp.expand(M.charpoly(lam).as_expr() - (lam**2 - (u**2 + v**2))) == 0)

# ----------------------------------------------------------------------
# S3: characteristic polynomial of D(kappa) (symbolic; note's Thm 1)
# ----------------------------------------------------------------------
yA_s, yB_s, kap_s = sp.symbols("yA yB kappa", positive=True)
Dk = sp.Matrix([[0, yA_s, kap_s, 0],
                [yA_s, 0, 0, 0],
                [kap_s, 0, 0, yB_s],
                [0, 0, yB_s, 0]])
A_s = yA_s**2 + yB_s**2
B_s = yA_s**2 * yB_s**2
target = lam**4 - (A_s + kap_s**2) * lam**2 + B_s
check("S3 det(lI - D(kappa)) = l^4 - (A+s) l^2 + B (symbolic)",
      sp.expand(Dk.charpoly(lam).as_expr() - target) == 0)


def D_of_kappa(yA, yB, kap):
    return np.array([[0, yA, kap, 0],
                     [yA, 0, 0, 0],
                     [kap, 0, 0, yB],
                     [0, 0, yB, 0]], dtype=float)


# ----------------------------------------------------------------------
# N1: d=1 two-stack spectrum
# ----------------------------------------------------------------------
a, b = 1.3, -0.4
Dlt = a - b
X = np.diag([a, a, b, b])
adX = ad_matrix(X)
ev = np.linalg.eigvalsh(adX)
ok, det = multiset_eq(ev, {0.0: 8, Dlt: 4, -Dlt: 4})
check("N1a spec(ad_X), d=1 two-stack = {0 x8, +Dlt x4, -Dlt x4}", ok, det)
ev2 = np.linalg.eigvalsh(adX @ adX)
ok, det = multiset_eq(ev2, {0.0: 8, Dlt**2: 8})
check("N1b spec(ad_X^2) = {0 x8, Dlt^2 x8} (intra massless, inter mass^2 = Dlt^2)",
      ok, det)

# kernel of ad_X = matrices supported on equal-position pairs (intra-stack)
ker_dim = int(np.sum(np.abs(ev) < 1e-9))
check("N1c dim ker(ad_X) = 8 = intra-stack ordered pairs (2^2 + 2^2)", ker_dim == 8)

# ----------------------------------------------------------------------
# N2: d=2 two-stack: full Dfrak with Pauli gammas
# ----------------------------------------------------------------------
a2v = np.array([1.3, -0.2])
b2v = np.array([-0.4, 0.9])
Dx = a2v - b2v
m2 = float(Dx @ Dx)
X1 = np.diag([a2v[0], a2v[0], b2v[0], b2v[0]])
X2 = np.diag([a2v[1], a2v[1], b2v[1], b2v[1]])
ad1, ad2 = ad_matrix(X1), ad_matrix(X2)
sig1 = np.array([[0, 1], [1, 0]], dtype=complex)
sig2 = np.array([[0, -1j], [1j, 0]], dtype=complex)
Dfrak = np.kron(sig1, ad1) + np.kron(sig2, ad2)
Dfrak2 = Dfrak @ Dfrak
rhs = np.kron(np.eye(2), ad1 @ ad1 + ad2 @ ad2)
check("N2a Dfrak^2 = 1 (x) (ad_X1^2 + ad_X2^2): cross term vanishes (commuting bg)",
      np.max(np.abs(Dfrak2 - rhs)) < 1e-10,
      f"max dev {np.max(np.abs(Dfrak2 - rhs)):.2e}")
ev = np.linalg.eigvalsh(Dfrak2)
ok, det = multiset_eq(ev, {0.0: 16, m2: 16})
check("N2b spec(Dfrak^2) = {0 x16, |Dx|^2 x16}", ok, det)
ev = np.linalg.eigvalsh(Dfrak)
ok, det = multiset_eq(ev, {0.0: 16, np.sqrt(m2): 8, -np.sqrt(m2): 8})
check("N2c spec(Dfrak) = {0 x16, +|Dx| x8, -|Dx| x8}", ok, det)

# ----------------------------------------------------------------------
# N3: unequal stacks 3+1, d=1
# ----------------------------------------------------------------------
X = np.diag([a, a, a, b])
ev = np.linalg.eigvalsh(ad_matrix(X))
ok, det = multiset_eq(ev, {0.0: 10, Dlt: 3, -Dlt: 3})
check("N3 stacks 3+1: {0 x10, +Dlt x3, -Dlt x3} (inter mult = 2*nA*nB = 6)",
      ok, det)

# ----------------------------------------------------------------------
# N4: split stacks vs D(kappa)
# ----------------------------------------------------------------------
yA, yB, kap = 1.2, 0.7, 0.5
A_par = yA**2 + yB**2
B_par = yA**2 * yB**2
s_par = kap**2
specDk = np.linalg.eigvalsh(D_of_kappa(yA, yB, kap))
qp = (A_par + s_par + np.sqrt((A_par + s_par)**2 - 4 * B_par)) / 2
qm = (A_par + s_par - np.sqrt((A_par + s_par)**2 - 4 * B_par)) / 2
check("N4a D(kappa) spectrum = {+-sqrt(q+), +-sqrt(q-)}",
      np.allclose(np.sort(specDk),
                  np.sort([np.sqrt(qp), -np.sqrt(qp), np.sqrt(qm), -np.sqrt(qm)]),
                  atol=1e-12))

for Dlt_t in (0.0, 0.9, 2.3):
    aa, bb = Dlt_t, 0.0
    pos = np.array([aa + yA, aa - yA, bb + yB, bb - yB])
    Xs = np.diag(pos)
    ev_ad = np.linalg.eigvalsh(ad_matrix(Xs))
    diffs = np.array([pos[i] - pos[j] for i in range(4) for j in range(4)])
    check(f"N4b split-stack ad spectrum = pairwise differences (Dlt={Dlt_t})",
          np.allclose(np.sort(ev_ad), np.sort(diffs), atol=1e-10))
    # intra / inter absolute values
    intra_abs = sorted(abs(pos[i] - pos[j]) for i in range(2) for j in range(2))
    intra_abs += sorted(abs(pos[i] - pos[j]) for i in range(2, 4) for j in range(2, 4))
    check(f"N4c intra |values| = {{0,0,2yA,2yA... }} pattern (Dlt={Dlt_t})",
          np.allclose(np.sort(intra_abs),
                      np.sort([0, 0, 2 * yA, 2 * yA, 0, 0, 2 * yB, 2 * yB]),
                      atol=1e-10))
    inter_abs = sorted(abs(pos[i] - pos[j]) for i in range(2) for j in range(2, 4))
    inter_abs += sorted(abs(pos[i] - pos[j]) for i in range(2, 4) for j in range(2))
    exp_inter = sorted([abs(Dlt_t + yA + yB), abs(Dlt_t + yA - yB),
                        abs(Dlt_t - yA + yB), abs(Dlt_t - yA - yB)] * 2)
    check(f"N4d inter |values| = |Dlt +- yA +- yB| each x2 (Dlt={Dlt_t})",
          np.allclose(np.sort(inter_abs), np.sort(exp_inter), atol=1e-10))
    # no pair of |ad| eigenvalues reproduces D(kappa)'s two roots
    absvals = sorted(set(np.round(np.abs(ev_ad), 9)))
    bad = []
    for ii in range(len(absvals)):
        for jj in range(ii, len(absvals)):
            uu, vv = absvals[ii], absvals[jj]
            if abs(uu**2 + vv**2 - (A_par + s_par)) < 1e-7 and \
               abs(uu**2 * vv**2 - B_par) < 1e-7:
                bad.append((uu, vv))
    check(f"N4e no pair (u,v) of |ad| eigenvalues has u^2+v^2 = A+s and "
          f"u^2 v^2 = B (Dlt={Dlt_t}): spec D(kappa) not in commutator spectrum",
          len(bad) == 0, f"violating pairs: {bad}")
    gap = min(min(abs(abs(e) - np.sqrt(qp)), abs(abs(e) - np.sqrt(qm)))
              for e in ev_ad)
    check(f"N4f min distance from |ad| spectrum to {{sqrt(q+), sqrt(q-)}} "
          f"(Dlt={Dlt_t}) bounded away from 0", gap > 0.02, f"gap = {gap:.4f}")

# ----------------------------------------------------------------------
# N5: noncommuting control — cross term
# ----------------------------------------------------------------------
X1n = np.diag([0.9, 0.1, -0.3, -0.7])
X2n = np.zeros((4, 4))
X2n[0, 1] = X2n[1, 0] = 0.3
X2n[2, 3] = X2n[3, 2] = 0.2
comm = X1n @ X2n - X2n @ X1n
ad_c = ad_matrix(comm)
check("N5a [X1,X2] != 0 and ad_[X1,X2] != 0 (control background)",
      np.linalg.norm(comm) > 0.1 and np.linalg.norm(ad_c) > 0.1,
      f"||ad_[X1,X2]|| = {np.linalg.norm(ad_c):.3f}")
ad1n, ad2n = ad_matrix(X1n), ad_matrix(X2n)
Dfr_n = np.kron(sig1, ad1n) + np.kron(sig2, ad2n)
dev = np.max(np.abs(Dfr_n @ Dfr_n - np.kron(np.eye(2), ad1n @ ad1n + ad2n @ ad2n)))
check("N5b cross term Gamma^12 (x) ad_[X1,X2] nonzero: Dfrak^2 != 1 (x) (ad1^2+ad2^2)",
      dev > 0.01, f"max dev {dev:.3f}")

# ----------------------------------------------------------------------
# N6: X := D(kappa) as background
# ----------------------------------------------------------------------
ev_adDk = np.linalg.eigvalsh(ad_matrix(D_of_kappa(yA, yB, kap)))
diffs_Dk = np.array([specDk[i] - specDk[j] for i in range(4) for j in range(4)])
check("N6a spec(ad_{D(kappa)}) = pairwise differences of spec D(kappa)",
      np.allclose(np.sort(ev_adDk), np.sort(diffs_Dk), atol=1e-10))
same = np.allclose(np.sort(ev_adDk), np.sort(np.concatenate([specDk, np.zeros(12)])),
                   atol=1e-10)
check("N6b spec(ad_{D(kappa)}) != spec D(kappa) (padded): no self-reproduction",
      not same)

# ----------------------------------------------------------------------
# N7: dictionary bookkeeping — inter mass from the actual spectrum,
#     over a range of separations; and the inverted-dictionary identity.
# ----------------------------------------------------------------------
seps = [0.0, 0.25, 0.5, 1.0, 2.0, 5.0, 20.0]
measured = []
for D in seps:
    XD = np.diag([D, D, 0.0, 0.0])
    evD = np.linalg.eigvalsh(ad_matrix(XD) @ ad_matrix(XD))
    nz = evD[evD > 1e-9]
    measured.append(np.sqrt(nz[0]) if len(nz) else 0.0)
measured = np.array(measured)
check("N7a inter-stack mass read off spec(ad_X^2) equals |Dx| for all "
      "separations tested, = 0 at coincidence, strictly increasing",
      np.allclose(measured, np.array(seps), atol=1e-8)
      and np.all(np.diff(measured) > 0),
      f"measured masses: {np.round(measured, 6)}")
# Inverted dictionary: kappa := 1/|Dx| (|Dx| > 0). Then the model's
# distance 1/|kappa| returns the separation itself.
ok = all(abs(1.0 / (1.0 / D) - D) < 1e-12 for D in seps if D > 0)
check("N7b under kappa = 1/|Dx|: model distance 1/|kappa| = |Dx| "
      "(the separation), and kappa -> 0 iff |Dx| -> infinity", ok)

print()
if fails:
    print(f"{len(fails)} CHECK(S) FAILED: {fails}")
    sys.exit(1)
print("ALL CHECKS PASSED")
