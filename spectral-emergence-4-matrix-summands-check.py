#!/usr/bin/env python3
"""Spectral Emergence -- Open Problem 1 of Note II (matrix summands), independent check.

Written from scratch. Verifies:
  Part 0: Note II's C^4 / KO-6 realisation and Theorem D on it (independent code),
          Proposition B's entrywise formula, and the D0^2 counterexample showing that
          "any polynomial in D0" is NOT in Theorem D's closure class.
  Part A: tensor-factorised order-one rule for matrix summands (kernel analysis of
          the double-commutator map on every bimodule block, for A = M2+M2 and
          A = C+C+M2), plus explicit both-directions tests.
  Part B: A2 = 0 when D0 satisfies order-one (Jacobi identity checked as operators);
          A2 != 0 generically when D0 violates order-one, with block support of
          A1, A1~, A2 still preserved.
  Part C: Theorem D for matrix summands: no fluctuation term creates a block
          between two disconnected groups of bimodule components.
  Part D: fluctuation-space dimension on an existing link: full M2 (dim_C 4) on a
          mixed (M2, C) link vs dim_C 1 (pure rescaling) on the C^4 (1,3) link.
  Part E: Caveat 1 demonstration: a fluctuation populates a zero ENTRY inside a
          nonzero block, while every zero block stays exactly zero.
"""
import numpy as np
from itertools import product as iproduct

rng = np.random.default_rng(20261210)
ok = True


def check(name, cond, info=""):
    global ok
    print(("PASS  " if cond else "FAIL  ") + name, info)
    ok &= bool(cond)


def comm(X, Y):
    return X @ Y - Y @ X


def rand_c(n, m=None):
    m = n if m is None else m
    return rng.normal(size=(n, m)) + 1j * rng.normal(size=(n, m))


def rand_v(n):
    return rng.normal(size=n) + 1j * rng.normal(size=n)


def basis_units(n):
    out = []
    for p in range(n):
        for q in range(n):
            E = np.zeros((n, n), complex)
            E[p, q] = 1.0
            out.append(E)
    return out


# =====================================================================
# Generic Krajewski bimodule realisation.
# A = sum_i M_{n_i}(C).  Component (i,j): C^{n_i} (x) C^{m_ij} (x) (C^{n_j})^o,
# basis index (p, mu, q) -> (p*m_ij + mu)*n_j + q.
# pi(a)  = a_i (x) 1 (x) 1          (left factor)
# pio(b) = 1 (x) 1 (x) b_j^T        (right factor; = J pi(b)* J^{-1}, checked)
# J = U o conj, U swaps (i,j)->(j,i), (p,mu,q)->(q,mu',p), mu' = 1-mu if i==j.
# Diagonal components carry m_ii = 2 so that a KO-6 grading exists:
# gamma = +/-1 on (i,j)/(j,i) for i!=j, and 1 (x) diag(1,-1) (x) 1 for i==j.
# pi and pio act trivially on the multiplicity factor.
# =====================================================================
class Triple:
    def __init__(self, sizes, mult):
        self.n = list(sizes)
        self.N = len(sizes)
        self.mult = dict(mult)
        self.comps = [(i, j) for i in range(self.N) for j in range(self.N)]
        self.cdim, self.off = {}, {}
        off = 0
        for c in self.comps:
            i, j = c
            d = self.n[i] * self.mult[c] * self.n[j]
            self.cdim[c] = d
            self.off[c] = off
            off += d
        self.dim = off
        U = np.zeros((self.dim, self.dim))
        for (i, j) in self.comps:
            ni, nj, m = self.n[i], self.n[j], self.mult[(i, j)]
            for p in range(ni):
                for mu in range(m):
                    for q in range(nj):
                        src = self.off[(i, j)] + (p * m + mu) * nj + q
                        mu2 = (1 - mu) if i == j else mu
                        dst = self.off[(j, i)] + (q * m + mu2) * ni + p
                        U[dst, src] = 1.0
        self.U = U

    def sl(self, c):
        return slice(self.off[c], self.off[c] + self.cdim[c])

    def pi(self, a):
        M = np.zeros((self.dim, self.dim), complex)
        for (i, j) in self.comps:
            s = self.sl((i, j))
            M[s, s] = np.kron(np.kron(a[i], np.eye(self.mult[(i, j)])),
                              np.eye(self.n[j]))
        return M

    def pio(self, b):
        M = np.zeros((self.dim, self.dim), complex)
        for (i, j) in self.comps:
            s = self.sl((i, j))
            M[s, s] = np.kron(np.kron(np.eye(self.n[i]),
                                      np.eye(self.mult[(i, j)])), b[j].T)
        return M

    def gamma(self):
        M = np.zeros((self.dim, self.dim), complex)
        for (i, j) in self.comps:
            s = self.sl((i, j))
            if i < j:
                M[s, s] = np.eye(self.cdim[(i, j)])
            elif i > j:
                M[s, s] = -np.eye(self.cdim[(i, j)])
            else:
                M[s, s] = np.kron(np.kron(np.eye(self.n[i]),
                                          np.diag([1.0, -1.0])),
                                  np.eye(self.n[i]))
        return M

    def Jop(self, M):
        return self.U @ M.conj() @ self.U.T

    def block(self, M, x, y):
        return M[self.sl(x), self.sl(y)]

    def rand_a(self):
        return tuple(rand_c(n) for n in self.n)


def algebra_basis(T):
    basis = []
    for s in range(T.N):
        for E in basis_units(T.n[s]):
            a = [np.zeros((T.n[t], T.n[t]), complex) for t in range(T.N)]
            a[s] = E
            basis.append(tuple(a))
    return basis


def fluctuations(T, D0):
    """Full basis-sum A1, A1~ (J-copy), A2 of the CCvS formalism."""
    basis = algebra_basis(T)
    A1 = np.zeros_like(D0)
    A1o = np.zeros_like(D0)
    for a in basis:
        Pa, Poa = T.pi(a), T.pio(a)
        for b in basis:
            A1 += Pa @ comm(D0, T.pi(b))
            A1o += Poa @ comm(D0, T.pio(b))
    A2 = np.zeros_like(D0)
    for a in basis:
        Poa = T.pio(a)
        for b in basis:
            A2 += Poa @ comm(A1, T.pio(b))
    return A1, A1o, A2


def max_block_outside(T, M, supp_pairs):
    worst = 0.0
    for x in T.comps:
        for y in T.comps:
            if (x, y) not in supp_pairs:
                worst = max(worst, np.abs(T.block(M, x, y)).max())
    return worst


# =====================================================================
# Part 0 -- Note II's C^4 realisation and Theorem D, independently rebuilt
# =====================================================================
print("== Part 0: Note II C^4/KO-6 realisation, Theorem D ==")
GOOD = [(0, 0), (0, 1), (2, 0), (3, 0)]          # vertices 1..4 of Note II
VERT = GOOD + [(j, i) for (i, j) in GOOD]
L = np.array([v[0] for v in VERT])
R = np.array([v[1] for v in VERT])
S8 = np.zeros((8, 8))
for t in range(4):
    S8[t + 4, t] = S8[t, t + 4] = 1.0
Jop8 = lambda M: S8 @ M.conj() @ S8
pi8 = lambda a: np.diag(np.asarray(a, complex)[L])
pio8 = lambda b: np.diag(np.asarray(b, complex)[R])


def D4(k, yA=1.2, yB=0.7):
    return np.array([[0, yA, k, 0], [yA, 0, 0, 0],
                     [k, 0, 0, yB], [0, 0, yB, 0]], complex)


def D8(k):
    Z = np.zeros((4, 4), complex)
    return np.block([[D4(k), Z], [Z, D4(k)]])


g4 = np.diag([-1.0, 1.0, 1.0, -1.0]).astype(complex)
g8 = np.block([[g4, np.zeros((4, 4))], [np.zeros((4, 4)), -g4]])

e = max(np.abs(Jop8(pi8(a).conj().T) - pio8(a)).max()
        for a in [rand_v(4) for _ in range(30)])
check("0a J^2=+1, J pi(a)* J^-1 = pio(a), order-zero",
      np.allclose(S8 @ S8, np.eye(8)) and e < 1e-14 and
      max(np.linalg.norm(comm(pi8(rand_v(4)), pio8(rand_v(4))))
          for _ in range(30)) < 1e-12, f"pio err {e:.1e}")
check("0b JD=DJ, {gamma,D}=0, J gamma J^-1 = -gamma (KO-6)",
      all(np.allclose(Jop8(D8(k)), D8(k)) and
          np.linalg.norm(g8 @ D8(k) + D8(k) @ g8) < 1e-12
          for k in (0.0, 0.5, 1.3)) and np.allclose(Jop8(g8), -g8))

# Proposition B entrywise formula vs brute force
worst = 0.0
for _ in range(60):
    D = rand_c(8)
    a, b = rand_v(4), rand_v(4)
    DC = comm(comm(D, pi8(a)), pio8(b))
    formula = np.array([[D[x, y] * (a[L[y]] - a[L[x]]) * (b[R[y]] - b[R[x]])
                         for y in range(8)] for x in range(8)])
    worst = max(worst, np.abs(DC - formula).max())
check("0c Proposition B formula [[D,pi(a)],pio(b)]_xy = "
      "D_xy (a_L(y)-a_L(x)) (b_R(y)-b_R(x))", worst < 1e-12, f"max diff {worst:.1e}")

# Theorem D on the C^4 realisation, full basis sums, kappa = 0 and kappa != 0
units4 = [np.eye(4)[i] for i in range(4)]  # basis of C^4 as vectors


def fluct8(D):
    A1 = np.zeros((8, 8), complex)
    A1o = np.zeros((8, 8), complex)
    for i in range(4):
        for j in range(4):
            A1 += pi8(units4[i]) @ comm(D, pi8(units4[j]))
            A1o += pio8(units4[i]) @ comm(D, pio8(units4[j]))
    A2 = np.zeros((8, 8), complex)
    for i in range(4):
        for j in range(4):
            A2 += pio8(units4[i]) @ comm(A1, pio8(units4[j]))
    return A1, A1o, A2


for k in (0.0, 0.5):
    D = D8(k)
    supp = np.abs(D) > 0
    A1, A1o, A2 = fluct8(D)
    worst = max(np.abs(M[~supp]).max() for M in (A1, A1o, A2))
    check(f"0d Theorem D on C^4 realisation (kappa={k}): A1, A1~, A2 vanish "
          "outside supp(D0)", worst == 0.0, f"max outside = {worst:.1e}")

# D0^2 is NOT in the closure class: it follows a two-step path 2-1-3
D = D8(0.5)
val = (D @ D)[1, 2]
check("0e D0^2 populates the zero entry (2,3) via the path 2-1-3: "
      "(D0^2)_23 = yA*kappa != 0 although (D0)_23 = 0",
      abs(D[1, 2]) == 0.0 and abs(val - 1.2 * 0.5) < 1e-12,
      f"(D0^2)_23 = {val:.3f}")


# =====================================================================
# Part A -- tensor-factorised order-one rule (multiplicity-free blocks)
# Block D : H_y -> H_x, x=(i,j), y=(k,l), H_(i,j) = C^{n_i} (x) (C^{n_j})^o.
# pi_x(a) = a_i (x) 1, pi_y(a) = a_k (x) 1, pio_x(b) = 1 (x) b_j^T, pio_y = 1 (x) b_l^T.
# Claim: [[D,pi(a)],pio(b)] = 0 for all a,b  iff
#   D in (1 (x) T  if i==k)  +  (S (x) 1  if j==l).
# =====================================================================
print("\n== Part A: tensor-factorised order-one rule ==")


def dcomm_block(D, ai, ak, bj, bl):
    ni, nj = ai.shape[0], bj.shape[0]
    nk, nl = ak.shape[0], bl.shape[0]
    M = D @ np.kron(ak, np.eye(nl)) - np.kron(ai, np.eye(nj)) @ D
    return M @ np.kron(np.eye(nk), bl.T) - np.kron(np.eye(ni), bj.T) @ M


def kernel_analysis(sizes, x, y):
    i, j = x
    k, l = y
    ni, nj, nk, nl = sizes[i], sizes[j], sizes[k], sizes[l]
    dx, dy = ni * nj, nk * nl
    # Spanning set of pairs (a_i, a_k) as a ranges over the full algebra:
    # if i == k the pair is (E, E); if i != k it is (E, 0) and (0, F),
    # from algebra elements supported on one summand at a time.  (A bare
    # Cartesian product of units would miss e.g. a_i != a_k for 1-dim
    # summands, where the only unit is 1.)
    def pair_list(n1, n2, same):
        if same:
            return [(E, E) for E in basis_units(n1)]
        Z1 = np.zeros((n1, n1), complex)
        Z2 = np.zeros((n2, n2), complex)
        return ([(E, Z2) for E in basis_units(n1)] +
                [(Z1, F) for F in basis_units(n2)])

    apairs = pair_list(ni, nk, i == k)
    bpairs = pair_list(nj, nl, j == l)
    # basis of block space: matrix units of size dx x dy
    units = []
    for p in range(dx):
        for q in range(dy):
            E = np.zeros((dx, dy), complex)
            E[p, q] = 1.0
            units.append(E)
    combos = [(ai, ak, bj, bl) for (ai, ak) in apairs
              for (bj, bl) in bpairs]
    cols = []
    for E in units:
        col = np.concatenate([dcomm_block(E, *cb).reshape(-1)
                              for cb in combos])
        cols.append(col)
    Lmat = np.array(cols).T  # (n_out, n_in)
    sv = np.linalg.svd(Lmat, compute_uv=False)
    rank = int((sv > 1e-9).sum())
    kdim = Lmat.shape[1] - rank
    claimed = []
    cdim = 0
    if i == k:
        for p in range(nj):
            for q in range(nl):
                E = np.zeros((nj, nl), complex)
                E[p, q] = 1.0
                claimed.append(np.kron(np.eye(ni), E).reshape(-1))
        cdim += nj * nl
    if j == l:
        for p in range(ni):
            for q in range(nk):
                E = np.zeros((ni, nk), complex)
                E[p, q] = 1.0
                claimed.append(np.kron(E, np.eye(nj)).reshape(-1))
        cdim += ni * nk
    if i == k and j == l:
        cdim -= 1  # scalar identity counted twice
    okc = (kdim == cdim)
    if claimed:
        C = np.array(claimed).T
        okc &= np.abs(Lmat @ C).max() < 1e-10          # claimed space in kernel
        # kernel subseteq claimed space: project SVD kernel basis
        _, _, Vt = np.linalg.svd(Lmat)
        K = Vt[rank:].T
        if K.shape[1] > 0:
            Q, _ = np.linalg.qr(C)
            resid = np.abs(K - Q @ (Q.conj().T @ K)).max()
            okc &= resid < 1e-9
    return okc, kdim, cdim


for sizes, label in [([2, 2], "M2+M2"), ([1, 1, 2], "C+C+M2")]:
    bad = []
    for x in iproduct(range(len(sizes)), repeat=2):
        for y in iproduct(range(len(sizes)), repeat=2):
            okc, kdim, cdim = kernel_analysis(sizes, x, y)
            if not okc:
                bad.append((x, y, kdim, cdim))
    check(f"A1 kernel == claimed tensor-factorised space on every block "
          f"({label})", not bad, f"mismatches: {bad}")


def rand_full(sizes):
    return tuple(rand_c(n) for n in sizes)


def dcomm_full(D, a, b, x, y):
    i, j = x
    k, l = y
    return dcomm_block(D, a[i], a[k], b[j], b[l])


# explicit direction tests, A = M2+M2
sizes = [2, 2]
T1 = rand_c(2)
S1 = rand_c(2)
tests = [
    ("left-preserving (i=k), D = 1 (x) T", (0, 1), (0, 0),
     np.kron(np.eye(2), T1), True),
    ("right-preserving (j=l), D = S (x) 1", (0, 1), (1, 1),
     np.kron(S1, np.eye(2)), True),
    ("both indices shared, D = 1 (x) T + S (x) 1", (0, 0), (0, 0),
     np.kron(np.eye(2), T1) + np.kron(S1, np.eye(2)), True),
    ("violating block (i!=k, j!=l), generic D", (0, 1), (1, 0),
     rand_c(4), False),
]
for name, x, y, D, allowed in tests:
    m = max(np.linalg.norm(dcomm_full(D, rand_full(sizes), rand_full(sizes),
                                      x, y)) for _ in range(30))
    if allowed:
        check(f"A2 order-one holds: {name}", m < 1e-11, f"max {m:.1e}")
    else:
        check(f"A2 order-one FAILS: {name}", m > 0.1, f"max {m:.2f}")


# =====================================================================
# Part B -- A2 sanity check on a genuine KO-6 triple, A = M2 + M2
# =====================================================================
print("\n== Part B: A2 with/without order-one (A = M2+M2, KO-6) ==")
MULT22 = {(0, 0): 2, (1, 1): 2, (0, 1): 1, (1, 0): 1}
T = Triple([2, 2], MULT22)
check("B0 triple axioms: U^2=1, J pi(b)* J^-1 = pio(b) (tensor form), "
      "order-zero, gamma^2=1, J gamma J^-1 = -gamma",
      np.allclose(T.U @ T.U, np.eye(T.dim)) and
      max(np.abs(T.Jop(T.pi(b).conj().T) - T.pio(b)).max()
          for b in [T.rand_a() for _ in range(20)]) < 1e-13 and
      max(np.linalg.norm(comm(T.pi(T.rand_a()), T.pio(T.rand_a())))
          for _ in range(20)) < 1e-12 and
      np.allclose(T.gamma() @ T.gamma(), np.eye(T.dim)) and
      np.allclose(T.Jop(T.gamma()), -T.gamma()))


def set_block(T, M, x, y, B):
    M[T.sl(x), T.sl(y)] = B


# D0 from allowed-form blocks only, then symmetrise (adjoint, J, gamma-odd
# projection -- each step preserves the allowed tensor forms).
X = np.zeros((T.dim, T.dim), complex)
set_block(T, X, (0, 1), (0, 0), np.kron(np.eye(2), rand_c(2, 4)))       # i=k
set_block(T, X, (0, 1), (1, 1),
          np.kron(np.kron(rand_c(2), rand_c(1, 2)), np.eye(2)))        # j=l
set_block(T, X, (1, 0), (1, 1), np.kron(np.eye(2), rand_c(2, 4)))      # i=k
set_block(T, X, (1, 0), (0, 0),
          np.kron(np.kron(rand_c(2), rand_c(1, 2)), np.eye(2)))        # j=l
D = X + X.conj().T
D = D + T.Jop(D)
gam = T.gamma()
D = (D - gam @ D @ gam) / 2
res1 = max(np.linalg.norm(comm(comm(D, T.pi(T.rand_a())), T.pio(T.rand_a())))
           for _ in range(60))
badblocks = [(x, y) for x in T.comps for y in T.comps
             if np.abs(T.block(D, x, y)).max() > 1e-10
             and not (x[0] == y[0] or x[1] == y[1])]
check("B1 constructed D0: self-adjoint, JD0J^-1=D0, {gamma,D0}=0, "
      "order-one residual ~ 0, nonzero blocks all index-sharing",
      np.allclose(D, D.conj().T) and np.allclose(T.Jop(D), D) and
      np.linalg.norm(gam @ D + D @ gam) < 1e-12 and res1 < 1e-11
      and not badblocks,
      f"order-one residual {res1:.1e}, bad blocks {badblocks}")

A1, A1o, A2 = fluctuations(T, D)
nA2 = np.linalg.norm(A2)
b_r = T.rand_a()
ncomm = np.linalg.norm(comm(A1, T.pio(b_r)))
check("B2 order-one holds => [A1, pio(b)] = 0 and A2 = 0 identically",
      nA2 < 1e-10 and ncomm < 1e-10,
      f"||A2|| = {nA2:.1e}, ||[A1,pio(b)]|| = {ncomm:.1e}")

# order-one-VIOLATING D0: add a generic block (0,1)<-(1,0) (shares no index)
V = np.zeros((T.dim, T.dim), complex)
set_block(T, V, (0, 1), (1, 0), rand_c(4))
Dv = D + V + V.conj().T
res2 = max(np.linalg.norm(comm(comm(Dv, T.pi(T.rand_a())), T.pio(T.rand_a())))
           for _ in range(60))
A1v, A1ov, A2v = fluctuations(T, Dv)
supp_v = {(x, y) for x in T.comps for y in T.comps
          if np.abs(T.block(Dv, x, y)).max() > 0}
worst_v = max(max_block_outside(T, M, supp_v) for M in (A1v, A1ov, A2v))
check("B3 violating D0: order-one fails, A2 != 0 generically",
      res2 > 0.1 and np.linalg.norm(A2v) > 1e-3,
      f"residual {res2:.2f}, ||A2|| = {np.linalg.norm(A2v):.2f}")
check("B4 violating D0: block support of A1, A1~, A2 still inside supp(Dv)",
      worst_v == 0.0, f"max outside = {worst_v:.1e}")
# Jacobi identity as operators, in the violating case (both sides nonzero)
b_r = T.rand_a()
LHS = comm(A1v, T.pio(b_r))
RHS = np.zeros_like(Dv)
for a in algebra_basis(T):
    for bb in algebra_basis(T):
        RHS += T.pi(a) @ comm(comm(Dv, T.pi(bb)), T.pio(b_r))
check("B5 Jacobi: [A1,pio(b)] = sum pi(a) [[D0,pi(b)],pio(b)] as operators",
      np.linalg.norm(LHS - RHS) < 1e-10 and np.linalg.norm(LHS) > 1e-2,
      f"diff {np.linalg.norm(LHS - RHS):.1e}, ||LHS|| = "
      f"{np.linalg.norm(LHS):.2f}")

# =====================================================================
# Part C -- Theorem D for matrix summands (disconnected component groups)
# =====================================================================
print("\n== Part C: Theorem D, matrix summands ==")
for sizes, mult, groups, label in [
        ([2, 2], MULT22, [{(0, 0), (0, 1)}, {(1, 0), (1, 1)}], "M2+M2"),
        ([1, 1, 2], {(i, j): (2 if i == j else 1)
                     for i in range(3) for j in range(3)},
         [{(0, 0), (0, 2), (2, 0), (2, 2)}, {(1, 1), (1, 2), (2, 1)}],
         "C+C+M2")]:
    Tc = Triple(sizes, mult)
    X = np.zeros((Tc.dim, Tc.dim), complex)
    for x in Tc.comps:
        for y in Tc.comps:
            if any(x in G and y in G for G in groups):
                set_block(Tc, X, x, y,
                          rand_c(Tc.cdim[x], Tc.cdim[y]))
    D0 = X + X.conj().T
    A1c, A1oc, A2c = fluctuations(Tc, D0)
    supp_c = {(x, y) for x in Tc.comps for y in Tc.comps
              if np.abs(Tc.block(D0, x, y)).max() > 0}
    worst_c = max(max_block_outside(Tc, M, supp_c)
                  for M in (A1c, A1oc, A2c))
    inside = max(np.abs(Tc.block(A1c, x, y)).max()
                 for (x, y) in supp_c)
    check(f"C  Theorem D ({label}): no A1/A1~/A2 block between disconnected "
          "component groups", worst_c == 0.0 and inside > 0.1,
          f"max cross-group = {worst_c:.1e}, max within-group A1 entry "
          f"= {inside:.2f}")

# =====================================================================
# Part D -- fluctuation multiplet on an existing link
# =====================================================================
print("\n== Part D: multiplet on a link: matrix summands vs C^4 ==")
# C^4 (Note I): (A1)_13 = kappa * sum_j a_j[1] (b_j[3] - b_j[1]) -- one complex
# number's worth of freedom: a pure rescaling of the single entry.
D = D4(0.5)
vals = []
worst = 0.0
for _ in range(30):
    A1 = np.zeros((4, 4), complex)
    pred = 0.0
    for _ in range(8):
        a, b = rand_v(4), rand_v(4)
        A1 += np.diag(a) @ comm(D, np.diag(b))
        pred += a[0] * (b[2] - b[0])
    worst = max(worst, abs(A1[0, 2] - 0.5 * pred))
    vals.append(A1[0, 2] / 0.5)
vals = np.array(vals)
check("D1 C^4 (1,3) link: (A1)_13 = kappa * (one complex scalar); "
      "fluctuation space on the link has dim_C = 1 (rescaling only)",
      worst < 1e-12 and vals.real.std() > 0.1 and vals.imag.std() > 0.1,
      f"formula err {worst:.1e}, Re/Im std of (A1)_13/kappa: "
      f"{vals.real.std():.2f}/{vals.imag.std():.2f}")

# Matrix case: A = C+C+M2, mixed components x=(3,1), y=(3,2) (1-indexed),
# i.e. (2,0), (2,1) 0-indexed; both share the left M2 index.
Tm = Triple([1, 1, 2], {(i, j): (2 if i == j else 1)
                        for i in range(3) for j in range(3)})
Mm = np.array([[1.2, 0.3], [0.0, 0.7]], complex)
D0 = np.zeros((Tm.dim, Tm.dim), complex)
set_block(Tm, D0, (2, 0), (2, 1), Mm)
set_block(Tm, D0, (2, 1), (2, 0), Mm.conj().T)
basis_m = algebra_basis(Tm)
pairs_m = [(a, b) for a in basis_m for b in basis_m]


def sample_rank(which):
    rows = []
    for _ in range(40):
        acc = np.zeros((Tm.dim, Tm.dim), complex)
        for (a, b) in pairs_m:
            c = rng.normal() + 1j * rng.normal()
            if which == "A1":
                acc += c * (Tm.pi(a) @ comm(D0, Tm.pi(b)))
            else:
                acc += c * (Tm.pio(a) @ comm(D0, Tm.pio(b)))
        rows.append(Tm.block(acc, (2, 0), (2, 1)).reshape(-1))
    sv = np.linalg.svd(np.array(rows), compute_uv=False)
    return int((sv > 1e-8).sum()), sv


r1, _ = sample_rank("A1")
r1o, _ = sample_rank("A1o")
check("D2 mixed (M2,C) link: A1 fluctuation space on the link is the full "
      "M2 (dim_C = 4) -- a multiplet, not a rescaling", r1 == 4,
      f"rank = {r1}")
check("D3 same link: J-copy A1~ contributes only scalar multiples of M "
      "(dim_C = 1) on this block", r1o == 1, f"rank = {r1o}")

# =====================================================================
# Part E -- Caveat 1: entrywise vs bimodule-block support
# =====================================================================
print("\n== Part E: Caveat 1 demonstration ==")
Te = Triple([2, 2], MULT22)
x = (0, 1)  # one bimodule component, dim 4
E11 = np.zeros((2, 2), complex)
E11[0, 0] = 1.0
B0 = np.kron(E11, E11)  # single nonzero entry inside the (x,x) block
D0 = np.zeros((Te.dim, Te.dim), complex)
set_block(Te, D0, x, x, B0)
A1e, _, _ = fluctuations(Te, D0)
blk = Te.block(A1e, x, x)
mask = np.abs(B0) == 0
gained = np.abs(blk[mask]).max()
supp_e = {(u, v) for u in Te.comps for v in Te.comps
          if np.abs(Te.block(D0, u, v)).max() > 0}
outside_e = max_block_outside(Te, A1e, supp_e)
check("E1 fluctuation populates previously-zero ENTRIES inside the nonzero "
      "block (x,x), while every zero BLOCK stays exactly zero",
      gained > 0.1 and outside_e == 0.0,
      f"max gained entry inside block = {gained:.2f} "
      f"(e.g. entry ((1,1),(2,1)) of the block: {abs(blk[0, 2]):.2f}, "
      f"was 0); max outside supp_B(D0) = {outside_e:.1e}")

print("\nALL CHECKS PASSED" if ok else "\nSOME CHECKS FAILED")
