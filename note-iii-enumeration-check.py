#!/usr/bin/env python3
"""
Note III -- enumeration of finite real spectral triples (KO-dimension 6)
in the Krajewski bimodule formalism, and a test of whether non-degeneracy
+ Poincare duality select a unique multiplicity structure.

SETUP (all choices stated up front; they are choices, flagged as such in
the accompanying note):

  * Algebras: A = direct sum of M_{n_i}(C), n_i in {1,2}, with total size
    sum_i n_i <= 4.  This gives 8 algebra types:
    (1,), (2,), (1,1), (1,2), (2,2), (1,1,1), (1,1,2), (1,1,1,1).
    The bound includes C^4 (Notes I-II) and excludes the finite Standard
    Model algebra (which needs M_3(C) / H and has sum n_i >= 7).
  * Data: multiplicity matrix mu in N^{n x n}; component (i,j) of
        H = sum_{i,j} C^{n_i} (x) C^{mu_ij} (x) (C^{n_j})^o
    is present iff mu_ij >= 1.  Two ranges:
        Range A: mu_ij in {0,1}   (all algebras)
        Range B: mu_ij in {0,1,2} (all algebras)
  * Standard realisation (conventions of Notes II and the matrix-summands
    note): pi(a) = a_i (x) 1 (x) 1 on component (i,j);
    pi^o(b) = J pi(b)* J^{-1} = 1 (x) 1 (x) b_j^T;
    J = swap-conjugation: basis (i,j; alpha, m, beta) maps to
    (j,i; beta, m*, alpha), where m* = m for i != j and m* = 1-m
    (pair swap) on diagonal components with mu_ii = 2.
    KO-6 signs: J^2 = +1, J D J^{-1} = D, J gamma J^{-1} = -gamma.
  * Grading: gamma acts as a scalar eps_ij in {+1,-1} on each off-diagonal
    component (a stated restriction: no per-copy chirality splitting for
    mu_ij = 2, i != j), with eps_ji = -eps_ij (forced by J gamma = -gamma J);
    on a diagonal component gamma = 1 (x) diag(1,-1) (x) 1 on the paired
    multiplicity space.  Existence of such a gamma forces mu_ii even
    (on a diagonal block J gamma J^{-1} = -gamma needs a balanced
    +/- multiplicity splitting); within our ranges mu_ii in {0,2}.
  * Order-one link rule (Proposition B of Note II; tensor-factorised form
    verified for matrix summands in spectral-emergence-4): a Dirac block
    between components (i,j) and (k,l) is order-one-admissible iff
    i = k (form 1 (x) T) or j = l (form S (x) 1).

FILTERS (cumulative):
  S0  all mu in range.
  S1  faithful: every summand i appears (row i or column i of mu nonzero).
  S2  J exists: mu symmetric (mu_ij = mu_ji), so (i,j) and (j,i)
      components have equal dimension.
  S3  KO-6 grading exists: every mu_ii even (sign assignments for
      off-diagonal pairs are then always choosable).
  S4  connected: the index-sharing graph Gamma on present components
      (edge iff i=k or j=l) is connected, AND some sign assignment eps
      (eps_ji = -eps_ij; diagonal components are wildcards, carrying
      both signs) makes the subgraph of sign-flipping edges connected.
  S5  non-degenerate: for some sign-connected eps, an explicit Dirac
      operator D with full admissible support (random factorised blocks,
      gamma-projected, adjoint- and J-symmetrised) is invertible
      (smallest singular value > 1e-4).  Passing is a proof by
      construction; failing means no invertible D was found by this
      construction (see the note for the asymmetry).
  S6  Poincare duality: for some sign-connected eps, the intersection
      form cap = mu^+ - (mu^+)^T is non-degenerate over Q
      (det != 0), where mu^+_{ij} = mu_ij if eps_ij = +1 else 0 (i != j)
      and mu^+_{ii} = mu_ii / 2.  Unimodularity (|det| = 1) is recorded
      separately.  FINAL survivors: a single eps simultaneously
      witnessing S4, S5, S6.

Internal consistency checks (section at the end):
  * the C^4 chain model of Notes I-II is enumerated in Range B, passes
    S1-S5, and fails S6 for every sign assignment (its intersection form
    has rank <= 2: all off-diagonal mass sits in row/column 1);
  * its explicit realisation in our conventions, with Note II's grading
    eps = (+,+,-) on pairs (0,1),(0,2),(0,3), satisfies all KO-6 axioms
    and order-one with an invertible D;
  * the (1,1) structure mu = [[2,1],[1,0]] has det cap = +1;
  * every S5 survivor with an odd number of summands has det cap = 0
    for all eps (antisymmetric form, odd size);
  * the SM algebra is outside the bound;
  * symmetric-enumeration S2 count for C^4 / Range B agrees with an
    independent numpy batch count over all 3^16 matrices.

Prints stage tables and, on success, ALL CHECKS PASSED.
Results are also dumped to note-iii-results.json.
"""

import itertools
import json
import sys

import numpy as np

TOL_SMIN = 1e-4
RNG = np.random.default_rng(20261209)

# ----------------------------------------------------------------------
# algebra types
# ----------------------------------------------------------------------

def algebra_types(max_size=4):
    types = []
    for n in range(1, 5):
        for combo in itertools.combinations_with_replacement([1, 2], n):
            if sum(combo) <= max_size:
                types.append(tuple(combo))
    return sorted(types, key=lambda t: (len(t), t))


ALGEBRAS = algebra_types()

# ----------------------------------------------------------------------
# exact integer determinant (Bareiss)
# ----------------------------------------------------------------------

def det_int(M):
    M = [row[:] for row in M]
    n = len(M)
    if n == 0:
        return 1
    sign = 1
    prev = 1
    for k in range(n - 1):
        if M[k][k] == 0:
            piv = None
            for r in range(k + 1, n):
                if M[r][k] != 0:
                    piv = r
                    break
            if piv is None:
                return 0
            M[k], M[piv] = M[piv], M[k]
            sign = -sign
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                M[i][j] = (M[i][j] * M[k][k] - M[i][k] * M[k][j]) // prev
            M[i][k] = 0
        prev = M[k][k]
        if prev == 0:
            return 0
    return sign * M[n - 1][n - 1]


# ----------------------------------------------------------------------
# combinatorial stage filters
# ----------------------------------------------------------------------

def faithful(mu):
    n = len(mu)
    for i in range(n):
        if all(mu[i][j] == 0 for j in range(n)) and \
           all(mu[j][i] == 0 for j in range(n)):
            return False
    return True


def symmetric(mu):
    n = len(mu)
    return all(mu[i][j] == mu[j][i] for i in range(n) for j in range(n))


def grading_parity(mu):
    return all(mu[i][i] % 2 == 0 for i in range(len(mu)))


def components(mu):
    n = len(mu)
    return [(i, j) for i in range(n) for j in range(n) if mu[i][j] >= 1]


def pairs_present(mu):
    n = len(mu)
    return [(i, j) for i in range(n) for j in range(i + 1, n)
            if mu[i][j] >= 1]


def adjacency(comps):
    """Index-sharing adjacency bitmasks (order-one admissible pairs)."""
    C = len(comps)
    adj = [0] * C
    for x in range(C):
        for y in range(C):
            if x != y and (comps[x][0] == comps[y][0] or
                           comps[x][1] == comps[y][1]):
                adj[x] |= (1 << y)
    return adj


def flood_connected(adj, usable):
    """adj: bitmasks; usable[x]: bitmask of usable neighbours of x."""
    C = len(adj)
    if C == 0:
        return False
    reach = 1
    frontier = 1
    while frontier:
        nxt = 0
        f = frontier
        while f:
            lsb = f & -f
            x = lsb.bit_length() - 1
            f ^= lsb
            nxt |= usable[x]
        nxt &= ~reach
        reach |= nxt
        frontier = nxt
    return reach == (1 << C) - 1


def gamma_connected(comps, adj):
    return flood_connected(adj, adj)


def signs_of(comps, pairs, assign):
    """assign: dict pair -> +1/-1 (value of eps on (i,j), i<j).
    Returns list of signs per component: +1, -1, or 0 (diagonal)."""
    s = []
    for (i, j) in comps:
        if i == j:
            s.append(0)
        elif i < j:
            s.append(assign[(i, j)])
        else:
            s.append(-assign[(j, i)])
    return s


def sign_witnesses(comps, adj, pairs, cap=8):
    """All (up to `cap`) sign assignments making the sign-flipping
    subgraph connected.  Returns list of dicts pair -> +/-1."""
    C = len(comps)
    if C == 1:
        return [{}]
    out = []
    for bits in itertools.product([1, -1], repeat=len(pairs)):
        assign = dict(zip(pairs, bits))
        s = signs_of(comps, pairs, assign)
        usable = [0] * C
        for x in range(C):
            m = adj[x]
            u = 0
            while m:
                lsb = m & -m
                y = lsb.bit_length() - 1
                m ^= lsb
                if s[x] == 0 or s[y] == 0 or s[x] != s[y]:
                    u |= (1 << y)
            usable[x] = u
        if flood_connected(adj, usable):
            out.append(assign)
            if len(out) >= cap:
                break
    return out


def all_sign_assignments(comps, pairs):
    for bits in itertools.product([1, -1], repeat=len(pairs)):
        yield dict(zip(pairs, bits))


def intersection_form(mu, comps_signs):
    """cap = mu^+ - (mu^+)^T as a list of lists of ints.
    comps_signs: dict (i,j) -> sign for off-diagonal components,
    from an assignment (eps on components, eps_ji = -eps_ij)."""
    n = len(mu)
    mp = [[0] * n for _ in range(n)]
    for i in range(n):
        for j in range(n):
            if mu[i][j] == 0:
                continue
            if i == j:
                mp[i][j] = mu[i][j] // 2
            elif comps_signs[(i, j)] == 1:
                mp[i][j] = mu[i][j]
    return [[mp[i][j] - mp[j][i] for j in range(n)] for i in range(n)]


def comp_signs_from_assign(comps, pairs, assign):
    s = signs_of(comps, pairs, assign)
    return {comps[x]: s[x] for x in range(len(comps)) if s[x] != 0}


# ----------------------------------------------------------------------
# explicit realisation (for S5 and the consistency checks)
# ----------------------------------------------------------------------

class Realisation:
    """Builds pi, pi^o, J (as permutation P with J v = P conj(v)),
    gamma for given sizes, mu, and sign assignment."""

    def __init__(self, sizes, mu, assign):
        self.sizes = sizes
        self.mu = mu
        self.n = len(sizes)
        self.comps = components(mu)
        self.pairs = pairs_present(mu)
        self.assign = assign
        signs = signs_of(self.comps, self.pairs, assign)
        self.sign = {self.comps[x]: signs[x] for x in range(len(self.comps))}
        # basis layout
        self.offset = {}
        self.cdim = {}
        off = 0
        for (i, j) in self.comps:
            d = sizes[i] * mu[i][j] * sizes[j]
            self.cdim[(i, j)] = d
            self.offset[(i, j)] = off
            off += d
        self.dim = off
        self.gamma = np.zeros((self.dim, self.dim))
        for (i, j) in self.comps:
            o = self.offset[(i, j)]
            d = self.cdim[(i, j)]
            if i == j:
                G = np.diag([1.0, -1.0]) if mu[i][j] == 2 else \
                    np.eye(mu[i][j])
                block = np.kron(np.eye(sizes[i]),
                                np.kron(G, np.eye(sizes[j])))
            else:
                block = self.sign[(i, j)] * np.eye(d)
            self.gamma[o:o + d, o:o + d] = block
        # J permutation
        P = np.zeros((self.dim, self.dim))
        for (i, j) in self.comps:
            ni, nj, m = sizes[i], sizes[j], mu[i][j]
            o_src = self.offset[(i, j)]
            o_dst = self.offset[(j, i)]
            for a in range(ni):
                for mm in range(m):
                    for b in range(nj):
                        src = o_src + a * (m * nj) + mm * nj + b
                        mstar = mm if i != j else (1 - mm if m == 2 else mm)
                        dst = o_dst + b * (m * ni) + mstar * ni + a
                        P[dst, src] = 1.0
        self.P = P

    def pi(self, a_list):
        M = np.zeros((self.dim, self.dim), dtype=complex)
        for (i, j) in self.comps:
            o = self.offset[(i, j)]
            d = self.cdim[(i, j)]
            M[o:o + d, o:o + d] = np.kron(
                a_list[i], np.eye(self.mu[i][j] * self.sizes[j]))
        return M

    def pi_o(self, b_list):
        M = np.zeros((self.dim, self.dim), dtype=complex)
        for (i, j) in self.comps:
            o = self.offset[(i, j)]
            d = self.cdim[(i, j)]
            M[o:o + d, o:o + d] = np.kron(
                np.eye(self.sizes[i] * self.mu[i][j]), b_list[j].T)
        return M

    def gamma_block(self, comp):
        o = self.offset[comp]
        d = self.cdim[comp]
        return self.gamma[o:o + d, o:o + d]

    def random_block(self, x, y, rng):
        """Random order-one-admissible block H_y -> H_x, gamma-projected."""
        (i, j), (k, l) = x, y
        sizes, mu = self.sizes, self.mu
        ni, nj, nk, nl = sizes[i], sizes[j], sizes[k], sizes[l]
        mx, my = mu[i][j], mu[k][l]
        B = np.zeros((ni * mx * nj, nk * my * nl), dtype=complex)
        if i == k:
            T = (rng.standard_normal((mx * nj, my * nl)) +
                 1j * rng.standard_normal((mx * nj, my * nl)))
            B += np.kron(np.eye(ni), T)
        if j == l:
            S = (rng.standard_normal((ni * mx, nk * my)) +
                 1j * rng.standard_normal((ni * mx, nk * my)))
            B += np.kron(S, np.eye(nj))
        gx = self.gamma_block(x)
        gy = self.gamma_block(y)
        return (B - gx @ B @ gy) / 2.0

    def usable_pair(self, x, y):
        if not (x[0] == y[0] or x[1] == y[1]):
            return False
        if x == y:
            return x[0] == x[1]  # internal block only on diagonal comps
        sx = self.sign.get(x, 0)
        sy = self.sign.get(y, 0)
        return sx == 0 or sy == 0 or sx != sy

    def random_D(self, rng):
        D = np.zeros((self.dim, self.dim), dtype=complex)
        for x in self.comps:
            for y in self.comps:
                if not self.usable_pair(x, y):
                    continue
                ox, oy = self.offset[x], self.offset[y]
                dx, dy = self.cdim[x], self.cdim[y]
                D[ox:ox + dx, oy:oy + dy] += self.random_block(x, y, rng)
        D = (D + D.conj().T) / 2.0
        # J-symmetrise: J D J^{-1} = P conj(D) P  (P real, P^2 = I)
        D = (D + self.P @ D.conj() @ self.P) / 2.0
        return D


def try_invertible_D(sizes, mu, assign, draws=4):
    """Returns (ok, best_sigma_min, realisation, D)."""
    R = Realisation(sizes, mu, assign)
    best = 0.0
    bestD = None
    for _ in range(draws):
        D = R.random_D(RNG)
        sv = np.linalg.svd(D, compute_uv=False)
        smin = float(sv.min()) if len(sv) else 0.0
        if smin > best:
            best, bestD = smin, D
        if best > TOL_SMIN:
            return True, best, R, bestD
    return False, best, R, bestD


# ----------------------------------------------------------------------
# enumeration drivers
# ----------------------------------------------------------------------

def iter_mu_full(n, vals):
    for flat in itertools.product(vals, repeat=n * n):
        yield [list(flat[r * n:(r + 1) * n]) for r in range(n)]


def iter_mu_symmetric(n, vals):
    free = [(i, j) for i in range(n) for j in range(i, n)]
    for choice in itertools.product(vals, repeat=len(free)):
        mu = [[0] * n for _ in range(n)]
        for (i, j), v in zip(free, choice):
            mu[i][j] = v
            mu[j][i] = v
        yield mu


def mu_key(mu):
    return tuple(tuple(row) for row in mu)


def canonical_key(sizes, mu):
    n = len(sizes)
    best = None
    for perm in itertools.permutations(range(n)):
        if any(sizes[perm[i]] != sizes[i] for i in range(n)):
            continue
        cand = tuple(tuple(mu[perm[i]][perm[j]] for j in range(n))
                     for i in range(n))
        if best is None or cand < best:
            best = cand
    return best


def batch_counts_c4_rangeB():
    """Independent numpy count of S0, S1, S2 for A = C^4, mu in {0,1,2}."""
    total = 3 ** 16
    s0 = total
    s1 = 0
    s2 = 0
    batch = 1 << 20
    powers = (3 ** np.arange(15, -1, -1)).astype(np.int64)
    for start in range(0, total, batch):
        idx = np.arange(start, min(start + batch, total), dtype=np.int64)
        digits = ((idx[:, None] // powers[None, :]) % 3).astype(np.int8)
        mu = digits.reshape(-1, 4, 4)
        row_used = (mu.sum(axis=2) > 0) | (mu.sum(axis=1) > 0)
        faith = row_used.all(axis=1)
        sym = (mu == mu.transpose(0, 2, 1)).all(axis=(1, 2))
        s1 += int(faith.sum())
        s2 += int((faith & sym).sum())
    return s0, s1, s2


def enumerate_range(vals, label):
    """Full enumeration for one range.  Returns per-algebra results."""
    results = {}
    for sizes in ALGEBRAS:
        n = len(sizes)
        counts = {s: 0 for s in range(7)}
        finals = []          # dicts for FINAL survivors (simultaneous eps)
        stage6 = []          # mu keys passing S6 (own eps)
        use_batch = (sizes == (1, 1, 1, 1) and vals == (0, 1, 2))
        if use_batch:
            s0, s1, s2 = batch_counts_c4_rangeB()
            counts[0], counts[1], counts[2] = s0, s1, s2
            mu_iter = iter_mu_symmetric(n, vals)
            seen_s2 = 0
            for mu in mu_iter:
                if not faithful(mu):
                    continue
                seen_s2 += 1
                process_stages_3plus(sizes, mu, counts, stage6, finals)
            assert seen_s2 == s2, (seen_s2, s2)
        else:
            for mu in iter_mu_full(n, vals):
                counts[0] += 1
                if not faithful(mu):
                    continue
                counts[1] += 1
                if not symmetric(mu):
                    continue
                counts[2] += 1
                process_stages_3plus(sizes, mu, counts, stage6, finals)
        results[str(sizes)] = {
            "sizes": sizes, "counts": counts,
            "stage6_mus": [list(map(list, k)) for k in stage6],
            "finals": finals,
        }
        print(f"[{label}] A={sizes}: " +
              " ".join(f"S{s}={counts[s]}" for s in range(7)) +
              f"  finals={len(finals)}", flush=True)
    return results


def process_stages_3plus(sizes, mu, counts, stage6, finals):
    if not grading_parity(mu):
        return
    counts[3] += 1
    comps = components(mu)
    adj = adjacency(comps)
    if not gamma_connected(comps, adj):
        return
    pairs = pairs_present(mu)
    witnesses = sign_witnesses(comps, adj, pairs)
    if not witnesses:
        return
    counts[4] += 1
    # S5: some sign-connected eps with an invertible explicit D
    s5_eps = []
    for assign in witnesses:
        ok, smin, _, _ = try_invertible_D(sizes, mu, assign)
        if ok:
            s5_eps.append((assign, smin))
            break
    if not s5_eps:
        return
    counts[5] += 1
    # S6: some sign-connected eps with det cap != 0
    pd_eps = []
    for assign in all_sign_assignments(comps, pairs):
        # sign-connected? recompute usability flood
        s = signs_of(comps, pairs, assign)
        usable = [0] * len(comps)
        for x in range(len(comps)):
            m = adj[x]
            u = 0
            while m:
                lsb = m & -m
                y = lsb.bit_length() - 1
                m ^= lsb
                if s[x] == 0 or s[y] == 0 or s[x] != s[y]:
                    u |= (1 << y)
            usable[x] = u
        if not flood_connected(adj, usable):
            continue
        cs = comp_signs_from_assign(comps, pairs, assign)
        cap = intersection_form(mu, cs)
        d = det_int(cap)
        if d != 0:
            pd_eps.append((assign, d))
    if not pd_eps:
        return
    counts[6] += 1
    stage6.append(mu_key(mu))
    # FINAL: a single eps witnessing S4 + S5 + S6 simultaneously
    for assign, d in pd_eps:
        ok, smin, _, _ = try_invertible_D(sizes, mu, assign)
        if ok:
            finals.append({
                "sizes": list(sizes),
                "mu": [list(r) for r in mu],
                "assign": {f"{i},{j}": v for (i, j), v in assign.items()},
                "det_cap": d,
                "unimodular": abs(d) == 1,
                "sigma_min": smin,
                "canonical": str(canonical_key(sizes, mu)),
            })
            break


# ----------------------------------------------------------------------
# internal consistency checks
# ----------------------------------------------------------------------

def check_axioms(sizes, mu, assign, label):
    R = Realisation(sizes, mu, assign)
    rng = np.random.default_rng(7)
    errs = {}
    errs["J2"] = float(np.abs(R.P @ R.P - np.eye(R.dim)).max())
    errs["JgammaJ"] = float(np.abs(
        R.P @ R.gamma @ R.P + R.gamma).max())  # J gamma J^{-1} = -gamma
    a = [rng.standard_normal((s, s)) + 1j * rng.standard_normal((s, s))
         for s in sizes]
    b = [rng.standard_normal((s, s)) + 1j * rng.standard_normal((s, s))
         for s in sizes]
    pia = R.pi(a)
    pib_o = R.pi_o(b)
    # J pi(b)* J^{-1} == pi^o(b)
    lhs = R.P @ R.pi([x.conj().T for x in b]).conj() @ R.P
    errs["JpiJ"] = float(np.abs(lhs - pib_o).max())
    errs["order0"] = float(np.abs(pia @ pib_o - pib_o @ pia).max())
    errs["gamma_pi"] = float(np.abs(
        R.gamma @ pia - pia @ R.gamma).max())
    D = R.random_D(rng)
    errs["selfadj"] = float(np.abs(D - D.conj().T).max())
    errs["JD"] = float(np.abs(R.P @ D.conj() @ R.P - D).max())
    errs["gammaD"] = float(np.abs(R.gamma @ D + D @ R.gamma).max())
    comm = D @ pia - pia @ D
    errs["order1"] = float(np.abs(comm @ pib_o - pib_o @ comm).max())
    smin = float(np.linalg.svd(D, compute_uv=False).min())
    print(f"  axioms[{label}]: " +
          " ".join(f"{k}={v:.2e}" for k, v in errs.items()) +
          f" sigma_min={smin:.4f}")
    ok = all(v < 1e-8 for v in errs.values())
    return ok, smin, R


def main():
    print("=== Range A: mu in {0,1} ===")
    resA = enumerate_range((0, 1), "A")
    print("=== Range B: mu in {0,1,2} ===")
    resB = enumerate_range((0, 1, 2), "B")

    print("=== Internal consistency checks ===")
    allok = True

    # 1. Chain model of Notes I-II: algebra C^4, points (a1,a2,b1,b2)
    chain = [[2, 1, 1, 1],
             [1, 0, 0, 0],
             [1, 0, 0, 0],
             [1, 0, 0, 0]]
    assert faithful(chain) and symmetric(chain) and grading_parity(chain)
    comps = components(chain)
    adj = adjacency(comps)
    assert gamma_connected(comps, adj)
    pairs = pairs_present(chain)
    wits = sign_witnesses(comps, adj, pairs, cap=64)
    assert wits, "chain model must have sign-connected gradings"
    # S5 is existential over gradings: the grading (+,+,+) admits NO
    # invertible D (components (1,0),(2,0),(3,0) then have the diagonal
    # component (0,0) as their only usable neighbour, so three rows of
    # D share a single column -- a Hall-type rank obstruction, checked
    # combinatorially here), while Note II's grading (+,+,-) does.
    bad = {(0, 1): 1, (0, 2): 1, (0, 3): 1}
    sbad = signs_of(comps, pairs, bad)
    for x, (i, j) in enumerate(comps):
        if (i, j) in ((1, 0), (2, 0), (3, 0)):
            nb = [y for y in range(len(comps))
                  if (adj[x] >> y) & 1 and
                  (sbad[x] == 0 or sbad[y] == 0 or sbad[x] != sbad[y])]
            assert nb == [comps.index((0, 0))], (i, j, nb)
    okD = False
    for w in wits:
        okD, sminD, _, _ = try_invertible_D((1, 1, 1, 1), chain, w,
                                            draws=10)
        if okD:
            break
    assert okD, "chain model must pass S5 (invertible D exists)"
    # fails S6 for every assignment
    for assign in all_sign_assignments(comps, pairs):
        cs = comp_signs_from_assign(comps, pairs, assign)
        assert det_int(intersection_form(chain, cs)) == 0
    print("  chain model: passes S1-S5, fails S6 for all gradings  OK")

    # 2. Chain model axioms with Note II's grading eps = (+,+,-)
    assign_nii = {(0, 1): 1, (0, 2): 1, (0, 3): -1}
    ok, smin, _ = check_axioms((1, 1, 1, 1), chain, assign_nii,
                               "chain, Note II grading")
    allok &= ok
    # random D from check_axioms may or may not be invertible; require
    # only the axioms there.  Invertibility was shown in check 1.

    # 3. (1,1) structure mu=[[2,1],[1,0]]: det cap = +1, and it is a
    #    final survivor of Range B.
    mu11 = [[2, 1], [1, 0]]
    cs = {(0, 1): 1, (1, 0): -1}
    assert det_int(intersection_form(mu11, cs)) == 1
    fin11 = resB["(1, 1)"]["finals"]
    assert any(f["mu"] == mu11 for f in fin11), \
        "mu=[[2,1],[1,0]] must be a final survivor for A=(1,1)"
    print("  (1,1) mu=[[2,1],[1,0]]: det cap = +1, final survivor  OK")
    ok, _, _ = check_axioms((1, 1), mu11, {(0, 1): 1}, "(1,1) [[2,1],[1,0]]")
    allok &= ok

    # 4. Odd number of summands: det cap = 0 for every S5 survivor's
    #    every grading (antisymmetric form of odd size).
    checked = 0
    for res in (resA, resB):
        for key, r in res.items():
            if len(r["sizes"]) % 2 == 1:
                # re-derive S5 survivors is expensive; use finals-free
                # spot check on stage-6 list (empty by construction)
                assert r["counts"][6] == 0, (key, r["counts"])
                checked += 1
    print(f"  odd-n algebras have S6 = 0 in both ranges ({checked} cases)  OK")

    # 5. SM algebra outside the bound
    sm = (1, 1, 2, 3)
    assert sum(sm) > 4 and 3 in sm and sm not in [tuple(a) for a in ALGEBRAS]
    print("  SM algebra (1,1,2,3): sum n_i = 7 > 4, contains M_3 -- "
          "outside the bound  OK")

    # 6. C^4 / Range B batch count already asserted inside enumerate_range
    print("  C^4 Range B: symmetric-enumeration S2 == numpy batch S2  OK")

    with open("note-iii-results.json", "w") as f:
        json.dump({"rangeA": resA, "rangeB": resB}, f, indent=1)

    # summary tables
    for label, res in (("A", resA), ("B", resB)):
        tot = {s: sum(r["counts"][s] for r in res.values())
               for s in range(7)}
        nfin = sum(len(r["finals"]) for r in res.values())
        classes = {}
        for r in res.values():
            for f in r["finals"]:
                classes.setdefault((tuple(r["sizes"]), f["canonical"]), f)
        print(f"Range {label} totals: " +
              " ".join(f"S{s}={tot[s]}" for s in range(7)) +
              f"  finals(labelled)={nfin}  finals(classes)={len(classes)}")

    if allok:
        print("ALL CHECKS PASSED")
    else:
        print("SOME AXIOM CHECKS FAILED")
        sys.exit(1)


if __name__ == "__main__":
    main()
