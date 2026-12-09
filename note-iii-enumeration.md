# Note III: Which Diagrams? — An Enumeration of Small KO-6 Multiplicity Structures, and Whether Poincaré Duality Selects One

**Status.** Working preprint — not peer-reviewed. All counts below are
produced by `note-iii-enumeration-check.py` (prints ALL CHECKS PASSED);
the full survivor data (witness gradings, σ_min values) are in
`note-iii-results.json`. This note answers Open Problem 2 of Note II
("Spectral Emergence II", §4): *classify the multiplicity structures
that give a connected diagram with an even grading and KO-6, and ask
whether any principle selects one.* The candidate principles tested
are non-degeneracy and Poincaré duality, as proposed when the problem
was posed.

**Why this question.** Note II's Theorem D (independently verified,
including for matrix summands, in `matrix-summands-note.md`) says that
inner fluctuations — first order, real-structure copies, and the
second-order terms of the first-order-free formalism — never create a
Dirac-operator link between bimodule components that are disconnected
in D₀. A connected diagram's links are therefore *data*: a mixed
bimodule component present in ℋ, with a nonzero entry of D. Open
Problem 2 asks the natural next question: is the data itself forced?
Does any standard axiom, applied to the finite list of possible
multiplicity structures, leave only one standing?

**Short answer.** No — not within the bound and ranges enumerated
here, and the way it fails is informative. The filters do heavy work
(Range B: 43,086,336 multiplicity matrices → 8,648 labelled survivors,
a cut by a factor of ≈ 5×10³; Poincaré duality annihilates every
algebra with an odd number of summands and kills the Notes I–II chain
model, which passes every other filter). But they do not select a
unique structure: with multiplicities in {0,1} exactly **2**
isomorphism classes survive (both on ℂ⁴); with multiplicities in
{0,1,2} exactly **496** classes survive (83 of them unimodular).
Uniqueness would need input beyond non-degeneracy + Poincaré duality.

---

## 1. Setup — stated up front, choices flagged

**Algebras.** 𝒜 = ⊕_{i=1}^n M_{n_i}(ℂ) with n_i ∈ {1, 2} and total
size Σn_i ≤ 4. This bound is a *choice*, made so the enumeration is
finite and complete within it. It gives 8 algebra types:

(1), (2), (1,1), (1,2), (2,2), (1,1,1), (1,1,2), (1,1,1,1) = ℂ⁴.

It includes the ℂ⁴ chain model of Notes I–II. It **excludes the
finite Standard Model algebra**: in complex form that is
ℂ ⊕ ℂ ⊕ M₂(ℂ) ⊕ M₃(ℂ), with Σn_i = 7 > 4 and an M₃ summand outside
the {ℂ, M₂} class. No SM-like diagram is enumerated here, and nothing
below should be read as a statement about it.

**Data.** A multiplicity matrix μ ∈ M_n(ℕ). The Hilbert space is the
Krajewski bimodule space

ℋ = ⊕_{i,j} ℂ^{n_i} ⊗ ℂ^{μ_ij} ⊗ (ℂ^{n_j})°,

with component (i,j) present iff μ_ij ≥ 1. Two ranges are enumerated
separately: **Range A**, μ_ij ∈ {0,1} (all 8 algebras), and
**Range B**, μ_ij ∈ {0,1,2} (all 8 algebras; for ℂ⁴ this is
3^16 = 43,046,721 matrices, counted by a vectorised batch pass and
cross-checked against direct symmetric enumeration).

**Realisation conventions** (those of Note II and the matrix-summands
verification, so the notes are comparable): π(a) = a_i ⊗ 1 ⊗ 1 and
π°(b) := Jπ(b)*J⁻¹ = 1 ⊗ 1 ⊗ b_jᵀ on component (i,j); J is the
swap-conjugation, sending basis (i,j; α, m, β) to (j,i; β, m*, α),
where m* = m off the diagonal and m* = 1 − m (pair swap) on a diagonal
component with μ_ii = 2. KO-6 signs: J² = +1, JD J⁻¹ = D,
Jγ J⁻¹ = −γ, {γ, D} = 0.

**Grading.** γ acts as a scalar ε_ij ∈ {+1,−1} on each off-diagonal
component — a *stated restriction*: for μ_ij = 2, i ≠ j, we do not
allow the two copies to carry opposite chiralities (per-copy
splitting would enlarge the search space; see §6). Jγ J⁻¹ = −γ forces
ε_ji = −ε_ij. On a diagonal component γ = 1 ⊗ diag(1,−1) ⊗ 1 on the
paired multiplicity space.

**Order-one link rule** (Note II, Proposition B; tensor-factorised
form verified for matrix summands in
`spectral-emergence-4-matrix-summands-check.py`): a Dirac block
between components (i,j) and (k,l) is order-one-admissible iff
i = k (block of the form 1 ⊗ T) or j = l (block of the form S ⊗ 1).

## 2. The filters, operationalised

Cumulative stages; a structure passes a stage if it passed all
previous ones and the stated condition holds. Gradings ε are
existentially quantified at each stage; the FINAL stage (§2.6)
requires a *single* ε witnessing everything at once.

**S0.** All μ in range. **S1 (faithful).** Every summand appears:
row i or column i of μ is nonzero for each i (otherwise that summand
acts as zero and the "algebra" is a smaller one in disguise).
**S2 (J exists).** μ symmetric. J maps component (i,j) to (j,i), and
dim ℋ_{ij} = n_i μ_ij n_j equals dim ℋ_{ji} iff μ_ij = μ_ji; without
symmetry no real structure of the stated form exists.

**S3 (even grading / KO-6, condition (i)).** Every diagonal
multiplicity is even. Reason: on a diagonal block, JγJ⁻¹ = −γ with
γ = 1 ⊗ G ⊗ 1 requires the multiplicity space to carry a Hermitian
unitary G whose ±1 eigenspaces are exchanged by an antilinear
involution; this exists iff the two eigenspaces have equal dimension,
i.e. iff μ_ii is even. Within our ranges: μ_ii ∈ {0, 2}. Off-diagonal
signs are then always assignable (choose ε_ij freely for i < j, set
ε_ji = −ε_ij), so parity is the whole content of S3.

**S4 (connected, condition (ii)).** Let Γ be the graph on present
components with an edge between distinct components iff they share a
left or a right index (the order-one rule). Require (a) Γ connected,
and (b) some sign assignment ε makes the subgraph of *sign-flipping*
edges connected — an edge is usable for D only if its endpoints have
opposite ε, with diagonal components counting as wildcards (they
carry both signs internally, so any incident edge is usable). This is
the precise sense of "D *can* connect all summands": a Dirac operator
with support on the usable edges joins every component, and since
each component touches its row and column summands, all summands lie
in one geometry.

**S5 (non-degenerate, condition (iv)).** For some sign-connected ε,
an explicit Dirac operator with full admissible support is
invertible. Construction: random factorised blocks (1 ⊗ T and/or
S ⊗ 1, complex Gaussian entries) on every usable ordered pair,
projected onto the γ-anticommuting subspace, then averaged with the
adjoint and with the J-conjugate, giving D = D*, JD J⁻¹ = D,
{γ, D} = 0 by construction; the test is σ_min(D) > 10⁻⁴ (up to 4
random draws per grading). *Operationalisation, stated plainly:*
passing S5 is a proof (an explicit invertible D is exhibited, and
for the named checks of §5 the full axiom set, including order-one,
is verified numerically to < 10⁻⁸). Failing S5 means the random
construction found no invertible D for any sign-connected grading —
strong evidence, not a proof of impossibility. §5 exhibits one
failure whose mechanism is exact (a Hall-type support obstruction),
which is the typical failure mode.

**S6 (Poincaré duality, condition (v)).** For some sign-connected ε,
the intersection form is non-degenerate over ℚ. We use the standard
finite-triple form on K₀(𝒜) = ℤⁿ: with μ⁺ the multiplicity matrix of
the γ-positive part (μ⁺_ij = μ_ij if ε_ij = +1, else 0, for i ≠ j;
μ⁺_ii = μ_ii/2),

∩ = μ⁺ − (μ⁺)ᵀ,  PD ⟺ det ∩ ≠ 0.

Unimodularity over ℤ (|det ∩| = 1) is *not* imposed; it is recorded
for every survivor. (Convention flagged: ∩ is unweighted by the
matrix sizes n_i, as in Krajewski [4] and the standard finite-triple
literature.) Two structural remarks. (1) ∩ is antisymmetric, so for
**odd n, det ∩ = 0 identically**: Poincaré duality is impossible for
(1), (2), (1,1,1), (1,1,2) in this class, before any enumeration.
(2) For **n = 2**, det ∩ = μ_12² (whichever way ε points, one of
μ⁺_12, μ⁺_21 is μ_12 and the other is 0), so PD ⟺ μ_12 ≥ 1 and
unimodularity ⟺ μ_12 = 1.

**FINAL.** A single grading ε simultaneously witnessing S4
(sign-connected), S5 (explicit invertible D), and S6 (det ∩ ≠ 0).
Counts are given labelled (summands distinguishable) and up to
isomorphism (permutations of equal-size summands).

## 3. Counts

### Range A — μ_ij ∈ {0,1}

| algebra | S0 | S1 | S2 | S3 | S4 | S5 | S6 | FINAL |
|---|---|---|---|---|---|---|---|---|
| (1) | 2 | 1 | 1 | 0 | 0 | 0 | 0 | 0 |
| (2) | 2 | 1 | 1 | 0 | 0 | 0 | 0 | 0 |
| (1,1) | 16 | 13 | 5 | 1 | 0 | 0 | 0 | 0 |
| (1,2) | 16 | 13 | 5 | 1 | 0 | 0 | 0 | 0 |
| (2,2) | 16 | 13 | 5 | 1 | 0 | 0 | 0 | 0 |
| (1,1,1) | 512 | 469 | 45 | 4 | 1 | 1 | 0 | 0 |
| (1,1,2) | 512 | 469 | 45 | 4 | 1 | 1 | 0 | 0 |
| ℂ⁴ | 65,536 | 63,577 | 809 | 41 | 19 | 19 | 19 | 13 |
| **total** | **66,612** | **64,556** | **916** | **52** | **21** | **21** | **19** | **13 = 2 classes** |

### Range B — μ_ij ∈ {0,1,2}

| algebra | S0 | S1 | S2 | S3 | S4 | S5 | S6 | FINAL |
|---|---|---|---|---|---|---|---|---|
| (1) | 3 | 2 | 2 | 1 | 1 | 1 | 0 | 0 |
| (2) | 3 | 2 | 2 | 1 | 1 | 1 | 0 | 0 |
| (1,1) | 81 | 76 | 22 | 9 | 6 | 4 | 4 | 4 |
| (1,2) | 81 | 76 | 22 | 9 | 6 | 4 | 4 | 4 |
| (2,2) | 81 | 76 | 22 | 9 | 6 | 4 | 4 | 4 |
| (1,1,1) | 19,683 | 19,448 | 656 | 185 | 148 | 142 | 0 | 0 |
| (1,1,2) | 19,683 | 19,448 | 656 | 185 | 148 | 124 | 0 | 0 |
| ℂ⁴ | 43,046,721 | 42,968,464 | 56,284 | 10,865 | 9,808 | 9,327 | 8,863 | 8,636 |
| **total** | **43,086,336** | **43,007,592** | **57,666** | **11,264** | **10,124** | **9,607** | **8,875** | **8,648 = 496 classes** |

Observations from the tables.

- The sharpest cuts are S2 (symmetry: Range B total falls by a factor
  ≈ 750) and S3 (diagonal parity: a further factor ≈ 5). S4–S6 are
  comparatively gentle — *except* that S6 is exactly 0 on every
  odd-n algebra, as §2 predicts, and it removes the chain model (§5).
- In Range A, S5 = S4 at every algebra: every connected {0,1}
  structure admitted an invertible D. In Range B, S5 < S4
  (10,124 → 9,607): multiplicity 2 creates grading-dependent support
  obstructions that no grading escapes, for 517 structures.
- S6 → FINAL also drops (8,875 → 8,648 labelled): 227 structures pass
  Poincaré duality with one grading and non-degeneracy with another,
  but no single grading does both. The FINAL column, not S6, is the
  honest survivor count.

## 4. The survivors, explicitly

### Range A: exactly 2 classes, both on ℂ⁴, both with μ_ii = 0

**A1** (12 labelled copies; det ∩ = +1, **unimodular**). Support =
all index pairs except (1,2) and (1,3) — i.e. the diagram links every
pair of points except two pairs sharing point 1:

μ = [[0,0,0,1], [0,0,1,1], [0,1,0,1], [1,1,1,0]],
witness ε: ε_14 = ε_23 = ε_34 = +1, ε_24 = −1 (indices 1-based:
pairs (1,4),(2,3),(3,4) positive, (2,4) negative).

**A2** (1 labelled copy; det ∩ = 9, not unimodular). The complete
diagram: every off-diagonal pair linked exactly once,

μ = J − I = [[0,1,1,1], [1,0,1,1], [1,1,0,1], [1,1,1,0]].

No other algebra contributes in Range A: for n = 2 the only S3
structure is μ = [[0,1],[1,0]], whose two components share no index,
so it is disconnected (this is the {0,1} shadow of Theorem D's
moral: two points alone cannot be linked without a diagonal hub);
for odd n, PD is impossible (§2).

### Range B, n = 2: the pattern

For each of (1,1), (1,2), (2,2) there are 4 labelled survivors. Up to
isomorphism the μ-patterns are (det ∩ in brackets):

- (ℂ⊕ℂ): [[0,1],[1,2]] [1, unimodular, ×2 labelled],
  [[2,1],[1,2]] [1, unimodular], [[2,2],[2,2]] [4].
- (ℂ⊕M₂): [[0,1],[1,2]] [1, unimodular], [[0,2],[2,2]] [4],
  [[2,1],[1,2]] [1, unimodular], [[2,2],[2,2]] [4].
- (M₂⊕M₂): [[0,1],[1,2]] [1, unimodular, ×2 labelled],
  [[2,1],[1,2]] [1, unimodular], [[2,2],[2,2]] [4].

The pattern is readable: μ_12 ≥ 1 (PD, §2), at least one diagonal
μ_ii = 2 — the diagonal component is the *hub* that makes the diagram
connected, since (1,2) and (2,1) share no index and cannot be linked
directly — and the two labelled structures with μ_12 = 2 and exactly
one diagonal hub fail at S5/FINAL on (1,1) and (2,2) (they survive on
(ℂ⊕M₂), where the hub dimensions differ). Nothing with μ_ii = 0
survives at n = 2.

### Range B, ℂ⁴: 8,636 labelled, 486 classes, 77 unimodular classes

Too many to print in the body; Appendix A lists all 486 class
representatives in compact form (μ as a 16-digit row-major string,
labelled multiplicity, det ∩, unimodularity). Two named examples:
the "doubled complete" diagram μ = [[2,1,1,1],[1,2,1,1],[1,1,2,1],
[1,1,1,2]] (every diagonal doubled, every pair linked once) survives
with det ∩ = +1, unimodular; the constant diagram μ_ij = 2 for all
i,j survives with det ∩ = 16. Witness gradings and σ_min values for
every labelled survivor are in `note-iii-results.json`.

### Range B, n = 1 and n = 3: none

μ = [2] on (1) and on (2) passes S1–S5 (a single diagonal component
with an invertible internal Dirac operator) and fails S6, as it must:
a 1×1 antisymmetric form is zero. The n = 3 algebras have 266 S5
survivors between them and no S6 survivors at all — the odd-n
obstruction of §2, confirmed by the count.

## 5. The fate of the Notes I–II chain model, and other checks

The chain model of Notes I–II is the ℂ⁴ structure (points ordered
a₁, a₂, b₁, b₂)

μ_chain = [[2,1,1,1], [1,0,0,0], [1,0,0,0], [1,0,0,0]].

The script confirms it is enumerated in Range B and passes S1–S5:
it is faithful, symmetric, parity-clean, connected (the diagonal
component (a₁,a₁) is the hub), and with Note II's own grading
(ε = (+,+,−) on the pairs (a₁a₂), (a₁b₁), (a₁b₂)) our construction
produces a D with σ_min = 0.070 and *every* KO-6 axiom and the
order-one condition satisfied to 0.0 at machine precision — an
independent reproduction of Note II's Theorem A realisation in the
enumeration's conventions. It then **fails S6 for all 8 of its
gradings**: every off-diagonal entry of μ_chain sits in row or column
1, so μ⁺ has rank ≤ 2 and det ∩ = 0 identically. The model around
which Notes I–II are built does not satisfy Poincaré duality. (One
more chain-model fact the enumeration exposed: at the grading
(+,+,+) it admits *no* invertible D at all — components (a₂,a₁),
(b₁,a₁), (b₂,a₁) then have the hub as their only usable neighbour,
three rows of D share one column, a Hall-type obstruction. Note II's
grading (+,+,−) is not cosmetic; it is the one that makes the model
non-degenerate. Verified combinatorially in the script.)

Remaining internal checks (all in the script, all passing):
det ∩ = +1 computed exactly for the (1,1) survivor [[2,1],[1,0]],
whose explicit realisation also passes the full axiom check
(σ_min = 0.121); S6 = 0 for all 8 odd-n algebra/range combinations;
the ℂ⁴ Range B S2 count (56,284) obtained by symmetric enumeration
agrees with an independent numpy batch count over all 3^16 matrices.

## 6. Verdict, and what it does not say

**Verdict.** Within Σn_i ≤ 4, n_i ∈ {1,2}: non-degeneracy +
Poincaré duality (on top of faithfulness, a real structure, a KO-6
grading, and connectedness) do **not** single out a multiplicity
structure. In Range A they leave a *small family* — exactly 2 classes,
1 of them unimodular. In Range B they leave *many* — 496 classes,
83 unimodular. Even adding unimodularity as a further axiom does not
produce uniqueness in Range B. So Open Problem 2's hope, as posed, is
not realised at this bound: if a principle selects the diagram data
that Theorem D leaves free, it is not these two. What the computation
does give is a sharp map of where the freedom lives: it lives in
multiplicity 2 (Range A is nearly rigid) and in ℂ⁴ (n = 2 is a
four-pattern list; odd n is excluded outright). A future selection
principle must either forbid μ_ij = 2 off the diagonal, or come from
outside this filter list — dynamics (a spectral-action potential on
diagrams), minimality, or an additional axiom not tested here.

**Honesty flags** (the bound and operationalisations are choices; a
selection within them would not have been a selection in general,
and non-selection is likewise a within-bound statement):

1. *Bound.* Σn_i ≤ 4, summands only ℂ and M₂(ℂ), μ_ij ≤ 2. Enlarging
   any of these can only add survivors. The SM diagram is outside
   the bound entirely (§1).
2. *Grading restriction.* γ is scalar on off-diagonal components;
   per-copy chirality splitting for μ_ij = 2, i ≠ j, is not
   enumerated. Relaxing it enlarges the space of triples per μ and
   could change S4–S6 counts (it cannot resurrect a μ that fails S2
   or S3, and it cannot make det ∩ ≠ 0 for odd n, since ∩ would
   still be antisymmetric — but the μ⁺ split, hence det ∩ for even
   n, could change).
3. *Non-degeneracy is by construction.* S5-passing is a proof;
   S5-failing is "not found by ≤ 4 random factorised draws per
   grading". The one failure mechanism we inspected exactly (the
   chain model at (+,+,+)) is a genuine support obstruction, but we
   do not claim every S5 failure is one.
4. *Poincaré duality convention.* ∩ = μ⁺ − (μ⁺)ᵀ on K₀ = ℤⁿ,
   unweighted by n_i, non-degeneracy over ℚ. A weighted or integral
   variant is a different filter and would give different counts.
5. *Classes* are up to permutation of equal-size summands only;
   gradings are witnesses, not part of the class data — two
   non-isomorphic triples can share a class representative μ with
   different witness gradings.

## Appendix A. The 486 ℂ⁴ Range B classes

Each line: a class representative μ as a 16-digit row-major string
(1-based indices, rows = left index), the number of labelled
structures in the class, det ∩ for the representative's witness
grading, and unimodularity. Witness gradings and σ_min values: see
`note-iii-results.json`.

| μ (row-major) | labelled | det ∩ | unimodular |
|---|---|---|---|
| 0001001001011012 | 24 | 1 | yes |
| 0001001001021022 | 24 | 1 | yes |
| 0001001001211012 | 12 | 1 | yes |
| 0001001001221022 | 12 | 1 | yes |
| 0001001101011110 | 12 | 1 | yes |
| 0001001101011112 | 12 | 1 | yes |
| 0001001101021120 | 24 | 1 | yes |
| 0001001101021122 | 24 | 1 | yes |
| 0001001101201100 | 24 | 1 | yes |
| 0001001101201102 | 24 | 1 | yes |
| 0001001101211110 | 24 | 1 | yes |
| 0001001101211112 | 24 | 1 | yes |
| 0001001101221120 | 24 | 1 | yes |
| 0001001101221122 | 24 | 1 | yes |
| 0001001201021220 | 12 | 1 | yes |
| 0001001201021222 | 12 | 1 | yes |
| 0001001201201200 | 24 | 1 | yes |
| 0001001201201202 | 24 | 1 | yes |
| 0001001201211210 | 24 | 1 | yes |
| 0001001201211212 | 24 | 1 | yes |
| 0001001201221220 | 24 | 1 | yes |
| 0001001201221222 | 24 | 1 | yes |
| 0001002002021022 | 24 | 4 | no |
| 0001002002211012 | 24 | 4 | no |
| 0001002002221020 | 24 | 4 | no |
| 0001002002221022 | 24 | 4 | no |
| 0001002102011112 | 12 | 4 | no |
| 0001002102021120 | 24 | 4 | no |
| 0001002102021122 | 24 | 4 | no |
| 0001002102201102 | 24 | 4 | no |
| 0001002102211110 | 24 | 4 | no |
| 0001002102211112 | 24 | 4 | no |
| 0001002102221120 | 24 | 4 | no |
| 0001002102221122 | 24 | 4 | no |
| 0001002202021220 | 12 | 4 | no |
| 0001002202021222 | 12 | 4 | no |
| 0001002202201200 | 24 | 4 | no |
| 0001002202201202 | 24 | 4 | no |
| 0001002202211210 | 24 | 4 | no |
| 0001002202211212 | 24 | 4 | no |
| 0001002202221220 | 24 | 4 | no |
| 0001002202221222 | 24 | 4 | no |
| 0001021001211010 | 24 | 1 | yes |
| 0001021001211012 | 24 | 1 | yes |
| 0001021001221020 | 24 | 1 | yes |
| 0001021001221022 | 24 | 1 | yes |
| 0001021101211110 | 12 | 1 | yes |
| 0001021101211112 | 12 | 1 | yes |
| 0001021101221120 | 24 | 1 | yes |
| 0001021101221122 | 24 | 1 | yes |
| 0001021201221220 | 12 | 1 | yes |
| 0001021201221222 | 12 | 1 | yes |
| 0001022002211010 | 24 | 4 | no |
| 0001022002211012 | 24 | 4 | no |
| 0001022002221020 | 24 | 4 | no |
| 0001022002221022 | 24 | 4 | no |
| 0001022102211110 | 12 | 4 | no |
| 0001022102211112 | 12 | 4 | no |
| 0001022102221120 | 24 | 4 | no |
| 0001022102221122 | 24 | 4 | no |
| 0001022202221220 | 12 | 4 | no |
| 0001022202221222 | 12 | 4 | no |
| 0002001101012112 | 12 | 4 | no |
| 0002001101022120 | 24 | 4 | no |
| 0002001101022122 | 24 | 4 | no |
| 0002001101202102 | 24 | 4 | no |
| 0002001101212110 | 24 | 4 | no |
| 0002001101212112 | 24 | 4 | no |
| 0002001101222120 | 24 | 4 | no |
| 0002001101222122 | 24 | 4 | no |
| 0002001201022222 | 12 | 4 | no |
| 0002001201202200 | 24 | 4 | no |
| 0002001201202202 | 24 | 4 | no |
| 0002001201212210 | 24 | 4 | no |
| 0002001201212212 | 24 | 4 | no |
| 0002001201222220 | 24 | 4 | no |
| 0002001201222222 | 24 | 4 | no |
| 0002002002222022 | 12 | 16 | no |
| 0002002102022122 | 24 | 16 | no |
| 0002002102212112 | 24 | 16 | no |
| 0002002102222120 | 24 | 16 | no |
| 0002002102222122 | 24 | 16 | no |
| 0002002202022220 | 12 | 16 | no |
| 0002002202022222 | 12 | 16 | no |
| 0002002202202202 | 24 | 16 | no |
| 0002002202212210 | 24 | 16 | no |
| 0002002202212212 | 24 | 16 | no |
| 0002002202222220 | 24 | 16 | no |
| 0002002202222222 | 24 | 16 | no |
| 0002021001212012 | 24 | 4 | no |
| 0002021001222020 | 24 | 4 | no |
| 0002021001222022 | 24 | 4 | no |
| 0002021101212110 | 12 | 4 | no |
| 0002021101212112 | 12 | 4 | no |
| 0002021101222120 | 24 | 4 | no |
| 0002021101222122 | 24 | 4 | no |
| 0002021201222220 | 12 | 4 | no |
| 0002021201222222 | 12 | 4 | no |
| 0002022002212012 | 24 | 16 | no |
| 0002022002222020 | 24 | 16 | no |
| 0002022002222022 | 24 | 16 | no |
| 0002022102212110 | 12 | 16 | no |
| 0002022102212112 | 12 | 16 | no |
| 0002022102222120 | 24 | 16 | no |
| 0002022102222122 | 24 | 16 | no |
| 0002022202222220 | 12 | 16 | no |
| 0002022202222222 | 12 | 16 | no |
| 0011001111011112 | 12 | 4 | no |
| 0011001111021120 | 6 | 4 | no |
| 0011001111021122 | 12 | 4 | no |
| 0011001111201102 | 6 | 4 | no |
| 0011001111211112 | 6 | 4 | no |
| 0011001111221122 | 6 | 4 | no |
| 0011001211001202 | 24 | 1 | yes |
| 0011001211011210 | 24 | 9 | no |
| 0011001211011212 | 24 | 9 | no |
| 0011001211021220 | 24 | 9 | no |
| 0011001211021222 | 24 | 9 | no |
| 0011001211201200 | 24 | 9 | no |
| 0011001211201202 | 24 | 9 | no |
| 0011001211211210 | 24 | 9 | no |
| 0011001211211212 | 24 | 9 | no |
| 0011001211221220 | 24 | 9 | no |
| 0011001211221222 | 24 | 9 | no |
| 0011002212011212 | 24 | 16 | no |
| 0011002212021220 | 12 | 16 | no |
| 0011002212021222 | 24 | 16 | no |
| 0011002212201202 | 12 | 16 | no |
| 0011002212211212 | 12 | 16 | no |
| 0011002212221222 | 12 | 16 | no |
| 0011020110011110 | 12 | 1 | yes |
| 0011020110011112 | 12 | 1 | yes |
| 0011020110021120 | 24 | 1 | yes |
| 0011020110021122 | 24 | 1 | yes |
| 0011020110201100 | 12 | 1 | yes |
| 0011020110201102 | 24 | 1 | yes |
| 0011020110211110 | 24 | 1 | yes |
| 0011020110211112 | 24 | 1 | yes |
| 0011020110221120 | 24 | 1 | yes |
| 0011020110221122 | 24 | 1 | yes |
| 0011020210011210 | 12 | 4 | no |
| 0011020210011212 | 12 | 4 | no |
| 0011020210021220 | 24 | 4 | no |
| 0011020210021222 | 24 | 4 | no |
| 0011020210201200 | 24 | 4 | no |
| 0011020210201202 | 24 | 4 | no |
| 0011020210211210 | 24 | 4 | no |
| 0011020210211212 | 24 | 4 | no |
| 0011020210221220 | 24 | 4 | no |
| 0011020210221222 | 24 | 4 | no |
| 0011021111001102 | 12 | 4 | no |
| 0011021111011110 | 12 | 4 | no |
| 0011021111011112 | 24 | 4 | no |
| 0011021111021120 | 12 | 4 | no |
| 0011021111021122 | 24 | 4 | no |
| 0011021111201102 | 12 | 4 | no |
| 0011021111211112 | 12 | 4 | no |
| 0011021111221122 | 12 | 4 | no |
| 0011021211001202 | 12 | 1 | yes |
| 0011021211011210 | 24 | 9 | no |
| 0011021211011212 | 24 | 9 | no |
| 0011021211021220 | 24 | 9 | no |
| 0011021211021222 | 24 | 9 | no |
| 0011021211201200 | 24 | 9 | no |
| 0011021211201202 | 24 | 9 | no |
| 0011021211211210 | 24 | 9 | no |
| 0011021211211212 | 24 | 9 | no |
| 0011021211221220 | 24 | 9 | no |
| 0011021211221222 | 24 | 1 | yes |
| 0011022212001202 | 24 | 16 | no |
| 0011022212011210 | 12 | 16 | no |
| 0011022212011212 | 24 | 16 | no |
| 0011022212021220 | 12 | 16 | no |
| 0011022212021222 | 24 | 16 | no |
| 0011022212201202 | 12 | 16 | no |
| 0011022212211212 | 12 | 16 | no |
| 0011022212221222 | 12 | 16 | no |
| 0012001211012212 | 12 | 16 | no |
| 0012001211022220 | 12 | 16 | no |
| 0012001211022222 | 12 | 16 | no |
| 0012001211202202 | 12 | 16 | no |
| 0012001211212210 | 12 | 16 | no |
| 0012001211212212 | 12 | 16 | no |
| 0012001211222220 | 12 | 16 | no |
| 0012001211222222 | 12 | 16 | no |
| 0012002112012112 | 24 | 25 | no |
| 0012002112022120 | 12 | 25 | no |
| 0012002112022122 | 24 | 25 | no |
| 0012002112202102 | 12 | 9 | no |
| 0012002112212112 | 12 | 25 | no |
| 0012002112222122 | 12 | 25 | no |
| 0012002212002202 | 24 | 4 | no |
| 0012002212012210 | 24 | 4 | no |
| 0012002212012212 | 24 | 4 | no |
| 0012002212022220 | 24 | 4 | no |
| 0012002212022222 | 24 | 36 | no |
| 0012002212202200 | 24 | 4 | no |
| 0012002212202202 | 24 | 4 | no |
| 0012002212212210 | 24 | 4 | no |
| 0012002212212212 | 24 | 36 | no |
| 0012002212222220 | 24 | 36 | no |
| 0012002212222222 | 24 | 36 | no |
| 0012020110022120 | 12 | 1 | yes |
| 0012020110022122 | 12 | 1 | yes |
| 0012020110202100 | 12 | 1 | yes |
| 0012020110202102 | 24 | 1 | yes |
| 0012020110212110 | 24 | 1 | yes |
| 0012020110212112 | 24 | 1 | yes |
| 0012020110222120 | 24 | 1 | yes |
| 0012020110222122 | 24 | 1 | yes |
| 0012020210022220 | 12 | 4 | no |
| 0012020210022222 | 12 | 4 | no |
| 0012020210202200 | 24 | 4 | no |
| 0012020210202202 | 24 | 4 | no |
| 0012020210212210 | 24 | 4 | no |
| 0012020210212212 | 24 | 4 | no |
| 0012020210222220 | 24 | 4 | no |
| 0012020210222222 | 24 | 4 | no |
| 0012021011012010 | 12 | 4 | no |
| 0012021011012012 | 24 | 4 | no |
| 0012021011022020 | 24 | 4 | no |
| 0012021011022022 | 24 | 4 | no |
| 0012021011202002 | 24 | 4 | no |
| 0012021011212010 | 12 | 4 | no |
| 0012021011212012 | 24 | 4 | no |
| 0012021011222020 | 24 | 4 | no |
| 0012021011222022 | 24 | 4 | no |
| 0012021111012110 | 24 | 1 | yes |
| 0012021111012112 | 24 | 9 | no |
| 0012021111022120 | 24 | 9 | no |
| 0012021111022122 | 24 | 9 | no |
| 0012021111202100 | 12 | 9 | no |
| 0012021111202102 | 24 | 9 | no |
| 0012021111212110 | 24 | 9 | no |
| 0012021111212112 | 24 | 9 | no |
| 0012021111222120 | 24 | 9 | no |
| 0012021111222122 | 24 | 1 | yes |
| 0012021211012210 | 24 | 16 | no |
| 0012021211012212 | 24 | 16 | no |
| 0012021211022220 | 24 | 16 | no |
| 0012021211022222 | 24 | 16 | no |
| 0012021211202200 | 24 | 16 | no |
| 0012021211202202 | 24 | 16 | no |
| 0012021211212210 | 24 | 16 | no |
| 0012021211212212 | 24 | 16 | no |
| 0012021211222220 | 24 | 16 | no |
| 0012021211222222 | 24 | 16 | no |
| 0012022012012012 | 24 | 16 | no |
| 0012022012022020 | 24 | 16 | no |
| 0012022012022022 | 24 | 16 | no |
| 0012022012202002 | 24 | 16 | no |
| 0012022012212010 | 12 | 16 | no |
| 0012022012212012 | 24 | 16 | no |
| 0012022012222020 | 24 | 16 | no |
| 0012022012222022 | 24 | 16 | no |
| 0012022112002102 | 12 | 9 | no |
| 0012022112012110 | 24 | 9 | no |
| 0012022112012112 | 24 | 25 | no |
| 0012022112022120 | 24 | 25 | no |
| 0012022112022122 | 24 | 25 | no |
| 0012022112202100 | 12 | 25 | no |
| 0012022112202102 | 24 | 9 | no |
| 0012022112212110 | 24 | 9 | no |
| 0012022112212112 | 24 | 25 | no |
| 0012022112222120 | 24 | 25 | no |
| 0012022112222122 | 24 | 25 | no |
| 0012022212002202 | 12 | 4 | no |
| 0012022212012210 | 24 | 4 | no |
| 0012022212012212 | 24 | 36 | no |
| 0012022212022220 | 24 | 36 | no |
| 0012022212022222 | 24 | 36 | no |
| 0012022212202200 | 24 | 4 | no |
| 0012022212202202 | 24 | 36 | no |
| 0012022212212210 | 24 | 36 | no |
| 0012022212212212 | 24 | 36 | no |
| 0012022212222220 | 24 | 36 | no |
| 0012022212222222 | 24 | 36 | no |
| 0022002222222222 | 6 | 64 | no |
| 0022020120022120 | 12 | 4 | no |
| 0022020120022122 | 12 | 4 | no |
| 0022020120202102 | 24 | 4 | no |
| 0022020120212110 | 24 | 4 | no |
| 0022020120212112 | 24 | 4 | no |
| 0022020120222120 | 24 | 4 | no |
| 0022020120222122 | 24 | 4 | no |
| 0022020220022220 | 12 | 16 | no |
| 0022020220022222 | 12 | 16 | no |
| 0022020220202200 | 12 | 16 | no |
| 0022020220202202 | 24 | 16 | no |
| 0022020220212210 | 24 | 16 | no |
| 0022020220212212 | 24 | 16 | no |
| 0022020220222220 | 24 | 16 | no |
| 0022020220222222 | 24 | 16 | no |
| 0022021121012110 | 12 | 16 | no |
| 0022021121012112 | 24 | 16 | no |
| 0022021121022120 | 12 | 16 | no |
| 0022021121022122 | 24 | 16 | no |
| 0022021121202102 | 12 | 16 | no |
| 0022021121212112 | 12 | 16 | no |
| 0022021121222122 | 12 | 16 | no |
| 0022021221012210 | 24 | 4 | no |
| 0022021221012212 | 24 | 4 | no |
| 0022021221022220 | 24 | 36 | no |
| 0022021221022222 | 24 | 36 | no |
| 0022021221202200 | 12 | 4 | no |
| 0022021221202202 | 24 | 4 | no |
| 0022021221212210 | 24 | 36 | no |
| 0022021221212212 | 24 | 36 | no |
| 0022021221222220 | 24 | 36 | no |
| 0022021221222222 | 24 | 36 | no |
| 0022022222022222 | 24 | 64 | no |
| 0022022222212212 | 12 | 64 | no |
| 0022022222222222 | 12 | 64 | no |
| 0111101111011110 | 1 | 9 | no |
| 0111101111011112 | 4 | 9 | no |
| 0111101111021120 | 6 | 4 | no |
| 0111101111021122 | 12 | 4 | no |
| 0111101111201102 | 6 | 4 | no |
| 0111101111211112 | 6 | 1 | yes |
| 0111101111221122 | 6 | 4 | no |
| 0111101211021220 | 12 | 25 | no |
| 0111101211021222 | 9 | 25 | no |
| 0111101211201202 | 24 | 9 | no |
| 0111101211211210 | 12 | 16 | no |
| 0111101211211212 | 24 | 16 | no |
| 0111101211221220 | 24 | 25 | no |
| 0111101211221222 | 24 | 9 | no |
| 0111102212021220 | 3 | 36 | no |
| 0111102212021222 | 12 | 36 | no |
| 0111102212201202 | 12 | 16 | no |
| 0111102212211212 | 12 | 25 | no |
| 0111102212221222 | 12 | 36 | no |
| 0111120010211012 | 12 | 1 | yes |
| 0111120010221022 | 12 | 4 | no |
| 0111120110211112 | 12 | 4 | no |
| 0111120110221122 | 24 | 1 | yes |
| 0111120210221222 | 12 | 16 | no |
| 0111121111211112 | 4 | 1 | yes |
| 0111121111221122 | 12 | 4 | no |
| 0111121211221222 | 12 | 1 | yes |
| 0111122212221222 | 4 | 4 | no |
| 0112101211022220 | 4 | 4 | no |
| 0112101211022222 | 3 | 36 | no |
| 0112101211202202 | 12 | 16 | no |
| 0112101211212210 | 12 | 25 | no |
| 0112101211212212 | 12 | 25 | no |
| 0112101211222220 | 12 | 36 | no |
| 0112101211222222 | 9 | 36 | no |
| 0112102112012110 | 3 | 16 | no |
| 0112102112012112 | 7 | 16 | no |
| 0112102112022120 | 12 | 9 | no |
| 0112102112022122 | 24 | 49 | no |
| 0112102112202102 | 12 | 25 | no |
| 0112102112212112 | 12 | 36 | no |
| 0112102112222122 | 12 | 49 | no |
| 0112102212022220 | 12 | 64 | no |
| 0112102212022222 | 9 | 64 | no |
| 0112102212202202 | 24 | 36 | no |
| 0112102212212210 | 24 | 49 | no |
| 0112102212212212 | 24 | 49 | no |
| 0112102212222220 | 24 | 64 | no |
| 0112102212222222 | 24 | 64 | no |
| 0112120010212012 | 24 | 1 | yes |
| 0112120010222022 | 24 | 4 | no |
| 0112120110212110 | 6 | 4 | no |
| 0112120110212112 | 12 | 4 | no |
| 0112120110222120 | 24 | 9 | no |
| 0112120110222122 | 24 | 9 | no |
| 0112120210222220 | 12 | 16 | no |
| 0112120210222222 | 12 | 16 | no |
| 0112121011202002 | 12 | 4 | no |
| 0112121011212012 | 24 | 1 | yes |
| 0112121011222022 | 24 | 16 | no |
| 0112121111212110 | 6 | 4 | no |
| 0112121111212112 | 12 | 16 | no |
| 0112121111222120 | 24 | 1 | yes |
| 0112121111222122 | 24 | 1 | yes |
| 0112121211222220 | 12 | 36 | no |
| 0112121211222222 | 12 | 4 | no |
| 0112122012202002 | 12 | 16 | no |
| 0112122012212012 | 24 | 9 | no |
| 0112122012222022 | 24 | 4 | no |
| 0112122112212110 | 6 | 16 | no |
| 0112122112212112 | 12 | 36 | no |
| 0112122112222120 | 24 | 9 | no |
| 0112122112222122 | 24 | 1 | yes |
| 0112122212222220 | 12 | 64 | no |
| 0112122212222222 | 12 | 64 | no |
| 0122102222012210 | 3 | 1 | yes |
| 0122102222012212 | 9 | 1 | yes |
| 0122102222022220 | 5 | 4 | no |
| 0122102222022222 | 12 | 100 | no |
| 0122102222212212 | 6 | 81 | no |
| 0122102222222222 | 6 | 100 | no |
| 0122120020212012 | 12 | 1 | yes |
| 0122120020222022 | 12 | 4 | no |
| 0122120120202102 | 24 | 4 | no |
| 0122120120212112 | 24 | 9 | no |
| 0122120120222120 | 12 | 16 | no |
| 0122120120222122 | 24 | 16 | no |
| 0122120220202202 | 24 | 16 | no |
| 0122120220212210 | 12 | 25 | no |
| 0122120220212212 | 24 | 25 | no |
| 0122120220222220 | 24 | 36 | no |
| 0122120220222222 | 24 | 36 | no |
| 0122121121022120 | 4 | 4 | no |
| 0122121121022122 | 12 | 36 | no |
| 0122121121202102 | 12 | 16 | no |
| 0122121121212112 | 12 | 25 | no |
| 0122121121222122 | 12 | 36 | no |
| 0122121221022220 | 12 | 64 | no |
| 0122121221022222 | 12 | 64 | no |
| 0122121221202202 | 24 | 4 | no |
| 0122121221212210 | 12 | 49 | no |
| 0122121221212212 | 24 | 49 | no |
| 0122121221222220 | 24 | 64 | no |
| 0122121221222222 | 24 | 64 | no |
| 0122122222012212 | 12 | 81 | no |
| 0122122222022220 | 12 | 100 | no |
| 0122122222022222 | 24 | 100 | no |
| 0122122222202202 | 12 | 64 | no |
| 0122122222212212 | 12 | 81 | no |
| 0122122222222222 | 12 | 100 | no |
| 0222202222022220 | 1 | 144 | no |
| 0222202222022222 | 4 | 144 | no |
| 0222202222202202 | 6 | 64 | no |
| 0222202222212212 | 6 | 100 | no |
| 0222202222222222 | 6 | 144 | no |
| 0222220020212012 | 12 | 4 | no |
| 0222220020222022 | 12 | 16 | no |
| 0222220120212112 | 12 | 16 | no |
| 0222220120222122 | 24 | 4 | no |
| 0222220220222222 | 12 | 64 | no |
| 0222221121212112 | 4 | 36 | no |
| 0222221121222122 | 12 | 64 | no |
| 0222221221222222 | 12 | 100 | no |
| 0222222222222222 | 4 | 144 | no |
| 2001021001211012 | 12 | 1 | yes |
| 2001021001221022 | 12 | 1 | yes |
| 2001021101211112 | 12 | 1 | yes |
| 2001021101221122 | 24 | 1 | yes |
| 2001021201221222 | 12 | 1 | yes |
| 2001022002211012 | 24 | 4 | no |
| 2001022002221022 | 24 | 4 | no |
| 2001022102211112 | 12 | 4 | no |
| 2001022102221122 | 24 | 4 | no |
| 2001022202221222 | 12 | 4 | no |
| 2002021101212112 | 12 | 4 | no |
| 2002021101222122 | 24 | 4 | no |
| 2002021201222222 | 12 | 4 | no |
| 2002022002212012 | 12 | 16 | no |
| 2002022002222022 | 12 | 16 | no |
| 2002022102212112 | 12 | 16 | no |
| 2002022102222122 | 24 | 16 | no |
| 2002022202222222 | 12 | 16 | no |
| 2011021111201102 | 3 | 4 | no |
| 2011021111211112 | 6 | 4 | no |
| 2011021111221122 | 6 | 4 | no |
| 2011021211201202 | 12 | 9 | no |
| 2011021211211212 | 24 | 1 | yes |
| 2011021211221222 | 24 | 1 | yes |
| 2011022212201202 | 12 | 16 | no |
| 2011022212211212 | 12 | 16 | no |
| 2011022212221222 | 12 | 16 | no |
| 2012021211212212 | 12 | 16 | no |
| 2012021211222222 | 12 | 16 | no |
| 2012022112202102 | 6 | 25 | no |
| 2012022112212112 | 12 | 25 | no |
| 2012022112222122 | 12 | 9 | no |
| 2012022212202202 | 12 | 36 | no |
| 2012022212212212 | 24 | 36 | no |
| 2012022212222222 | 24 | 36 | no |
| 2022022222202202 | 3 | 64 | no |
| 2022022222212212 | 6 | 64 | no |
| 2022022222222222 | 6 | 64 | no |
| 2111121111211112 | 1 | 1 | yes |
| 2111121111221122 | 6 | 4 | no |
| 2111121211221222 | 12 | 1 | yes |
| 2111122212221222 | 4 | 4 | no |
| 2112121211222222 | 4 | 4 | no |
| 2112122112212112 | 3 | 16 | no |
| 2112122112222122 | 12 | 25 | no |
| 2112122212222222 | 12 | 16 | no |
| 2122122222212212 | 3 | 81 | no |
| 2122122222222222 | 6 | 100 | no |
| 2222222222222222 | 1 | 16 | no |
## Appendix B. Verification record

`note-iii-enumeration-check.py` — ALL CHECKS PASSED:

- Stage counts as tabulated in §3, for both ranges and all 8 algebras;
  the ℂ⁴ Range B counts S0–S2 were computed twice (vectorised batch
  over all 3^16 matrices; direct symmetric enumeration) with agreement.
- The ℂ⁴ chain model of Notes I–II is reproduced as an enumerated
  Range B structure: passes S1–S5, fails S6 for all 8 gradings; the
  Hall-type obstruction at grading (+,+,+) is verified
  combinatorially; its explicit realisation with Note II's grading
  satisfies J² = +1, Jπ(b)*J⁻¹ = π°(b), order-zero, JγJ⁻¹ = −γ,
  [γ, π] = [γ, π°] = 0, D = D*, JD J⁻¹ = D, {γ, D} = 0 and order-one,
  all with residual 0.0, and σ_min(D) = 0.070.
- The (1,1) survivor μ = [[2,1],[1,0]]: det ∩ = +1 exactly; explicit
  realisation passes the same axiom battery, σ_min(D) = 0.121.
- S6 = 0 for every algebra with an odd number of summands, both
  ranges (8 combinations) — the antisymmetry obstruction of §2.
- The finite Standard Model algebra (1,1,2,3) is outside the bound
  (Σn_i = 7 > 4, contains M₃(ℂ)) and is not enumerated.

*— End of working preprint —*
