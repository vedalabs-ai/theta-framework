# Realising a Four-Point Spectral Model as a Real Spectral Triple, and a No-Go for Link Generation

*Series subtitle: Spectral Emergence II.*

**Author:** Daniel Sadeh — ORCID 0009-0002-3629-2669
**Status: Working preprint — not peer-reviewed.**
Not yet published or submitted anywhere; circulation only by the author's decision.

**Accompanying computation script** (to be published with this note
in the project repository and its Zenodo record):

- `spectral-emergence-3-realization-check.py` — every numerical
  statement below (§§1–4). Prints ALL CHECKS PASSED.
- `spectral-emergence-4-matrix-summands-check.py` — independent
  verification of Theorem D for matrix summands (M₂(ℂ) ⊕ M₂(ℂ),
  ℂ ⊕ ℂ ⊕ M₂(ℂ)), the tensor-factorised order-one rule, and A₂
  under and without order-one. Written by an independent reviewer;
  not re-run by the author of this note.

Companion to *Notes on a Four-Point Spectral Model* (Spectral
Emergence I, "Note I"), whose model, notation and §8 problem 3 this
note takes up.

**AI-use and methods declaration.** Large language models were used
in drafting this note, in generating candidate constructions, and in
writing and running the computations reported here. An AI-proposed
starter script for the real-triple test was found to contain
convention errors (§5) and was not used. Every computational
statement was verified by explicit matrix computation in the script
above. No AI output is presented as independent evidence or proof,
and no experimental data are reported. The author takes full
responsibility for the claims made.

**Labelling convention.** Every statement is *derived* (proved or
computed from the stated structure), *postulated*, or *verified by
script only* (numerical, not proved). The one item
marked **[verify]** (the novelty status of Theorem D, §2) must be
checked against the literature before any submission. References
[10] and [11] were checked against the arXiv and publisher records
by an independent reviewer.

## Abstract

Note I studied a four-point finite spectral triple D(κ) with two
sectors and one inter-sector coupling κ, and left open (its §8,
problem 3) whether the model survives a proper real-triple test:
the order-one condition on a doubled space with a genuine real
structure. We show that it does. D(κ) is realised as a
KO-dimension-6 real finite spectral triple on the algebra ℂ⁴ in
which the order-one condition *permits* the link for every κ, the
grading is even, and the spectral distance between the sectors is
infinite at κ = 0 and exactly 1/|κ| otherwise. The realisation
works because the Hilbert space contains a *mixed* bimodule
component — a basis vector carrying a left index in one sector and
a right index in the other; with a purely single-sector labelling
the order-one condition forbids κ ≠ 0. We then prove, at the level
of block support, a no-go statement: inner fluctuations of a
block-diagonal Dirac operator — first order, their real-structure
copies, and the second-order terms of the first-order-free
formalism — never create a link between distinct bimodule
components. In this class of models the link's existence is
therefore data (a mixed component and a nonzero entry of D₀), not
an output of the dynamics. The note is a precise answer to a
question left open in Note I; it makes no physical claim.

## 1. The real triple

**Conventions (KO-dimension 6).** A real finite spectral triple
(𝒜, ℋ, D, J, γ) with J² = +1, JD = DJ, Jγ = −γJ, γ² = 1,
{γ, D} = 0, order-zero [π(a), Jπ(b)*J⁻¹] = 0, and order-one
[[D, π(a)], Jπ(b)*J⁻¹] = 0 [2, 4, 5, 9].

**The algebra and its points.** 𝒜 = ℂ⁴ with points
(a₁, a₂, b₁, b₂), so that the two sectors of Note I are the point
sets {a₁, a₂} and {b₁, b₂}.

**Vertices (bimodule description).** Each basis vector x of ℋ
carries a pair (L(x), R(x)) of algebra points, with
π(a) = diag(a_{L(x)}) and π°(b) := Jπ(b)*J⁻¹ = diag(b_{R(x)}). The
real structure is J = S∘K (S swaps x ↔ x̄ = (R(x), L(x)); K is
complex conjugation), so J² = +1 automatically. The eight vertices:

| toy site | particle vertex (L, R) | conjugate vertex |
|---|---|---|
| 1 | (a₁, a₁) | (a₁, a₁) |
| 2 | (a₁, a₂) | (a₂, a₁) |
| 3 | (b₁, a₁) | (a₁, b₁) |
| 4 | (b₂, a₁) | (a₁, b₂) |

The Dirac operator is D₈(κ) = D(κ) ⊕ conj(D(κ)), with D(κ) the
4×4 matrix of Note I §1 on the particle vertices.

**Theorem A (realisation; derived, verified by script).**
(i) (𝒜, ℋ = ℂ⁸, D₈(κ), J, γ) satisfies J² = +1, JD₈ = D₈J, and
order-zero, for every κ. (ii) With γ = diag(γ₄, −γ₄) and
γ₄ = diag(−1, 1, 1, −1) (the two-colouring of the path
2–1–3–4), γ is an even grading: γ² = 1, γ = γ*, {γ, D₈(κ)} = 0
for every κ, Jγ = −γJ (the KO-6 sign), and γ commutes with π(a)
and π°(b). (iii) The order-one condition holds for every κ.
(iv) spec D₈(κ) is the spectrum of Note I Theorem 1, each
eigenvalue doubled.

*Proof.* (i) π and π° are diagonal, hence commute; x̄ = (R, L)
gives Jπ(a)*J⁻¹ = π°(a); D₈ is real in this basis, so JD₈J⁻¹ = D₈.
(ii) Colour the vertices of the path by γ₄; antiparticle vertices
take the opposite sign, so JγJ⁻¹ = −γ. γ is diagonal and so commutes
with π, π°. (iii) is Proposition B below applied to the edges
(1,3), (3,4), (1,2) and their conjugates, each of which shares a
left or right index. (iv) is the block structure. ∎
*Verification:* script items 1a–1g, 4.

**Proposition B (order-one is the link rule; derived).** For
𝒜 = ℂᴺ in the vertex description,
[[D, π(a)], π°(b)]_{xy} = D_{xy}(a_{L(y)} − a_{L(x)})(b_{R(y)} − b_{R(x)}).
Hence order-one holds iff D_{xy} = 0 whenever L(x) ≠ L(y) and
R(x) ≠ R(y): a Dirac entry may link two vertices only if they share
a left or a right index.

*Proof.* Entrywise from the diagonal forms of π and π°. ∎
*Verification:* script item 2c — each of the 28 vertex pairs tested
by brute force; allowed pairs coincide exactly with the rule.
*Relation to prior work:* this is the commutative case of the
diagrammatic rule of Krajewski [4] (links join vertices sharing an
algebra index); we record it because everything below uses it.

*The decisive example.* In the table, sites 1 and 3 share the
right index a₁, so the (1,3) link is allowed. Replace vertex 3 by
the single-sector vertex (b₁, b₁) (and 4 by (b₁, b₂)): sites 1 and 3
then share no index, and the order-one residual at κ = 0.5 is
5.06 (15.3 at κ = 1.3), against 10⁻¹⁵ at κ = 0 (script item 2b).
The mixed vertex is what licenses the link.

**Proposition C (metric; derived for d(a₁, b₁), verified by
script).** In the real triple, d(a₁, b₁) = +∞ at κ = 0 and
d(a₁, b₁) = 1/|κ| for κ ≠ 0.

*Proof.* At κ = 0 take a = (0, 0, c, c): then [D₈(0), π(a)] = 0 for
all c. For κ ≠ 0, the entry (1,3) of the commutator is
κ(b₁ − a₁), so ‖[D₈, π(a)]‖ ≥ |κ||a_{b₁} − a_{a₁}|, giving
d ≤ 1/|κ|; the choice a = (0, 0, 1/|κ|, 1/|κ|) has commutator
norm 1 and attains it. ∎
*Verification:* script 3a, 3b (numerical optimisation gives 2.0000
at κ = 0.5 and 0.7692 at κ = 1.3). *Not computed:* the other
pairwise distances. In the real triple the commutator norm of a
path is a Euclidean combination of edge weights, not a maximum, so
Note I's bounds for d(2,4) need not transfer unchanged.

**What this answers.** Note I §3 called the order-one line
inconclusive because its test was run on a bare ℂ⁴ with an
unsuitable J. On a proper real triple the answer is: order-one does
not forbid the link; it licenses it exactly when the two vertices
share an algebra index.

## 2. The no-go for link generation

**Theorem D (support is preserved; derived for the stated class,
verified by script on ℂ⁴).** Let ℋ = ⊕ₓ ℋₓ be a decomposition into
bimodule components on which π(𝒜) and π°(𝒜) act block-diagonally
(each component carrying an irreducible bimodule, tensored with a
multiplicity space on which they act trivially), and let D₀ have
blocks (D₀)_{xy}. Support in this statement is bimodule-block
support: supp_B(D₀) := {(x, y) : (D₀)_{xy} ≠ 0 as an operator block}.
Within a block with (D₀)_{xy} ≠ 0, a fluctuation may populate
individual matrix entries that vanish in D₀ — possible as soon as
dim ℋₓ or dim ℋ_y exceeds 1 — and no entrywise strengthening of the
statement holds. (On the ℂ⁴ realisation of §1 every block is 1×1,
so the two notions coincide there, and script item 5, which tests
entrywise support, tests block support.)
Then every operator of the form

- A₁ = Σ π(aⱼ)[D₀, π(bⱼ)],
- Ã₁ = Σ π°(aⱼ)[D₀, π°(bⱼ)] (the real-structure copy), and
- A₂ = Σ π°(aⱼ)[A₁, π°(bⱼ)] (the second-order term of the
  first-order-free formalism [10])

has blocks (·)_{xy} that vanish whenever (D₀)_{xy} = 0, for x ≠ y.
In particular, a link between two components that is absent from D₀
is absent from A₁, Ã₁, A₂, and from every operator obtained from D₀
by iterated sums, commutators with π(a) or π°(b), and left/right
multiplication by π(a) or π°(b) — hence from the full fluctuated
operator of [10] at every order of that recursion. The statement
does **not** extend to products of two D₀-dependent factors: D₀²
already has (2,3) entry y_Aκ ≠ 0 (0.600 at y_A = 1.2, κ = 0.5),
following the two-step path 2–1–3, although (D₀)₂₃ = 0.

*Proof.* π(a) and π°(b) are block-diagonal, so left or right
multiplication by them, and commutators with them, map the (x,y)
block of any operator to an operator on that same block:
(π(a)Tπ(b))_{xy} = πₓ(a)T_{xy}π_y(b), and likewise for
commutators. A zero block therefore stays zero; sums and the
recursion to higher orders preserve this. ∎

*Verification:* script item 5 — 200 random draws for each of
A₁, Ã₁, A₂ on the Theorem A triple: the maximum entry outside
supp(D₀) is exactly 0.0.

**Corollary (consequence for the model).** In the Theorem A triple
the link (1,3) is a block of D that is empty in D₀ at κ = 0 and so
is never generated by fluctuation. Equivalently: link existence
needs (a) a mixed bimodule component (vertex 3 = (b₁, a₁)) in ℋ,
which is data about the multiplicity structure, and (b) a nonzero
entry in D₀ or a dynamical field with that support, which is a
further postulate. **Neither is an output of the algebra's
fluctuations.**

*Relation to Note I.* Proposition 3.2 of Note I (the full
algebra M₄(ℂ)) generates the link only because M₄(ℂ) acts
irreducibly on ℂ⁴: there the "sectors" are not distinct blocks, so
Theorem D's hypothesis fails — the dichotomy of Note I §3 (sectors
as blocks ⇒ no generation; generation ⇒ no sectors) is the same
statement.

*Scope and honesty.* (1) Theorem D's proof is a block-support
argument; the numerical check covers only the commutative algebra
ℂ⁴. The statement for noncommutative bimodule components is the same
argument; it has since been checked independently for
𝒜 = M₂(ℂ) ⊕ M₂(ℂ) and 𝒜 = ℂ ⊕ ℂ ⊕ M₂(ℂ), including the
tensor-factorised order-one rule and the vanishing of A₂ under
order-one (`spectral-emergence-4-matrix-summands-check.py`, an
independent verification; not re-run by this note's author). (2) We regard
Theorem D as a restatement of known structure — in Krajewski's
diagrams [4] fluctuations move along the links already present —
and claim no novelty beyond having stated and tested it for this
model. **[verify against the literature before submission]**

## 3. What the realisation does and does not say

**Does:**
- The "dormant versus activated" statement of Note I Theorem 3
  holds in a genuine real triple: infinite versus finite spectral
  distance between the sectors, now with an even grading, J, and
  order-one satisfied.
- Open problem 1 of Note I (derive the link) is sharpened to a
  combinatorial question: which multiplicity structures (which
  vertex sets, with which shared indices) occur, and why.

**Does not:**
- Derive κ ≠ 0, or the mixed component, from anything.
- Treat noncommutative summands numerically.
- Provide any physical prediction, or connect to the continuum
  (Note I §7 applies unchanged).
- Claim identity with the spectral Standard Model. Note I §1
  identifies D(κ) at y_A = y_B with the neutrino block of the
  finite Standard Model, where the four sites are the whole of
  H_F for one generation. In the present realisation the four
  sites are only the *particle half* of an eight-dimensional
  space. These are different readings of the same 4×4 matrix; no
  correspondence between them is claimed.

## 4. Open problems

1. **Noncommutative summands.** Repeat Theorems A and D with
   matrix summands (e.g. M₂(ℂ)), where order-one has more
   structure than the index rule of Proposition B.
2. **Which diagrams?** Classify the multiplicity structures that
   give a connected diagram with an even grading and KO-6, and ask
   whether any principle selects one.
3. **A dynamical link.** Promote κ to a field on an
   almost-commutative geometry M × F and study the potential the
   spectral action assigns it. This is the setting of the
   scalar-field extension of the spectral Standard Model [11];
   any new statement there requires comparison with that work.
4. **External verification** by someone expert in finite spectral
   triples.

## 5. A note on conventions (why this note exists)

An AI-proposed starter script for this test used the doubling
Π(a) = diag(π(a), conj π(a)) for every algebra element. In that
representation the "opposite action" Jπ(b)*J⁻¹ is the same
representation again, so order-zero fails for noncommutative
algebras (norm 13.0 for M₂ ⊕ M₂) and order-one fails already at
κ = 0 for ℂ⁴ (norm 12.5): such a test cannot filter links. Its
statement that the grading diag(1, 1, −1, −1) is incompatible with
the (1,3) link is also backwards (that grading anticommutes with the
link and fails on the intra-sector entries), its lift of γ as
diag(γ, γ) has the wrong KO-6 sign (Jγ = +γJ), and its "ℂ² ⊕ ℂ²"
sampler duplicates ℂ⁴. We record this because the failure mode —
an order-one test that does not vanish on the unlinked operator —
is the same one reported in Note I §3, and because the correct
test is the bimodule one given here.

## References

[1] A. Connes, *Noncommutative Geometry*, Academic Press, 1994.
[2] A. Connes and M. Marcolli, *Noncommutative Geometry, Quantum
Fields and Motives*, AMS Colloquium Publications 55, 2008.
[3] A. H. Chamseddine and A. Connes, The spectral action
principle, *Commun. Math. Phys.* **186** (1997), 731–750.
[4] T. Krajewski, Classification of finite spectral triples,
*J. Geom. Phys.* **28** (1998), 1–30. arXiv:hep-th/9701081.
[5] M. Paschke and A. Sitarz, Discrete spectral triples and their
symmetries, *J. Math. Phys.* **39** (1998), 6191–6205.
[6] B. Iochum, T. Krajewski and P. Martinetti, Distances in finite
spaces from noncommutative geometry, *J. Geom. Phys.* **37**
(2001), 100–125.
[7] P. Martinetti, From Monge to Higgs: a survey of distance
computations in noncommutative geometry, Contemp. Math. 676
(2016). arXiv:1604.00499.
[8] F. D'Andrea and P. Martinetti, A dual formula for the
spectral distance in noncommutative geometry, *J. Geom. Phys.*
**159** (2021), 103920.
[9] W. D. van Suijlekom, *Noncommutative Geometry and Particle
Physics*, Springer, 2015.
[10] A. H. Chamseddine, A. Connes and W. D. van Suijlekom, Inner
fluctuations in noncommutative geometry without the first order
condition, *J. Geom. Phys.* **73** (2013), 222–234.
arXiv:1304.7583. DOI 10.1016/j.geomphys.2013.06.006.
[11] A. H. Chamseddine and A. Connes, Resilience of the spectral
standard model, *JHEP* **09** (2012), 104. arXiv:1208.1030.
DOI 10.1007/JHEP09(2012)104.

## Appendix A. Verification record

`spectral-emergence-3-realization-check.py` — ALL CHECKS PASSED:

- 1a–1g: J² = +1; Jπ(a)*J⁻¹ = π°(a) (error 0.0); order-zero;
  JD = DJ at κ = 0, 0.5, 1.3; grading γ² = 1, γ = γ*, {γ, D} = 0 at
  all three κ; KO-6 sign Jγ = −γJ; [γ, π(a)] = [γ, π°(b)] = 0.
- 2a: order-one residual ≤ 9×10⁻¹⁶ for the realisation at
  κ = 0, 0.5, 1.3. 2b: single-sector labelling: 1.8×10⁻¹⁵ at κ = 0,
  5.06 at κ = 0.5, 15.3 at κ = 1.3. 2c: all 28 vertex pairs agree
  with the shared-index rule.
- 3a, 3b: κ = 0, a = (0, 0, c, c) has zero commutator; d(a₁, b₁) =
  2.0000 (κ = 0.5), 0.7692 (κ = 1.3), against 1/κ.
- 4: spec D₈(0.5) = spec D(0.5) with each eigenvalue doubled
  (max error < 10⁻¹²).
- 5a, 5b: 200 draws each of A₁, Ã₁, A₂ at κ = 0: maximum entry
  outside supp(D₀) is 0.0.

**Independent verification (matrix summands).** For
𝒜 = M₂(ℂ) ⊕ M₂(ℂ) (dim ℋ = 24) and 𝒜 = ℂ ⊕ ℂ ⊕ M₂(ℂ), the reviewer
reports, with script `spectral-emergence-4-matrix-summands-check.py`
(ALL CHECKS PASSED): the order-one kernel equals the left-preserving
plus right-preserving blocks on every block (16 and 81 blocks); A₂ = 0
exactly under order-one and ≠ 0 (norm 22.0) when order-one is
violated, with the Jacobi identity holding to 8×10⁻¹⁵; the maximum
A₁/Ã₁/A₂ entry in any cross-group block is exactly 0.0 while
within-group fluctuations are nontrivial; on an existing mixed link
the A₁ fluctuation space is the full M₂(ℂ) (dimension 4), against a
single complex scalar on the 1×1 link of §1. These numbers are the
reviewer's; the author re-checked only the D₀² path example.

*— End of working preprint —*
