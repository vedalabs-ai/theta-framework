# Notes on a Four-Point Spectral Model: Connectivity, Fluctuation Obstructions, and a Variational Activation Law

*Series subtitle: Spectral Emergence I.*

**Author:** Daniel Sadeh — ORCID 0009-0002-3629-2669
**Status: Working preprint — not peer-reviewed.** Not yet published or
submitted anywhere; circulation only by the author's decision.

**Accompanying computation scripts** (to be published with this
note in the project repository and its Zenodo record, so that every
number below can be re-run):

- `verification-round-1-check.py` — the state-weighted trace formulas,
  the threshold law and its reachability condition, the ℂ⁴
  obstruction, and the spectral distances (§§2, 3, 5).
- `spectral-emergence-check.py` — the enlarged-algebra results
  (§3) and the bare spectral-action stability map (§6.1).
  Prints ALL CHECKS PASSED.
- `spectral-emergence-2-check.py` — the intertwiner selection
  (§4), the γ-stabilisation theorem (§6.2), the degenerate case
  (§6.1), the order-one support patterns (§3), and the
  γ-elimination attempt (§6.3). Prints ALL CHECKS PASSED.
- `spectral-higgs-mapping-check.py` — the seesaw identification
  of §1 (characteristic polynomial, permutation/rephasing
  equivalence with the finite-Standard-Model neutrino block,
  light-eigenvalue asymptotics), the lepton trace identities,
  and the corrected truncation analysis of §6.1 (Taylor
  coefficients vs. positive moments; the derived condition
  A < Λ²; the cutoff-boundary minimum). Prints ALL CHECKS
  PASSED.

**AI-use and methods declaration.** Large language models were used
during the drafting and structuring of this note and of the parent
framework, including in the discussions that generated candidate
constructions, and in carrying out and checking the computations
reported here. Every computation was verified by explicit matrix
and numerical computation in the scripts listed above; Appendix A
summarises the verification record. No AI output is presented as
independent evidence or proof, and no experimental data are
reported. The negative and null results were produced by the same
methods as the positive ones and are reported on the same footing.
The author takes full responsibility for the claims made, and for
the distinction between derived and postulated statements
throughout.

## Abstract

We study a four-point finite spectral triple with two sectors and
one coupling κ as a model of "activation" from a disconnected to a
connected geometry. Spectrum, traces and spectral distance are
exact; most are standard. We show that sector-respecting algebras
cannot generate the link by inner fluctuations, that M₄(ℂ) can
only at the cost of sectors, grading and real structure, and that
SU(2)-covariance fixes its shape. A state-weighted variational law
gives an exact activation threshold, conditional on a free
parameter r. A link-cost term γ stabilises the spectral action's
scale, but we show γ cannot be eliminated by coupling the two
mechanisms.

**Labelling convention (project rule).** Every statement below is
*derived* (proved or computed from the stated structure) or
*postulated* (placed into the structure by hand). The first arrow
of the parent programme,
Θ → (𝒜, ℋ, D₀), is a foundational postulate and is not touched by
anything in this note.

## Introduction and relation to prior work

This note uses only standard machinery of noncommutative
geometry: spectral triples and Connes' distance formula [1],
their textbook treatments [2, 9], the spectral action [3], and
the finite (dimension-zero) spectral triples classified in
[4, 5]. That classification is diagrammatic: in Krajewski's
diagrams [4] a finite triple is drawn with vertices for the
summands of the algebra and links for the off-diagonal blocks of
the Dirac operator, and Paschke–Sitarz [5] classified
zero-dimensional triples over complex and real algebras.
Spectral distances on finite spaces were computed explicitly in
[6]; the survey [7] collects the finite and almost-commutative
distance computations, and [8] gives a dual formula for the
distance. Against that background, the model of §1 is a minimal
two-vertex, one-link diagram, and the results of §§1–4 are,
individually, standard or elementary — each is flagged as such
where it appears. What this note adds is: (a) the complete
derived-versus-postulated accounting for this one model,
including the explicit structural costs of the only algebra that
generates the link (§3); (b) the state-weighted variational
analysis of §5 — the threshold law and its corrected
thermal-reachability condition (the natural claim that a dormant
ground state and a reachable threshold impose incompatible
conditions is false; the error is a sign); and
(c) the stability analysis of §6, including the negative result
that the stabilising weight γ cannot be eliminated by coupling
the two variational mechanisms (§6.3).

## 1. The finite model and its exact spectrum

The four-point finite spectral triple, with the algebra ℂ⁴ until
§3:

    𝒜 = ℂ⁴,   ℋ = ℂ⁴,   π(a) = diag(a₁, a₂, a₃, a₄),

    D(κ) = ⎛ 0    y_A   κ     0  ⎞
           ⎜ y_A   0    0     0  ⎟
           ⎜ κ     0    0    y_B ⎟
           ⎝ 0     0    y_B    0  ⎠ ,      s ≡ κ² ≥ 0,

with sector scales y_A, y_B > 0 (*postulated* inputs). At κ = 0
the geometry has two components, {1,2} and {3,4}; at κ ≠ 0 it is
connected. **Activation** in this note means exactly: κ ≠ 0 —
nonzero off-diagonal spectral coupling. The state-weighted
analysis of §5 uses ρ(p) = diag((1−p)/2, (1−p)/2, p/2, p/2), the
sector-occupation state (*postulated* family).

**Theorem 1 (exact spectrum; derived).**
det(λI − D(κ)) = λ⁴ − (A + s)λ² + B, where A = y_A² + y_B² and
B = y_A²y_B². Hence spec D(κ) = {±√q₊, ±√q₋} with

    q_±(s) = (A + s ± √((A + s)² − 4B)) / 2.

*Proof.* Direct expansion of the determinant along the block
structure, then solving the quadratic in λ². ∎
*Verification:* `spectral-emergence-check.py`, "eigenvalue formula"
(200 random draws, max err ~10⁻¹⁵).
*Relation to prior work:* finite triples of this form are part of
the classified landscape of [4, 5]. Theorem 1 itself is an
elementary 4×4 determinant, and Theorem 2 a standard trace
computation from it; both are included for completeness, because
every later section uses the closed forms. No novelty is claimed
for either.

*A coincidence worth recording.* At y_A = y_B =: m, D(κ) is —
up to a permutation and rephasing of the basis — the
one-generation neutrino block of the finite Dirac operator of
the spectral Standard Model [2, 9]: the two Dirac links carry
m and its conjugate, the (1,3) link carries the Majorana mass
M_R = κ, and the spectrum ±(√(m² + M_R²/4) ± M_R/2) of
Theorem 1 is the seesaw spectrum, with light eigenvalue
m²/M_R for M_R ≫ m ([9], §14.1.3, prints the matrix in an
ordering whose support is exactly {(1,2), (1,3), (3,4)}). The
identification requires y_A = y_B — in the finite Standard
Model the two Dirac links are related by the real structure —
so this note's y_A ≠ y_B regime has no counterpart there.
Nothing in the note uses the identification: the algebra,
the state ρ(p), and the functionals of §§5–6 are not those of
the finite Standard Model, and no physical claim is attached
to it. It is recorded because it fixes what (m, κ) would mean
in that established context, and because it warns against one
misreading: there κ = M_R is a constant entry of the finite
Dirac operator, not a thermally switched coupling.
Verification: `spectral-higgs-mapping-check.py`, items 1–2.

**Theorem 2 (traces and the quartic ratio; derived).**

    Tr D(κ)² = 2(A + s),
    Tr D(κ)⁴ = 2(y_A⁴ + y_B⁴) + 4As + 2s²,
    R(s) := Tr(D⁴)/Tr(D²)² = 1/2 − B/(A + s)²,
    dR/ds = 2B/(A + s)³ > 0,   R(s) → 1/2 as s → ∞.

*Proof.* Tr D² and Tr D⁴ are the power sums of the eigenvalues of
Theorem 1: 2(q₊ + q₋) = 2(A + s) and
2(q₊² + q₋²) = 2[(A + s)² − 2B]. Substituting gives R(s);
differentiation is immediate. ∎
*Verification:* `spectral-emergence-check.py` (trace identities,
200 draws); `verification-round-1-check.py` (state-weighted analogues,
§5).

Note what Theorem 2 already fixes: R(s) is a *bounded, increasing*
function of the coupling, with no interior extremum. Any scale
selection must come from a functional with more structure than
the ratio alone (§6).

## 2. The metric connectivity transition

Equip the triple with Connes' spectral distance

    d_D(i,j) = sup{ |a_i − a_j| : a = a* ∈ ℂ⁴, ‖[D, π(a)]‖ ≤ 1 }.

**Theorem 3 (connectivity transition; derived).**
1. At κ = 0, for i ∈ {1,2} and j ∈ {3,4}: d_{D(0)}(i,j) = +∞.
2. At κ ≠ 0 all pairwise distances are finite, and

       d_D(1,3) = 1/|κ|   exactly,
       1/|κ| ≤ d_D(2,4) ≤ 1/|y_A| + 1/|κ| + 1/|y_B|.

*Proof.* (1) At κ = 0 take a = (c_A, c_A, c_B, c_B): then
[D(0), π(a)] = 0 while |a₁ − a₃| = |c_A − c_B| is unbounded.
(2) The nonzero entries of [D(κ), π(a)] are ±y_A(a₂ − a₁),
±κ(a₃ − a₁), ±y_B(a₄ − a₃). The choice
a = (0, 0, |κ|⁻¹, |κ|⁻¹) has commutator norm 1 and attains
|a₃ − a₁| = |κ|⁻¹; conversely ‖[D, π(a)]‖ ≤ 1 bounds each of
|a₂ − a₁|, |a₃ − a₁|, |a₄ − a₃| by the reciprocal link weights,
and the (2,4) bound is the triangle inequality along the path
2–1–3–4. ∎
*Verification:* `verification-round-1-check.py`, item (d) — direct
numerical optimisation of the distance formula; the sharper
values d(2,4) = 2.663 at κ = 0.5 and 2.262 at κ = 1.3 (bounds
4.262 and 3.031) are computed there.

*Relation to prior work.* The distance formula is Connes' [1].
For the two-point space, the spectral distance is the reciprocal
of the off-diagonal entry of D — the classical computation, done
in [6] and surveyed in [7] (see also the dual formula of [8]).
The value d(1,3) = 1/|κ| in Theorem 3 is exactly that
two-point-type result applied to the linked pair, and is not
new. Moreover, [6] shows that for a *general* four-point space
the distances are roots of polynomials admitting no closed
formula; the present model is tractable only because its Dirac
operator has a chain structure — each point is linked to at most
two others — which reduces the optimisation to the path bound
proved above. What is specific to this note in §2 is the
assembly: the infinite-to-finite transition stated for the
two-sector model, with the (2,4) bounds, not the distance values
themselves.

This is the model's central exact statement: in this geometry,
"dormant" and "activated" differ by a *proved* metric property —
infinite versus finite spectral distance between the sectors.
It is a statement about a four-point space. What it is not is
spacetime (§7).

## 3. Can the link be generated? Fluctuation obstructions

An inner fluctuation is A = Σ_j a_j[D₀, b_j] (plus JAJ⁻¹ in a real
triple). The question is whether some choice of algebra makes the
(1,3) link one of these, instead of an inserted parameter.

**Proposition 3.1 (sector-respecting algebras; derived).** Let the
algebra be represented block-diagonally with respect to
ℂ⁴ = ℂ²_A ⊕ ℂ²_B and let D₀ be block-diagonal. Then every inner
fluctuation is block-diagonal, and no fluctuation creates an
inter-sector link.

*Proof.* π(a), π(b), D₀ block-diagonal ⇒ [D₀, π(b)]
block-diagonal ⇒ a[D₀, b] block-diagonal ⇒ every sum is. ∎

This covers 𝒜 = ℂ⁴ (diagonal representation; verified exactly
over 300 random fluctuation sums including the J-copy for
J = conjugation: max off-support entry 0.0) and
𝒜 = M₂(ℂ) ⊕ M₂(ℂ) with D₀ = diag(y_A σ₁, y_B σ₁) (verified over
200 random sums; the fluctuation span has rank 8 — fluctuations
generate *everything inside* the sectors and *nothing between*
them). **The sector decomposition, if the algebra respects it, is
fluctuation-proof.** Verification: `verification-round-1-check.py`
item (c); `spectral-emergence-check.py`, Part 1(i).

*Relation to prior work.* Proposition 3.1 is a direct, one-step
consequence of block structure; it is stated as a proposition
only because the accounting of this section turns on it. In
Krajewski's diagrammatic classification [4], inter-sector
couplings are precisely the links of the diagram — equivalently,
bimodule couplings between the sector algebras — and the
proposition says, in that standard language, that fluctuating a
block-diagonal D with a block-diagonal algebra cannot produce a
diagram link that is not already in the data. This is the
standard picture, restated for the minimal case, not a new
obstruction theory.

**Proposition 3.2 (the full algebra; derived, at a stated price).**
For 𝒜 = M₄(ℂ) on ℂ⁴, fluctuation sums span all of M₄(ℂ) (rank
16 of 16), and the link is an inner fluctuation with explicit
elements (matrix units E_ij are 1-indexed, as in §1; the link is
the (1,3) entry):

    E₁₁[D₀, E₂₃] = y_A·E₁₃,    E₃₃[D₀, E₃₂] = −y_A·E₃₁,
    κ(E₁₃ + E₃₁) = (κ/y_A)·E₁₁[D₀, E₂₃] − (κ/y_A)·E₃₃[D₀, E₃₂],

with D₀ + κ(E₁₃ + E₃₁) = D(κ) self-adjoint. Convention: a complex
(non-real) spectral triple; self-adjointness of the fluctuated
operator imposed directly; the first-order condition is a
real-triple condition and does not apply here. Verification:
`spectral-emergence-check.py`, Part 1(ii) (all identities to
< 10⁻¹²).

*The price, stated plainly.*
1. **The sectors are no longer algebraic.** M₄(ℂ) does not know
   the decomposition ℂ²⊕ℂ²; "two sectors" survives only as the
   block form of the chosen D₀. The algebra permits the link by
   permitting *everything* — the link is *allowed*, not
   *selected*.
2. **No even grading.** A grading must commute with M₄(ℂ); its
   commutant is ℂ·**1** (verified, dimension 1), so γ = ±**1**
   and {γ, D₀} = 0 forces D₀ = 0. The M₄ triple is necessarily
   odd.
3. **No real structure in the defining representation.** A real
   structure needs JbJ⁻¹ in the commutant for all b; the
   commutant is only the scalars. A real version requires the
   doubled space, not computed here.

**The sector-preserving alternative (postulated).** Adjoining a
linking bimodule ℰ_AB and setting
D_Φ = [[D_A, Φ], [Φ†, D_B]], Φ ∈ ℰ_AB, makes the link
well-defined *by construction*, preserving sectors and grading —
but Φ and ℰ_AB are postulated additions, not outputs of the
structure.

**The order-one line is inconclusive (reported as such).** A
natural first test is the order-one condition
[[D, π(a)], Jπ(b)*J⁻¹] = 0 on the bare ℂ⁴ space with
J = conjugation (or sector-swapping conjugation). We computed the
commutator support patterns — supp[D₀, π(a)] is the four
intra-block entries, supp[V, π(a)] for a general off-block V is
all eight cross-block entries (`spectral-emergence-2-check.py`,
Task 1(d)) — but the test itself is **not a valid order-one
filter**: with J of either naive form, Jπ(b)*J⁻¹ is again
diagonal, and the double commutator [[D₀, π(a)], π(b)] is already
nonzero for the *unlinked* D₀ (max norm 8.34 over 50 random real
diagonal draws). An expression that does not vanish on the
unlinked operator cannot certify or forbid a link. A proper test
requires a real spectral triple on a doubled space (§8,
problem 3). This line is recorded as **inconclusive**, not as a
result.

## 4. The link's shape: Schur intertwiner selection

Section 3 asks whether a link can *arise*. A different structural
question asks what form a link may take *if* it is required to
respect a symmetry the two sectors share.

**Theorem 4 (intertwiner reduction; derived).** Let
D₀ = diag(y_A σ₁, y_B σ₁) on ℂ²_A ⊕ ℂ²_B, and let
ΔD = [[0, T], [T†, 0]] be an off-diagonal perturbation commuting
with diag(U, U) for all U in SU(2) (or U(2)). Then
T = κ·**1**₂ for some κ ∈ ℂ. The perturbation ΔD is self-adjoint
for every such T (by its block form), and the phase of κ is
removable by rephasing sector B — diag(**1**₂, e^{iφ}**1**₂)
preserves D₀ and sends κ → e^{−iφ}κ — so the physical content is
**one real parameter |κ| ≥ 0**, and the intertwiner operator is

    D_int(κ) = ⎛ y_A σ₁    κ 1₂ ⎞
               ⎝ κ 1₂    y_B σ₁ ⎠ ,      κ ∈ ℝ after rephasing.

*Proof.* Commuting with diag(U, U) for all U is commuting with
the Pauli matrices σ₁, σ₂, σ₃; by Schur's lemma the commutant of
an irreducible representation is the scalars, T = κ**1**₂. The
rest is the paragraph above. ∎
*Verification:* `spectral-emergence-2-check.py`, Task 1(b) — the
commutant is computed as a linear system: rank 3 of 4, nullity 1,
null vector exactly vec(**1**₂); κ**1**₂ commutes with 200 random
SU(2) elements (max commutator 0.0) while generic T does not.
For D_int: Tr(D_int²) = 2(y_A² + y_B² + 2κ²) exactly, and at
(y_A, y_B, κ) = (1.2, 0.7, 0.5) the eigenvalues are
±1.509017, ±0.390983 (both verified to < 10⁻⁵).

*A remark on the proof.* A tempting one-line justification —
"self-adjointness requires T† = T" — is not the operative step,
since [[0, T], [T†, 0]] is self-adjoint for arbitrary T. The
conclusion (a single real coupling) stands via the rephasing
argument above, not via that step.

*Scope.* Theorem 4 restricts the *shape* of an allowed link; it
does not derive κ ≠ 0. Why the sectors share the symmetry, and
why an intertwiner appears at all, remain structural assumptions
of the model.

*Relation to prior work.* Theorem 4 is Schur's lemma — a
standard result of representation theory — applied to the
intertwiner space of the shared sector symmetry. Its only
model-specific content is the rephasing observation above and
the explicit form of D_int.

## 5. A variational activation law — conditional on the parameter regime

Replace the parameter κ by a state. With ρ(p) as in §1
and the state-weighted free energy (c₀ > 0, r := c₂Λ²/c₀ a
*free* parameter of the functional)

    F[p, s] = c₂Λ²·Tr(ρ(p)D²) + c₀·Tr(ρ(p)D⁴) − T·S_vN(p),
    S_vN(p) = −[(1−p)ln(1−p) + p ln p] + ln 2,

minimisation over s ≥ 0 derives the threshold instead of
inserting it.

**Conditional status, stated up front.** The law of Theorem 5
is exact, but the activation it describes is *conditional*: as
shown below, thermal activation is reachable only in the regime
r < −2(y_A² + y_B²), and r is a free parameter of the
functional F, chosen by hand, not derived from the structure.
The model therefore exhibits activation only in the parameter
regime its free parameters select. No statement in this section
— or in the abstract — should be read as claiming unconditional
or parameter-free switching.

**Theorem 5 (state-weighted traces and threshold law; derived).**

    Tr(ρ(p)D²) = (1−p)y_A² + p y_B² + s/2,
    Tr(ρ(p)D⁴) = (1−p)y_A⁴ + p y_B⁴ + (s/2)(y_A² + y_B²)
                 + (1−p)s y_A² + p s y_B² + s²/2,

and, with Δ_y := y_A² − y_B² and
μ₀ := (3/2)y_A² + (1/2)y_B² + r/2,

    s_*(p) = max(0, Δ_y·p − μ₀).

*Proof.* The traces are direct entry-wise computations. The
cross-term is the content: (1−p)s y_A² + p s y_B²
= s y_A² − Δ_y·p·s — occupation and mixing are bilinearly
coupled by the algebra itself, with no inserted coupling.
Differentiating in s at fixed p,
(1/c₀)∂F/∂s = s − Δ_y p + μ₀, whose unique minimiser on s ≥ 0
is the stated law. ∎
*Verification:* `verification-round-1-check.py`, item (b) — symbolic
differentiation (sympy) and numeric minimisation over 60 random
draws. (A caution on the cross-term: it is easily mis-stated —
a plausible variant of the Tr(ρD⁴) formula gives 1.7960 where
direct evaluation gives 2.0848, at the test point used in
`verification-round-1-check.py`. The formula above is the verified
one.)

**Corrected reachability (derived).** The following natural
claim is false: that a dormant ground state and a reachable
threshold impose incompatible inequalities on r — an
"obstruction" to thermal activation. The error is a sign:
E_B > E_A ⟺ r < −(y_A²+y_B²), not r >. With the corrected sign,
a dormant ground state and p_c < 1 hold simultaneously
(explicit counterexample in `verification-round-1-check.py`). The
true thermal-reachability condition is different: heating from
p = 0 at s = 0 raises p only
toward 1/2, so thermal activation requires

    p_c = μ₀/Δ_y < 1/2   ⟺   r < −2(y_A² + y_B²)   (for Δ_y > 0).

**The firing example (computed).** At (y_A, y_B, r) = (1.5, 0.4,
−5.0), p_c = 0.457 < 1/2 and the ground state is dormant
(E_A < E_B). Joint minimisation of F over (p, s) gives s_* = 0
at T = 0.05 and (p_*, s_*) = (0.478, 0.044) at T = 60, with s_*
matching the law Δ_y p − μ₀. When p_c ∈ (1/2, 1) the threshold
exists on paper but temperature alone never reaches it.
Verification: `verification-round-1-check.py`, item (b);
reproduced as the w = 0 baseline in
`spectral-emergence-2-check.py`, Task 2[A].

Two honest qualifications. First, the activation regime requires
r negative and large; r is a free parameter of the functional,
and this condition is *recorded*, not derived. Second, these are
finite-system bifurcations of a variational problem — a
four-dimensional system has no thermodynamic phase transition,
and none is claimed.

## 6. Stability and scale selection

### 6.1 The bare spectral action: local instability, no scale

With the exact spectrum (Theorem 1), the finite spectral action
— the trace functional of the spectral action principle [3],
which for a finite triple is a finite sum over the spectrum —
is the closed form S_Λ(x) = 2f(√q₊/Λ) + 2f(√q₋/Λ), x = κ², and
S_Λ(x) → 2f(0) = 2 as x → ∞.

**Proposition 6.1 (the a₂ sign condition; derived).**

    a₂ := S′_Λ(0) = [ h(y_B/Λ) − h(y_A/Λ) ] / (y_A² − y_B²),
    h(t) := −t·f′(t)     (y_A ≠ y_B; degenerate limit in script).

For the Gaussian and rational cutoffs, h rises on (0,1) and falls
on (1,∞); hence a₂ < 0 — κ = 0 locally unstable — whenever
h(y_B/Λ) < h(y_A/Λ), which holds across most of the grid.
*Degenerate case (verified):* at y_A = y_B = 1, Λ = 2, Gaussian,
a₂ = −0.292050, and the degenerate spectrum splits as
q_±(x) = y² + x/2 ± √(x(y² + x/4)).
Verification: `spectral-emergence-check.py` (a₂ against finite
differences, including the degenerate limit);
`spectral-emergence-2-check.py`, Task 1(c) (the degenerate
values, to 10⁻⁶).

**Global minima (computed; the region map).** On the 60-point
grid of `spectral-emergence-check.py`: the minimum sits at x = 0
in 12/60 points (all at Λ at or below the sector scales); it
*runs away* in 47/60 (S still decreasing toward its asymptote at
the grid edge — no finite scale selected); and there is exactly
**one** moderate scale-setting interior minimum (Gaussian,
(y_A, y_B, Λ) = (1.2, 0.7, 1.0): κ* = 0.858, depth 0.027), plus
one borderline case. The rational cutoff has no moderate minimum
anywhere.

**The polynomial truncation, corrected.** Truncating the finite
sum Tr f(D/Λ) at order D⁴ gives the *Taylor* coefficients of f
at 0, not the positive moments f₂, f₄ of the four-dimensional
spectral action — two different objects. For the Gaussian,
Tr e^{−D²/Λ²} = Tr**1** − Λ⁻²Tr D² + (1/2)Λ⁻⁴Tr D⁴ − ⋯, so in
S_mom = c₄Λ⁴Tr**1** + c₂Λ²Tr D² + c₀Tr D⁴ the Tr D² coefficient
is negative automatically, and the truncated action has a
stationary point at x_* = Λ² − A, nonzero exactly when A < Λ²:
a derived sign, not an inserted one. (An earlier version of
this paragraph asserted that a nonzero minimum "requires
c₂ < 0, which is not the moment of a positive cutoff"; that
conflated the Taylor coefficient with the moment
f₂ = ∫₀^∞ f(u)u du = +1 and was wrong.) The stationary point
is nevertheless not a selected scale. At x_* the expansion
parameter √q₊(x_*)/Λ ≈ 1 (0.9999 at the test point below): the
minimum sits at the cutoff, where the truncation is
uncontrolled. And the exact action does not support it: at
(y_A, y_B, Λ) = (0.3, 0.2, 2.0), x_* = 3.87 with
S′_Λ(x_*) = −0.184, and the exact action's only interior
minimum is at x ≈ 54.4 ≈ 13.6Λ², with depth 3×10⁻⁵ below its
asymptote — supra-cutoff and negligible. The truncation also
misstates Proposition 6.1's local condition: truncated a₂ < 0
holds iff A < Λ², while the exact condition is
h(y_B/Λ) < h(y_A/Λ) (at (0.9, 0.85, 1): exact a₂ = −0.218,
truncated a₂ = +1.065). Verification:
`spectral-higgs-mapping-check.py`, items 3–4. This section's
conclusion stands, with its reason corrected: the bare action
selects no finite scale — not because the sign must be
inserted (it is derived from f), but because the only
candidate minimum is a cutoff-boundary artefact of the
truncation.

### 6.2 The γ-stabilisation theorem

The runaway is a property of the *bare* action. Adding the link
cost suggested by Theorem 3 — the link distance is
d(1,3) = x^{−1/2}, so γx = γ/d² penalises short links — closes
it:

**Theorem 6 (stabilisation; derived).** Let f be a decaying
cutoff with f(0) = 1, f(∞) = 0, f′(∞) = 0, and suppose
a₂ = S′_Λ(0) < 0. For 𝒥_Λ(x; γ) = S_Λ(x) + γx and every
γ ∈ (0, −a₂): 𝒥′(0⁺) = a₂ + γ < 0 and 𝒥′(x) → γ > 0 as
x → ∞, so 𝒥 attains at least one finite interior minimum
x_* > 0, with κ_* = √x_* and d(1,3) = 1/κ_*.

*Proof.* 𝒥′(0⁺) = a₂ + γ < 0 by hypothesis; S′_Λ(x) → 0 as
x → ∞ (since f′(∞) = 0), so 𝒥′(x) → γ > 0; a continuous
function decreasing at 0⁺ and eventually increasing attains a
finite interior minimum. ∎
*Verification:* `spectral-emergence-2-check.py`, Task 1(a) —
the theorem's logic checked on a grid (γ at 0.1–0.9 of −a₂;
control γ > −a₂ gives 𝒥′(0⁺) > 0), and the five cases
tabulated below reproduced to ≤ 5×10⁻⁵ in every entry
(γ = −a₂/2 throughout):

| (y_A, y_B, Λ) | cutoff | a₂ | x_* | κ_* | d = 1/κ_* | gain 𝒥(0)−𝒥(x_*) |
|---|---|---|---|---|---|---|
| (1.5, 0.4, 1.0) | Gauss | −0.09646 | 0.4501 | 0.6709 | 1.4905 | +0.0099 |
| (1.2, 0.7, 1.0) | Gauss | −0.08629 | 0.2876 | 0.5363 | 1.8647 | +0.0058 |
| (2.0, 1.0, 2.0) | Gauss | −0.11545 | 2.4711 | 1.5720 | 0.6361 | +0.0637 |
| (1.5, 0.4, 1.0) | rational | −0.09006 | 1.5616 | 1.2496 | 0.8002 | +0.0291 |
| (1.2, 0.7, 1.0) | rational | −0.04455 | 1.5059 | 1.2272 | 0.8149 | +0.0139 |

Theorem 6 is exact — and γ is *chosen* in the window (0, −a₂).
Whether that choice can be removed is the subject of §6.3.

### 6.3 The γ-elimination attempt: coupling the two mechanisms

**Attempt A — the combined functional.** Couple §5's law to
§6.1's action, with c₀ normalised to 1:

    F_total[p, s] = F_Gibbs[p, s] + w · S_Λ(s),
    F_Gibbs[p, s] = r·Tr(ρD²) + Tr(ρD⁴) − T·S_vN(p)

(exactly the functional of Theorem 5 plus w times the §6.1
spectral action of the same D(s), Gaussian cutoff, Λ = 1).
Joint minimisation over (p, s), computed in
`spectral-emergence-2-check.py`, Task 2[A]:

- *Finiteness is never the problem:* F_Gibbs already contains
  +s²/2, so F_total is coercive in s and s_* is finite for every
  w ≥ 0. The runaway of §6.1 does not return.
- *But the selected scale is a function of w.* In the firing
  regime of §5 at T = 60: s_* = 0.044 (w = 0), 0.087 (w = 0.5),
  0.126 (w = 1), 0.192 (w = 2), 0.339 (w = 5) — a factor ~7.7
  across the scanned range, with p_* essentially unchanged
  (0.478–0.480). The spectral term acts through
  ∂F_total/∂s = (s − Δ_y p + μ₀) + w·S′_Λ(s): since
  S′_Λ < 0 in this regime, w lowers the effective threshold by
  ≈ w·|a₂|/Δ_y in p_c.
- *And w is load-bearing, not decorative.* In the control
  regime r = −4.2 (p_c = 0.648 > 1/2), the pure Gibbs-type law
  can never fire thermally: s_* = 0 at T = 60 for w = 0, 1, 2. But
  w = 5 gives s_* = 0.086 and w = 10 gives s_* = 0.290. A
  large enough weight *switches activation on in a regime
  where the derived law forbids it*. Whether the model
  activates at all can therefore depend on the free weight.

**Verdict on Attempt A: γ is not eliminated; it is renamed w.**
Any w in a wide range gives a well-defined model, and the
models disagree about the selected scale and, at the boundary,
about activation itself. No value of w is singled out by the
two functionals being added.

**Attempt B — the exact state-weighted action.** Replace the
truncated polynomial by the untruncated object it truncates:

    F_B[p, s] = Tr(ρ(p) f(D(s)²/Λ²)) − T·S_vN(p),

computed exactly by eigendecomposition (no moment expansion).
There is now genuinely **no added weight**: the only coefficient
is T, whose status is that of the state temperature — the same
status it already had in Theorem 5, not an action weight.
Joint minimisation (`spectral-emergence-2-check.py`, Task 2[B],
Gaussian cutoff, 48-point grid over (y_A, y_B), Λ, T):

- At Λ = 1: s_* = 0 at every grid point but one —
  (1.2, 0.7), T = 1 gives s_* = 0.355 with depth 0.0018,
  negligible.
- At Λ = 2: genuine interior minima s_* > 0 at *every* grid
  point, and they are not boundary artefacts (identical to
  three decimals with the s-cap raised from 400 to 5000; depth
  vs s = 0 is +0.23 to +0.26). But the selected scale is
  **supra-cutoff**: κ_* ≈ 4.3–4.4, κ_*/Λ ≈ 2.2, with depth
  against the s → ∞ asymptote only ≈ +0.011; and s_* drifts
  with temperature (9.8 → 26.0 as T goes 0.02 → 1 at
  (1.5, 0.4, Λ = 2)). The minimum sits where the Gaussian has
  already saturated — a property of the cutoff's tail, at a
  coupling larger than the cutoff that defines the model.

**Verdict on Attempt B:** the free weight is absent, but the
selection it was meant to perform is not achieved either: at
the model's own scale (Λ = 1) the exact action does not
activate, and where it does activate (Λ = 2) the selected
coupling lies outside the regime in which the cutoff
interpretation is self-consistent, and moves with T.

**Bottom line of the attempt.** γ was **not** eliminated. In
the polynomial coupling it survives as w, demonstrably
load-bearing. In the exact action it is absent, but the
resulting scale selection is supra-cutoff and
temperature-drifting. The cleanest statement the computation
supports is the parameter accounting of §6.4.

### 6.4 The resulting model: complete parameter list

The combined variational model (Attempt A form; Attempt B
differs as noted):

*Postulated structure:* the finite triple and its two-sector
decomposition; the state family ρ(p); the cutoff shape f; the
functional forms (Theorem 5's F, the spectral action S_Λ).

*Continuous parameters — all FREE inputs unless marked:*
- y_A, y_B > 0 — sector scales.
- Λ > 0 — cutoff scale (enters S_Λ; in F_Gibbs it is folded
  into r).
- r = c₂Λ²/c₀ — coefficient ratio of the Gibbs-type functional
  (c₀ = 1 normalisation). The activation regime requires
  r < −2(y_A² + y_B²): a condition on a free parameter,
  recorded, not derived. One qualification (§6.1): if F is
  *identified* with the order-D⁴ Taylor truncation of the
  state-weighted action Tr(ρ(p)f(D²/Λ²)) of Attempt B, r is
  fixed by the postulated cutoff's Taylor coefficients,
  r = 2Λ²f′(0)/f″(0) — Gaussian r = −2Λ², turning the
  activation condition into A < Λ²; rational r = −Λ²;
  f(u) = e^{−u²} gives r = 0. That is derivation from the
  postulated f, not from the geometry; the identification is
  an extra assumption, and §6.1 shows the truncation is
  uncontrolled at the minimum it produces. As F is defined in
  §5, r remains free and the count below is unchanged.
- T ≥ 0 — state temperature (a parameter of the state, as in
  Theorem 5).
- w ≥ 0 — relative weight of S_Λ in F_total (Attempt A only).
  **This is the γ of Theorem 6 under a new name.**

*Derived (fixed by the structure once the above are given):*
the spectrum and R(s) (Theorems 1–2); the distances
(Theorem 3); the link's allowed shape (Theorem 4); the
threshold law s_*(p) and p_c (Theorem 5); the a₂ sign
condition (Proposition 6.1); the stabilisation window
γ ∈ (0, −a₂) (Theorem 6); the joint minima of §6.3 as
functions of the free parameters.

Count: six continuous free parameters (y_A, y_B, Λ, r, T, w)
plus the discrete structural choices. Attempt B removes w —
five free parameters — at the cost described in §6.3. No
parameter is fitted to any datum, because there is no datum
(§7).

## 7. What this note is not

- **Not a continuum theory.** A four-point space is not a
  manifold, still less 4D spacetime. A continuum limit would
  require a sequence of triples 𝔗_N with convergent
  metric/spectral data and Weyl-type eigenvalue scaling
  𝒩_D(λ) ~ C₄λ⁴ over a resolved regime. Only preliminary
  grid diagnostics exist (1D mode counting approaches the 2¹
  law with resolution; coarse 4D grids give ratios far from
  2⁴ = 16, exactly the discreteness artefact one expects) —
  labelled **preliminary**, not a construction, and not
  reproduced as a result here.
- **Not Lorentzian, not dynamical.** Everything is Euclidean
  and finite; no causal structure, no Einstein-type equation,
  no time evolution is derived.
- **Not empirical.** No measured quantity is computed, fitted,
  or predicted.
- **Not evidence for the premise.** The premise (a pre-geometric
  ground, Θ, whose postulated structure is activated by
  perturbation) is *postulated* throughout. The theorems are
  about the finite models. They show the programme's central
  metaphor — dormant versus activated structure — can be made
  into exact mathematics with sharp obstructions and one
  derived activation law. They do not show the world is like
  this.
- **Not peer-reviewed**, and not yet checked by any
  mathematician outside this project. The scripts make every
  number reproducible; the proofs are short enough to check by
  hand, and should be.

## 8. Open problems, ranked

1. **Derive the link's existence.** Every route forbids the
   link (sector-respecting algebras, §3), permits it vacuously
   (M₄, §3), postulates it (bimodule, §3), or fixes only its
   shape (Theorem 4). A construction in which the dormant
   structure's own admissible dynamics *requires* an
   inter-sector term — or a proof that none exists in this
   class — is the programme's first problem.
2. **Eliminate the last free weight.** §6.3 shows γ/w is
   load-bearing in the polynomial coupling and that the exact
   action's selection is supra-cutoff. A single principle that
   fixes the relative weight of action and link cost — or
   derives γ itself — is missing.
3. **A proper real-triple test.** The order-one condition must
   be evaluated on a doubled space with a genuine real
   structure J (J² = ±1, JD J⁻¹ = ±D), where it can actually
   filter couplings. The bare-ℂ⁴ test is inconclusive (§3).
4. **The continuum limit (T4).** A sequence 𝔗_N of finite
   triples carrying the linking rule, with metric convergence
   and four-dimensional Weyl scaling demonstrated in a
   resolved regime — not read off a coarse grid.
5. **Empirical contact.** Any one quantity, computed from
   fixed parameters stated in advance, that could fail against
   a measurement or an established limit. None exists yet;
   until one does, this remains mathematics motivated by a
   metaphysical premise, and is presented as exactly that.

## References

[1] A. Connes, *Noncommutative Geometry*, Academic Press, San
Diego, 1994. ISBN 978-0-12-185860-5.

[2] A. Connes and M. Marcolli, *Noncommutative Geometry,
Quantum Fields and Motives*, Colloquium Publications 55,
American Mathematical Society, Providence, RI, 2008.
ISBN 978-0-8218-4210-2.

[3] A. H. Chamseddine and A. Connes, The spectral action
principle, *Commun. Math. Phys.* **186** (1997), 731–750.
DOI: 10.1007/s002200050126. arXiv:hep-th/9606001.

[4] T. Krajewski, Classification of finite spectral triples,
*J. Geom. Phys.* **28** (1998), 1–30.
DOI: 10.1016/S0393-0440(97)00068-5. arXiv:hep-th/9701081.

[5] M. Paschke and A. Sitarz, Discrete spectral triples and
their symmetries, *J. Math. Phys.* **39** (1998), 6191–6205.
DOI: 10.1063/1.532623. arXiv:q-alg/9612029.

[6] B. Iochum, T. Krajewski and P. Martinetti, Distances in
finite spaces from noncommutative geometry, *J. Geom. Phys.*
**37** (2001), 100–125. DOI: 10.1016/S0393-0440(00)00044-9.
arXiv:hep-th/9912217.

[7] P. Martinetti, From Monge to Higgs: a survey of distance
computations in noncommutative geometry, in *Noncommutative
Geometry and Optimal Transport*, Contemp. Math. 676, American
Mathematical Society, Providence, RI, 2016. arXiv:1604.00499.

[8] F. D'Andrea and P. Martinetti, A dual formula for the
spectral distance in noncommutative geometry, *J. Geom. Phys.*
**159** (2021), 103920. arXiv:1807.06935.

[9] W. D. van Suijlekom, *Noncommutative Geometry and Particle
Physics*, Mathematical Physics Studies, Springer, Dordrecht,
2015. DOI: 10.1007/978-94-017-9162-5.

## Appendix A. Verification record

Every displayed formula and number in this note was checked by
direct computation with the accompanying scripts; this appendix
is the record of that verification. No statement in the note
depends on anything outside the note and its scripts.

- `verification-round-1-check.py` — the state-weighted trace formulas
  of Theorem 5, including the −Δ_y·p·s cross-term (agreement to
  ~10⁻¹⁴ on random draws; a variant cross-term formula is
  numerically false, §5); the threshold law s_*(p), by symbolic
  differentiation and numeric minimisation; the corrected
  reachability condition of §5, with its firing example; the ℂ⁴
  inner-fluctuation obstruction of §3 (exact); and the spectral
  distances of Theorem 3, by direct optimisation of the distance
  formula.
- `spectral-emergence-check.py` — the eigenvalue and trace
  formulas of Theorems 1–2 (200 random draws); the
  enlarged-algebra results of §3 (fluctuation spans for ℂ⁴,
  M₂(ℂ)⊕M₂(ℂ), and M₄(ℂ), including the 1-indexed matrix-unit
  identities of Proposition 3.2); the a₂ sign condition and the
  60-point stability map of §6.1. Prints ALL CHECKS PASSED.
- `spectral-emergence-2-check.py` — the intertwiner reduction of
  Theorem 4 (the commutant computed as a linear system; the
  D_int traces and eigenvalues exact); the degenerate case of
  §6.1 (a₂ to 10⁻⁶); the order-one support patterns of §3; the
  γ-stabilisation theorem (Theorem 6), its five tabulated cases
  reproduced to ≤ 5×10⁻⁵ and its logic checked on a grid; and
  the γ-elimination attempt of §6.3 (Attempt A: the weight
  survives as w and is load-bearing; Attempt B: no weight, but
  supra-cutoff, temperature-drifting selection). Prints ALL
  CHECKS PASSED.
- `spectral-higgs-mapping-check.py` — the seesaw identification
  of §1: the characteristic polynomial and its roots
  symbolically (sympy), the equivalence with the
  Chamseddine–Connes–Marcolli neutrino block up to basis
  permutation and rephasing (100 random complex draws), the
  light eigenvalue m²/M_R asymptotics, and the lepton-sector
  trace identities; and the corrected §6.1 truncation analysis:
  the Gaussian's positive moment f₂ = +1 versus its negative
  Taylor coefficient, the truncated minimiser s* = Λ² − A and
  the condition A < Λ² (200 draws), r = 2Λ²f′(0)/f″(0) for
  three cutoffs, the truncated-versus-exact a₂ counterexample,
  and the exact action's behaviour at the truncated minimum
  (still decreasing; only interior minimum at ≈13.6Λ² with
  depth 3×10⁻⁵). Prints ALL CHECKS PASSED.

*— End of working preprint —*
