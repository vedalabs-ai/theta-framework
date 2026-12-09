# Changelog — Spectral Emergence I note

Version history of `spectral-emergence-1.md` ("Notes on a
Four-Point Spectral Model: Connectivity, Fluctuation
Obstructions, and a Variational Activation Law"). Moved out of
the note's header in v4: a changelog belongs to the repository,
not to the paper.

## Version 1 — 2026-12-08

Initial consolidated note. Verified the state-weighted trace
formulas and the threshold law, the obstruction claims, the ℂ⁴
inner-fluctuation obstruction, and the spectral distances;
settled the enlarged-algebra question (M₂(ℂ)⊕M₂(ℂ) cannot
generate the link; M₄(ℂ) can, at a stated price); mapped the
bare spectral action's stability (local instability of κ = 0,
runaway, one shallow interior minimum).

## Version 2 — 2026-12-08

Added the verification of the remaining results (the Schur
intertwiner selection and the γ-stabilisation theorem), the
attempt to eliminate the free weight γ by coupling the two
variational mechanisms, and the consolidated structure with the
complete parameter accounting.

## Version 3 — 2026-12-09

Revised after external critical review: retitled to note scope
(the previous title, "Spectral Emergence I — From Disconnected
Algebraic Sectors to Metric Connectivity", is retained only as
the series subtitle); an introduction positioning the note in
the spectral-triple literature and a References section added;
standard or elementary ingredients flagged as such at the
result itself, and the note's contribution restated
accordingly; the conditional status of the activation law of
§5 (a derived law that holds only in the parameter regime
selected by the free parameter r) stated in the abstract and
at the head of §5. No theorem statement, number, or
verification result changed.

## Version 4 — 2026-12-09

Revised after a further external review:

1. Project provenance removed throughout. Results previously
   framed as verdicts on external documents are restated as
   the note's own results (e.g. the false incompatibility
   claim of §5, with the sign error identified); the §7
   Higgs bullet and Appendix A row (e) deleted; Appendix A
   rewritten as a neutral verification record.
2. Abstract replaced with a ~150-word version.
3. §3 notation made consistent: Proposition 3.2 rewritten
   with 1-indexed matrix units (E₁₁[D₀,E₂₃] = y_A·E₁₃,
   E₃₃[D₀,E₃₂] = −y_A·E₃₁, both verified numerically); the
   link is the (1,3) entry throughout.
4. "KMS-type" renamed "Gibbs-type" throughout (nothing in
   the functional involves the KMS condition or modular
   flow); F_KMS renamed F_Gibbs.
5. Theorems renumbered in order of appearance: the
   intertwiner reduction is now Theorem 4 and the
   state-weighted threshold law Theorem 5; all
   cross-references updated.
6. This changelog moved from the note's header to this file.
7. All DOIs in the References re-verified against
   publisher/Crossref records (five DOIs; all correct as
   printed).

## Version 5 — 2026-12-09

Revised after verification of an external mapping analysis
(the spectral–Higgs mapping; full record in
`spectral-higgs-mapping-note.md`, checks in
`spectral-higgs-mapping-check.py`):

1. §6.1 corrected. The polynomial-truncation paragraph had
   conflated the Taylor coefficients of the finite action
   Tr f(D/Λ) with the positive moments f₂, f₄ of the
   four-dimensional spectral action, and concluded that a
   nonzero minimum "requires c₂ < 0 … an inserted sign
   choice". For the Gaussian the Tr D² Taylor coefficient is
   negative automatically; the truncated action's stationary
   point is x_* = Λ² − A (nonzero iff A < Λ²). The paragraph
   now states this, and records why the stationary point is
   nevertheless not a selected scale: it sits at the cutoff
   (expansion parameter ≈ 1) and the exact action does not
   support it (only interior minimum at ≈13.6Λ², depth
   3×10⁻⁵). §6.1's conclusion — no finite scale selected —
   is unchanged, with its reason corrected. The
   truncated-vs-exact a₂ conditions are now distinguished.
2. §6.4: the r bullet now reads "coefficient ratio" (was
   "moment ratio") and carries the qualification that r is
   fixed by the postulated cutoff's Taylor coefficients
   (r = 2Λ²f′(0)/f″(0); Gaussian −2Λ²) if F is identified
   with the truncated state-weighted action — derivation
   from f, not from the geometry; parameter count unchanged.
3. §1: a positioning paragraph records that at y_A = y_B the
   model coincides (up to basis permutation and rephasing)
   with the one-generation neutrino block of the spectral
   Standard Model, with κ as the Majorana mass and the
   seesaw spectrum; the y_A ≠ y_B restriction and an explicit
   no-physical-claims caveat are stated. No theorem
   statement, number, or prior verification result changed.

## Version 6 — 2026-12-09 (repository release v1.3.0)

Prepared for the v1.3.0 repository release, which publishes
both Spectral Emergence notes with all their scripts:

1. **Note II added.** `spectral-emergence-2.md` (*Realising a
   Four-Point Spectral Model as a Real Spectral Triple, and a
   No-Go for Link Generation*) joins this note in the release,
   with the caveat corrections of `matrix-summands-note.md` §6
   applied: Theorem D's support is stated as bimodule-block
   support (with the script-item-5 remark); the closure class
   is stated as iterated sums, commutators with π(a) or π°(b),
   and left/right multiplication by π(a) or π°(b) — not "any
   polynomial in π(𝒜), π°(𝒜), D₀", with the D₀² two-step-path
   counterexample recorded; the proof phrase reads "an operator
   on that same block"; and §2's scope note records the
   independent matrix-summand verification. Note II's
   references [10] and [11] were verified against the arXiv
   and publisher records and carry their DOIs
   (10.1016/j.geomphys.2013.06.006; 10.1007/JHEP09(2012)104).
2. **Script renamed.** `uploaded-claims-check.py` is renamed
   `verification-round-1-check.py` (the old name described
   the file's origin, not its content); every reference to
   the old filename in this note and in
   `spectral-higgs-mapping-note.md` is updated. The renamed
   script was re-run and passes. Earlier entries in this
   changelog that mention the old filename are left as
   written, as a historical record.
3. **Release contents (v1.3.0).** README.md, manuscript.md,
   essay.md, spectral-triple-supplement.md,
   spectral-emergence-1.md, spectral-emergence-2.md,
   ct-sva-formulation.md, CHANGELOG.md, CITATION.cff
   (version 1.3.0), .zenodo.json (version 1.3.0), LICENSE,
   PREP_NOTES.md, and the scripts
   verification-round-1-check.py, spectral-emergence-check.py,
   spectral-emergence-2-check.py,
   spectral-emergence-3-realization-check.py,
   spectral-emergence-4-matrix-summands-check.py,
   spectral-higgs-mapping-check.py,
   matrix-model-bridge-check.py, and
   ensemble-convergence-check.py. All scripts were re-run
   for the release and pass. The physics-programme paper
   and the internal working notes are not part of the
   release.

## Version 7 — 2026-12-09

Framing corrections to the companion viewpoint-space note
(`viewpoint-space-note.md`), after external review. No
computed formula, number, or script changed;
`viewpoint-space-check.py` re-run and still prints ALL
CHECKS PASSED.

1. Conventions stated. A paragraph at the head of §0 now
   states that the note's triple is a complex spectral
   triple on the undoubled module ℂ⁴ — no real structure
   J, no KO-dimension signs, order-one not imposed — and
   that in Note II's real-triple setting (KO-6, doubled
   module) the κ·1₂ link is not order-one-admissible
   (Note II, Proposition B), so the two notes' models are
   different objects and results do not transfer
   automatically between them. This conflict with Note II
   was previously unstated.
2. §4(a) downgraded from a "genuine lock" to a remark.
   The two 1/κ values come from different operators
   (Note I's chain D(κ) with a single (1,3) entry; this
   note's operator with the κ·1₂ intertwiner block) that
   share only the parameter name κ, and in each model the
   value is forced by the link entry alone: each cross
   distance is bounded below by the reciprocal of its
   model's link weight and attains it. The "identity
   between two constructions" framing is removed, and
   the §4 verdict and §6 bottom line are restated to
   match: no identity tying the viewpoint geometry to
   the earlier programme was found, and the note is a
   sideways step that bears on none of the programme's
   open problems.
3. Theorem 3.2 relabelled "Proposition 3.2 (numerically
   verified)": the cross-sector formula d = max{1/κ, Ψ}
   rests on SDP verification on a grid, not a proof.
   Citations updated. The proved parts — the 1/κ lower
   bound and attainment (Theorem 3.1), the κ = 0
   infinitude, and the leaf-infinitude certificates —
   remain labelled as proved.
4. §5 (Dimension) marked at its head as interpretive
   commentary connecting the computation to the
   premise's language, not a result.

## Version 8 — 2026-12-09

Release v1.3.1: the remaining working notes are published.
Everything in the v1.3.0 release is unchanged.

1. **Note III added** (`note-iii-enumeration.md`), with
   `note-iii-enumeration-check.py` and the full enumeration
   output `note-iii-results.json`. The enumeration of
   finite-spectral-triple multiplicity structures (algebras
   from ℂ and M₂(ℂ) summands, total size ≤ 4; even grading,
   KO-6, connected Krajewski diagram) filtered by
   non-degeneracy and Poincaré duality: the axioms exclude
   every odd-sized algebra and cut the space by ~5,000×;
   in the minimal multiplicity range exactly two classes
   survive (both ℂ⁴, one unimodular), while multiplicities
   up to 2 leave 496 classes — no unique structure is
   selected. The chain model of Notes I–II fails Poincaré
   duality for all of its gradings and is therefore excluded
   by the standard selection axiom.
2. **Viewpoint-space note added** (`viewpoint-space-note.md`,
   the corrected Version 7 text), with
   `viewpoint-space-check.py`. Pure-state (viewpoint)
   geometry of the two-sector model: leaf/finite-slice
   structure of the state space and cross-sector state
   distances. Published with its own framing intact — a
   complex triple with conventions stated at the head of
   §0 (including non-admissibility of its κ·1₂ link in
   Note II's real-triple setting), §4(a) as a remark, the
   cross-sector formula as a numerically verified
   proposition, and §5 marked interpretive. The note's own
   verdict is that it is a sideways step, not progress
   toward the premise.
3. **Metadata.** README.md gains a "v1.3.1 — what changed"
   section; CITATION.cff and .zenodo.json bumped to
   version 1.3.1 (date-released 2026-12-09).
4. **Release contents (v1.3.1).** The full v1.3.0 set
   (README.md, manuscript.md, essay.md,
   spectral-triple-supplement.md, spectral-emergence-1.md,
   spectral-emergence-2.md, ct-sva-formulation.md,
   CHANGELOG.md, CITATION.cff, .zenodo.json, LICENSE,
   PREP_NOTES.md, verification-round-1-check.py,
   spectral-emergence-check.py, spectral-emergence-2-check.py,
   spectral-emergence-3-realization-check.py,
   spectral-emergence-4-matrix-summands-check.py,
   spectral-higgs-mapping-check.py,
   matrix-model-bridge-check.py,
   ensemble-convergence-check.py) plus
   note-iii-enumeration.md, note-iii-enumeration-check.py,
   note-iii-results.json, viewpoint-space-note.md, and
   viewpoint-space-check.py.
