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
