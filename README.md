# The Theta Framework

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24917413.svg)](https://doi.org/10.5281/zenodo.24917413)

DOI (v1.1.0): https://doi.org/10.5281/zenodo.24917413 — DOI (v1.0.0): https://doi.org/10.5281/zenodo.24913855 — Concept DOI (all versions): https://doi.org/10.5281/zenodo.24913854 — Zenodo record: https://zenodo.org/records/24917413

## v1.3.1 — what changed (9 December 2026)

**Two more working notes added, with their check scripts and data.**
Everything in v1.3.0 is unchanged. v1.3.1 adds:

- `note-iii-enumeration.md` — *Note III: an enumeration of
  finite-spectral-triple multiplicity structures*. All multiplicity
  structures over algebras built from ℂ and M₂(ℂ) summands (total
  size ≤ 4) admitting an even grading and KO-6 with a connected
  Krajewski diagram are enumerated and then filtered by
  non-degeneracy and Poincaré duality. The two axioms do real work:
  they exclude every odd-sized algebra outright and cut the space
  by a factor of ~5,000 — in the minimal range (multiplicities
  0/1) exactly two classes survive, both on ℂ⁴, one of them
  unimodular. But they do not select a unique structure: with
  multiplicities up to 2, 496 classes remain. Notably, the chain
  model of Notes I–II itself **fails Poincaré duality** for every
  one of its gradings, so the standard selection axiom excludes
  the model this programme has been studying. The enumeration
  script is `note-iii-enumeration-check.py`; its full output data
  is `note-iii-results.json`.
- `viewpoint-space-note.md` — *The Viewpoint Space of the
  Two-Sector Model*: the pure-state ("viewpoint") geometry of the
  Note I model — spectral distances between states of
  M₂(ℂ) ⊕ M₂(ℂ), the leaf (finite-slice) structure of the state
  space, and cross-sector state distances. It is published as
  what the note itself says it is: a careful sideways step, not
  progress toward the premise. Its triple is a *complex* triple
  (no real structure, order-one not imposed), its conventions are
  stated at the head of its §0 — including that its κ·1₂ link is
  not order-one-admissible in Note II's real-triple setting — and
  its §5 (dimension) is marked as interpretive commentary, not a
  result. Verified by `viewpoint-space-check.py`.

## v1.3.0 — what changed (9 December 2026)

**Two mathematics notes added, with all their check scripts.** The
v1.0 manuscript, essay, and v1.1 spectral-triple supplement are
unchanged. v1.3.0 adds the *Spectral Emergence* notes — finite-model
mathematics that grew out of the supplement's spectral-triple work,
published with the same honesty rules as the rest of this repository
(derived vs. postulated labelled throughout; no physical claim is
made for either note):

- `spectral-emergence-1.md` — *Notes on a Four-Point Spectral Model:
  Connectivity, Fluctuation Obstructions, and a Variational
  Activation Law* (Spectral Emergence I). A four-point finite
  spectral triple with two sectors and one coupling κ: exact
  spectrum, traces, and spectral distance (infinite at κ = 0,
  exactly 1/|κ| otherwise); sector-respecting algebras cannot
  generate the link by inner fluctuations, and M₄(ℂ) can only at
  the cost of sectors, grading, and real structure; a state-weighted
  variational law gives an exact activation threshold, conditional
  on a free parameter; a link-cost term stabilises the spectral
  action's scale but provably cannot be eliminated by coupling the
  two mechanisms. At y_A = y_B the model coincides with the
  one-generation neutrino block of the spectral Standard Model,
  with κ as the Majorana mass (positioning only — no physics is
  claimed).
- `spectral-emergence-2.md` — *Realising a Four-Point Spectral
  Model as a Real Spectral Triple, and a No-Go for Link Generation*
  (Spectral Emergence II). The model of Note I is realised as a
  KO-dimension-6 real finite spectral triple in which the order-one
  condition permits the link exactly when a mixed bimodule
  component is present; and a no-go theorem (Theorem D) shows that
  inner fluctuations — first order, real-structure copies, and the
  second-order terms of the first-order-free formalism — never
  create a link between distinct bimodule components, for matrix
  summands as well as ℂ⁴. In this class of models the link's
  existence is data, not an output of the dynamics.
- `ct-sva-formulation.md` — a short companion, *Candidate Theory
  Formulation: Spectral Connectivity & Variational Activation
  (CT-SVA)*: the two notes' results restated as fixed axioms, with
  explicit falsification conditions and the remaining gaps named.
  It is a candidate formulation, not a theory.
- The check scripts: `verification-round-1-check.py`,
  `spectral-emergence-check.py`, `spectral-emergence-2-check.py`,
  `spectral-emergence-3-realization-check.py`,
  `spectral-emergence-4-matrix-summands-check.py`,
  `spectral-higgs-mapping-check.py`,
  `matrix-model-bridge-check.py`, and
  `ensemble-convergence-check.py` — every number in the notes is
  re-runnable: the notes' check scripts print ALL CHECKS PASSED,
  and the ensemble driver reproduces the finite-cutoff T⁴
  convergence experiment of the working notes in stages. (The
  matrix-model bridge check records a *negative* result: the
  four-point operator does not arise from the two-stack
  commutator operator, and the naive distance dictionary comes
  out inverted.)
- `CHANGELOG.md` — the Spectral Emergence I note's version
  history (v1–v6), moved out of the note itself.

## v1.2.0 — what changed (8 December 2026)

**Terminology only.** Throughout this repository, "perturbation" replaces
"enturbulation" (and its forms) as the name for Theta's self-agitation.
The concept is unchanged; only the word has changed, to communicate more
clearly. No claim, number, or result differs from v1.1.1.

> **Terminology note:** Versions v1.0.0–v1.1.1 of this work used the term
> "enturbulation" for Theta's self-agitation. From v1.2.0 the same concept
> is called "perturbation". The concept is unchanged; only the word has
> changed.

## v1.1.0 — what changed (7 December 2026)

**The v1.0 manuscript (`manuscript.md`) and essay (`essay.md`) are unchanged.**
v1.1.0 adds one new file, `spectral-triple-supplement.md`, a self-contained
summary of the spectral-triple calculations carried out after v1.0.0.
It is honest about what those calculations found — including negative
results:

- A finite, strictly 4D θ = 1/6 $M_6(\mathbb{C})$ clock-and-shift model
  in which a θ-dependent Yukawa coupling can be built, with exact
  $a_2$/$a_4$ coefficients and a θ = p/q table — labelled explicitly
  as a **conditional toy model**, with the α = 1/2 variational
  selection of $Y_{\mathrm{int}}$ and its assumptions stated plainly.
- The $O(\varepsilon^2)$ ensemble test: **enhancement, not suppression**,
  $\approx +37(\varepsilon\sigma)^2/\Lambda^4$.
- The Standard Model test as a **negative result**: canonical
  normalisation cancels a uniform $\cos(\pi\theta)$ from
  $\lambda_{\mathrm{phys}}$ and $m_{\mathrm{phys}}^2$; the RGE scan
  over all $p/q$, $q \le 12$, gives $m_H = 160$–$168$ GeV, and no
  $p/q$ hits $125.25$ GeV without a singlet σ — the minimal
  θ-twisted SM without σ is **falsified** on that test.
- A conformal benchmark (Theorem 4.1, Jensen barrier
  $\mathbb{E}[\sigma] \le -69.08$ for a $10^{-120}$ suppression) and a
  finite-cutoff $\mathbb{T}^4$ experiment: $\mathcal{R}(q,\Lambda) \ge 1$
  at every $(q,\Lambda)$ probed, no dip below 1, no finite-Λ suppression.
- An explicit "Retired claims" section: the $10^{-120}$ suppression,
  the Qiskit Theta-Pulse script as a spectral-action test, the toy raw
  shifts as physical predictions, and "θ fixes the Higgs mass".

v1.1.0 does **not** claim that θ fixes the Higgs mass, that Theta
predicts $Y_{\mathrm{int}}$, or that suppression is revived. The
supplement frames the work as premise A (structural, proved
conditionally), premise B (SM Higgs, falsified), premise C
(cosmological / perturbation / consciousness, not proved).

The v1.1.0 version DOI is https://doi.org/10.5281/zenodo.24917413;
the concept DOI above always resolves to the latest version.

## The claim, in three sentences

Theta (θ) is pure static potential — no wavelength, no mass, no properties — prior to time and space, and its self-movement, called perturbation, gives rise first to randomity and then to mathematics, which structures physics. Reality is therefore a game, defined by freedoms (quantum possibilities), barriers (conservation laws, light speed, Pauli exclusion) and purposes (entropy gradients, survival imperatives), played so that a unified consciousness can experience and know itself in differentiated form. The answer to "why is there a game at all?" is: to play.

## Status — please read this before citing or sharing

- **This is a preprint, not peer-reviewed work, and not a proof.**
- It is a **metaphysical framework**. The main manuscript contains **no equations, no derivations, no data, no simulation, and no falsifiable prediction** that a laboratory experiment could test.
- Its three "predictions" (in §7.4 of the manuscript) are indirect implications, not testable predictions: that the cosmological-constant problem is a category error (no number is predicted), that physicalist reduction of consciousness will remain permanently incomplete, and that alternative constants, if discoverable, would not support stable exploratory consciousness.
- The central mechanism, perturbation, is **defined as axiomatic** in the manuscript — it is not derived from anything more fundamental. A reader who wants a mechanism in the usual scientific sense will not find one here.
- The author is an independent scholar, not an academic physicist. This repository is published as a working preprint, open for criticism, not as a proven theory of everything.

## What would change the author's mind

The author invites falsification and revision. In particular, this framework would have to be abandoned or substantially revised if:

1. A concrete, quantitative derivation were shown to be impossible in principle from the proposed starting point — i.e. if the spectral-triple formalisation sketched in the project notes (Theta as a spectral triple, perturbation as modular flow) cannot be carried out for even one concrete model, or produces nothing that differs from standard physics.
2. Consciousness were shown to be fully reducible to physical processes in a way that leaves no explanatory remainder — a completed physicalist account of subjective experience, with a tested mechanism.
3. A competing framework explained the same phenomena (quantum statistics, fine-tuning, the hard problem, the effectiveness of mathematics) with fewer assumptions and at least one testable prediction that succeeded where this framework predicts nothing.

Conversely, what would strengthen it is the work named in `PREP_NOTES.md`: one concrete model, one calculation, one quantitative prediction that differs from standard physics.

## Contents

| File | What it is |
| --- | --- |
| `manuscript.md` | The main manuscript: *THE THETA FRAMEWORK: Static Potential, Perturbation, and the Unified Game of Reality* (~5,700 words including front matter and references). Converted to Markdown from the author's Google Doc "ArXiv Copy of THE THETA FRAMEWORK" (December 2026). Abstract, §§1–8, references (36), and appendix table of core concepts. |
| `essay.md` | *The Unified Game of Reality: Why Consciousness Created Physics* (~2,300 words) — the same ideas in non-technical, layman language. Prologue, Parts I–X, Epilogue and Afterword. This is the most readable piece in the repository. |
| `README.md` | This file. |
| `spectral-triple-supplement.md` | **New in v1.1.0.** Spectral-triple supplement: finite θ = 1/6 $M_6(\mathbb{C})$ model, α = 1/2 variational selection, $O(\varepsilon^2)$ ensemble test (enhancement, not suppression), Standard Model RGE test (negative result — minimal θ-twisted SM without σ falsified on the Higgs-mass test), conformal benchmark and Theorem 4.1, finite-cutoff $\mathbb{T}^4$ experiment, retired claims, and premise framing A/B/C. |
| `PREP_NOTES.md` | What was changed when preparing this preprint from the Google Docs, and what was left unresolved. |
| `LICENSE` | CC BY 4.0 — you may share and adapt this work with attribution. |

## How to cite

> Sadeh, D. (2026). *The Theta Framework: Static Potential, Perturbation, and the Unified Game of Reality*. Preprint, v1.1.0. https://doi.org/10.5281/zenodo.24917413

Zenodo record: https://zenodo.org/records/24917413 — Concept DOI (always resolves to the latest version): https://doi.org/10.5281/zenodo.24913854

Earlier citation (v1.0.0): Sadeh, D. (2026). *The Theta Framework*. Preprint, v1.0.0. https://doi.org/10.5281/zenodo.24913855

## Author

**Daniel Sadeh** — Independent Scholar, Clearwater, FL
danielsadeh@gmail.com — ORCID: 0009-0002-3629-2669

December 2026.

## What is NOT in this repository

- No arXiv endorsement request or endorsement code. An endorsement file existed in the author's working folder; it is deliberately excluded — it contained a live endorsement code and must never be published.
- No journal cover letters, submission letters, or placeholder documents.
- No duplicate versions of the manuscript. Earlier drafts (V1, "Different parts none complete", the Hebrew draft) were not included; the arXiv copy was chosen as the single canonical manuscript.
- No equations, data, or code beyond what is in the manuscript. There is no simulation or dataset to reproduce yet — that is the open work described above.
