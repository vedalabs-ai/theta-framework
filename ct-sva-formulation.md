# Candidate Theory Formulation: Spectral Connectivity & Variational Activation (CT-SVA)

**Status: candidate formulation — not a theory, and not part of
the note.** This document is a companion to the working preprint
*Notes on a Four-Point Spectral Model: Connectivity, Fluctuation
Obstructions, and a Variational Activation Law* (series: Spectral
Emergence I). It takes the exact finite-model results of that
note and states, as a disciplined candidate formulation, the
structure they suggest — axioms fixed up front, established
results separated from postulates, falsification conditions
stated in advance, and the remaining gaps named. Nothing here
upgrades a finite-model result into a claim about physical
spacetime: the model has no continuum limit, no Lorentzian
structure, and no empirical contact, and this formulation does
not present it as having any.

## 1. Core axioms of the candidate formulation

CT-SVA fixes its structure up front rather than tuning
parameters after inspecting outputs:

1. **Finite two-sector spectral architecture.** A
   physical degree-of-freedom configuration at the model level
   is represented by a finite spectral triple with two sectors
   (A and B) and an off-diagonal coupling κ controlling
   inter-sector connectivity (with s = κ² ≥ 0), where κ = 0
   corresponds to disconnected sector components and κ ≠ 0
   corresponds to a connected spectral geometry.
2. **Symmetry-constrained intertwiner shape.** Whenever an
   admissible inter-sector coupling is covariant under a
   shared SU(2) or U(2) symmetry representation across the two
   sectors, Schur's lemma restricts its off-diagonal shape to
   a scalar multiple of the identity, κ·**1**₂, with any phase
   removable by sector rephasing, so that the physical
   coupling strength reduces to a single real parameter
   |κ| ≥ 0.
3. **State-weighted variational activation.** Rather than
   inserting a hard step function by hand, coupling activation
   is governed by minimising a state-weighted (Gibbs-type)
   spectral free energy F[p, s] over sector occupation
   p ∈ [0, 1] and squared coupling s ≥ 0.
4. **Metric-stabilised scale selection.** Where a bare
   spectral action or truncated expansion destabilises the
   disconnected state (a₂ < 0) without fixing a finite
   coupling scale, pairing the spectral functional with a
   geometric link-cost / distance term — penalising short
   cross-sector spectral distance d_D(1,3) = 1/|κ| via
   γx = γ/d_D(1,3)² — is required to prevent runaway to
   κ → ∞.

## 2. What is established within this candidate formulation

All of the following are results *about the finite model*,
proved or computed in the companion note and reproducible with
its scripts:

- **Exact spectral and metric transition.** The closed-form
  eigenvalues, traces, and quartic ratio
  R(s) = 1/2 − B/(A+s)² (with dR/ds > 0) are exact, and
  Connes' spectral distance shifts from +∞ between
  disconnected components at κ = 0 to finite values at
  κ ≠ 0, including d_D(1,3) = 1/|κ|.
- **Algebraic fluctuation boundary.** Sector-respecting
  algebras (ℂ⁴ and M₂(ℂ)⊕M₂(ℂ) in block-diagonal
  representation) cannot generate an inter-sector link via
  inner fluctuations, whereas M₄(ℂ) can generate it
  explicitly at the cost of losing algebraic sector
  separation, an even grading on ℂ⁴, and a bare real
  structure.
- **Derived threshold law and corrected reachability.**
  Minimising F[p, s] derives s_*(p) = max(0, Δ_y p − μ₀) with
  cross-term −Δ_y·p·s, and thermal activation from a dormant
  ground state requires p_c < 1/2 ⟺ r < −2(y_A² + y_B²). The
  natural claim that dormancy and reachability are
  incompatible is false (the error is a sign). The law is
  exact but *conditional*: r is a free parameter, and the
  model exhibits activation only in the regime its free
  parameters select.
- **Runaway stabilisation and honest coupling trade-offs.**
  For a₂ < 0 and γ ∈ (0, −a₂), 𝒥_Λ(x; γ) = S_Λ(x) + γx
  eliminates the κ → ∞ runaway and guarantees a finite
  interior minimum x_* > 0; meanwhile, coupling the
  Gibbs-type law directly to the spectral action shows that
  γ either reappears as a load-bearing weight w (Attempt A)
  or gives supra-cutoff, temperature-drifting minima in the
  untruncated state-weighted action (Attempt B).

## 3. Falsification and refutation conditions

A candidate theory earns its keep by stating what breaks it.
CT-SVA is falsified or forced into revision if any of the
following occur:

1. **Parameter-tuning failure.** The model requires adjusting
   free parameters (y_A, y_B, Λ, r, T, w) after comparing
   against a target or limit to produce a desired activation
   point or ratio.
2. **Unchecked real-structure / order-one violation.** A
   proposed real spectral triple implementation fails the
   real-structure or order-one axioms on a properly
   constructed doubled/bimodule space, rather than merely
   failing an invalid diagonal test.
3. **Uncontrolled continuum scaling.** A proposed sequence of
   finite triples 𝔗_N purporting to model a higher-dimensional
   geometry fails to show convergent spectral/metric
   behaviour, or exhibits spurious cutoff-tail artifacts as
   resolution increases.
4. **Overclaiming finite-model results.** A finite-matrix
   bifurcation or stability point is presented as a
   thermodynamic phase transition, a Lorentzian spacetime
   derivation, or empirical confirmation of the underlying
   premise.

## 4. Remaining gaps required for a complete physical theory

To advance CT-SVA from a well-audited finite candidate
formulation to a full physical theory, three structural gaps
remain open:

1. **Non-circular origin of the link and its weight.**
   Deriving why an inter-sector coupling exists, and fixing
   γ (or w) from a single geometric/variational principle
   rather than choosing a weight from an interval.
2. **Doubled-space real spectral triple and order-one
   filter.** Formulating a genuine real spectral triple on a
   doubled/bimodule space so the order-one condition acts as
   a true algebraic filter.
3. **Controlled continuum and physical-observable bridge.**
   Constructing a continuum sequence 𝔗_N with genuine scaling
   convergence, and identifying at least one non-trivial
   observable or structural constraint tied to fixed inputs.
