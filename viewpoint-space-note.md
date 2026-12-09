# The Viewpoint Space of the Two-Sector Model: Pure States, Leaves, and Cross-Sector Distances

*Companion working note to "Notes on a Four-Point Spectral Model" (Note I).*
*Daniel Sadeh (ORCID 0009-0002-3629-2669). Status: unpublished working note, December 2026.*
*All numerical claims are verified by `viewpoint-space-check.py` (prints ALL CHECKS PASSED). Statements are labelled **[proved]** when a complete analytic argument is given here, and **[verified]** when they rest on the semidefinite-programme computation described in §6, cross-checked against independent optimisation.*

---

## 0. Setup

The algebra, Hilbert space and Dirac operator are those of Note I, with the link in the Schur-selected form of Note I, Theorem 4:

$$
\mathcal A = M_2(\mathbb C)\oplus M_2(\mathbb C),\qquad
\mathcal H = \mathbb C^4 = \mathbb C^2_A\oplus\mathbb C^2_B,
$$

$$
D(\kappa)=\begin{pmatrix} y_A\sigma_1 & \kappa\,\mathbf 1_2\\ \kappa\,\mathbf 1_2 & y_B\sigma_1\end{pmatrix},
\qquad y_A,y_B>0,\ \kappa\ge 0\ \text{real}.
$$

**Conventions.** The triple used in this note is a *complex* spectral triple on the undoubled module $\mathcal H=\mathbb C^4$: no real structure $J$ is present, no KO-dimension signs are imposed, and the order-one condition is not assumed. This matters for comparison with Note II, where the model is realised as a real triple (KO-dimension 6, on a doubled module): in that setting the link $\kappa\,\mathbf 1_2$ used here, which joins the $M_2$ blocks sharing no algebra index, is not order-one-admissible (Note II, Proposition B; the tensor-factorisation rule), so the two notes' models are different objects, and results proved in one do not transfer automatically to the other.

Notes I–II studied the *points* of this finite space (the spectral distances of Theorem 3 of Note I are distances between the four minimal projections). This note studies the **pure state space** instead — the "viewpoint space", in the terminology suggested by Daniel Sadeh ("space as viewpoint of dimension"): a point of view *is* a state, and the geometry is the spectral distance between states,

$$
d_D(\omega,\omega')=\sup\bigl\{\,|\omega(a)-\omega'(a)|:\ a=a^*\in\mathcal A,\ \|[D,a]\|\le 1\,\bigr\}.
$$

This is the state-space form of Connes' distance formula; for finite spaces it is a semidefinite programme, and D'Andrea–Martinetti (ref. [8] of Note I) give a dual formula for it. The pure states of $\mathcal A$ are $\omega=(\omega_A,0)$ or $(0,\omega_B)$ with $\omega_A,\omega_B$ pure states of $M_2(\mathbb C)$; writing $\omega^n(\,\cdot\,)=\mathrm{tr}(\rho_n\,\cdot\,)$ with $\rho_n=\tfrac12(\mathbf 1+n\cdot\sigma)$, $|n|=1$, the pure-state space is two Bloch spheres $S^2_A\sqcup S^2_B$.

**Notation.** A self-adjoint element is $a=(\alpha,\beta)$ with $\alpha=x\cdot\sigma$ (a scalar part in $\alpha$ never contributes to any state difference and is set to zero) and $\beta=w\mathbf 1+y\cdot\sigma$. Write $S=\beta-\alpha=w\mathbf 1+s\cdot\sigma$, $s=y-x$, for the *link element*, and $x_\perp=(x_2,x_3)$, the component of $x$ transverse to the $\sigma_1$ axis. The commutator is

$$
[D,a]=\begin{pmatrix} [y_A\sigma_1,\alpha] & \kappa S\\ \kappa S & [y_B\sigma_1,\beta]\end{pmatrix}.
$$

The functionals are $L_A(a)=\omega_A^n(a)-\omega_A^{n'}(a)=(n-n')\cdot x$ (intra-sector) and $L_\times(a)=\omega_A^n(a)-\omega_B^m(a)=n\cdot x-w-m\cdot y$ (cross-sector).

## 1. Finiteness: the commutant foliates both spheres into leaves

**Proposition 1.1 [proved].** For $\kappa>0$, the commutant of $D(\kappa)$ in $\mathcal A$ is
$\{(c_0\mathbf 1+c_1\sigma_1,\ c_0\mathbf 1+c_1\sigma_1):c_0,c_1\in\mathbb C\}$.
Consequently $d_D(\omega,\omega')<\infty$ only if $\omega$ and $\omega'$ agree on $(\sigma_1,\sigma_1)$.

*Proof.* $[D,a]=0$ forces $[y_A\sigma_1,\alpha]=0$ and $[y_B\sigma_1,\beta]=0$, so $\alpha,\beta\in\mathrm{span}\{\mathbf 1,\sigma_1\}$, and the off-diagonal block forces $\kappa(\beta-\alpha)=0$, i.e. $\beta=\alpha$. If $\omega((\sigma_1,\sigma_1))\ne\omega'((\sigma_1,\sigma_1))$, the elements $t(\sigma_1,\sigma_1)$, $t\in\mathbb R$, have zero commutator and $|\omega-\omega'|$ value $|t|\cdot|\omega(\sigma_1,\sigma_1)-\omega'(\sigma_1,\sigma_1)|\to\infty$. $\square$

Since $\omega_A^n((\sigma_1,\sigma_1))=n_1$ and $\omega_B^m((\sigma_1,\sigma_1))=m_1$:

- **Intra-sector:** $d_D(\omega_A^n,\omega_A^{n'})=\infty$ unless $n_1=n_1'$.
- **Cross-sector:** $d_D(\omega_A^n,\omega_B^m)=\infty$ unless $n_1=m_1$.

Each sphere is therefore foliated into **leaves** $\Lambda_c=\{n:n_1=c\}$, $c\in[-1,1]$ — latitude circles around the $\sigma_1$ axis (a point for $c=\pm1$) — and the spectral metric is finite only inside a leaf, resp. between matched leaves of the two spheres. This is the known finite-slice phenomenon for $M_2(\mathbb C)$: a Dirac operator whose commutant is two-dimensional controls only the Pauli directions transverse to its eigenaxis (Iochum–Krajewski–Martinetti, ref. [6] of Note I; survey in Martinetti, ref. [7] of Note I). What the coupling $\kappa$ changes is the *metric within and between* the leaves, computed below.

**The case $\kappa=0$ [proved].** At $\kappa=0$ the element $a=(\mathbf 1,0)$ commutes with $D$ and $\omega_A^n(a)-\omega_B^m(a)=1$, so **every** cross-sector distance is infinite: the two viewpoint spaces are completely disconnected, in agreement with the point-space statement of Note I, Theorem 3. (Within a sector at $\kappa=0$ the leaf metric is the bare one of §2.)

## 2. Intra-sector geometry: chordal on leaves, not the round metric

**Answer to the "round metric" question: no.** The induced distance on $S^2_A$ is *not* a multiple of the round (arc-length) metric, nor of the chordal metric on the whole sphere: it is infinite between distinct leaves, and within a leaf it is **chordal** — proportional to the Euclidean chord $|n-n'|$:

**Theorem 2.1 [proved for the dominant sector; verified in the other regimes].** Let $n,n'$ lie in one leaf of $S^2_A$. Then
$$
d_D(\omega_A^n,\omega_A^{n'})=\frac{|n-n'|}{\hat\Phi_A},
\qquad
\hat\Phi_A=\min_{\beta}\,\bigl\|[D,(\hat x,\beta)]\bigr\|\ \text{for any unit }\hat x\perp e_1,
$$
where $\hat\Phi_A$ depends only on $(y_A,y_B,\kappa)$:

- **Dominant sector** ($y_A\ge y_B$): $\hat\Phi_A=2y_A$ **[proved]**: $\|[D,a]\|\ge\|[y_A\sigma_1,\alpha]\|=2y_A|x_\perp|$ by compression to the $A$ block, and $\beta=\alpha$ attains $\max(2y_A,2y_B)|x_\perp|=2y_A|x_\perp|$.
- **Non-dominant sector** ($y_A<y_B$): two regimes,
$$
\hat\Phi_A^{\mathrm{bal}}=\sqrt{4y_A^{2}+\kappa^{2}\Bigl(1-\frac{y_A}{y_B}\Bigr)^{2}}
\quad\text{(balanced regime)},\qquad
\hat\Phi_A^{\mathrm{bnd}}=\frac{2y_B\,(\kappa^{2}-y_Ay_B)}{\kappa^{2}+y_B^{2}}
\quad\text{(boundary regime, }\kappa^{2}>y_Ay_B\text{)}.
$$
For $(y_A,y_B)=(0.7,1.2)$ the balanced formula is exact at $\kappa=0.3,0.5,1,2,2.49,3$ and the boundary formula at $\kappa=4,5,8,20$ (SDP agreement to $<10^{-6}$); the crossover $\kappa_c(y_A,y_B)$ between the regimes is a single number located numerically (for $(0.7,1.2)$, $3<\kappa_c<4$). Sector $B$ is identical with $y_A\leftrightarrow y_B$; in particular the dominant sector always has $\hat\Phi=2y_{\mathrm{own}}$.

*Comparison with the bare $M_2$ result.* For the single-sector triple $(M_2(\mathbb C),\mathbb C^2,y_A\sigma_1)$ alone, the same leaf decomposition holds and the within-leaf distance is $|n-n'|/(2y_A)$ — chord divided by the eigenvalue gap $2y_A$ of $D$ (the finite-slice formula of refs. [6,7] of Note I). The coupled model keeps the leaves but **shrinks** the non-dominant sector's distances: $\hat\Phi_A\ge 2y_A$ in both regimes, i.e. $d\le$ bare value, because the second sector's fluctuations, transmitted by the link, give additional Lipschitz elements. The dominant sector is unchanged. Note also $\hat\Phi_A^{\mathrm{bnd}}\to 2y_B$ as $\kappa\to\infty$: at strong coupling the weak sector's leaf metric is set by the *strong* sector's scale.

## 3. Cross-sector distance

Throughout, $n_1=m_1$ (otherwise the distance is $+\infty$, §1), $\delta=n\cdot m\in[2n_1^{2}-1,\,1]$.

### 3.1 The floor: every cross distance is at least $1/\kappa$, and identical viewpoints attain it

**Theorem 3.1 [proved].** For all pure states on different spheres and all $\kappa>0$,
$d_D(\omega_A^n,\omega_B^m)\ge 1/\kappa$, and $d_D(\omega_A^n,\omega_B^n)=1/\kappa$ exactly. Hence
$$
\min_{\text{all cross pairs}} d_D \;=\; \frac1\kappa .
$$

*Proof.* Lower bound: take $a=(0,-\rho_m)$. Then $[D,a]$ has only the off-diagonal block $-\kappa\rho_m$, so $\|[D,a]\|=\kappa$ (as $\rho_m$ is a rank-one projection), while $L_\times(a)=\mathrm{tr}(\rho_m^{2})=1$; the ratio is $1/\kappa$. Upper bound for identical states: for any $a$, $L_\times(a)=-w-n\cdot s=-\mathrm{tr}(\rho_n S)$, and $|\mathrm{tr}(\rho_n S)|\le\|S\|$ since $\rho_n$ is a rank-one projection, while $\kappa\|S\|\le\|[D,a]\|$ (the norm of a block matrix bounds the norm of its off-diagonal block). Hence $L_\times(a)\le\|[D,a]\|/\kappa$. $\square$

### 3.2 The full formula: a maximum of two mechanisms

**Proposition 3.2 (numerically verified).** For matched leaves,
$$
\boxed{\ d_D(\omega_A^n,\omega_B^m)=\max\Bigl\{\frac1\kappa,\ \Psi(n_1,\delta)\Bigr\}\ }
$$
where, with $h=\sqrt{(1-\delta)/2}$, $g=\sqrt{(1+\delta)/2-n_1^{2}}$,
$$
\Psi=\max_{\mu\in\mathbb R,\ s_1,w\in\mathbb R}\;
\frac{-\,w-n_1s_1+\sqrt{h^{2}(\mu+1)^{2}+g^{2}(\mu-1)^{2}}}{\mathcal N(\mu,s_1,w)},
$$
$$
\mathcal N^{2}=\tfrac12\Bigl[B+\sqrt{B^{2}-4Z^{2}}\Bigr],\quad
\begin{aligned}
B&=4y_A^{2}+4y_B^{2}\mu^{2}+2\kappa^{2}\bigl(w^{2}+s_1^{2}+(\mu-1)^{2}\bigr),\\
Z&=4y_Ay_B\mu+\kappa^{2}\bigl(s_1^{2}+(\mu-1)^{2}-w^{2}\bigr).
\end{aligned}
$$

*How this arises.* The supremum is attained on the family: $x_1=0$ (a gauge direction on matched leaves, by §1), $x_\perp$ of length $t$ at some angle $\psi$ in the transverse plane, $y_\perp=\mu\,x_\perp$ (the two blocks' transverse parts are parallel — this includes the *balanced* case $\mu=y_A/y_B$, where the two diagonal commutator blocks are equal), $s_\perp=(\mu-1)x_\perp$, and $s$ has no component along the commutator direction ($s\cdot\hat P=0$ in every optimiser found). The angle $\psi$ is maximised analytically, giving the square-root term (note it depends on the states only through $n_1$ and $\delta$: $g$ is the component of $m$ transverse to the plane spanned by $e_1$ and $n-m$). On this family the commutator's characteristic polynomial is biquadratic, $\lambda^{4}-B\lambda^{2}+(pq+\kappa^{2}T)^{2}=0$ in the notation of the check script, which gives $\mathcal N$ in closed form; the script verifies the polynomial against direct norm computation and the full formula against the independent SDP on a grid of 15+ parameter/state combinations, with agreement $\le 5\times10^{-4}$ (typically $\sim10^{-8}$). The two terms of the maximum are two genuinely different mechanisms: the $1/\kappa$ term is the pure link element of Theorem 3.1 (only $S$ active); the $\Psi$ term is a "diagonal" mechanism in which the element varies inside both sectors. They do not combine Pythagoreally — each saturates the Lipschitz budget on its own (cf. §4).

### 3.3 Closed-form special cases

- **Equal scales** $y_A=y_B=y$ **[verified]**: $\Psi=|n-m|/(2y)=d_D^{\text{intra}}(n,m)$, so
$d_D(\omega_A^n,\omega_B^m)=\max\{1/\kappa,\ |n-m|/(2y)\}$: the cross distance is the larger of the link distance and the ordinary intra-sector distance of the same two Bloch vectors.
- **Balanced sub-family** ($\mu=y_A/y_B$, $s_1=w=0$) gives the closed form
$$
\Psi_{\mathrm{bal}}=\frac{\sqrt{h^{2}\bigl(1+\frac{y_A}{y_B}\bigr)^{2}+g^{2}\bigl(1-\frac{y_A}{y_B}\bigr)^{2}}}{\sqrt{4y_A^{2}+\kappa^{2}\bigl(1-\frac{y_A}{y_B}\bigr)^{2}}}\ \le\ \Psi,
$$
with equality when $y_A\approx y_B$ or $\kappa$ is small, but **not** in general: at $(y_A,y_B,\kappa)=(0.7,1.2,2.49)$, antipodal equatorial pair, $\Psi_{\mathrm{bal}}=0.9087$ while $\Psi=0.9251$ (the optimiser tilts $\mu$ to $0.70$ and uses a small $w$). The balanced expression is a lower bound and a good approximation, not the answer.
- **Antipodal equatorial pair** ($n_1=0$, $\delta=-1$, i.e. $m=-n$, $n\perp e_1$) is the largest cross distance at fixed $(y_A,y_B,\kappa)$ **[verified on the grid]**: $d_{\max}=\max\{1/\kappa,\Psi(0,-1)\}$.

### 3.4 Limits

- $\kappa\to0^{+}$: $d_D\to\infty$ for every cross pair, through the $1/\kappa$ branch — consistent with the total disconnection at $\kappa=0$ (§1). (The balanced branch alone has the finite formal value $\Psi_{\mathrm{bal}}\to(y_A+y_B)/(2y_Ay_B)$ for the antipodal pair — the arithmetic mean of the two sectors' bare antipodal distances $1/y_A,1/y_B$ — but it is never the distance for small $\kappa$.)
- $\kappa\to\infty$ (antipodal equatorial): $\Psi\to 1/\max(y_A,y_B)$, the *smaller* of the two bare antipodal intra-sector distances **[verified]**: at strong coupling the cross distance is set entirely by the dominant sector.

## 4. The relation hunt

The point of the exercise was to look for a sharp relation with fewer free parameters than outputs. The three distance functions are all functions of $(y_A,y_B,\kappa)$ (and the states), so the question is whether any *identity* ties the viewpoint geometry to combinations already derived in the programme, or ties the three distances to each other.

**(a) Remark — the minimum cross distance attains the reciprocal of the link weight here too.** Theorem 3.1 gives $\min d_D^{\text{states}}=1/\kappa$ in this note's model, and Note I, Theorem 3 gives $d_D(1,3)=1/|\kappa|$ for the linked *points* of the four-point space. The agreement is not an identity between the two constructions, and should not be read as one: the operators are different — Note I's chain $D(\kappa)$ carries a single $(1,3)$ link entry, while this note's operator carries the link as the $\kappa\,\mathbf 1_2$ intertwiner block — and they share only the parameter name $\kappa$. In each model separately, the cross distance is bounded below by the reciprocal of that model's link weight, and the bound is attained (in both cases by the pure link element); the common value $1/\kappa$ is forced by the link entry alone, and nothing in either proof relates the two models.

**(b) Equal scales.** For $y_A=y_B$, $d_\times=\max\{1/\kappa, d_{\text{intra}}\}$ (§3.3): a forced relation among the three distances, but of *maximum* type, not Pythagorean. (For comparison, the two-sheet models of Martinetti–Tomassini exhibit a genuine Pythagoras $\sqrt{d^2+m^{-2}}$; here the two mechanisms share one Lipschitz budget and the larger wins. The $\sqrt{(1/\kappa)^2+\Psi^2}$ combination is excluded numerically, e.g. $(y_A,y_B,\kappa)=(1,1,2)$, right-angle pair: $d=0.7071=\max(0.5,0.7071)$, not $\sqrt{0.25+0.5}=0.8660$.)

**(c) No lock to $R(s)$, to $\sqrt{q_\pm}$, or to the Gibbs threshold.** At $(y_A,y_B,\kappa)=(0.7,1.2,2.49)$, antipodal equatorial pair, $\Psi=0.925058$, while: $R(\kappa^{2})=\tfrac12-B/(A+\kappa^{2})^{2}=0.489326$; $q_\pm$ (the eigenvalues of $D(\kappa)^2$) are $q_+=16.0848$, $q_-=0.175450$, giving $1/\sqrt{q_+}=0.249337$, $1/\sqrt{q_-}=2.38736$, $1/(\kappa\sqrt{q_-})=0.958795$, $\sqrt{R}=0.699518$ — none equals $\Psi$ (the closest, $1/(\kappa\sqrt{q_-})$, is $3.6\%$ off and separates further at other parameter values). The Gibbs threshold combination of Note I §5 involves the free parameter $r$ of the state-weighted functional, which is independent of $(y_A,y_B,\kappa)$; $\Psi$ is a function of $(y_A,y_B,\kappa,n_1,\delta)$ alone, so no identity between them can hold. The matrix-model bridge note's combination $|\Delta x|$ enters only through the dictionary $\kappa\leftrightarrow 1/|\Delta x|$, under which (a) reads: minimum viewpoint separation $=$ stack separation — a consistency remark, not a new identity.

**(d) No algebraic relation among the three distances.** For the antipodal equatorial pair at $(0.7,1.2,2.49)$: $d_A^{\text{intra}}=1.147757$, $d_B^{\text{intra}}=0.833333$, $d_\times=0.925058$. Candidate identities fail: $\sqrt{d_Ad_B}=0.977989$, $(d_A+d_B)/2=0.990545$, harmonic mean $0.965742$, $\sqrt{(d_A^{2}+d_B^{2})/2}=1.002943$ — none equals $d_\times$. What does hold **[verified on the grid]** is a *bracketing*: $d_B^{\text{intra}}\le d_\times\le d_A^{\text{intra}}$ for the antipodal pair, and both $\kappa$-limits of $\Psi$ (§3.4) are built from the intra-sector scales alone. The viewpoint geometry introduces **no new scale** beyond $1/\kappa$ and the two sectors' own scales — but it does not collapse to a function of them either: $\Psi$ depends on $\kappa$ and on the ratio $y_A/y_B$ in its own way (through the tilted optimiser of §3.3).

**Verdict of the hunt:** no identity tying the viewpoint geometry to the earlier programme was found. The minimum cross-sector distance attains the reciprocal of the link weight, $1/\kappa$, as does Note I's point distance for its different operator (remark (a)) — a parallel forced by each link entry separately, not a relation between the models. The only identity among the three distances is the conditional one (b) at equal scales. No relation to $R(s)$, $\sqrt{q_\pm}$, the Gibbs threshold, or among $(d_{\text{intra}}^A,d_{\text{intra}}^B,d_\times)$ exists beyond the max formula of Proposition 3.2 and the bracketing of (d). We state this plainly: the relation hunt found less than hoped.

## 5. Dimension

*This section is interpretive commentary connecting the computation to the premise's language, not a result.*

The finite triple has **spectral dimension 0**: $D$ has finite spectrum, the dimension spectrum is $\{0\}$, and no continuum dimension is present or claimed. The viewpoint space is richer than the point space but still finite-dimensional in a degenerate way: each Bloch sphere is a real **2-dimensional** manifold, yet the spectral metric only metrically resolves **one** of its two dimensions — distance is finite along the 1-dimensional leaves (latitude circles, with chordal metric) and infinite in the transverse direction ($n_1$), which the metric treats as a discrete label rather than a direction. Between the spheres, the same label must match, and then the distance is governed by §3. So, in the phrase that motivated this note, a "viewpoint" is a pure state; the "dimension" a viewpoint carries is selected by $D$ itself: of the two dimensions of the sphere of viewpoints, exactly one is spatial (finite-distance) for this Dirac operator, and the leaf label $n_1$ — the viewpoint's component along the Dirac axis $\sigma_1$ — is a superselection-like coordinate that no Lipschitz observable can change. Any continuum or higher-dimensional reading would require a different, larger triple; nothing here supports one.

## 6. Honest verdict and methods

**What was computed.** (i) The pure-state space of the two-sector model is foliated by the commutant of $D$ into latitude leaves; all intra- and cross-sector distances are infinite off matched leaves (proved). (ii) Within a leaf the metric is chordal with an explicit scale $\hat\Phi$ per sector: the bare value $2y$ for the dominant sector (proved), and a two-regime formula for the non-dominant sector (verified). It is not the round metric on the Bloch sphere. (iii) Cross-sector distances obey $d=\max\{1/\kappa,\Psi\}$ with $\Psi$ the explicit three-parameter variational formula of Proposition 3.2 (verified against an independent SDP to $\sim10^{-8}$ on most of the grid); the minimum over all pairs is $1/\kappa$, attained by identical viewpoints (proved). (iv) At $\kappa=0$ all cross distances are infinite (proved).

**Methods and their limits.** Distances were computed by a cutting-plane SDP (Kelley cuts on the primal norm formulation; the LP relaxation supplies a rigorous upper bracket, and all reported values have brackets closing below $10^{-4}$). The closed forms of §2 (boundary regime) and §3.2 are reductions to explicit finite-dimensional families: every SDP optimiser encountered lies in the stated family, and family value and SDP value agree on the whole test grid; a fully analytic proof that no element outside the family does better is *not* given, and the regime crossover $\kappa_c$ of §2 is located numerically, not in closed form. Claims labelled [proved] do not depend on these computations.

**Bottom line.** The viewpoint-space geometry of the model is completely computable, and the note gives the vocabulary "viewpoint = pure state" an exact meaning in the toy model; but it is a careful sideways step, not progress toward the premise: it yields no new forced relation among the programme's quantities and no new scale (the minimum cross-sector distance merely attains the reciprocal of the link weight, as Note I's point distance does for its different operator), and it bears on none of the programme's open problems — not the link's existence (Note II's no-go) and not physical contact. As with the earlier notes, this is a finite-model result: exact where labelled, and not evidence about any physical space.

## References

References [6], [7], [8] are as in Note I: B. Iochum, T. Krajewski & P. Martinetti, *Distances in finite spaces from noncommutative geometry*, J. Geom. Phys. **37** (2001) 100–125; P. Martinetti, *From Monge to Higgs: a survey of distance computations in noncommutative geometry*, Contemp. Math. 676, AMS 2016 (arXiv:1604.00499); F. D'Andrea & P. Martinetti, *A dual formula for the spectral distance in noncommutative geometry*, J. Geom. Phys. **159** (2021) 103920 (arXiv:1807.06935). The two-sheet Pythagorean relations alluded to in §4(b) are those of P. Martinetti & L. Tomassini, *Noncommutative geometry of the Moyal plane*, arXiv:1110.6164, and *Minimal length in quantum space*, arXiv:1106.0261.
