#!/usr/bin/env python3
"""
Ensemble convergence experiment (Stages 1-3 numerics) for the finite-cutoff
conformal spectral experiment on T^4. Builds directly on the validated setup
of finite-cutoff-convergence-check.py (imported as a module):

  sigma(x) = sum_mu (a_mu cos x_mu + b_mu sin x_mu),  a,b ~ N(0,q)
  Dtilde = M D0 M,  M = e^{-sigma/2} (multiplication)
  padded compression: Dtilde_comp = P_K M_pad D0_pad M_pad P_K^*, K_pad = K+dp
  T(Lambda) = Tr exp(-Dtilde^2 / Lambda^2) in the K basis
  R_K(Lambda) = T / T0_K(Lambda)   (same-basis unperturbed trace)
  per-draw volume factor: prod_mu I0(4 r_mu), r_mu = sqrt(a_mu^2+b_mu^2)

Estimators:
  * dense: exact eigvalsh (K=2 assembled by Kronecker products; validated
    against the base module's column-by-column dense construction).
  * cheb-block: Chebyshev expansion of exp(-lambda^2/Lambda^2) (DCT-I
    coefficients from the base module) applied to a BLOCK of complex
    Rademacher probes simultaneously + Hutchinson estimator.
  * slq: stochastic Lanczos quadrature on H = Dtilde^2 (alpha/beta only,
    no vector storage); one Lanczos run yields T(Lambda) for all Lambda.
    Used only where validated against dense / Chebyshev values.

Usage:
  python3 ensemble-convergence-check.py bench
  python3 ensemble-convergence-check.py validate
  python3 ensemble-convergence-check.py stage1
  python3 ensemble-convergence-check.py stage1pad
  python3 ensemble-convergence-check.py stage2
  python3 ensemble-convergence-check.py stage3x   (extended-Lambda crossover)
Each stage writes ensemble-partial-<stage>.json (merged by the analysis
script ensemble-analyze.py). All seeds fixed and recorded in the outputs.
"""
import importlib.util, json, sys, time
import numpy as np
from scipy.special import i0

spec = importlib.util.spec_from_file_location(
    "base", "finite-cutoff-convergence-check.py")
base = importlib.util.module_from_spec(spec)
spec.loader.exec_module(base)

ALPHA = base.ALPHA
LAMBDAS_ALL = [0.2, 0.35, 0.5, 0.75, 1.0, 1.5, 2.0]
OUT_PREFIX = "ensemble-partial-"


def save(name, obj):
    with open(OUT_PREFIX + name + ".json", "w") as f:
        json.dump(obj, f, indent=2, default=str)
    print(f"[saved {OUT_PREFIX + name}.json]", flush=True)


# ---------------------------------------------------------------- block op
class BlockOp:
    """Padded-compressed Dtilde acting on blocks of probe vectors.
    Arrays have shape (L,L,L,L,4,P): K-basis modes, spin, probe axis."""

    def __init__(self, a, b, K, Kpad):
        self.K, self.Kpad = K, Kpad
        self.L = 2 * K + 1
        self.Lp = 2 * Kpad + 1
        self.off = Kpad - K
        self.Ms = [base.m1d(a[mu], b[mu], Kpad) for mu in range(4)]
        self.dim = self.L ** 4 * 4
        mnorm = float(np.prod([np.linalg.svd(m, compute_uv=False)[0]
                               for m in self.Ms]))
        self.Lmax = mnorm ** 2 * (2.0 * Kpad) * 1.05
        # per-axis mode values for D0, broadcast-shaped (.., 1, 1)
        self.naxis = []
        nvals = np.arange(-Kpad, Kpad + 1, dtype=float)
        for mu in range(4):
            shape = [1, 1, 1, 1, 1, 1]
            shape[mu] = self.Lp
            self.naxis.append(nvals.reshape(shape))

    def _apply_M(self, v):
        for axis in range(4):
            v = np.tensordot(self.Ms[axis], v, axes=([1], [axis]))
            v = np.moveaxis(v, 0, axis)
        return v

    def _apply_D0(self, v):
        out = np.zeros_like(v)
        for mu in range(4):
            w = np.tensordot(v, (-ALPHA[mu]).T, axes=([4], [1]))
            w = np.moveaxis(w, -1, 4)
            out += self.naxis[mu] * w
        return out

    def apply(self, vK):
        vp = np.zeros((self.Lp,) * 4 + (4, vK.shape[-1]), complex)
        o, L = self.off, self.L
        vp[o:o + L, o:o + L, o:o + L, o:o + L, :, :] = vK
        vp = self._apply_M(self._apply_D0(self._apply_M(vp)))
        return vp[o:o + L, o:o + L, o:o + L, o:o + L, :, :]

    def apply1(self, v):
        """Single-vector apply, v shaped (L,L,L,L,4)."""
        return self.apply(v[..., None])[..., 0]


def probe_block(rng, dim, L, P):
    v = ((rng.integers(0, 2, dim * P) * 2 - 1) +
         1j * (rng.integers(0, 2, dim * P) * 2 - 1)) / np.sqrt(2.0)
    return v.reshape((L, L, L, L, 4, P))


def apply_cheb_block(op, v, coeffs):
    b1 = np.zeros_like(v)
    b2 = np.zeros_like(v)
    for k in range(len(coeffs) - 1, 0, -1):
        b0 = coeffs[k] * v + 2.0 * (op.apply(b1) / op.Lmax) - b2
        b2, b1 = b1, b0
    return coeffs[0] * v + (op.apply(b1) / op.Lmax) - b2


def cheb_trace_reps(op, lam, rep_seeds, P=8):
    """Return per-rep probe estimates of T(lam): list of lists."""
    coeffs, deg = base.cheb_coeffs(op.Lmax, lam)
    reps = []
    for s in rep_seeds:
        rng = np.random.default_rng(s)
        v = probe_block(rng, op.dim, op.L, P)
        fv = apply_cheb_block(op, v, coeffs)
        est = np.real(np.einsum('abcdsp,abcdsp->p', v.conj(), fv))
        reps.append(est.tolist())
    return reps, deg


# --------------------------------------------------------------------- slq
def slq_trace(op, lam_list, m, rng):
    """One SLQ probe run on H = Dtilde^2. Returns dict lam -> estimate
    of T(lam) from this single probe."""
    shape = (op.L,) * 4 + (4,)
    v = ((rng.integers(0, 2, op.dim) * 2 - 1) +
         1j * (rng.integers(0, 2, op.dim) * 2 - 1)) / np.sqrt(2.0)
    v = v.reshape(shape)
    nv = float(np.vdot(v.ravel(), v.ravel()).real)
    w = v / np.sqrt(nv)
    alphas, betas = [], []
    wprev = np.zeros_like(w)
    beta = 0.0
    for j in range(m):
        Hw = op.apply1(op.apply1(w))
        if j > 0:
            Hw = Hw - beta * wprev
        aj = float(np.vdot(w.ravel(), Hw.ravel()).real)
        alphas.append(aj)
        Hw = Hw - aj * w
        beta = float(np.sqrt(max(np.vdot(Hw.ravel(), Hw.ravel()).real, 0.0)))
        if beta < 1e-13:
            break
        betas.append(beta)
        wprev, w = w, Hw / beta
    k = len(alphas)
    Tm = np.diag(alphas) + np.diag(betas[:k - 1], 1) + np.diag(betas[:k - 1], -1)
    th, U = np.linalg.eigh(Tm)
    wts = U[0, :] ** 2
    return {lam: float(nv * np.sum(wts * np.exp(-th / lam ** 2)))
            for lam in lam_list}, k


def slq_trace_reps(op, lam_list, m, seeds):
    """Per-seed (per-probe) SLQ estimates: {lam: [est per probe]}."""
    out = {lam: [] for lam in lam_list}
    ks = []
    for s in seeds:
        rng = np.random.default_rng(s)
        est, k = slq_trace(op, lam_list, m, rng)
        ks.append(k)
        for lam in lam_list:
            out[lam].append(est[lam])
    return out, ks


# ------------------------------------------------------------- dense (K=2)
def dense_K2_eigs(a, b):
    """Exact eigenvalues of the unpadded K=2 Dtilde, assembled as
    Dtilde = sum_mu (W diag(n_mu) W) (x) (-alpha_mu), W the 625x625
    mode-space M matrix. Algebraically identical to the Kronecker
    assembly (W (x) I4) D0 (W (x) I4) but ~10x cheaper; validated
    against the Kronecker assembly and the base module's dense
    construction (see ensemble note, Methods)."""
    K = 2
    Ms = [base.m1d(a[mu], b[mu], K) for mu in range(4)]
    W = np.kron(np.kron(Ms[0], Ms[1]), np.kron(Ms[2], Ms[3]))
    modes = base.modes_array(K)
    D = np.zeros((2500, 2500), complex)
    for mu in range(4):
        A = (W * modes[:, mu][None, :]) @ W
        D += np.kron(A, -ALPHA[mu])
    herm = float(np.max(np.abs(D - D.conj().T)))
    ev = np.linalg.eigvalsh(D)
    return ev, herm


def T_from_eigs(ev, lam):
    return float(np.sum(np.exp(-ev ** 2 / lam ** 2)))


def vol_factor(a, b):
    r = np.sqrt(np.asarray(a) ** 2 + np.asarray(b) ** 2)
    return float(np.prod(i0(4.0 * r))), r.tolist()


# ------------------------------------------------------------------- bench
def bench():
    a, b = base.draw_q05_trial1()
    for K, Kpad in [(4, 5), (6, 7), (8, 9)]:
        op = BlockOp(a, b, K, Kpad)
        rng = np.random.default_rng(1)
        v = probe_block(rng, op.dim, op.L, 4)
        t0 = time.time(); op.apply(v); t1 = time.time()
        op.apply(v); t2 = time.time()
        print(f"K={K} pad={Kpad} dim={op.dim} Lmax={op.Lmax:.1f} "
              f"block4 matvec: first {t1-t0:.2f}s, second {t2-t1:.2f}s",
              flush=True)
        # slq timing probe
        t0 = time.time()
        est, k = slq_trace(op, [1.0], 60, np.random.default_rng(2))
        print(f"   SLQ m=60: {time.time()-t0:.1f}s  T(1.0)~{est[1.0]:.1f} "
              f"(T0_K={base.T0_K(1.0, K):.1f})", flush=True)


def validate():
    out = {"checks": []}
    a, b = base.draw_q05_trial1()
    # 1) kron dense vs base module dense (unpadded K=2, exact)
    ev, herm = dense_K2_eigs(a, b)
    ref = json.load(open("finite-cutoff-convergence-results.json"))
    Tref = ref["q0.05"]["runs"]["K2_unpadded"]["T"]
    row = {"test": "kron-dense K=2 unpadded vs base dense", "herm": herm}
    for lam in [0.5, 0.75, 1.0, 2.0]:
        mine = T_from_eigs(ev, lam)
        row[f"lam{lam}"] = {"mine": mine, "ref": Tref[str(lam)],
                            "rel_diff": abs(mine - Tref[str(lam)]) / Tref[str(lam)]}
    out["checks"].append(row)
    print(row, flush=True)
    # 2) cheb-block vs trusted values (K=4,5,6 padded, from the note)
    trusted = {4: {0.75: 3.224, 1.0: 3.286, 2.0: 2.284},
               5: {0.75: 3.293, 1.0: 3.383, 2.0: 2.757},
               6: {0.75: 3.223, 1.0: 3.339, 2.0: 3.072}}
    for K, tab in trusted.items():
        op = BlockOp(a, b, K, K + 1)
        for lam, Rref in tab.items():
            reps, deg = cheb_trace_reps(op, lam, [91000], P=16)
            est = np.mean(reps[0])
            R = est / base.T0_K(lam, K)
            row = {"test": f"cheb-block K={K} lam={lam}", "R": R,
                   "R_trusted": Rref, "rel_diff": abs(R - Rref) / Rref,
                   "deg": deg}
            out["checks"].append(row)
            print(row, flush=True)
    # 3) SLQ vs trusted (K=5,6), m scan
    for K in [5, 6]:
        op = BlockOp(a, b, K, K + 1)
        for m in [120, 200, 280]:
            est, ks = slq_trace_reps(op, [0.75, 1.0, 2.0], m,
                                     [92000 + i for i in range(8)])
            row = {"test": f"slq K={K} m={m}", "steps": ks}
            for lam in [0.75, 1.0, 2.0]:
                R = float(np.mean(est[lam])) / base.T0_K(lam, K)
                row[f"R_lam{lam}"] = R
                row[f"rel_lam{lam}"] = abs(R - trusted[K][lam]) / trusted[K][lam]
            out["checks"].append(row)
            print(row, flush=True)
    save("validate", out)


# ----------------------------------------------------------------- stage 1
def stage1():
    """Fixed seed-777 q=0.05 draw. SLQ reps at K=5,6,7,8 (primary
    sequence for successive differences; any SLQ bias is common-mode
    and cancels in differences), plus Chebyshev arbitration at K=6
    (Lambda=0.75,1.0) and K=5 (Lambda=1.0) where SLQ and the earlier
    Chebyshev run disagreed."""
    a, b = base.draw_q05_trial1()
    vol, r = vol_factor(a, b)
    out = {"draw": "seed777 q=0.05 trial1", "a": a.tolist(), "b": b.tolist(),
           "volume_factor": vol, "cheb": {}, "slq": {}}
    print(f"stage1: vol={vol:.4f}", flush=True)
    for K, lams in [(6, [0.75, 1.0]), (5, [1.0])]:
        op = BlockOp(a, b, K, K + 1)
        for lam in lams:
            seeds = [91000 + 100 * K + i for i in range(2)]
            t0 = time.time()
            reps, deg = cheb_trace_reps(op, lam, seeds, P=8)
            Rreps = [[e / base.T0_K(lam, K) for e in rep] for rep in reps]
            out["cheb"][f"K{K}_lam{lam}"] = {
                "deg": deg, "R_reps": Rreps,
                "R_mean": float(np.mean(Rreps)),
                "se_of_mean": float(np.std(np.mean(Rreps, axis=1), ddof=1)
                                    / np.sqrt(2))}
            print(f"cheb K={K} lam={lam}: R={np.mean(Rreps):.4f} "
                  f"({time.time()-t0:.0f}s)", flush=True)
            save("stage1", out)
    for K, m, nprobe in [(5, 240, 16), (6, 240, 16), (7, 240, 16),
                         (8, 240, 12)]:
        op = BlockOp(a, b, K, K + 1)
        seeds = [93000 + 100 * K + i for i in range(nprobe)]
        t0 = time.time()
        est, ks = slq_trace_reps(op, [0.75, 1.0, 2.0], m, seeds)
        entry = {"m": m, "steps": ks}
        for lam in [0.75, 1.0, 2.0]:
            R = np.array(est[lam]) / base.T0_K(lam, K)
            entry[f"R_lam{lam}"] = R.tolist()
            entry[f"R_lam{lam}_mean"] = float(np.mean(R))
            entry[f"R_lam{lam}_se"] = float(np.std(R, ddof=1) / np.sqrt(len(R)))
        out["slq"][f"K{K}"] = entry
        print(f"slq K={K}: " + " ".join(
            f"R({lam})={entry[f'R_lam{lam}_mean']:.4f}±{entry[f'R_lam{lam}_se']:.4f}"
            for lam in [0.75, 1.0, 2.0]) + f" ({time.time()-t0:.0f}s)",
            flush=True)
        save("stage1", out)
    save("stage1", out)


def stage1pad():
    """Padding sensitivity: K=5,6; Kpad = K+1,K+2,K+3; paired probes."""
    a, b = base.draw_q05_trial1()
    out = {"draw": "seed777 q=0.05 trial1", "runs": {}}
    P = 8
    plan = [(5, 1, [0.75, 1.0]), (5, 2, [0.75, 1.0]), (5, 3, [0.75, 1.0]),
            (6, 1, [0.75, 1.0]), (6, 2, [1.0]), (6, 3, [0.75, 1.0])]
    for K, dp, lams in plan:
        for lam in lams:
            op = BlockOp(a, b, K, K + dp)
            if True:
                seeds = [94000 + i for i in range(2)]  # same across pads
                reps, deg = cheb_trace_reps(op, lam, seeds, P=P)
                Rreps = [[e / base.T0_K(lam, K) for e in rep] for rep in reps]
                key = f"K{K}_dp{dp}_lam{lam}"
                out["runs"][key] = {"deg": deg, "R_reps": Rreps,
                                    "R_mean": float(np.mean(Rreps))}
                print(f"pad {key}: R={np.mean(Rreps):.4f}", flush=True)
                save("stage1pad", out)
    save("stage1pad", out)


# ----------------------------------------------------------------- stage 2
def stage2():
    """Ensemble: 30 draws at q=0.05 and q=0.25 (master seed 20261209).
    Per draw: exact volume factor; dense K=2 (all Lambda); SLQ at K=4
    padded (all Lambda from one run per probe). Identical realizations
    across cutoff sizes."""
    rng = np.random.default_rng(20261209)
    try:
        out = json.load(open("ensemble-partial-stage2.json"))
        done = {d["idx"] for d in out["draws"]}
        print(f"resuming stage2: {len(done)} draws already saved", flush=True)
    except FileNotFoundError:
        out = {"master_seed": 20261209, "n_draws": 30, "draws": []}
        done = set()
    idx = 0
    for q in [0.05, 0.25]:
        for i in range(30):
            a = rng.normal(0, np.sqrt(q), 4)
            b = rng.normal(0, np.sqrt(q), 4)
            if idx in done:
                idx += 1
                continue
            vol, r = vol_factor(a, b)
            ev, herm = dense_K2_eigs(a, b)
            R2 = {lam: T_from_eigs(ev, lam) / base.T0_K(lam, 2)
                  for lam in LAMBDAS_ALL}
            op = BlockOp(a, b, 4, 5)
            seeds = [95000 + 1000 * idx + j for j in range(10)]
            t0 = time.time()
            est, ks = slq_trace_reps(op, LAMBDAS_ALL, 200, seeds)
            R4 = {}
            R4se = {}
            for lam in LAMBDAS_ALL:
                R = np.array(est[lam]) / base.T0_K(lam, 4)
                R4[lam] = float(np.mean(R))
                R4se[lam] = float(np.std(R, ddof=1) / np.sqrt(len(R)))
            out["draws"].append({
                "idx": idx, "q": q, "a": a.tolist(), "b": b.tolist(),
                "r_mu": r, "volume_factor": vol, "K2_herm": herm,
                "R_K2": {str(k): v for k, v in R2.items()},
                "K4_Lmax": op.Lmax, "K4_slq_steps": ks,
                "R_K4": {str(k): v for k, v in R4.items()},
                "R_K4_se": {str(k): v for k, v in R4se.items()}})
            print(f"draw {idx} q={q}: vol={vol:.3f} R4(0.75)={R4[0.75]:.3f} "
                  f"R4(1.0)={R4[1.0]:.3f} R2(0.75)={R2[0.75]:.3f} "
                  f"({time.time()-t0:.0f}s)", flush=True)
            idx += 1
            save("stage2", out)
    save("stage2", out)


# ---------------------------------------------------------------- stage 3x
def stage3x():
    """Extended-Lambda crossover for the seed-777 q=0.05 draw:
    fixed-K R_K(Lambda) at large Lambda (must tend to 1 at fixed K),
    vs the K-growing sequence at moderate Lambda (tends to R(Lambda),
    and R(Lambda) -> volume factor as Lambda -> inf)."""
    a, b = base.draw_q05_trial1()
    vol, r = vol_factor(a, b)
    out = {"draw": "seed777 q=0.05 trial1", "volume_factor": vol, "runs": {}}
    ev, herm = dense_K2_eigs(a, b)
    lams = [2.0, 3.0, 4.0, 6.0, 8.0, 12.0, 20.0]
    out["runs"]["K2_dense"] = {str(lam): T_from_eigs(ev, lam) / base.T0_K(lam, 2)
                               for lam in lams}
    print("K2 dense extended:", out["runs"]["K2_dense"], flush=True)
    for K in [4, 6]:
        op = BlockOp(a, b, K, K + 1)
        est, ks = slq_trace_reps(op, [3.0, 6.0], 240,
                                 [96000 + 100 * K + i for i in range(12)])
        out["runs"][f"K{K}_slq"] = {
            str(lam): {"R_mean": float(np.mean(est[lam]) / base.T0_K(lam, K)),
                       "R_se": float(np.std(est[lam], ddof=1) / np.sqrt(12)
                                     / base.T0_K(lam, K))}
            for lam in [3.0, 6.0]}
        print(f"K{K} slq extended:", out["runs"][f"K{K}_slq"], flush=True)
        save("stage3x", out)
    save("stage3x", out)



def validate_q25():
    """Cross-check SLQ vs Chebyshev-block on the q=0.25 trial-1 draw at
    K=4 (the ensemble's q=0.25 runs rely on SLQ; no dense K=4 exists)."""
    out = {"draw": "seed777 q=0.25 trial1", "checks": []}
    a, b = base.draw_q25_trial1()
    vol, r = vol_factor(a, b)
    out["volume_factor"] = vol
    op = BlockOp(a, b, 4, 5)
    out["Lmax"] = op.Lmax
    print(f"q0.25 K4: vol={vol:.1f} Lmax={op.Lmax:.1f}", flush=True)
    est, ks = slq_trace_reps(op, [0.75, 1.0], 200,
                             [97000 + i for i in range(8)])
    for lam in [0.75, 1.0]:
        reps, deg = cheb_trace_reps(op, lam, [97100], P=16)
        Rcheb = float(np.mean(reps[0])) / base.T0_K(lam, 4)
        Rslq = float(np.mean(est[lam])) / base.T0_K(lam, 4)
        row = {"lam": lam, "R_cheb": Rcheb, "R_slq": Rslq,
               "rel_diff": abs(Rcheb - Rslq) / Rcheb, "deg": deg}
        out["checks"].append(row)
        print(row, flush=True)
        save("validate_q25", out)
    save("validate_q25", out)


def validate2():
    """Lean SLQ validation (the full validate() was interrupted by a
    runtime restart after its dense and Chebyshev checks passed; those
    results are in ensemble-validate.log and are quoted in the note).
    Here: SLQ m=240, 8 probes, at K=5,6 (q=0.05, vs trusted Chebyshev
    values) and the q=0.25 K=4 SLQ-vs-Chebyshev cross-check."""
    out = {"checks": []}

    def rec(row):
        out["checks"].append(row)
        print(row, flush=True)
        save("validate2", out)

    a, b = base.draw_q05_trial1()
    trusted = {5: {0.75: 3.293, 1.0: 3.383, 2.0: 2.757},
               6: {0.75: 3.223, 1.0: 3.339, 2.0: 3.072}}
    for K in [5, 6]:
        op = BlockOp(a, b, K, K + 1)
        t0 = time.time()
        est, ks = slq_trace_reps(op, [0.75, 1.0, 2.0], 240,
                                 [92000 + i for i in range(8)])
        for lam in [0.75, 1.0, 2.0]:
            R = float(np.mean(est[lam])) / base.T0_K(lam, K)
            se = float(np.std(est[lam], ddof=1) / np.sqrt(8)) / base.T0_K(lam, K)
            rec({"test": f"slq K={K} m=240 lam={lam}", "R": R, "se": se,
                 "R_trusted": trusted[K][lam],
                 "rel_diff": abs(R - trusted[K][lam]) / trusted[K][lam],
                 "steps": ks, "secs": round(time.time() - t0)})
    # q=0.25 cross-check at K=4
    a25, b25 = base.draw_q25_trial1()
    vol25, _ = vol_factor(a25, b25)
    op = BlockOp(a25, b25, 4, 5)
    rec({"test": "q0.25 K4 header", "volume_factor": vol25, "Lmax": op.Lmax})
    est, ks = slq_trace_reps(op, [0.75, 1.0], 200,
                             [97000 + i for i in range(8)])
    for lam in [0.75, 1.0]:
        reps, deg = cheb_trace_reps(op, lam, [97100], P=16)
        Rcheb = float(np.mean(reps[0])) / base.T0_K(lam, 4)
        Rslq = float(np.mean(est[lam])) / base.T0_K(lam, 4)
        rec({"test": f"q0.25 K4 lam={lam}", "R_cheb": Rcheb, "R_slq": Rslq,
             "rel_diff": abs(Rcheb - Rslq) / Rcheb, "deg": deg})
    save("validate2", out)



def lanczos_bound(op, m=48, seed=97531):
    """Estimate ||Dtilde|| by Lanczos on H = Dtilde^2 (top Ritz value),
    returned with a 1.3x safety factor, capped at the loose bound
    op.Lmax. Used to set a tighter Chebyshev interval where the
    SVD-product bound is very loose (q=0.25)."""
    shape = (op.L,) * 4 + (4,)
    rng = np.random.default_rng(seed)
    v = ((rng.integers(0, 2, op.dim) * 2 - 1) +
         1j * (rng.integers(0, 2, op.dim) * 2 - 1)) / np.sqrt(2.0)
    v = v.reshape(shape)
    nv = float(np.vdot(v.ravel(), v.ravel()).real)
    w = v / np.sqrt(nv)
    alphas, betas = [], []
    wprev = np.zeros_like(w)
    beta = 0.0
    for j in range(m):
        Hw = op.apply1(op.apply1(w))
        if j > 0:
            Hw = Hw - beta * wprev
        aj = float(np.vdot(w.ravel(), Hw.ravel()).real)
        alphas.append(aj)
        Hw = Hw - aj * w
        beta = float(np.sqrt(max(np.vdot(Hw.ravel(), Hw.ravel()).real, 0.0)))
        if beta < 1e-13:
            break
        betas.append(beta)
        wprev, w = w, Hw / beta
    k = len(alphas)
    Tm = np.diag(alphas) + np.diag(betas[:k - 1], 1) + np.diag(betas[:k - 1], -1)
    th = np.linalg.eigvalsh(Tm)
    est = 1.3 * float(np.sqrt(max(th[-1], 0.0)))
    return float(min(est, op.Lmax)), float(np.sqrt(max(th[-1], 0.0)))


def validate_bound():
    """Validate lanczos_bound against exact dense spectra (K=2, both q)
    and against a trusted loose-bound Chebyshev value (K=4, q=0.05)."""
    out = {"checks": []}

    def rec(row):
        out["checks"].append(row)
        print(row, flush=True)
        save("validate_bound", out)

    for name, draw, exact in [("q0.05 K2 padded", base.draw_q05_trial1(), 7.04),
                              ("q0.25 K2 padded", base.draw_q25_trial1(), 64.61)]:
        a, b = draw
        op = BlockOp(a, b, 2, 3)
        bound, raw = lanczos_bound(op)
        rec({"test": name, "bound_with_safety": bound, "raw_est": raw,
             "exact_max_eig": exact, "bound_covers_exact": bound >= exact,
             "loose_bound": op.Lmax})
    a, b = base.draw_q05_trial1()
    op = BlockOp(a, b, 4, 5)
    bound, raw = lanczos_bound(op)
    rec({"test": "q0.05 K4 bound", "bound_with_safety": bound,
         "raw_est": raw, "loose_bound": op.Lmax})
    op.Lmax = bound
    reps, deg = cheb_trace_reps(op, 1.0, [91000], P=16)
    R = float(np.mean(reps[0])) / base.T0_K(1.0, 4)
    rec({"test": "q0.05 K4 lam=1.0 cheb with estimated bound", "R": R,
         "R_trusted_loose_bound": 3.286, "deg": deg})
    save("validate_bound", out)


def stage2x():
    """Cross-checks for the ensemble's SLQ K=4 numbers, on the SAME
    ensemble draws (master seed 20261209, regenerated identically):
    q=0.05 draws 0,1,2 and q=0.25 draws 0,1,2 (global idx 30,31,32):
    Chebyshev-block (loose bound at q=0.05; Lanczos-estimated bound at
    q=0.25) vs the SLQ values recorded in stage2."""
    rng = np.random.default_rng(20261209)
    draws = []
    for q in [0.05, 0.25]:
        for i in range(30):
            a = rng.normal(0, np.sqrt(q), 4)
            b = rng.normal(0, np.sqrt(q), 4)
            draws.append((q, a, b))
    out = {"runs": {}}
    s2 = json.load(open("ensemble-partial-stage2.json"))
    s2map = {d["idx"]: d for d in s2["draws"]}
    for idx, lams in [(0, [0.75, 1.0]), (1, [0.75, 1.0]), (2, [0.75, 1.0]),
                      (30, [1.0]), (31, [1.0]), (32, [1.0])]:
        q, a, b = draws[idx]
        op = BlockOp(a, b, 4, 5)
        bound_used = op.Lmax
        if q > 0.1:
            bound_used, raw = lanczos_bound(op)
            op.Lmax = bound_used
        for lam in lams:
            t0 = time.time()
            reps, deg = cheb_trace_reps(op, lam, [97200 + idx], P=16)
            Rcheb = float(np.mean(reps[0])) / base.T0_K(lam, 4)
            se = float(np.std(reps[0], ddof=1) / np.sqrt(16)) / base.T0_K(lam, 4)
            key = f"idx{idx}_lam{lam}"
            out["runs"][key] = {
                "q": q, "bound_used": bound_used, "deg": deg,
                "R_cheb": Rcheb, "R_cheb_se": se,
                "R_slq_stage2": s2map[idx]["R_K4"][str(lam)],
                "R_slq_stage2_se": s2map[idx]["R_K4_se"][str(lam)],
                "rel_diff": abs(Rcheb - s2map[idx]["R_K4"][str(lam)]) / Rcheb,
                "secs": round(time.time() - t0)}
            print(out["runs"][key], flush=True)
            save("stage2x", out)
    save("stage2x", out)



def stage1k8():
    """K=8 SLQ only, merged into the existing stage1 partial (the first
    attempt was killed by a runtime restart after ~25 min)."""
    out = json.load(open("ensemble-partial-stage1.json"))
    a, b = base.draw_q05_trial1()
    op = BlockOp(a, b, 8, 9)
    seeds = [93000 + 800 + i for i in range(12)]
    t0 = time.time()
    est, ks = slq_trace_reps(op, [0.75, 1.0, 2.0], 240, seeds)
    entry = {"m": 240, "steps": ks}
    for lam in [0.75, 1.0, 2.0]:
        R = np.array(est[lam]) / base.T0_K(lam, 8)
        entry[f"R_lam{lam}"] = R.tolist()
        entry[f"R_lam{lam}_mean"] = float(np.mean(R))
        entry[f"R_lam{lam}_se"] = float(np.std(R, ddof=1) / np.sqrt(len(R)))
    out["slq"]["K8"] = entry
    print(f"slq K=8: " + " ".join(
        f"R({lam})={entry[f'R_lam{lam}_mean']:.4f}±{entry[f'R_lam{lam}_se']:.4f}"
        for lam in [0.75, 1.0, 2.0]) + f" ({time.time()-t0:.0f}s)",
        flush=True)
    save("stage1", out)



def stage1pad2():
    """Reduced padding-sensitivity set (the full stage1pad plan was
    cut for runtime; see the note): Lambda=1.0 only, paired probes
    (seeds 94000, 94001; blocks of 8). K=5 dp1 at Lambda=1.0 already
    exists in the stage1pad partial under the same seeds and is
    merged in stage1pad's file; here: K=5 dp2,dp3 and K=6 dp1,dp2,dp3.
    Results are saved into the stage1pad partial file."""
    a, b = base.draw_q05_trial1()
    out = json.load(open("ensemble-partial-stage1pad.json"))
    P = 8
    for K, dps in [(5, [2, 3]), (6, [1, 2, 3])]:
        for dp in dps:
            op = BlockOp(a, b, K, K + dp)
            lam = 1.0
            seeds = [94000 + i for i in range(2)]
            reps, deg = cheb_trace_reps(op, lam, seeds, P=P)
            Rreps = [[e / base.T0_K(lam, K) for e in rep] for rep in reps]
            key = f"K{K}_dp{dp}_lam{lam}"
            out["runs"][key] = {"deg": deg, "R_reps": Rreps,
                                "R_mean": float(np.mean(Rreps))}
            print(f"pad2 {key}: R={np.mean(Rreps):.4f}", flush=True)
            with open("ensemble-partial-stage1pad.json", "w") as f:
                json.dump(out, f, indent=2, default=str)


if __name__ == "__main__":
    cmd = sys.argv[1] if len(sys.argv) > 1 else "bench"
    globals()[cmd.replace("-", "_")]()
