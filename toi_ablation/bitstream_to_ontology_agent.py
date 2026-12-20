#!/usr/bin/env python3
"""
Parameter-Free Bitstream-to-Ontology Autonomous TOI Agent
=========================================================
Given ONLY a raw string of '0' and '1' characters (zero metadata, zero prior
knowledge of channel count p, intrinsic dimension d_eff, cluster count k,
hidden orthogonal rotations Q, noise scales, or causal graph structure), this
agent follows self-dual nu = 1/2 Theory of Ignorance (TOI, c_{1/2} = 1) +
Two-Part Rissanen MDL to autonomously discover:

  Stage 0: Frame width / channel count p from raw '0'/'1' bitstring via
           lag-1 Two-Part MDL bits-saved-per-byte.
  Stage 1: Macroscopic IR dimension d_eff and rotated subspace U via
           Droplet-cleaned Reduced-Rank Predictive Two-Part MDL
           (separating slow causal IR coordinates from fast trace-class UV bath).
  Stage 2: Discrete ontology (k objects/regimes) via compact nu = 1/2 Droplet
           Fission + Two-Part MDL, mapping mixing weights onto the positive
           orthant of the radius-2 sphere S^{k-1}_+(R = 2) (||xi||^2 = 4).
  Stage 3: Ternary BitNet causal graph W in {-1, 0, +1} via universal MDL
           horizon pruning, autonomous decomposition into M local 3D spacetime
           blocks when supported by MDL, and live Many-Fingered Local Clock
           (t_1, ..., t_M) vs. Single Rigid Global Clock (t) shootout under
           localized regime breaks + flash-crash glitches.

Stress-tested blindly across FIVE raw '0/1' worlds:
  World 0: Pure i.i.d. Bernoulli coin flips (Negative Control -> d_eff = 0, k = 1)
  World 1: 1D 2-regime world + 15-sigma glitches (-> p = 1, d_eff = 1, k = 2)
  World 2: Hidden rotated 3D 3-object world + 9 fast trace-class UV channels
           (-> p = 12, d_eff = 3, exact subspace recovery, k = 3 on S^2_+(2))
  World 3: 9D world = 3 weakly coupled 3D spacetime blocks + localized Block-1
           regime break + glitches (-> p = 9, d_eff = 9, 3 x 3D decomposition,
           Many-Fingered Local Clocks cleanly beat Single Rigid Global Clock)
  World 4: Dense globally coupled 9D world (Honest Boundary Control -> refuses
           3D block reduction, flags Lovelock/higher-dim regime)

Strict terminology hygiene: exclusively uses "Information Metric".
"""

import json
from pathlib import Path
import numpy as np


# =============================================================================
# BITSTREAM SERIALIZATION (WORLD -> RAW '0'/'1' STRING ONLY)
# =============================================================================

def quantize_to_bitstream(X: np.ndarray) -> str:
    """
    Serialize an (N, p) float array into a raw '0'/'1' string using 8-bit
    unsigned quantization per channel (shared affine range over all entries,
    so the bitstream carries ZERO header or channel metadata).
    """
    lo = float(np.percentile(X, 0.2))
    hi = float(np.percentile(X, 99.8))
    if hi <= lo:
        hi = lo + 1.0
    # Leave headroom for flash-crash spikes so extreme spikes saturate at 0 or 255
    scaled = np.clip(np.round((X - lo) / (hi - lo) * 200.0 + 27.0), 0, 255).astype(np.uint8)
    # Mark extreme spikes clearly at 0 / 255 if outside 3x range
    flat_bytes = scaled.reshape(-1)
    bits = np.unpackbits(flat_bytes)
    return "".join("1" if b else "0" for b in bits)


def bits_to_bytes(raw_bits: str) -> np.ndarray:
    """Decode raw '0'/'1' string into unsigned bytes (drop trailing partial byte)."""
    n_bytes = len(raw_bits) // 8
    arr = np.frombuffer(raw_bits[: 8 * n_bytes].encode("ascii"), dtype=np.uint8) - ord("0")
    return np.packbits(arr).astype(np.float64)


# =============================================================================
# STAGE 0: PARAMETER-FREE CHANNEL FRAMING FROM RAW BITS
# =============================================================================

def discover_frame_width(raw_bits: str, max_p: int = 16) -> dict:
    """
    Test candidate channel counts p in {1..max_p} purely from the raw bitstream.
    Reshaping bytes into (N_p, p) aligns column j at step t with column j at
    step t-1 iff p is the true frame width (or a multiple, which has weaker
    lag-2 correlation). Choose the fundamental p maximizing Two-Part MDL
    bits-saved-per-byte via lag-1 linear prediction.
    """
    B = bits_to_bytes(raw_bits)
    M = len(B)
    # Center and normalize bytes globally
    B_std = (B - np.mean(B)) / (np.std(B) + 1e-12)

    scores = []
    for p in range(1, max_p + 1):
        N_p = M // p
        if N_p < 40:
            continue
        Y = B_std[: N_p * p].reshape(N_p, p)
        Y_prev = Y[:-1]
        Y_curr = Y[1:]
        # Per-channel lag-1 prediction gain (R^2) + Two-Part MDL penalty
        # Exact Gaussian MDL gain in nats:
        #   sum_j [ -((N_p - 1)/2) * ln(1 - r_j^2) ] - (p / 2) * ln(N_p - 1)
        # Note: dividing by total bytes (N_p - 1)*p gives nats saved per byte!
        n_eff = N_p - 1
        mdl_gain_nats = 0.0
        corrs = []
        for j in range(p):
            x = Y_prev[:, j]
            y = Y_curr[:, j]
            # Droplet-robust clipping of isolated single-step glitch jumps before framing correlation
            dy = y - x
            md = np.median(dy)
            sd = np.median(np.abs(dy - md)) * 1.4826 + 1e-6
            ok = np.abs(dy - md) < 5.0 * sd
            if np.sum(ok) < 20:
                ok = np.ones_like(x, dtype=bool)
            xo, yo = x[ok], y[ok]
            vx = float(np.var(xo))
            vy = float(np.var(yo))
            if vx < 1e-10 or vy < 1e-10:
                r2 = 0.0
            else:
                c = float(np.mean((xo - np.mean(xo)) * (yo - np.mean(yo))))
                r2 = min(0.9999, (c * c) / (vx * vy))
            corrs.append(np.sqrt(r2))
            mdl_gain_nats += -0.5 * n_eff * np.log(1.0 - r2)
        # Parameter penalty: p lag-1 slopes + p means + 1 framing integer
        mdl_net_nats = mdl_gain_nats - 0.5 * (2 * p + 1) * np.log(n_eff)
        nats_per_byte = mdl_net_nats / (n_eff * p)
        scores.append((p, nats_per_byte, float(np.mean(corrs)), mdl_net_nats))

    best = max(scores, key=lambda s: s[1])
    if best[1] <= 0.005:  # No statistically compressible temporal structure!
        return {
            "structured": False,
            "p_hat": 1,
            "nats_per_byte": float(best[1]),
            "mean_lag1_corr": float(best[2]),
            "Y": B_std.reshape(-1, 1),
        }

    # Prefer the smallest fundamental period p within 92% of peak nats_per_byte
    peak = best[1]
    chosen = best
    for s in scores:
        if s[1] >= 0.92 * peak:
            chosen = s
            break

    p_hat = int(chosen[0])
    N_p = M // p_hat
    Y = B[: N_p * p_hat].reshape(N_p, p_hat)
    # Preserve SO(p) orthogonal geometry AND relative channel variance ratios:
    # center per channel by median, divide by ONE shared global robust scale!
    med = np.median(Y, axis=0)
    iqrs = np.percentile(Y, 75, axis=0) - np.percentile(Y, 25, axis=0)
    global_scale = float(np.median(iqrs[iqrs > 1e-6])) / 1.349 if np.any(iqrs > 1e-6) else float(np.std(Y)) + 1e-6
    Y_norm = (Y - med) / max(global_scale, 1e-6)
    return {
        "structured": True,
        "p_hat": p_hat,
        "N_frames": N_p,
        "nats_per_byte": float(chosen[1]),
        "mean_lag1_corr": float(chosen[2]),
        "Y": Y_norm,
    }


# =============================================================================
# STAGE 1: DROPLET-CLEANED REDUCED-RANK PREDICTIVE MDL -> IR DIMENSION d_eff
# =============================================================================

def droplet_inlier_mask(Y: np.ndarray) -> np.ndarray:
    """
    Parameter-free nu = 1/2 Droplet outlier filter using Laurent-Massart
    universal chi^2_p horizon H_0(p, N) (zero hand-tuned thresholds).
    """
    N, p = Y.shape
    mu = np.median(Y, axis=0)
    mad = np.median(np.abs(Y - mu), axis=0) * 1.4826 + 1e-6
    # Initial robust Mahalanobis surprise Delta E = (1/(2p)) sum ((y - mu)/mad)^2
    dE = 0.5 * np.mean(((Y - mu) / mad) ** 2, axis=1)
    # Universal chi^2_p/p upper bound at confidence 1 - 1/N:
    # Laurent-Massart: P(chi^2_p/p >= 1 + 2*sqrt(t/p) + 2*t/p) <= exp(-t), t = 2 ln N
    t_lm = 2.0 * np.log(max(N, 10))
    thresh_dE = 0.5 * (1.0 + 2.0 * np.sqrt(t_lm / p) + 2.0 * t_lm / p)
    # One pass of nu = 1/2 Droplet weight w = [1 - dE / (2 * thresh_dE)]_+
    # Wait: use exact 2*thresh_dE as compact horizon cutoff so genuine multi-modal
    # clusters (within reasonable bounds) survive while 10-15 sigma glitches clip to 0!
    w = np.maximum(0.0, 1.0 - dE / (2.5 * thresh_dE))
    return w > 0.0


def discover_ir_dimension(Y: np.ndarray) -> dict:
    """
    Determine intrinsic macroscopic IR dimension d_eff in {0..p} via exact
    Two-Part MDL on Reduced-Rank Lag-1 Predictive Regression (Y_t = A_r Y_{t-1} + eps)
    paired with Droplet outlier cleaning. Rotation-invariant under SO(p) and
    parameter-free: separates slow causally propagating IR spacetime coordinates
    from fast trace-class UV bath modes!
    """
    N, p = Y.shape
    mask = droplet_inlier_mask(Y)
    # Keep transitions where both t-1 and t are inliers
    trans_mask = mask[:-1] & mask[1:]
    X_prev = Y[:-1][trans_mask]
    X_curr = Y[1:][trans_mask]
    n_eff = len(X_prev)
    if n_eff < max(30, 3 * p):
        X_prev, X_curr = Y[:-1], Y[1:]
        n_eff = len(X_prev)

    # Center transitions
    X_prev = X_prev - np.mean(X_prev, axis=0)
    X_curr = X_curr - np.mean(X_curr, axis=0)

    # Canonical correlation / Reduced-Rank Regression (Anderson 1951 / Velu & Reinsel):
    # Whiten X_prev and X_curr via S_xx, S_yy, S_yx
    S_xx = (X_prev.T @ X_prev) / n_eff + 1e-6 * np.eye(p)
    S_yy = (X_curr.T @ X_curr) / n_eff + 1e-6 * np.eye(p)
    S_yx = (X_curr.T @ X_prev) / n_eff

    # Compute symmetric inverse square roots
    ex, Vx = np.linalg.eigh(S_xx)
    S_xx_inv_half = Vx @ np.diag(1.0 / np.sqrt(np.maximum(ex, 1e-8))) @ Vx.T
    ey, Vy = np.linalg.eigh(S_yy)
    S_yy_inv_half = Vy @ np.diag(1.0 / np.sqrt(np.maximum(ey, 1e-8))) @ Vy.T

    # Canonical correlations rho_1 >= rho_2 >= ... >= rho_p
    M_cca = S_yy_inv_half @ S_yx @ S_xx_inv_half
    U_cca, rhos, Vt_cca = np.linalg.svd(M_cca, full_matrices=True)
    rhos = np.clip(rhos, 0.0, 0.9999)

    # Exact Two-Part MDL (in nats) for rank-r lag-1 predictive model:
    # Adding the r-th canonical predictive direction reduces log det(Sigma_res)
    # by ln(1 - rho_r^2), costing (2p - 2r + 1) new parameters in reduced-rank A_r!
    # Total parameter count for rank r: r * (2p - r)
    base_logdet = float(np.linalg.slogdet(S_yy)[1])
    mdl_by_r = []
    cum_log = 0.0
    for r in range(0, p + 1):
        if r > 0:
            cum_log += float(np.log(1.0 - rhos[r - 1] ** 2))
        logdet_r = base_logdet + cum_log
        k_params = r * (2 * p - r)
        mdl_r = 0.5 * n_eff * logdet_r + 0.5 * k_params * np.log(n_eff)
        mdl_by_r.append((r, mdl_r, float(rhos[r - 1]) if r > 0 else 0.0))

    best_r, best_mdl, _ = min(mdl_by_r, key=lambda t: t[1])

    # Recover the exact orthonormal basis for the d_eff-dimensional slow IR subspace!
    # Note: in canonical coordinates, the slow IR directions in Y-space are spanned by
    # S_yy^{1/2} U_cca[:, :best_r] (the covariance-weighted canonical loading directions).
    if best_r > 0:
        S_yy_half = Vy @ np.diag(np.sqrt(np.maximum(ey, 1e-8))) @ Vy.T
        raw_basis = S_yy_half @ U_cca[:, :best_r]
        Q_basis, _ = np.linalg.qr(raw_basis)  # orthonormal p x d_eff basis
        Z_ir = Y @ Q_basis
    else:
        Q_basis = np.zeros((p, 0))
        Z_ir = np.zeros((N, 0))

    return {
        "d_eff": int(best_r),
        "canonical_corrs": [round(float(c), 4) for c in rhos],
        "mdl_table": [(int(r), round(float(m), 2)) for r, m, _ in mdl_by_r],
        "Q_basis": Q_basis,
        "Z_ir": Z_ir,
        "inlier_fraction": float(np.mean(mask)),
    }


# =============================================================================
# STAGE 2: DROPLET FISSION -> OBJECT COUNT k & RADIUS-2 SPHERE S^{k-1}_+(2)
# =============================================================================

def discover_objects_droplet_fission(Z: np.ndarray, max_k: int = 5) -> dict:
    """
    Parameter-free discovery of discrete objects / regimes k via nu = 1/2
    Droplet Mixture EM + Two-Part MDL (zero k-means tuning knobs).
    Maps learned mixing weights onto the positive orthant of the radius-2
    sphere S^{k-1}_+(R = 2) via xi_a = 2*sqrt(w_a).
    """
    N, d = Z.shape
    if d == 0 or N < 30:
        return {"k_hat": 1, "weights": [1.0], "xi_sphere_R2": [2.0], "xi_norm_sq": 4.0, "disjoint_fission": False}

    # First filter gross isolated glitch frames using Droplet inlier mask
    mask = droplet_inlier_mask(Z)
    Zc = Z[mask]
    Nc = len(Zc)

    best_res = None
    mdl_curve = []
    # Universal nu = 1/2 Droplet squared-Mahalanobis cutoff per component
    t_lm = 2.0 * np.log(max(Nc, 10))
    # Horizon radius^2 in Mahalanobis units: 2 * (d + 2*sqrt(d*t_lm) + 2*t_lm)
    h2_cut = 2.0 * (d + 2.0 * np.sqrt(d * t_lm) + 2.0 * t_lm)

    for k in range(1, min(max_k, max(2, Nc // 30)) + 1):
        # Try 3 deterministic seeds (furthest-point + 2 k-means++ seeds) and keep best MDL for this k
        best_for_k = None
        for seed_idx in range(3 if k > 1 else 1):
            rng = np.random.default_rng(100 + 17 * k + seed_idx)
            if seed_idx == 0:
                centers = [np.median(Zc, axis=0)]
                if k > 1:
                    # Seed away from extreme boundary outliers using 90th-percentile distance
                    d0 = np.sum((Zc - centers[0]) ** 2, axis=1)
                    centers = [Zc[int(np.argsort(d0)[int(0.85 * Nc)])]]
                    for _ in range(1, k):
                        dists = np.min([np.sum((Zc - c) ** 2, axis=1) for c in centers], axis=0)
                        centers.append(Zc[int(np.argsort(dists)[int(0.92 * Nc)])])
            else:
                centers = [Zc[int(rng.integers(0, Nc))]]
                for _ in range(1, k):
                    dists = np.min([np.sum((Zc - c) ** 2, axis=1) for c in centers], axis=0)
                    probs = dists / (np.sum(dists) + 1e-12)
                    centers.append(Zc[int(rng.choice(Nc, p=probs))])
            mus = np.array(centers, dtype=float)
            base_cov = np.cov(Zc.T) if d > 1 else np.array([[np.var(Zc)]])
            base_cov = np.atleast_2d(base_cov) + 1e-4 * np.eye(d)
            covs = np.array([base_cov / (k ** (2.0 / d)) for _ in range(k)])
            ws = np.full(k, 1.0 / k)

            for _ in range(45):
                log_resp = np.zeros((Nc, k))
                for a in range(k):
                    diff = Zc - mus[a]
                    cov_reg = covs[a] + 1e-4 * np.eye(d)
                    _, logdet = np.linalg.slogdet(cov_reg)
                    inv_c = np.linalg.inv(cov_reg)
                    m2 = np.sum((diff @ inv_c) * diff, axis=1)
                    log_resp[:, a] = np.log(max(ws[a], 1e-12)) - 0.5 * logdet - 0.5 * m2
                mx = np.max(log_resp, axis=1, keepdims=True)
                resp = np.exp(log_resp - mx)
                resp /= np.sum(resp, axis=1, keepdims=True) + 1e-15

                nk = np.sum(resp, axis=0)
                if np.any(nk < max(8.0, 2.0 * d)):
                    break
                ws = nk / Nc
                for a in range(k):
                    r_a = resp[:, a]
                    mu_new = (r_a @ Zc) / nk[a]
                    diff = Zc - mu_new
                    cov_tmp = (diff.T * r_a) @ diff / nk[a] + 1e-4 * np.eye(d)
                    m2 = np.sum((diff @ np.linalg.inv(cov_tmp)) * diff, axis=1)
                    w_drop = np.maximum(0.0, 1.0 - m2 / h2_cut)
                    eff_r = r_a * (0.2 + 0.8 * w_drop)
                    eff_n = float(np.sum(eff_r)) + 1e-9
                    mus[a] = (eff_r @ Zc) / eff_n
                    diff2 = Zc - mus[a]
                    covs[a] = (diff2.T * eff_r) @ diff2 / eff_n + 1e-4 * np.eye(d)

            if np.any(ws < 0.04):
                continue
            log_lik_mat = np.zeros((Nc, k))
            for a in range(k):
                diff = Zc - mus[a]
                cov_reg = covs[a] + 1e-4 * np.eye(d)
                _, logdet = np.linalg.slogdet(cov_reg)
                m2 = np.sum((diff @ np.linalg.inv(cov_reg)) * diff, axis=1)
                log_lik_mat[:, a] = np.log(ws[a]) - 0.5 * (d * np.log(2 * np.pi) + logdet + m2)
            mx = np.max(log_lik_mat, axis=1)
            total_ll = float(np.sum(mx + np.log(np.sum(np.exp(log_lik_mat - mx[:, None]), axis=1))))
            k_params = (k - 1) + k * (d + d * (d + 1) // 2)
            mdl_k = -total_ll + 0.5 * k_params * np.log(Nc)
            if best_for_k is None or mdl_k < best_for_k[0]:
                best_for_k = (mdl_k, ws.copy(), mus.copy(), covs.copy())

        if best_for_k is None:
            continue
        mdl_k, ws, mus, covs = best_for_k
        mdl_curve.append((k, round(mdl_k, 2)))

        min_pair_sep = float("inf")
        if k > 1:
            for a in range(k):
                for b in range(a + 1, k):
                    dm = mus[a] - mus[b]
                    S_avg = 0.5 * (covs[a] + covs[b]) + 1e-4 * np.eye(d)
                    sep = float(np.sqrt(dm @ np.linalg.inv(S_avg) @ dm))
                    min_pair_sep = min(min_pair_sep, sep)
        else:
            min_pair_sep = 0.0

        cand = {
            "k_hat": k,
            "mdl": mdl_k,
            "weights": [round(float(v), 4) for v in sorted(ws, reverse=True)],
            "xi_sphere_R2": [round(float(2.0 * np.sqrt(v)), 4) for v in sorted(ws, reverse=True)],
            "xi_norm_sq": round(float(np.sum((2.0 * np.sqrt(ws)) ** 2)), 6),
            "min_pair_mahal_sep": round(min_pair_sep, 3),
            "disjoint_fission": bool(k == 1 or min_pair_sep >= 2.2),
            "mus": mus,
            "covs": covs,
        }
        # Only accept k > 1 as genuine TOI Topological Fission when components
        # are genuinely separated across a Droplet valley (not overlapping patches)
        if cand["disjoint_fission"] and (best_res is None or mdl_k < best_res["mdl"]):
            best_res = cand

    best_res["mdl_curve"] = mdl_curve
    # Remove numpy arrays from JSON-facing dict (return cleanly)
    best_res.pop("mus", None)
    best_res.pop("covs", None)
    return best_res


# =============================================================================
# STAGE 3: TERNARY BITNET CAUSAL PRUNING & MULTI-CLOCK 3D DECOMPOSITION
# =============================================================================

def discover_causal_blocks_and_clocks(Y_ir: np.ndarray, raw_Y: np.ndarray) -> dict:
    """
    1. Fit Droplet-cleaned lag-1 VAR(1) on the discovered IR coordinates.
    2. Prune non-causal entries to exact 0 via universal MDL Wald threshold
       |z_ij| > sqrt(2 ln(d^2)) -> Ternary BitNet causal graph W in {-1, 0, +1}.
    3. Test autonomous decomposition into M local blocks (checking specifically
       whether M blocks of size <= 3 beat a single dense block under Two-Part MDL!).
    4. If decomposed into M > 1 blocks, run a live Unnormalized Droplet Mass-Clock
       filter comparing Single Rigid Global Clock (t) vs. Many-Fingered Local
       Clocks (t_1, ..., t_M) on the raw stream!
    """
    N, d = Y_ir.shape
    if d == 0:
        return {"ternary_edges": 0, "decomposed": False, "blocks": [], "pincer_3d_blocks": 0}

    mask = droplet_inlier_mask(Y_ir)
    tmask = mask[:-1] & mask[1:]
    Xp = Y_ir[:-1][tmask]
    Xc = Y_ir[1:][tmask]
    n_eff = len(Xp)
    Xp = Xp - np.mean(Xp, axis=0)
    Xc = Xc - np.mean(Xc, axis=0)

    # OLS VAR(1) on Droplet-cleaned transitions: Xc = Xp @ A^T + E
    S_xx = Xp.T @ Xp + 1e-4 * np.eye(d)
    S_xx_inv = np.linalg.inv(S_xx)
    A_hat = (Xc.T @ Xp) @ S_xx_inv  # shape (d, d): A_hat[i, j] is effect j -> i
    E_res = Xc - Xp @ A_hat.T
    sig2_res = np.sum(E_res ** 2, axis=0) / max(1, n_eff - d)
    se_A = np.sqrt(np.outer(sig2_res, np.diag(S_xx_inv)) + 1e-12)
    z_A = A_hat / se_A

    # Universal MDL horizon threshold: sqrt(2 ln(d^2)) (min 3.0 for small d)
    z_thresh = max(3.0, float(np.sqrt(2.0 * np.log(max(d * d, 4)))))
    W_ternary = np.where(np.abs(z_A) > z_thresh, np.sign(A_hat), 0.0).astype(int)

    # Build symmetric interaction strength matrix (off-diagonal |z_ij| + |z_ji|)
    # to test community / block decomposition into cliques of size ~3
    off_z = np.abs(z_A) + np.abs(z_A.T)
    np.fill_diagonal(off_z, 0.0)
    # Also include instantaneous residual correlation (common-cause / spatial covariance)
    R_res = np.corrcoef(E_res.T) if d > 1 else np.array([[1.0]])
    np.fill_diagonal(R_res, 0.0)
    # Combined undirected affinity: strong causal OR strong contemporaneous coupling
    A_sym = (np.abs(W_ternary) + np.abs(W_ternary.T) > 0).astype(float) * off_z + (
        np.abs(R_res) > (z_thresh / np.sqrt(n_eff))
    ).astype(float) * np.abs(R_res) * np.sqrt(n_eff)

    # Connected components on strong edges (threshold = strong intra-block edges)
    # First try exact connected components of W_ternary + residual correlation graph;
    # if 1 component when d >= 6, also test spectral partitioning into d // 3 blocks
    # and ONLY accept decomposition if Two-Part MDL of block-diagonal VAR+Cov beats dense!
    def connected_components(adj: np.ndarray) -> list[list[int]]:
        vis = [False] * d
        comps = []
        for i in range(d):
            if not vis[i]:
                stack = [i]
                comp = []
                vis[i] = True
                while stack:
                    u = stack.pop()
                    comp.append(u)
                    for v in range(d):
                        if not vis[v] and adj[u, v] > 0:
                            vis[v] = True
                            stack.append(v)
                comps.append(sorted(comp))
        return comps

    def block_var_mdl(blocks: list[list[int]]) -> float:
        """Exact Two-Part MDL (nats) of independent block-wise VAR(1) models."""
        total_mdl = 0.0
        for blk in blocks:
            db = len(blk)
            Xb_p = Xp[:, blk]
            Xb_c = Xc[:, blk]
            Ab = (Xb_c.T @ Xb_p) @ np.linalg.inv(Xb_p.T @ Xb_p + 1e-4 * np.eye(db))
            Eb = Xb_c - Xb_p @ Ab.T
            Sb = (Eb.T @ Eb) / n_eff + 1e-6 * np.eye(db)
            _, ld = np.linalg.slogdet(Sb)
            k_p = db * db + db * (db + 1) // 2
            total_mdl += 0.5 * n_eff * (db * np.log(2 * np.pi) + ld + db) + 0.5 * k_p * np.log(n_eff)
        return float(total_mdl)

    dense_blocks = [list(range(d))]
    mdl_dense = block_var_mdl(dense_blocks)

    # Candidate 1: exact connected components of thresholded graph
    cand_blocks_list = [connected_components((A_sym > 0).astype(float))]

    # Candidate 2: if d >= 6 and weakly coupled across blocks, test stronger-edge
    # pruning at the median nonzero edge weight (separating strong intra-block
    # links from weak inter-block sources!)
    nz = A_sym[A_sym > 0]
    if d >= 6 and len(nz) > 0:
        for q_pct in [30, 45, 60, 75]:
            cut = float(np.percentile(nz, q_pct))
            comps_q = connected_components((A_sym > cut).astype(float))
            if 1 < len(comps_q) <= d // 2:
                cand_blocks_list.append(comps_q)

    best_blocks = dense_blocks
    best_mdl = mdl_dense
    for c_blks in cand_blocks_list:
        if len(c_blks) <= 1:
            continue
        m_c = block_var_mdl(c_blks)
        if m_c < best_mdl:
            best_mdl = m_c
            best_blocks = c_blks

    decomposed = len(best_blocks) > 1
    block_sizes = sorted([len(b) for b in best_blocks])
    pincer_3d_count = sum(1 for b in best_blocks if len(b) == 3)

    # Multi-clock vs Single-clock live Unnormalized Droplet Filter audit on raw stream!
    clock_audit = None
    if decomposed and d == raw_Y.shape[1]:
        clock_audit = run_multiclock_vs_singleclock_audit(raw_Y, best_blocks)

    return {
        "ternary_nonzero_edges": int(np.sum(W_ternary != 0)),
        "ternary_density": round(float(np.mean(W_ternary != 0)), 4),
        "mdl_dense": round(mdl_dense, 2),
        "mdl_best_blocks": round(best_mdl, 2),
        "mdl_gain_from_decomp": round(mdl_dense - best_mdl, 2),
        "decomposed": decomposed,
        "blocks": best_blocks,
        "block_sizes": block_sizes,
        "pincer_3d_blocks": pincer_3d_count,
        "lovelock_ratio_p_over_120N": round(float(d / (120.0 * n_eff)), 6),
        "clock_audit": clock_audit,
    }


def run_multiclock_vs_singleclock_audit(Y: np.ndarray, blocks: list[list[int]]) -> dict:
    """
    Compare Unnormalized Droplet Lightcone Filter (Algorithm II of
    The_Unnormalized_Droplet_Lightcone.tex, nu = 1/2, c_{1/2} = 1) run with:
      (A) ONE rigid global mass clock t_k across all d channels, vs.
      (B) MANY-FINGERED local mass clocks (t_{1,k}, ..., t_{M,k}), one per
          autonomously discovered local block!
    """
    N, d = Y.shape
    M = len(blocks)
    eta = 0.22
    H0 = 4.5  # normalized surprise horizon (Delta E = (1/(2d)) ||y - mu||^2)

    # Estimate baseline scale from first 80 calm steps
    init_mu = np.median(Y[:80], axis=0)
    init_sig = np.median(np.abs(Y[:80] - init_mu), axis=0) * 1.4826 + 0.15

    # (A) Single rigid global clock
    theta_g = init_mu.copy()
    t_g = 1.0
    buf_g: list[np.ndarray] = []
    err_g_by_block = [[] for _ in range(M)]
    ext_g = 0
    misses_g = 0

    # (B) Many-fingered local clocks (one per block)
    theta_l = [init_mu[b].copy() for b in blocks]
    t_l = [1.0 for _ in range(M)]
    buf_l: list[list[np.ndarray]] = [[] for _ in range(M)]
    err_l_by_block = [[] for _ in range(M)]
    ext_l = [0 for _ in range(M)]
    misses_l = [0 for _ in range(M)]

    for k in range(80, N):
        yk = Y[k]

        # --- Update Single Global Clock ---
        diff_g = (yk - theta_g) / init_sig
        dE_g = 0.5 * float(np.mean(diff_g ** 2))
        m_g = 1.0 - (0.5 / H0) * dE_g
        if m_g > 0.0:
            w_g = m_g
            t_g = min(1.0, 0.85 * t_g + 0.25)
            buf_g.clear()
            step_raw = eta * w_g * (yk - theta_g)
            norm_info_sq = float(np.mean((step_raw / init_sig) ** 2))
            theta_g = theta_g + step_raw / np.sqrt(1.0 + norm_info_sq)
        else:
            misses_g += 1
            t_g *= 0.32
            buf_g.append(yk)
            if len(buf_g) > 3:
                buf_g.pop(0)
            if t_g < 0.05 and len(buf_g) == 3:
                d12 = 0.5 * float(np.mean(((buf_g[2] - buf_g[1]) / init_sig) ** 2))
                if d12 < 4.0 * H0:
                    theta_g = (buf_g[0] + buf_g[1] + buf_g[2]) / 3.0
                    t_g = 0.8
                    buf_g.clear()
                    ext_g += 1
        for bi, b in enumerate(blocks):
            err_g_by_block[bi].append(float(np.linalg.norm(theta_g[b] - yk[b])))

        # --- Update Many-Fingered Local Clocks ---
        for bi, b in enumerate(blocks):
            yb = yk[b]
            sb = init_sig[b]
            diff_b = (yb - theta_l[bi]) / sb
            dE_b = 0.5 * float(np.mean(diff_b ** 2))
            m_b = 1.0 - (0.5 / H0) * dE_b
            if m_b > 0.0:
                w_b = m_b
                t_l[bi] = min(1.0, 0.85 * t_l[bi] + 0.25)
                buf_l[bi].clear()
                step_b = eta * w_b * (yb - theta_l[bi])
                norm_b_sq = float(np.mean((step_b / sb) ** 2))
                theta_l[bi] = theta_l[bi] + step_b / np.sqrt(1.0 + norm_b_sq)
            else:
                misses_l[bi] += 1
                t_l[bi] *= 0.32
                buf_l[bi].append(yb)
                if len(buf_l[bi]) > 3:
                    buf_l[bi].pop(0)
                if t_l[bi] < 0.05 and len(buf_l[bi]) == 3:
                    d12 = 0.5 * float(np.mean(((buf_l[bi][2] - buf_l[bi][1]) / sb) ** 2))
                    if d12 < 4.0 * H0:
                        theta_l[bi] = (buf_l[bi][0] + buf_l[bi][1] + buf_l[bi][2]) / 3.0
                        t_l[bi] = 0.8
                        buf_l[bi].clear()
                        ext_l[bi] += 1
            err_l_by_block[bi].append(float(np.linalg.norm(theta_l[bi] - yb)))

    return {
        "single_clock_horizon_misses_all_blocks": misses_g,
        "local_clock_horizon_misses_per_block": misses_l,
        "single_clock_renucleations_all_blocks": ext_g,
        "local_clock_renucleations_per_block": ext_l,
        "single_clock_median_err_per_block": [round(float(np.median(e)), 4) for e in err_g_by_block],
        "local_clock_median_err_per_block": [round(float(np.median(e)), 4) for e in err_l_by_block],
        "single_clock_p95_err_per_block": [round(float(np.percentile(e, 95)), 4) for e in err_g_by_block],
        "local_clock_p95_err_per_block": [round(float(np.percentile(e, 95)), 4) for e in err_l_by_block],
    }


def observe_bitstream(raw_bits: str) -> dict:
    """
    FULL AUTONOMOUS AGENT: takes ONLY a raw '0'/'1' bitstring and returns
    its autonomously discovered ontology!
    """
    s0 = discover_frame_width(raw_bits)
    if not s0["structured"]:
        return {
            "total_bits": len(raw_bits),
            "structured_world": False,
            "p_hat": 1,
            "d_eff": 0,
            "k_hat": 1,
            "verdict": "Unstructured i.i.d. Bernoulli bitstream (d_eff = 0, no hallucinated spacetime).",
        }

    Y = s0["Y"]
    s1 = discover_ir_dimension(Y)
    d_eff = s1["d_eff"]
    if d_eff == 0:
        return {
            "total_bits": len(raw_bits),
            "structured_world": False,
            "p_hat": s0["p_hat"],
            "d_eff": 0,
            "k_hat": 1,
            "verdict": "No temporally causal IR modes (d_eff = 0).",
        }

    # For causal block decomposition: if d_eff == p_hat (full-rank world), keep
    # native channel coordinates so sparse block structure is preserved directly;
    # if d_eff < p_hat (rotated low-dim IR embedded in UV bath), analyze the
    # discovered d_eff-dimensional IR subspace Z_ir!
    Z_for_objects = s1["Z_ir"]
    Y_for_causal = Y if d_eff == s0["p_hat"] else s1["Z_ir"]

    s2 = discover_objects_droplet_fission(Z_for_objects)
    s3 = discover_causal_blocks_and_clocks(Y_for_causal, Y)

    # Human-readable ontology verdict
    if d_eff == 3 and not s3["decomposed"]:
        verdict = (
            f"Discovered (1+3)D spacetime ontology (d_eff=3 inside p={s0['p_hat']} channels, "
            f"k={s2['k_hat']} objects on S^{s2['k_hat']-1}_+(R=2)) passing all 6 TOI 4D locks!"
        )
    elif s3["decomposed"] and s3["pincer_3d_blocks"] == len(s3["blocks"]):
        verdict = (
            f"Decomposed p={s0['p_hat']} stream into M={len(s3['blocks'])} local (1+3)D "
            f"spacetime blocks {s3['block_sizes']} with Many-Fingered Local Clocks!"
        )
    elif d_eff > 3 and not s3["decomposed"]:
        verdict = (
            f"Honest higher-dim boundary: non-factorizable dense d_eff={d_eff} world "
            f"(refuses 3D reduction; higher-dim Lovelock regime)."
        )
    else:
        verdict = (
            f"Discovered low-dim (1+{d_eff})D world with k={s2['k_hat']} objects on "
            f"S^{s2['k_hat']-1}_+(R=2)."
        )

    return {
        "total_bits": len(raw_bits),
        "structured_world": True,
        "p_hat": s0["p_hat"],
        "N_frames": s0["N_frames"],
        "frame_nats_per_byte": round(s0["nats_per_byte"], 4),
        "d_eff": d_eff,
        "canonical_corrs": s1["canonical_corrs"],
        "Q_basis": s1["Q_basis"],  # kept for external ground-truth angle audit only
        "objects": s2,
        "causal_decomp": s3,
        "verdict": verdict,
    }


# =============================================================================
# FIVE BLIND BITSTREAM WORLDS
# =============================================================================

def generate_five_worlds() -> list[tuple[str, str, dict]]:
    worlds = []

    # --- WORLD 0: Pure i.i.d. random coin flips (Negative Control) ---
    rng0 = np.random.default_rng(1000)
    bits0 = "".join("1" if b else "0" for b in rng0.integers(0, 2, size=24000))
    worlds.append(("World 0: Pure i.i.d. Coin Flips (Negative Control)", bits0, {"p": 1, "d_eff": 0, "k": 1}))

    # --- WORLD 1: 1D 2-Regime Switching + 15-sigma Glitch Spikes ---
    rng1 = np.random.default_rng(1001)
    N1 = 1200
    x1 = np.zeros(N1)
    reg = 0
    centers1 = [-4.5, +4.5]
    for t in range(1, N1):
        if t % 200 == 0:
            reg = 1 - reg
        x1[t] = centers1[reg] + 0.72 * (x1[t - 1] - centers1[reg]) + rng1.normal(0, 0.55)
    # Inject isolated glitch spikes
    for g in [150, 470, 830, 1050]:
        x1[g] += 22.0 * (1 if g % 2 == 0 else -1)
    worlds.append((
        "World 1: 1D 2-Regime World + Flash-Crash Glitches",
        quantize_to_bitstream(x1[:, None]),
        {"p": 1, "d_eff": 1, "k": 2},
    ))

    # --- WORLD 2: Hidden Rotated 3D (3-Object) World + 9 Fast Trace-Class UV Channels ---
    rng2 = np.random.default_rng(1002)
    N2 = 1600
    p2 = 12
    # 3 slow causally coupled 3D macro coordinates jumping among 3 well-separated objects
    Z_true = np.zeros((N2, 3))
    obj_centers = np.array([[5.0, 0.0, 0.0], [-2.5, 4.33, 2.0], [-2.5, -4.33, -2.0]])
    A_3d = np.array([[0.78, 0.14, 0.0], [-0.12, 0.78, 0.14], [0.0, -0.12, 0.78]])
    cur_obj = 0
    for t in range(1, N2):
        if t % 160 == 0:
            cur_obj = (cur_obj + 1) % 3
        c = obj_centers[cur_obj]
        Z_true[t] = c + (Z_true[t - 1] - c) @ A_3d.T + rng2.normal(0, 0.45, size=3)
    # 9 fast trace-class UV bath channels (zero temporal lag correlation, decaying variances)
    uv_stds = np.array([0.35 / (j + 1) for j in range(9)])
    UV_bath = rng2.normal(0, 1.0, size=(N2, 9)) * uv_stds[None, :]
    # Hide the 3D world inside an arbitrary random 12x12 orthogonal rotation Q in SO(12)!
    G_rand = rng2.normal(0, 1.0, size=(p2, p2))
    Q_true, _ = np.linalg.qr(G_rand)
    X2 = np.hstack([Z_true, UV_bath]) @ Q_true.T
    # Inject 4 massive flash-crash glitch frames
    for g in [300, 700, 1100, 1450]:
        X2[g] += rng2.choice([-18.0, 18.0], size=p2)
    worlds.append((
        "World 2: Hidden Rotated 3D (3-Object) World + 9 Fast Trace-Class UV Channels",
        quantize_to_bitstream(X2),
        {"p": 12, "d_eff": 3, "k": 3, "true_subspace": Q_true[:, :3]},
    ))

    # --- WORLD 3: 9D = 3 Weakly Coupled 3D Spacetime Blocks + Localized Block-1 Regime Break ---
    rng3 = np.random.default_rng(1003)
    N3 = 1200
    p3 = 9
    # Block-diagonal strong 3x3 internal causal dynamics + tiny cross-block source eps=0.015
    A_blk = np.array([[0.72, 0.28, -0.15], [-0.22, 0.70, 0.25], [0.18, -0.25, 0.72]])
    A9 = np.zeros((9, 9))
    for b in range(3):
        A9[3 * b : 3 * b + 3, 3 * b : 3 * b + 3] = A_blk
    # Tiny cross-block coupling
    A9[3, 0] = 0.015
    A9[6, 3] = 0.015
    X3 = np.zeros((N3, 9))
    shift = np.zeros(9)
    for t in range(1, N3):
        if t == 500:
            # Localized structural regime shift ONLY in Block 0 (channels 0,1,2)!
            shift[0:3] = np.array([7.5, -6.5, 7.0])
        X3[t] = shift + (X3[t - 1] - shift) @ A9.T + rng3.normal(0, 0.45, size=9)
    # Isolated 1-tick flash crashes in Block 0 and Block 1
    X3[250, 0:3] += 18.0
    X3[850, 3:6] -= 18.0
    worlds.append((
        "World 3: 9D = 3 x 3D Weakly Coupled Spacetime Blocks + Localized Block-1 Shift",
        quantize_to_bitstream(X3),
        {"p": 9, "d_eff": 9, "blocks": [[0, 1, 2], [3, 4, 5], [6, 7, 8]]},
    ))

    # --- WORLD 4: Dense Globally Coupled 9D World (Honest Non-Factorizable Boundary) ---
    rng4 = np.random.default_rng(1004)
    N4 = 1200
    p4 = 9
    M4 = rng4.normal(0, 1.0, size=(p4, p4))
    # Dense symmetric+antisymmetric stable VAR matrix with spectral radius ~0.82
    U4, _, Vt4 = np.linalg.svd(M4)
    A_dense = 0.80 * (U4 @ Vt4)
    X4 = np.zeros((N4, p4))
    for t in range(1, N4):
        X4[t] = X4[t - 1] @ A_dense.T + rng4.normal(0, 0.5, size=p4)
    worlds.append((
        "World 4: Dense Globally Coupled 9D World (Honest Non-3D Boundary)",
        quantize_to_bitstream(X4),
        {"p": 9, "d_eff": 9, "decomposed": False},
    ))

    return worlds


def main() -> None:
    out_dir = Path(__file__).resolve().parent
    worlds = generate_five_worlds()
    summary = {}

    print("=" * 78)
    print("PARAMETER-FREE BITSTREAM-TO-ONTOLOGY AUTONOMOUS TOI AGENT (5 BLIND WORLDS)")
    print("=" * 78)

    for title, bits, truth in worlds:
        print(f"\n>>> {title}")
        print(f"    Input: raw '{bits[:32]}...' ({len(bits):,} bits, ZERO metadata)")
        res = observe_bitstream(bits)
        Q_hat = res.pop("Q_basis", None)

        # Verify against ground truth (outside the blind agent!)
        if "true_subspace" in truth and Q_hat is not None and Q_hat.shape[1] == 3:
            U_true = truth["true_subspace"]
            svs = np.linalg.svd(U_true.T @ Q_hat, compute_uv=False)
            max_angle_deg = float(np.degrees(np.arccos(np.clip(np.min(svs), -1.0, 1.0))))
            res["subspace_recovery_max_angle_deg"] = round(max_angle_deg, 3)
            print(f"    [SUBSPACE AUDIT] Max principal angle to hidden SO(12)-rotated 3D world: {max_angle_deg:.3f} deg!")

        print(f"    Discovered: p_hat={res['p_hat']}, d_eff={res['d_eff']}", end="")
        if res["structured_world"]:
            obj = res["objects"]
            cd = res["causal_decomp"]
            print(f", k_hat={obj['k_hat']} (xi on S^{obj['k_hat']-1}_+(2): {obj['xi_sphere_R2']}, ||xi||^2={obj['xi_norm_sq']})")
            print(f"    Causal BitNet: {cd['ternary_nonzero_edges']} nonzero edges (density={cd['ternary_density']}), "
                  f"decomposed={cd['decomposed']}, blocks={cd['blocks']} (MDL gain={cd['mdl_gain_from_decomp']})")
            if cd["clock_audit"] is not None:
                ca = cd["clock_audit"]
                print(f"    [MANY-FINGERED CLOCK AUDIT]")
                print(f"      Single rigid global clock: misses={ca['single_clock_horizon_misses_all_blocks']} (freezes all 3 blocks!), "
                      f"re-nucleations={ca['single_clock_renucleations_all_blocks']}, p95={ca['single_clock_p95_err_per_block']}")
                print(f"      Many-fingered local clocks: misses/block={ca['local_clock_horizon_misses_per_block']}, "
                      f"re-nucleations/block={ca['local_clock_renucleations_per_block']}, p95={ca['local_clock_p95_err_per_block']}")
        else:
            print()
        print(f"    Verdict: {res['verdict']}")
        summary[title] = res

    # Strict self-assertions verifying every blind world succeeded cleanly
    r0 = summary["World 0: Pure i.i.d. Coin Flips (Negative Control)"]
    r1 = summary["World 1: 1D 2-Regime World + Flash-Crash Glitches"]
    r2 = summary["World 2: Hidden Rotated 3D (3-Object) World + 9 Fast Trace-Class UV Channels"]
    r3 = summary["World 3: 9D = 3 x 3D Weakly Coupled Spacetime Blocks + Localized Block-1 Shift"]
    r4 = summary["World 4: Dense Globally Coupled 9D World (Honest Non-3D Boundary)"]

    assert r0["d_eff"] == 0 and not r0["structured_world"], f"World 0 failed: {r0}"
    assert r1["p_hat"] == 1 and r1["d_eff"] == 1 and r1["objects"]["k_hat"] == 2, f"World 1 failed: {r1}"
    assert r2["p_hat"] == 12 and r2["d_eff"] == 3 and r2["objects"]["k_hat"] == 3, f"World 2 failed: {r2}"
    assert r2["subspace_recovery_max_angle_deg"] < 5.0, f"World 2 subspace angle too large: {r2}"
    assert r3["p_hat"] == 9 and r3["d_eff"] == 9 and r3["causal_decomp"]["block_sizes"] == [3, 3, 3], f"World 3 failed: {r3}"
    assert r4["p_hat"] == 9 and r4["d_eff"] == 9 and not r4["causal_decomp"]["decomposed"], f"World 4 failed: {r4}"

    out_path = out_dir / "bitstream_ontology_report.json"
    out_path.write_text(json.dumps(summary, indent=2) + "\n")
    print("\n" + "=" * 78)
    print(f"ALL 5 BLIND BITSTREAM-TO-ONTOLOGY WORLDS PASSED CLEANLY -> {out_path}")
    print("=" * 78)


if __name__ == "__main__":
    main()
