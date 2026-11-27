#!/usr/bin/env python3
"""
Beta-binomial interaction engine for DSF (--stat_mode interaction --intx_engine betabinom).

Per intron and sample s, with focal count Y_s and denominator D_s (trials n_s = D_s, failures D_s - Y_s):
    Y_s ~ BetaBinomial(n_s, mu_s, rho),  logit(mu_s) = b0 + b1 * [s in group1] (+ covariates),
    rho = 1 / (1 + phi) shared by the samples of the intron.
H0: b1 = 0, likelihood-ratio test. A weak ridge penalty b ~ N(0, RIDGE_SD^2) on the log-odds coefficients
(both models) keeps the fit finite under separation (e.g. every group2 sample with Y = 0); log(phi) is
bounded to [LPHI_LO, LPHI_HI]. Samples with n_s = 0 contribute nothing. The test runs only when
>= --min_samples_per_group samples of each group have n_s > 0, and the intron has a focal count and an
alternative count (D - Y > 0) in at least one sample (else PValue = NA; with no alternative anywhere PSI is
1 in every sample and nothing can be tested).
Two-sided by default (p = P(chi2_1 > LR)); --alternative greater / less gives the one-sided signed-root
p = 1 - Phi(z) / Phi(z), z = sign(b1) sqrt(LR).
logFC = b1 / ln 2 = log2 odds ratio of group1 vs group2 (same scale as the DEXSeq / edgeR interaction
engines). Group PSI = fitted means expit(b0) and expit(b0 + b1), with Wald 95% CIs.

This is the FTLD-TDP snRNA long-read study's donor-level test (junction_stats.bb_test), ported unchanged in
its numerics (damped Newton-Raphson, analytic gradient / Hessian, two log(phi) starts) and generalised to a
two-sided default and DSF's input contract.
"""

import argparse
import os
import sys
from multiprocessing import Pool

import numpy as np
import pandas as pd
from scipy.special import digamma, expit, gammaln, polygamma
from scipy.stats import chi2, norm

RIDGE_SD = 10.0
LPHI_LO, LPHI_HI = -3.0, 12.0
LPHI_STARTS = (1.0, 6.0)
MAX_IT = 60


def _trigamma(x):
    return polygamma(1, x)


def _loglik(J, N, eta, lphi):
    phi = np.exp(lphi)[:, None]
    mu = expit(eta)
    a = np.maximum(mu * phi, 1e-300); b = np.maximum((1 - mu) * phi, 1e-300)
    t = gammaln(J + a) - gammaln(a) + gammaln(N - J + b) - gammaln(b) - gammaln(N + phi) + gammaln(phi)
    return t.sum(1)


def _objective(J, N, X, beta, lphi):
    eta = np.einsum("kip,kp->ki", X, beta)
    return _loglik(J, N, eta, lphi) - (beta ** 2).sum(1) / (2 * RIDGE_SD ** 2)


def _grad_hess(J, N, X, beta, lphi):
    eta = np.einsum("kip,kp->ki", X, beta)
    phi = np.exp(lphi)[:, None]
    mu = expit(eta); v = mu * (1 - mu)
    a = np.maximum(mu * phi, 1e-300); b = np.maximum((1 - mu) * phi, 1e-300)
    dNp, dp = digamma(N + phi), digamma(phi)
    ga = digamma(J + a) - digamma(a) - dNp + dp
    gb = digamma(N - J + b) - digamma(b) - dNp + dp
    tNp, tp = _trigamma(N + phi), _trigamma(phi)
    hab = -tNp + tp
    haa = _trigamma(J + a) - _trigamma(a) + hab
    hbb = _trigamma(N - J + b) - _trigamma(b) + hab
    pv = phi * v
    g_eta = pv * (ga - gb)
    g_l = a * ga + b * gb
    H_ee = pv ** 2 * (haa - 2 * hab + hbb) + pv * (1 - 2 * mu) * (ga - gb)
    H_el = pv * (ga - gb) + pv * (a * haa + b * hab - a * hab - b * hbb)
    H_ll = a * ga + b * gb + a * a * haa + 2 * a * b * hab + b * b * hbb
    K, n, p = X.shape
    g = np.empty((K, p + 1)); H = np.empty((K, p + 1, p + 1))
    g[:, :p] = np.einsum("kip,ki->kp", X, g_eta) - beta / RIDGE_SD ** 2
    g[:, p] = g_l.sum(1)
    H[:, :p, :p] = np.einsum("kip,kiq,ki->kpq", X, X, H_ee) - np.eye(p)[None] / RIDGE_SD ** 2
    H[:, :p, p] = H[:, p, :p] = np.einsum("kip,ki->kp", X, H_el)
    H[:, p, p] = H_ll.sum(1)
    return g, H


def _solve(g, H):
    p1 = g.shape[1]
    A = -H
    ev = np.linalg.eigvalsh(A)
    lam = np.maximum(0.0, 1e-8 - ev[:, 0]) + 1e-10
    A = A + lam[:, None, None] * np.eye(p1)[None]
    return np.linalg.solve(A, g[..., None])[..., 0]


def _newton(J, N, X, beta, lphi):
    K, n, p = X.shape
    f = _objective(J, N, X, beta, lphi)
    active = np.ones(K, bool)
    for _ in range(MAX_IT):
        idx = np.where(active)[0]
        if not len(idx):
            break
        g, H = _grad_hess(J[idx], N[idx], X[idx], beta[idx], lphi[idx])
        at_hi = (lphi[idx] >= LPHI_HI - 1e-9) & (g[:, p] > 0)
        at_lo = (lphi[idx] <= LPHI_LO + 1e-9) & (g[:, p] < 0)
        pin = at_hi | at_lo
        g[pin, p] = 0.0
        H[pin, p, :] = 0.0; H[pin, :, p] = 0.0; H[pin, p, p] = -1.0
        step = _solve(g, H)
        out = ((lphi[idx] >= LPHI_HI - 1e-9) & (step[:, p] > 0)) | ((lphi[idx] <= LPHI_LO + 1e-9) & (step[:, p] < 0))
        out &= ~pin
        if out.any():
            g2, H2 = g[out].copy(), H[out].copy()
            g2[:, p] = 0.0; H2[:, p, :] = 0.0; H2[:, :, p] = 0.0; H2[:, p, p] = -1.0
            step[out] = _solve(g2, H2)
        sn = np.abs(step).max(1)
        step *= np.minimum(1.0, 10.0 / np.maximum(sn, 1e-300))[:, None]
        t = np.ones(len(idx))
        f0 = f[idx]
        nb, nl, nf = beta[idx].copy(), lphi[idx].copy(), f0.copy()
        todo = np.ones(len(idx), bool)
        for _ in range(30):
            j = np.where(todo)[0]
            if not len(j):
                break
            cb = beta[idx[j]] + t[j, None] * step[j, :p]
            cl = np.clip(lphi[idx[j]] + t[j] * step[j, p], LPHI_LO, LPHI_HI)
            cf = _objective(J[idx[j]], N[idx[j]], X[idx[j]], cb, cl)
            ok = np.isfinite(cf) & (cf >= f0[j] - 1e-12)
            nb[j[ok]], nl[j[ok]], nf[j[ok]] = cb[ok], cl[ok], cf[ok]
            todo[j[ok]] = False
            t[j[~ok]] *= 0.5
        gain = nf - f0
        beta[idx], lphi[idx], f[idx] = nb, nl, nf
        conv = (np.abs(g).max(1) < 1e-6) | ((gain < 1e-9) & (np.abs(t * np.abs(step).max(1)) < 1e-6)) | todo
        active[idx[conv]] = False
    return beta, lphi, f


def bb_fit(J, N, X, beta0=None, lphi_starts=LPHI_STARTS):
    J = np.asarray(J, float); N = np.asarray(N, float)
    K, n = J.shape
    X = np.asarray(X, float)
    if X.ndim == 2:
        X = np.broadcast_to(X, (K,) + X.shape)
    p = X.shape[2]
    if beta0 is None:
        beta0 = np.zeros((K, p))
        beta0[:, 0] = np.log((J.sum(1) + 0.5) / (N.sum(1) - J.sum(1) + 0.5))
    best = None
    for l0 in lphi_starts:
        b, l, f = _newton(J, N, X, beta0.copy(), np.full(K, float(l0)))
        if best is None:
            best = [b, l, f]
        else:
            m = f > best[2]
            best[0][m], best[1][m], best[2][m] = b[m], l[m], f[m]
    _, H = _grad_hess(J, N, X, best[0], best[1])
    return best[0], best[1], best[2], H


def bb_test(J, N, isG1, X_extra=None, min_samples=3, alternative="two-sided"):
    """BB LRT of group1 vs group2 for K introns over n samples.

    J, N: (K, n); isG1: (n,) or (K, n) bool; X_extra: (n, q) covariates (centred numeric / dummy columns).
    Returns dict of (K,) arrays: p, z, lrt, b1, psi_g1(_lo/_hi), psi_g2(_lo/_hi), rho.
    """
    J = np.asarray(J, float); N = np.asarray(N, float)
    K, n = J.shape
    F = np.broadcast_to(np.asarray(isG1, bool), (K, n))
    cols = [np.ones((K, n)), F.astype(float)]
    if X_extra is not None and np.asarray(X_extra).size:
        Xe = np.asarray(X_extra, float)
        cols += [np.broadcast_to(Xe[:, j], (K, n)) for j in range(Xe.shape[1])]
    X1 = np.stack(cols, 2)
    X0 = np.concatenate([X1[:, :, :1], X1[:, :, 2:]], 2)
    nf = ((N > 0) & F).sum(1); nh = ((N > 0) & ~F).sum(1)
    # untestable: no focal count anywhere, or no alternative (N - J) anywhere (PSI 1 in every sample); the
    # ridge-penalised fit would otherwise return a small constant LR (p ~ 0.85) for these
    informative = (J.sum(1) > 0) & ((N - J).sum(1) > 0)
    ok = (nf >= min_samples) & (nh >= min_samples) & informative
    keys = ["p", "z", "lrt", "b1", "psi_g1", "psi_g1_lo", "psi_g1_hi", "psi_g2", "psi_g2_lo", "psi_g2_hi", "rho"]
    out = {k: np.full(K, np.nan) for k in keys}
    if not ok.any():
        return out
    Jo, No, X1o, X0o, Fo = J[ok], N[ok], X1[ok], X0[ok], F[ok]
    b0, l0, f0, _ = bb_fit(Jo, No, X0o)
    jf = (Jo * Fo).sum(1); nfo = (No * Fo).sum(1); jh = (Jo * ~Fo).sum(1); nho = (No * ~Fo).sum(1)
    st = np.zeros((len(Jo), X1o.shape[2]))
    st[:, 0] = np.log((jh + 0.5) / (nho - jh + 0.5))
    st[:, 1] = np.log((jf + 0.5) / (nfo - jf + 0.5)) - st[:, 0]
    st[:, 2:] = b0[:, 1:]
    b1, l1, f1, H1 = bb_fit(Jo, No, X1o, beta0=st)
    lrt = np.maximum(0.0, 2 * (f1 - f0))
    z = np.sign(b1[:, 1]) * np.sqrt(lrt)
    if alternative == "greater":
        p = norm.sf(z)
    elif alternative == "less":
        p = norm.cdf(z)
    else:
        p = chi2.sf(lrt, 1)
    try:
        V = np.linalg.inv(-H1)
    except np.linalg.LinAlgError:
        V = np.linalg.pinv(-H1)
    var_h = V[:, 0, 0]; var_f = V[:, 0, 0] + V[:, 1, 1] + 2 * V[:, 0, 1]
    se_h = np.sqrt(np.maximum(var_h, 0)); se_f = np.sqrt(np.maximum(var_f, 0))
    eh = b1[:, 0]; ef = b1[:, 0] + b1[:, 1]
    if X1o.shape[2] > 2:
        xm = X1o[0, :, 2:].mean(0)
        eh = eh + b1[:, 2:] @ xm; ef = ef + b1[:, 2:] @ xm
    res = dict(p=p, z=z, lrt=lrt, b1=b1[:, 1], psi_g1=expit(ef), psi_g1_lo=expit(ef - 1.96 * se_f),
               psi_g1_hi=expit(ef + 1.96 * se_f), psi_g2=expit(eh), psi_g2_lo=expit(eh - 1.96 * se_h),
               psi_g2_hi=expit(eh + 1.96 * se_h), rho=1 / (1 + np.exp(l1)))
    for k, v in res.items():
        out[k][ok] = v
    return out


def _chunk(args):
    J, N, F, Xe, ms, alt = args
    return bb_test(J, N, F, Xe, ms, alt)


def bb_test_parallel(J, N, isG1, X_extra=None, min_samples=3, alternative="two-sided", cpu=1, chunk=2000):
    chunks = [(J[i:i + chunk], N[i:i + chunk], isG1, X_extra, min_samples, alternative)
              for i in range(0, len(J), chunk)]
    if not chunks:
        return bb_test(J, N, isG1, X_extra, min_samples, alternative)
    if cpu > 1 and len(chunks) > 1:
        with Pool(cpu) as pool:
            res = pool.map(_chunk, chunks)
    else:
        res = [_chunk(c) for c in chunks]
    return {k: np.concatenate([r[k] for r in res]) for k in res[0]}


def make_names(x):
    import re
    s = re.sub(r"[^A-Za-z0-9._]", ".", str(x))
    if not re.match(r"^[A-Za-z.]", s) or re.match(r"^\.[0-9]", s):
        s = "X" + s
    return s


def covariate_matrix(samples_sub, cols):
    mats = []
    for c in cols:
        v = samples_sub[c]
        num = pd.to_numeric(v, errors="coerce")
        if num.notna().all():
            mats.append((num - num.mean()).values[:, None])
        else:
            d = pd.get_dummies(v.astype(str), drop_first=True).astype(float)
            if d.shape[1]:
                mats.append(d.values)
    return np.hstack(mats) if mats else None


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--counts", required=True)
    ap.add_argument("--denominators", required=True)
    ap.add_argument("--annotations", required=True)
    ap.add_argument("--samples", required=True)
    ap.add_argument("--output", required=True)
    ap.add_argument("--group_col", default="group")
    ap.add_argument("--batch_col", default=None)
    ap.add_argument("--covariate_cols", default=None)
    ap.add_argument("--contrast", required=True)
    ap.add_argument("--fdr_threshold", type=float, default=0.05)
    ap.add_argument("--min_logFC", type=float, default=0.0)
    ap.add_argument("--alternative", choices=["two-sided", "greater", "less"], default="two-sided")
    ap.add_argument("--min_samples_per_group", type=int, default=3)
    ap.add_argument("--cpu", type=int, default=1)
    a = ap.parse_args(argv)

    counts = pd.read_csv(a.counts, sep="\t", index_col=0)
    denoms = pd.read_csv(a.denominators, sep="\t", index_col=0)
    ann = pd.read_csv(a.annotations, sep="\t", index_col=0)
    samples = pd.read_csv(a.samples, sep="\t", comment="#", dtype=str, keep_default_na=False)
    samples = samples.set_index("sample_id").reindex(counts.columns)
    if samples[a.group_col].isna().any():
        raise SystemExit("Sample metadata missing for some samples in count matrix")
    if list(counts.columns) != list(denoms.columns) or list(counts.index) != list(denoms.index):
        raise SystemExit("counts / denominators are not aligned")
    g1, g2 = [x.strip() for x in a.contrast.split(",", 1)]
    grp = samples[a.group_col].astype(str)
    use = grp.isin([g1, g2]).values
    Y = counts.values[:, use].astype(float)
    D = denoms.values[:, use].astype(float)
    D = np.maximum(D, Y)                        # denominator < count is clamped (as the R engines clamp other >= 0)
    isG1 = (grp.values[use] == g1)
    cov_cols = [c for c in ([a.batch_col] if a.batch_col else []) +
                ([x.strip() for x in a.covariate_cols.split(",")] if a.covariate_cols else []) if c]
    Xe = covariate_matrix(samples[use], cov_cols) if cov_cols else None
    print(f"=== Beta-binomial interaction analysis ===\n{len(Y)} introns x {use.sum()} samples "
          f"({isG1.sum()} {g1}, {(~isG1).sum()} {g2}); alternative={a.alternative}; covariates={cov_cols or 'none'}",
          flush=True)
    r = bb_test_parallel(Y, D, isG1, Xe, a.min_samples_per_group, a.alternative, a.cpu)
    from statsmodels.stats.multitest import multipletests
    fdr = np.full(len(Y), np.nan)
    m = ~np.isnan(r["p"])
    if m.any():
        fdr[m] = multipletests(r["p"][m], method="fdr_bh")[1]
    lib = Y.sum(0) + 1.0
    logcpm = np.log2((Y + 0.5) / lib * 1e6).mean(1)
    res = pd.DataFrame({
        "intron_id": counts.index, "logFC": r["b1"] / np.log(2), "logCPM": logcpm, "LR": r["lrt"],
        "PValue": r["p"], "FDR": fdr, "contrast": f"{make_names(g1)}_vs_{make_names(g2)}",
        "stat_mode": "interaction", "intx_engine": "betabinom",
        "bb_alternative": a.alternative, "bb_z": r["z"], "bb_rho": r["rho"],
        "bb_psi_group1": r["psi_g1"], "bb_psi_group1_lo": r["psi_g1_lo"], "bb_psi_group1_hi": r["psi_g1_hi"],
        "bb_psi_group2": r["psi_g2"], "bb_psi_group2_lo": r["psi_g2_lo"], "bb_psi_group2_hi": r["psi_g2_hi"],
        "n_group1_covered": ((D > 0) & isG1).sum(1), "n_group2_covered": ((D > 0) & ~isG1).sum(1),
    })
    for c in ["chr", "start", "end", "strand", "donor", "acceptor", "splice_pair", "splice_flag",
              "offset_mode", "model_denominator_mode", "psi_denominator_mode", "offset_source",
              "gene_name", "intron_status", "overlapping_genes"]:
        if c in ann.columns:
            res[c] = ann.loc[res.intron_id, c].values
    res["significant"] = (res.FDR < a.fdr_threshold).fillna(False) & (res.logFC.abs() >= a.min_logFC)
    res["contrast_group1_mean_count"] = Y[:, isG1].mean(1)
    res["contrast_group2_mean_count"] = Y[:, ~isG1].mean(1)
    res = res.sort_values("PValue", na_position="last")
    print(f"Tested: {int(m.sum())} of {len(res)}; significant (FDR < {a.fdr_threshold}): {int(res.significant.sum())}",
          flush=True)
    res.to_csv(f"{a.output}.intron_results.tsv", sep="\t", index=False, na_rep="NA")
    sig = res[res.significant]
    if len(sig):
        sig.to_csv(f"{a.output}.significant_introns.tsv", sep="\t", index=False, na_rep="NA")


if __name__ == "__main__":
    main()
