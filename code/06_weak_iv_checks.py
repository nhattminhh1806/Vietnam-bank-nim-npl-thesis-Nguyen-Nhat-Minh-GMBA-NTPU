"""
06_weak_iv_checks.py
Weak-identification statistics for Table 4.6 and Table D1
(Nguyen Nhat Minh, NTPU thesis). Python creates NO variables: it reads
Data/du_lieu_uoc_luong.dta saved by phan_tich_luan_van.do.

1. Anderson-Rubin (AR) confidence sets (Wald version, as ivreg2; the LM
   version computed by weakiv is printed as well) for the coefficient on NPL in the NIM
   equation (ivreg2 model 7b: CRE, G2(t-1) excluded, clustered by bank), obtained
   by inverting the cluster-robust AR test (as weakiv does), full sample and
   without NCB (ticker NVB). The AR F-statistic uses the same scaling as
   ivreg2: Wald/L x (N-K)/N x (G-1)/G, compared with F(L, G-1).
2. Kleibergen-Paap rk Wald F-statistics without NCB for the NIM equation (G2(t-1))
   and the NPL equation (NIM(t-1), DIV, RES, m_DIV, m_RES). With one endogenous
   regressor the statistic equals the cluster-robust first-stage Wald F.
3. Leave-one-bank-out estimates of the coefficient on NPL in the NIM equation under
   fixed effects (xtreg, fe) and CRE (xtreg, re with bank means; sigma_u = 0, so
   identical to OLS with the means), each bank's share of the cluster-robust
   variance, and the estimate without NCB with its wild cluster restricted
   bootstrap p-value (Rademacher by bank, 9,999 replications, seed 20261128).

Run from the Thesis/Data folder:  python3 code/06_weak_iv_checks.py
Output: printed, and saved to Data/weak_iv_checks.csv
"""
import math
import os
import sys
import numpy as np
import pandas as pd

B = 9999
SEED = 20261128
HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, '..', 'du_lieu_uoc_luong.dta')
OUT = os.path.join(HERE, '..', 'weak_iv_checks.csv')

LAG = ['npl_l1', 'npl_l1_covid', 'npl_l1_stress']
MAC = ['gdpg', 'inf', 'covid', 'stress']
XNIM = LAG + ['nim_l1', 'size', 'cap', 'loan', 'opex', 'div', 'res', 'lgr_l1', 'state'] + MAC
XNPL = LAG + ['g2_l1', 'size', 'cap', 'loan', 'opex', 'lgr_l1', 'state'] + MAC
MNIM = ['m_size', 'm_cap', 'm_loan', 'm_opex', 'm_div', 'm_res', 'm_lgr_l1']
MNPL = ['m_size', 'm_cap', 'm_loan', 'm_opex', 'm_lgr_l1']


# ---------- F distribution (no scipy): regularised incomplete beta ----------
def _betacf(a, b, x):
    qab, qap, qam = a + b, a + 1.0, a - 1.0
    c, d = 1.0, 1.0 - qab * x / qap
    d = 1.0 / (d if abs(d) > 1e-300 else 1e-300)
    h = d
    for m in range(1, 300):
        m2 = 2 * m
        aa = m * (b - m) * x / ((qam + m2) * (a + m2))
        d = 1.0 + aa * d; d = 1.0 / (d if abs(d) > 1e-300 else 1e-300)
        c = 1.0 + aa / c if abs(c) > 1e-300 else 1e-300
        h *= d * c
        aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2))
        d = 1.0 + aa * d; d = 1.0 / (d if abs(d) > 1e-300 else 1e-300)
        c = 1.0 + aa / c if abs(c) > 1e-300 else 1e-300
        de = d * c; h *= de
        if abs(de - 1.0) < 1e-14:
            break
    return h


def betainc(a, b, x):
    if x <= 0: return 0.0
    if x >= 1: return 1.0
    lb = math.lgamma(a + b) - math.lgamma(a) - math.lgamma(b) + a * math.log(x) + b * math.log(1 - x)
    if x < (a + 1) / (a + b + 2):
        return math.exp(lb) * _betacf(a, b, x) / a
    return 1.0 - math.exp(lb) * _betacf(b, a, 1 - x) / b


def f_sf(F, d1, d2):
    return betainc(d2 / 2, d1 / 2, d2 / (d2 + d1 * F))


def f_ppf(q, d1, d2):
    lo, hi = 0.0, 1000.0
    for _ in range(200):
        mid = (lo + hi) / 2
        if 1 - f_sf(mid, d1, d2) < q: lo = mid
        else: hi = mid
    return (lo + hi) / 2


# ---------- helpers ----------
def sandwich(W, e, cl):
    A = np.linalg.pinv(W.T @ W)
    meat = np.zeros((W.shape[1], W.shape[1]))
    for g in np.unique(cl):
        m = cl == g
        s = W[m].T @ e[m]
        meat += np.outer(s, s)
    return A, A @ meat @ A


def reduced_form(d, dep, exog, inst):
    """Coefficients of the excluded instruments in the regression of dep on [Z, X],
    with the unadjusted cluster sandwich (the basis of ivreg2's AR and KP statistics)."""
    N = len(d)
    X = np.column_stack([d[exog].to_numpy(float), np.ones(N)])
    Z = d[inst].to_numpy(float)
    W = np.column_stack([Z, X])
    y = d[dep].to_numpy(float)
    b = np.linalg.lstsq(W, y, rcond=None)[0]
    return W, y - W @ b, b, X.shape[1]


def ar_set(d, dep, endog, exog, inst, levels=(0.95, 0.90)):
    """AR confidence set for the coefficient on the endogenous regressor (one
    excluded instrument): solves (gy - b gx)^2 <= c (Vyy - 2b Vyx + b^2 Vxx)."""
    assert len(inst) == 1
    cl = d['bankid'].to_numpy()
    N, G = len(d), len(np.unique(cl))
    Wy, ey, by, K = reduced_form(d, dep, exog, inst)
    _, ex, bx, _ = reduced_form(d, endog, exog, inst)
    A = np.linalg.pinv(Wy.T @ Wy)
    sy = np.zeros(Wy.shape[1]); meat = np.zeros((2, 2))
    for g in np.unique(cl):
        m = cl == g
        u = np.array([(A @ Wy[m].T @ ey[m])[0], (A @ Wy[m].T @ ex[m])[0]])
        meat += np.outer(u, u)
    gy, gx = by[0], bx[0]
    Vyy, Vyx, Vxx = meat[0, 0], meat[0, 1], meat[1, 1]
    scale = (N - (K - 1) - 1) / N * (G - 1) / G  # ivreg2 F scaling, L = 1
    res = {'N': N, 'G': G, 'K': K,
           'first_stage_F': gx ** 2 / Vxx * scale,
           'AR_F_at_0': gy ** 2 / Vyy * scale,
           'AR_p_at_0': f_sf(gy ** 2 / Vyy * scale, 1, G - 1),
           'IV_estimate': gy / gx}
    for lev in levels:
        c = f_ppf(lev, 1, G - 1) / scale            # critical value on the Wald scale
        a2 = gx ** 2 - c * Vxx
        a1 = -2 * gy * gx + 2 * c * Vyx
        a0 = gy ** 2 - c * Vyy
        disc = a1 ** 2 - 4 * a2 * a0
        if disc < 0:
            txt = 'empty' if a2 > 0 else '(-inf, +inf)'
        else:
            r1, r2 = sorted([(-a1 - math.sqrt(disc)) / (2 * a2), (-a1 + math.sqrt(disc)) / (2 * a2)])
            txt = f'[{r1:.3f}, {r2:.3f}]' if a2 > 0 else f'(-inf, {r1:.3f}] U [{r2:.3f}, +inf)'
        res[f'AR_set_{int(lev*100)}'] = txt
        res[f'F_crit_{int(lev*100)}'] = f_ppf(lev, 1, G - 1)
    return res


def ar_set_general(d, dep, endog, exog, inst, level=0.95, lo=-50.0, hi=50.0, step=0.0005):
    """AR confidence set for any number of excluded instruments, by inverting the
    cluster-robust AR test over a grid; the tails are open when the first-stage
    statistic is below the critical value (the AR statistic tends to it as |b| grows)."""
    cl = d['bankid'].to_numpy()
    N, G, L = len(d), len(np.unique(cl)), len(inst)
    Wy, ey, by, K = reduced_form(d, dep, exog, inst)
    _, ex, bx, _ = reduced_form(d, endog, exog, inst)
    A = np.linalg.pinv(Wy.T @ Wy)
    S = np.zeros((2 * L, 2 * L))
    for g in np.unique(cl):
        m = cl == g
        u = np.concatenate([(A @ Wy[m].T @ ey[m])[:L], (A @ Wy[m].T @ ex[m])[:L]])
        S += np.outer(u, u)
    gy, gx = by[:L], bx[:L]
    Vyy, Vyx, Vxx = S[:L, :L], S[:L, L:], S[L:, L:]
    scale = (N - (K - 1) - L) / N * (G - 1) / G
    crit = f_ppf(level, L, G - 1)
    bs = np.arange(lo, hi + step / 2, step)
    acc = np.empty(len(bs), dtype=bool)
    for j, b in enumerate(bs):
        r = gy - b * gx
        V = Vyy - b * (Vyx + Vyx.T) + b * b * Vxx
        acc[j] = float(r @ np.linalg.solve(V, r)) / L * scale <= crit
    tail = float(gx @ np.linalg.solve(Vxx, gx)) / L * scale <= crit
    parts, start = [], None
    for j in range(len(bs)):
        if acc[j] and start is None: start = bs[j]
        if (not acc[j] or j == len(bs) - 1) and start is not None:
            end = bs[j - 1] if not acc[j] else bs[j]
            parts.append([start, end]); start = None
    txt = []
    for a, b in parts:
        left = '-inf' if (tail and a == bs[0]) else f'{a:.3f}'
        right = '+inf' if (tail and b == bs[-1]) else f'{b:.3f}'
        txt.append(f'[{left}, {right}]')
    return ' U '.join(txt) if txt else 'empty'


def iv_stats(d, dep, endog, exog, inst):
    """2SLS coefficient with its cluster-robust SE (unadjusted sandwich, as ivreg2
    without the small option; reproduces Table 4.6) and the AR F-test of a zero
    coefficient."""
    cl = d['bankid'].to_numpy()
    N, G, L = len(d), len(np.unique(cl)), len(inst)
    X = np.column_stack([d[exog].to_numpy(float), np.ones(N)])
    W = np.column_stack([d[inst].to_numpy(float), X])
    R = np.column_stack([d[endog].to_numpy(float), X])
    y = d[dep].to_numpy(float)
    PR = W @ np.linalg.lstsq(W, R, rcond=None)[0]
    bread = np.linalg.pinv(PR.T @ R)
    beta = bread @ (PR.T @ y); e = y - R @ beta
    meat = np.zeros((R.shape[1],) * 2)
    for g in np.unique(cl):
        m = cl == g
        sg = PR[m].T @ e[m]; meat += np.outer(sg, sg)
    V = bread @ meat @ bread
    Wy, ey, by, K = reduced_form(d, dep, exog, inst)
    _, Vr = sandwich(Wy, ey, cl)
    g_ = by[:L]
    ar = float(g_ @ np.linalg.solve(Vr[:L, :L], g_)) / L * (N - (K - 1) - L) / N * (G - 1) / G
    return beta[0], math.sqrt(V[0, 0]), ar, f_sf(ar, L, G - 1), L, G - 1


def _lm_parts(d, dep, endog, exog, inst):
    """Cluster scores of the partialled-out instruments with the residuals of y and
    x on the exogenous regressors; the LM statistic at b0 uses y - b0*x."""
    N = len(d)
    X = np.column_stack([d[exog].to_numpy(float), np.ones(N)])
    Z = d[inst].to_numpy(float)
    Zt = Z - X @ np.linalg.lstsq(X, Z, rcond=None)[0]
    ry = d[dep].to_numpy(float); ry = ry - X @ np.linalg.lstsq(X, ry, rcond=None)[0]
    rx = d[endog].to_numpy(float); rx = rx - X @ np.linalg.lstsq(X, rx, rcond=None)[0]
    cl = d['bankid'].to_numpy()
    sy = np.array([Zt[cl == g].T @ ry[cl == g] for g in np.unique(cl)])
    sx = np.array([Zt[cl == g].T @ rx[cl == g] for g in np.unique(cl)])
    return sy, sx


def ar_lm_stat(d, dep, endog, exog, inst, b0, parts=None):
    """Lagrange multiplier (LM) version of the cluster-robust AR statistic, as
    computed by weakiv: the variance uses the residuals restricted by H0
    (y - b0*x regressed on the exogenous regressors only). Chi-squared(L)."""
    sy, sx = parts if parts is not None else _lm_parts(d, dep, endog, exog, inst)
    sg = sy - b0 * sx
    s = sg.sum(axis=0); S = sg.T @ sg
    return float(s @ np.linalg.solve(S, s))


def ar_lm_set(d, dep, endog, exog, inst, level=0.95):
    """Inverts the LM version over a grid (step 0.001 in [-5, 5], 0.05 beyond)."""
    L = len(inst)
    crit = {(1, .95): 3.841459, (2, .95): 5.991465, (4, .95): 9.487729, (5, .95): 11.070498,
            (1, .90): 2.705543, (2, .90): 4.605170, (4, .90): 7.779440, (5, .90): 9.236357}[(L, level)]
    grid = np.unique(np.concatenate([np.arange(-50, -5, 0.05), np.arange(-5, 5.0005, 0.001),
                                     np.arange(5, 50.001, 0.05)]))
    parts_ = _lm_parts(d, dep, endog, exog, inst)
    acc = np.array([ar_lm_stat(d, dep, endog, exog, inst, b, parts_) <= crit for b in grid])
    parts, start = [], None
    for j in range(len(grid)):
        if acc[j] and start is None: start = grid[j]
        if (not acc[j] or j == len(grid) - 1) and start is not None:
            end = grid[j - 1] if not acc[j] else grid[j]
            parts.append(f"[{'-inf' if start == grid[0] else f'{start:.3f}'}, "
                         f"{'+inf' if end == grid[-1] else f'{end:.3f}'}]"); start = None
    return ' U '.join(parts) if parts else 'empty'


def kp_f(d, endog, exog, inst):
    cl = d['bankid'].to_numpy()
    N, G = len(d), len(np.unique(cl))
    W, e, b, K = reduced_form(d, endog, exog, inst)
    _, V = sandwich(W, e, cl)
    L = len(inst)
    g = b[:L]; Vg = V[:L, :L]
    # ivreg2 scaling: (N - k - L)/N x (G-1)/G, k = exogenous regressors without the constant
    return float(g @ np.linalg.solve(Vg, g)) / L * (N - (K - 1) - L) / N * (G - 1) / G


def within(d, cols):
    return d[cols] - d.groupby('bankid', observed=True)[cols].transform('mean')


def design(d, kind):
    regs = ['npl'] + XNIM
    if kind == 'FE':
        regs = [r for r in regs if r != 'state']          # time-invariant, absorbed
        w = within(d, ['nim'] + regs)
        y = w['nim'].to_numpy(float); X = w[regs].to_numpy(float)
        K = X.shape[1] + 1                                # Stata counts the constant
        adj = lambda N, G: G / (G - 1) * (N - 1) / (N - K)
    else:                                                 # CRE = OLS with bank means
        regs = regs + MNIM
        y = d['nim'].to_numpy(float)
        X = np.column_stack([d[regs].to_numpy(float), np.ones(len(d))])
        K = X.shape[1]
        adj = lambda N, G: G / (G - 1) * (N - 1) / (N - K)
    return y, X, adj


def est(d, kind):
    y, X, adj = design(d, kind)
    cl = d['bankid'].to_numpy()
    b = np.linalg.lstsq(X, y, rcond=None)[0]; e = y - X @ b
    A, V = sandwich(X, e, cl)
    G = len(np.unique(cl))
    se = math.sqrt(V[0, 0] * adj(len(y), G))
    return b, e, A, X, y, se


def wild_p(d, kind):
    y, X, adj = design(d, kind)
    cl = d['bankid'].to_numpy()
    codes = pd.factorize(cl)[0]; G = codes.max() + 1
    b, e, A, _, _, se = est(d, kind)
    t0 = b[0] / se
    Xr = X[:, 1:]
    br = np.linalg.lstsq(Xr, y, rcond=None)[0]; er = y - Xr @ br; fit = Xr @ br
    rng = np.random.default_rng(SEED)
    tb = np.empty(B)
    for i in range(B):
        w = rng.choice([-1.0, 1.0], size=G)[codes]
        ys = fit + er * w
        bs = A @ X.T @ ys; es = ys - X @ bs
        meat = 0.0
        for g in range(G):
            m = codes == g
            meat += ((A @ X[m].T @ es[m])[0]) ** 2
        tb[i] = bs[0] / math.sqrt(meat * adj(len(y), G))
    return b[0], se, t0, float(np.mean(np.abs(tb) >= abs(t0)))


def leave_one_out(d, kind):
    b, e, A, X, y, se = est(d, kind)
    rows = []
    shares = {}
    for code in d['bank_code'].unique():
        m = (d['bank_code'] == code).to_numpy()
        shares[code] = ((A @ X[m].T @ e[m])[0]) ** 2
        bl = est(d[~m].reset_index(drop=True), kind)[0][0]
        rows.append({'estimator': kind, 'bank_dropped': code, 'coef_npl': bl})
    tot = sum(shares.values())
    for r in rows:
        r['share_of_cluster_variance'] = shares[r['bank_dropped']] / tot
    return b[0], se, pd.DataFrame(rows).sort_values('coef_npl')


def main(path=DATA):
    d0 = pd.read_stata(path)
    d0 = d0[d0['insample'] == 1].reset_index(drop=True)
    noncb = d0[d0['bank_code'] != 'NVB'].reset_index(drop=True)
    out = []

    print('=== 1-2. AR confidence sets and first-stage strength, NIM equation (7b) ===')
    for lab, dd in [('Full sample', d0), ('Without NCB', noncb)]:
        r = ar_set(dd, 'nim', 'npl', XNIM + MNIM, ['g2_l1'])
        print(lab, r)
        out.append({'item': f'7b {lab}', **r})

    print('\n=== 1b. AR sets for all four columns of Table 4.6 (grid inversion) ===')
    XNIM_OV = LAG + ['nim_l1', 'size', 'cap', 'loan', 'opex', 'div', 'res', 'state'] + MAC
    cols = [('(1) 7b', 'nim', 'npl', XNIM + MNIM, ['g2_l1']),
            ('(2) 7c', 'nim', 'npl', XNIM_OV + MNIM, ['g2_l1', 'lgr_l1']),
            ('(3) 7d', 'npl', 'nim', XNPL + MNPL, ['nim_l1', 'div', 'res', 'm_div', 'm_res']),
            ('(4) 7e', 'npl', 'nim', ['nim_l1'] + XNPL + MNPL, ['div', 'res', 'm_div', 'm_res'])]
    for lab, dd in [('Full sample', d0), ('Without NCB', noncb)]:
        for c, dep, en, ex, ins in cols:
            s95 = ar_set_general(dd, dep, en, ex, ins, 0.95)
            s90 = ar_set_general(dd, dep, en, ex, ins, 0.90)
            fs = kp_f(dd, en, ex, ins)
            cf, se, arf, arp, l1, l2 = iv_stats(dd, dep, en, ex, ins)
            print(f'{lab:12s} {c}: 2SLS coef = {cf:.3f} (raw cluster SE {se:.3f}); AR F({l1},{l2}) = {arf:.2f} [p = {arp:.3f}]')
            print(f'{lab:12s} {c}: KP F = {fs:.2f}; AR 95% set {s95}; AR 90% set {s90}')
            lm0 = ar_lm_stat(dd, dep, en, ex, ins, 0.0)
            print(f'{lab:12s} {c}: LM version (weakiv): chi2({len(ins)}) = {lm0:.2f}; '
                  f'95% set {ar_lm_set(dd, dep, en, ex, ins, 0.95)}; 90% set {ar_lm_set(dd, dep, en, ex, ins, 0.90)}')
            out.append({'item': f'{c} {lab}', 'N': len(dd), 'first_stage_F': fs,
                        'AR_set_95': s95, 'AR_set_90': s90})

    print('\n=== 2. Kleibergen-Paap F, NPL equation (7d) ===')
    for lab, dd in [('Full sample', d0), ('Without NCB', noncb)]:
        f = kp_f(dd, 'nim', XNPL + MNPL, ['nim_l1', 'div', 'res', 'm_div', 'm_res'])
        print(lab, 'N =', len(dd), 'KP F =', round(f, 3))
        out.append({'item': f'7d {lab}', 'N': len(dd), 'first_stage_F': f})

    if '--no-loo' in sys.argv:          # quick run without the leave-one-out part
        return
    print('\n=== 3. Leave-one-bank-out, NIM equation, coefficient on NPL ===')
    loo = []
    for kind in ['FE', 'CRE']:
        b, se, tab = leave_one_out(d0, kind)
        print(f'{kind}: full sample coef = {b:.4f}, cluster SE = {se:.4f}')
        print(tab.to_string(index=False))
        others = tab[tab.bank_dropped != 'NVB'].coef_npl
        print(f'{kind}: excluding a bank other than NCB -> range {others.min():.4f} to {others.max():.4f}')
        c, s, t, p = wild_p(noncb, kind)
        print(f'{kind} without NCB: N={len(noncb)} coef={c:.4f} se={s:.4f} t={t:.2f} wild p={p:.4f}')
        cf, sf_, tf, pf = wild_p(d0, kind)
        print(f'{kind} full sample: coef={cf:.4f} se={sf_:.4f} t={tf:.2f} wild p={pf:.4f}')
        out.append({'item': f'{kind} full', 'coef': cf, 'se': sf_, 't': tf, 'wild_p': pf, 'N': len(d0)})
        out.append({'item': f'{kind} without NCB', 'coef': c, 'se': s, 't': t, 'wild_p': p, 'N': len(noncb),
                    'loo_min_other': others.min(), 'loo_max_other': others.max()})
        loo.append(tab)
    pd.DataFrame(out).to_csv(OUT, index=False)
    pd.concat(loo).to_csv(os.path.join(HERE, '..', 'ket_qua_anh_huong_ngan_hang_FE_CRE.csv'), index=False)
    print('Saved:', os.path.abspath(OUT))


if __name__ == '__main__':
    main(sys.argv[1] if len(sys.argv) > 1 and not sys.argv[1].startswith('--') else DATA)
