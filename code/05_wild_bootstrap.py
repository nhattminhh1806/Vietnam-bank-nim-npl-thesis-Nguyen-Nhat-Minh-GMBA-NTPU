"""
05_wild_bootstrap.py
Wild cluster bootstrap p-values for the single-equation estimates of the thesis
(Nguyen Nhat Minh, NTPU). Replaces boottest, which does not run in Stata 14.1.

What it does
- Reads Data/du_lieu_uoc_luong.dta, which phan_tich_luan_van.do saves after all
  variables are built (winsorised, with the Mundlak bank means). Python creates
  NO new variables: every variable comes from the do-file.
- 2SLS equations: wild restricted efficient (WRE) bootstrap of Davidson and
  MacKinnon (2010), the method boottest uses after ivreg2. H0: coefficient on the
  endogenous regressor = 0.
- OLS equations: wild cluster restricted (WCR) bootstrap (Cameron, Gelbach and
  Miller, 2008).
- Rademacher weights drawn by bank (27 clusters), 9,999 replications, symmetric
  two-sided p-values, seed 20261128.

How to run (Terminal on the Mac, from the Thesis/Data folder):
    python3 code/05_wild_bootstrap.py
Results are printed and saved to Data/ket_qua_wild_bootstrap.csv.
"""
import os
import sys
import numpy as np
import pandas as pd

B = 9999
SEED = 20261128
HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, '..', 'du_lieu_uoc_luong.dta')
OUT = os.path.join(HERE, '..', 'ket_qua_wild_bootstrap.csv')

# ---- variable lists: identical to the globals of phan_tich_luan_van.do ----
LAG = ['npl_l1', 'npl_l1_covid', 'npl_l1_stress']
MAC = ['gdpg', 'inf', 'covid', 'stress']
XNIM = LAG + ['nim_l1', 'size', 'cap', 'loan', 'opex', 'div', 'res', 'lgr_l1', 'state'] + MAC
XNPL = LAG + ['g2_l1', 'size', 'cap', 'loan', 'opex', 'lgr_l1', 'state'] + MAC
XNIM_OV = LAG + ['nim_l1', 'size', 'cap', 'loan', 'opex', 'div', 'res', 'state'] + MAC
MNIM = ['m_size', 'm_cap', 'm_loan', 'm_opex', 'm_div', 'm_res', 'm_lgr_l1']
MNPL = ['m_size', 'm_cap', 'm_loan', 'm_opex', 'm_lgr_l1']

# (label, dependent, endogenous or None, exogenous regressors, excluded instruments)
MODELS = [
    ('7b NIM eq, IV = G2(t-1)',              'nim', 'npl', XNIM + MNIM,             ['g2_l1']),
    ('7c NIM eq, IV = G2(t-1), LGR(t-1)',     'nim', 'npl', XNIM_OV + MNIM,          ['g2_l1', 'lgr_l1']),
    ('7d NPL eq, IV = NIM(t-1), DIV, RES',    'npl', 'nim', XNPL + MNPL,             ['nim_l1', 'div', 'res', 'm_div', 'm_res']),
    ('7e NPL eq + NIM(t-1), IV = DIV, RES',   'npl', 'nim', ['nim_l1'] + XNPL + MNPL, ['div', 'res', 'm_div', 'm_res']),
    ('6 OLS NIM eq (NPL exogenous)',         'nim', None,  ['npl'] + XNIM,           []),
    ('6 CRE NIM eq (NPL exogenous)',         'nim', None,  ['npl'] + XNIM + MNIM,    []),
    ('6 OLS NPL eq (NIM exogenous)',         'npl', None,  ['nim'] + XNPL,           []),
    ('6 CRE NPL eq (NIM exogenous)',         'npl', None,  ['nim'] + XNPL + MNPL,    []),
]


def ols(y, X):
    b, *_ = np.linalg.lstsq(X, y, rcond=None)
    return b, y - X @ b


def cluster_t(Xhat, e, bread, k, groups, G, N, K):
    """Cluster-robust t-statistic of coefficient k (CR1 finite-sample factor, as Stata small)."""
    meat = np.zeros((Xhat.shape[1], Xhat.shape[1]))
    for g in groups:
        s = Xhat[g].T @ e[g]
        meat += np.outer(s, s)
    V = bread @ meat @ bread * (G / (G - 1)) * ((N - 1) / (N - K))
    return V


def tsls(y, R, W):
    """2SLS of y on R with instruments W; returns beta, residuals, Xhat=P_W R, bread."""
    PR = W @ np.linalg.lstsq(W, R, rcond=None)[0]
    bread = np.linalg.pinv(PR.T @ R)
    beta = bread @ (PR.T @ y)
    return beta, y - R @ beta, PR, bread


def run_iv(d, dep, endog, exog, inst, rng, groups, G):
    N = len(d)
    y1 = d[dep].to_numpy(float)
    y2 = d[endog].to_numpy(float)
    X = np.column_stack([d[exog].to_numpy(float), np.ones(N)])
    Z = d[inst].to_numpy(float)
    W = np.column_stack([Z, X])
    R = np.column_stack([y2, X])
    K = R.shape[1]
    beta, e, PR, bread = tsls(y1, R, W)
    V = cluster_t(PR, e, bread, 0, groups, G, N, K)
    se = np.sqrt(V[0, 0]); t0 = beta[0] / se
    # --- WRE: restricted structural residuals and efficient reduced form ---
    gt, ut = ols(y1, X)                       # H0: beta = 0
    pi_full, _ = ols(y2, np.column_stack([W, ut]))
    pi = pi_full[:-1]
    vt = y2 - W @ pi                          # keeps the part correlated with ut
    fit1 = X @ gt; fit2 = W @ pi
    tb = np.empty(B)
    gid = np.empty(N, dtype=int)
    for j, g in enumerate(groups):
        gid[g] = j
    for b in range(B):
        w = rng.choice([-1.0, 1.0], size=G)[gid]
        y1s = fit1 + ut * w
        y2s = fit2 + vt * w
        Rs = np.column_stack([y2s, X])
        bs, es, PRs, breads = tsls(y1s, Rs, W)
        Vs = cluster_t(PRs, es, breads, 0, groups, G, N, K)
        tb[b] = bs[0] / np.sqrt(Vs[0, 0])
    p = np.mean(np.abs(tb) >= abs(t0))
    return beta[0], se, t0, p


def run_ols(d, dep, regs, rng, groups, G):
    N = len(d)
    y = d[dep].to_numpy(float)
    X = np.column_stack([d[regs].to_numpy(float), np.ones(N)])
    K = X.shape[1]
    bread = np.linalg.pinv(X.T @ X)
    b, e = ols(y, X)
    V = cluster_t(X, e, bread, 0, groups, G, N, K)
    se = np.sqrt(V[0, 0]); t0 = b[0] / se
    Xr = X[:, 1:]                              # H0: first coefficient = 0
    br, er = ols(y, Xr)
    fit = Xr @ br
    gid = np.empty(N, dtype=int)
    for j, g in enumerate(groups):
        gid[g] = j
    tb = np.empty(B)
    for i in range(B):
        w = rng.choice([-1.0, 1.0], size=G)[gid]
        ys = fit + er * w
        bs, es = ols(ys, X)
        Vs = cluster_t(X, es, bread, 0, groups, G, N, K)
        tb[i] = bs[0] / np.sqrt(Vs[0, 0])
    p = np.mean(np.abs(tb) >= abs(t0))
    return b[0], se, t0, p


def main(path=DATA):
    d = pd.read_stata(path)
    d = d[d['insample'] == 1].copy()
    out = []
    for label, dep, endog, exog, inst in MODELS:
        cols = [dep] + ([endog] if endog else []) + exog + inst + ['bankid']
        dd = d[cols].dropna().reset_index(drop=True)
        codes = pd.factorize(dd['bankid'])[0]
        groups = [np.where(codes == j)[0] for j in range(codes.max() + 1)]
        G = len(groups)
        rng = np.random.default_rng(SEED)
        if endog:
            coef, se, t, p = run_iv(dd, dep, endog, exog, inst, rng, groups, G)
            name = endog
        else:
            coef, se, t, p = run_ols(dd, dep, exog, rng, groups, G)
            name = exog[0]
        out.append(dict(model=label, variable=name, N=len(dd), clusters=G,
                        coef=coef, cluster_se=se, t=t, wild_p=p))
        print(f'{label:40s} {name:4s} N={len(dd)} G={G} coef={coef: .4f} '
              f'se={se:.4f} t={t: .2f} wild p={p:.4f}', flush=True)
    pd.DataFrame(out).to_csv(OUT, index=False)
    print('Saved:', os.path.abspath(OUT))
    influence(d)


def influence(d):
    """Influence of single banks on the OLS coefficient of NPL in the NIM equation
    (Chapter Four, section 4.3.5): leave-one-bank-out estimates, each bank's share
    of the cluster-robust variance, and the wild bootstrap without NCB (ticker NVB)."""
    regs = ['npl'] + XNIM
    dd = d[['nim', 'bank_code', 'bankid'] + regs].dropna().reset_index(drop=True)
    X = np.column_stack([dd[regs].to_numpy(float), np.ones(len(dd))])
    y = dd['nim'].to_numpy(float)
    b, e = ols(y, X)
    A = np.linalg.pinv(X.T @ X)
    rows = []
    shares = {}
    for g in dd['bank_code'].unique():
        m = (dd['bank_code'] == g).to_numpy()
        shares[g] = ((A @ X[m].T @ e[m])[0]) ** 2
        bl, _ = ols(y[~m], X[~m])
        rows.append(dict(bank_dropped=g, coef_npl=bl[0]))
    tot = sum(shares.values())
    for r in rows:
        r['share_of_cluster_variance'] = shares[r['bank_dropped']] / tot
    res = pd.DataFrame(rows).sort_values('coef_npl')
    path = os.path.join(HERE, '..', 'ket_qua_anh_huong_ngan_hang.csv')
    res.to_csv(path, index=False)
    print('Full-sample OLS coefficient on NPL:', round(b[0], 4))
    print(res.to_string(index=False))
    sub = dd[dd['bank_code'] != 'NVB'].reset_index(drop=True)
    codes = pd.factorize(sub['bankid'])[0]
    groups = [np.where(codes == j)[0] for j in range(codes.max() + 1)]
    coef, se, t, p = run_ols(sub, 'nim', regs, np.random.default_rng(SEED), groups, len(groups))
    print(f'Without NCB (NVB): N={len(sub)} G={len(groups)} coef={coef:.4f} se={se:.4f} t={t:.2f} wild p={p:.4f}')
    print('Saved:', os.path.abspath(path))


if __name__ == '__main__':
    main(sys.argv[1] if len(sys.argv) > 1 else DATA)
