# Determinants of Net Interest Margin and Non-Performing Loans in Vietnamese Listed Commercial Banks: A Simultaneous Equations Approach

Replication code for the master's thesis of **Nguyen Nhat Minh**, MBA in Finance, National Taipei University (NTPU).

The thesis estimates a dynamic two-equation system for the net interest margin (NIM) and the non-performing loan (NPL) ratio of the 27 commercial banks listed on HOSE, HNX and UPCoM over 2016–2025. The main model is estimated by three-stage least squares (3SLS) with bank means (Mundlak / correlated random effects) and a cluster bootstrap that resamples banks. The files below reproduce every table of Chapter 4 and Appendices B–D, and they are the files printed in Appendix E of the thesis.

## Files

| File | Content | Output used in |
|---|---|---|
| `phan_tich_luan_van.do` | Main do-file: construction of all variables, descriptive statistics, single-equation estimates, first-stage diagnostics, main 3SLS model with cluster bootstrap and long-run effects, robustness checks | Chapters 3–4; Tables 4.1–4.9; Appendices B–D |
| `code/05_wild_bootstrap.py` | Wild cluster bootstrap p-values (WRE and WCR) and the influence of individual banks | Tables 4.4, 4.6, 4.8; Table D1 |
| `kiem_dinh_hieu_ung_ngan_hang_nam.do` | Tests for bank effects and year effects, considered separately; pooled 3SLS, 3SLS with the means of the instruments and 3SLS with year effects | Table 4.5; Table 4.9 |
| `code/06_weak_iv_checks.py` | Anderson–Rubin confidence sets; first-stage statistics without NCB; leave-one-bank-out estimates under fixed effects and CRE | Table 4.6; Table D1 |
| `weak_iv_stata_check.do` | Stata check of the Anderson–Rubin sets (weakiv), of Panel B of Table 4.6 and of the leave-one-bank-out estimates | Table 4.6; Table D1 |
| `liml_check_dec2026.do` | 2SLS and LIML estimates of the NPL equation; 3SLS and 2SLS estimates of the system; first stage of the NIM equation with and without NCB | Table 4.8; Table D4; section 4.3.3 |
| `revision_checks_dec2026.do` | Regime effects at the mean of NPL(t−1); sensitivity of the NPL equation to the exclusion of NIM(t−1) (Conley, Hansen and Rossi, 2012); system without NCB; bank means recomputed on each sample; initial conditions (Wooldridge, 2005) | Tables 4.7, 4.9, 4.10, D2, D3; section 4.3.4 |
| `nhan_xet_GS_14-12.do` | Autocorrelation of the residuals of the main 3SLS system; NPL equation with NIM(t−2) as an excluded variable and C test of NIM(t−1); COVID and GDP growth in the NIM equation (combined effect of 2020–2021); persistence of the NPL ratio by group of years, with and without NPL(t−1) × FORB(t−1) | Section 4.3.4; Tables D5–D6 |

## Order of execution

1. `phan_tich_luan_van.do` reads the raw bank data, creates every variable and saves the estimation dataset `du_lieu_uoc_luong.dta`.
2. All other files only read `du_lieu_uoc_luong.dta` and create no new model variables, so they can be run in any order afterwards.

The do-files set the working directory with `cd "~/Desktop/Thesis/Data"`; change this line to the folder that contains the data. The Python scripts are run from that folder, for example `python3 code/05_wild_bootstrap.py`.

## Software

- Stata 14.1 with the user-written commands `winsor2`, `estout`, `xttest3`, `xtserial` (st0039), `ivreg2`, `ranktest`, `weakiv` and `avar`, all available from SSC except `xtserial` (`net sj 3-2`, `net install st0039`).
- Python 3 with `numpy` and `pandas`.
- The 3SLS bootstrap uses 999 replications and the wild bootstrap 9,999 replications, with the seed 20261128.

## Data

The data are not included in this repository. Bank-level data come from the audited consolidated financial statements and annual reports of the banks and from Vietcap IQ. Macroeconomic data come from the World Bank World Development Indicators (GDP growth and inflation retrieved on 13 July 2026; GDP deflator retrieved on 28 November 2026). Readers who wish to replicate the results can contact the author.
