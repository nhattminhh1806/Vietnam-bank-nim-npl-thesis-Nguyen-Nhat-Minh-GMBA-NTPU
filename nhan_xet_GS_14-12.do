* =====================================================================
* nhan_xet_GS_14-12.do
* Checks requested by Professor Chen on 14/12/2026
*
*   Block 1 : Serial correlation and the validity of NIM(t-1)  (comment 1)
*     1a  The Wooldridge test exactly as reported in Table 4.5
*     1b  Autocorrelation of the residuals of the main 3SLS system
*     1c  NPL equation with NIM(t-2): replacement and C test of NIM(t-1)
*   Block 2 : Persistence of NPLs by regime with FORB(t-1)  (comment 4)
*   Block 3 : COVID and GDP growth in the NIM equation       (comment 5)
*
* Input   : du_lieu_uoc_luong.dta (saved by phan_tich_luan_van.do)
* Output  : log_nhan_xet_GS_14-12.log
* Requires: xtserial, ivreg2, ranktest (already installed)
* Run     : cd "~/Desktop/Thesis/Data"
*           do nhan_xet_GS_14-12.do
* Run time: about 12-20 minutes with 999 replications (5 bootstrap runs).
*           Set REPS to 99 below for a quick test.
* =====================================================================
version 14
clear all
set more off
capture log close
log using "log_nhan_xet_GS_14-12.log", replace text

global REPS 999          // bootstrap replications (99 for a quick test)
global SEED 20261128     // same seed as the main do-file

use "du_lieu_uoc_luong.dta", clear
xtset bankid year

* --- Variable lists (identical to the main do-file) ---
global LAG   "npl_l1 npl_l1_covid npl_l1_stress"
global MAC   "gdpg inf covid stress"
global XNIM  "$LAG nim_l1 size cap loan opex div res lgr_l1 state $MAC"
global XNPL  "$LAG g2_l1 size cap loan opex lgr_l1 state $MAC"
global MNIM  "m_size m_cap m_loan m_opex m_div m_res m_lgr_l1"
global MNPL  "m_size m_cap m_loan m_opex m_lgr_l1"
global MVARS "size cap loan opex div res lgr_l1"

* --- Helper: recompute the bank means (Mundlak) over the observations kept ---
capture program drop remean
program define remean
    syntax [if]
    marksample touse, novarlist
    foreach v of global MVARS {
        capture drop m_`v'
        quietly bysort bankid: egen m_`v' = mean(cond(`touse', `v', .))
    }
end

* NIM(t-2), built from the winsorised NIM(t-1)
gen nim_l2 = L.nim_l1


* =====================================================================
* BLOCK 1. Serial correlation (comment 1)
* =====================================================================

* --- 1a. The test reported in the note to Table 4.5 -------------------
*     xtserial regresses the first-differenced residuals of a SINGLE
*     equation estimated by OLS on their own lag and tests that the
*     coefficient equals -0.5. Here NPL and NIM are treated as exogenous,
*     and the lagged dependent variable is included among the regressors.
display as result "1a. Wooldridge test as in Table 4.5 (single equation, OLS)"
xtserial nim npl npl_l1 nim_l1 size cap loan opex div res lgr_l1 if insample
xtserial npl nim npl_l1 g2_l1 size cap loan opex lgr_l1 if insample

* --- 1b. Residuals of the main 3SLS system ----------------------------
display as result "1b. Main 3SLS system: point estimates and residuals"
reg3 (nim npl $XNIM $MNIM) (npl nim $XNPL $MNPL) if insample, endog(nim npl)
predict double e_nim if insample, equation(nim) residuals
predict double e_npl if insample, equation(npl) residuals
gen double de_nim = D.e_nim
gen double de_npl = D.e_npl

foreach e in nim npl {
    display as result "---------- Residuals of the `e' equation ----------"
    * (i) Wooldridge-type test on the system residuals.
    *     H0: no serial correlation in the idiosyncratic error,
    *     which implies a coefficient of -0.5 on the lagged difference.
    regress de_`e' L.de_`e', vce(cluster bankid)
    test L.de_`e' = -0.5
    * (ii) Second-order test in first differences (Arellano & Bond, 1991).
    *     H0: coefficient = 0. Rejection means correlation beyond one lag.
    regress de_`e' L2.de_`e', vce(cluster bankid)
    * (iii) Pattern in levels: an MA(1) error is correlated at lag 1 only;
    *     an AR(1) error decays gradually (lag 2 about the square of lag 1).
    *     Levels also contain any bank effect left after the bank means.
    capture drop e_`e'_l1 e_`e'_l2 e_`e'_l3
    gen double e_`e'_l1 = L.e_`e'
    gen double e_`e'_l2 = L2.e_`e'
    gen double e_`e'_l3 = L3.e_`e'
    pwcorr e_`e' e_`e'_l1 e_`e'_l2 e_`e'_l3, obs
}

* (iv) The moment that matters for NIM(t-1) in the NPL equation:
*     NIM(t-1) depends on last year's shocks to both equations, so it is a
*     valid excluded variable only if this year's NPL shock is unrelated to
*     them. H0: both coefficients are zero.
display as result "1b(iv). NPL residual on last year's residuals of both equations"
regress e_npl L.e_npl L.e_nim, vce(cluster bankid)
test L.e_npl L.e_nim

* --- 1c. NIM(t-2) in the NPL equation (CRE 2SLS, clustered) ------------
*     NIM(t-2) is a valid excluded variable if the error is MA(1), not if
*     it is AR(1). All three regressions use the same sample (2018-2025,
*     because NIM(t-2) is missing for 2017) with the bank means recomputed.
preserve
keep if insample & !missing(nim_l2)
remean
display as result "1c(i). Baseline excluded variables, common sample"
ivreg2 npl $XNPL $MNPL (nim = nim_l1 div res m_div m_res), cluster(bankid)
display as result "1c(ii). NIM(t-2) replaces NIM(t-1)"
ivreg2 npl $XNPL $MNPL (nim = nim_l2 div res m_div m_res), cluster(bankid)
display as result "1c(iii). Both lags; C test of NIM(t-1), valid if NIM(t-2) is valid"
ivreg2 npl $XNPL $MNPL (nim = nim_l1 nim_l2 div res m_div m_res), cluster(bankid) orthog(nim_l1)
restore


* =====================================================================
* BLOCK 2. Persistence of NPLs by regime (comment 4)
*   Estimation sample: 2017-2025. Regime indicators by year:
*     2017-2019 none | 2020 COVID | 2021 COVID, FORB(t-1)
*     2022 STRESS, FORB(t-1) | 2023 STRESS | 2024-2025 FORB(t-1)
*   Persistence in a year = NPL(t-1) + the interactions that are switched
*   on in that year. Same seed and sample as the main do-file, so the
*   coefficients and intervals of the FORB row of Table D2 are reproduced.
* =====================================================================
preserve
keep if insample
xtset, clear
display as result "BLOCK 2. Regime indicators by year"
table year, contents(mean covid mean stress mean forb_l1 freq)

* 2a. Main model: persistence by regime
display as result "2a. Main model: persistence of NPLs by regime"
capture drop newid
bootstrap p_normal=(_b[npl:npl_l1])                          ///
          p_covid=(_b[npl:npl_l1]+_b[npl:npl_l1_covid])        ///
          p_stress=(_b[npl:npl_l1]+_b[npl:npl_l1_stress]),     ///
    reps($REPS) seed($SEED) cluster(bankid) idcluster(newid) nodots: ///
    reg3 (nim npl $XNIM $MNIM) (npl nim $XNPL $MNPL), endog(nim npl)
estat bootstrap, percentile

* 2b. With NPL(t-1) x FORB(t-1): persistence in each group of years
display as result "2b. FORB specification: persistence of NPLs by year group"
capture drop newid
bootstrap b_forb=(_b[npl:npl_l1_forb])                                            ///
          b_stress=(_b[npl:npl_l1_stress])                                         ///
          p_1719=(_b[npl:npl_l1])                                                  ///
          p_2020=(_b[npl:npl_l1]+_b[npl:npl_l1_covid])                             ///
          p_2021=(_b[npl:npl_l1]+_b[npl:npl_l1_covid]+_b[npl:npl_l1_forb])         ///
          p_2022=(_b[npl:npl_l1]+_b[npl:npl_l1_stress]+_b[npl:npl_l1_forb])        ///
          p_2023=(_b[npl:npl_l1]+_b[npl:npl_l1_stress])                            ///
          p_2425=(_b[npl:npl_l1]+_b[npl:npl_l1_forb]),                             ///
    reps($REPS) seed($SEED) cluster(bankid) idcluster(newid) nodots: ///
    reg3 (nim npl npl_l1_forb $XNIM $MNIM) (npl nim npl_l1_forb $XNPL $MNPL), endog(nim npl)
estat bootstrap, percentile
restore


* =====================================================================
* BLOCK 3. COVID and GDP growth in the NIM equation (comment 5)
*   As in Block 1 of revision_checks_dec2026.do, NPL(t-1) is centred inside
*   the interactions, so COVID measures the shift for a bank with the mean
*   NPL(t-1) (0.454 in Table 4.7 text). The combined effect compares
*   2020-2021 with 2017-2019 through COVID, GDPG and INF together:
*     comb = b_COVID + b_GDPG*(GDPG 2020-21 - GDPG 2017-19)
*                    + b_INF *(INF  2020-21 - INF  2017-19)
*   If the combined effect is stable across 3a-3c while the separate
*   coefficients move, the data identify only the joint effect.
* =====================================================================
preserve
keep if insample
xtset, clear
quietly summarize npl_l1
local mu = r(mean)
gen npl_l1_covid_c  = (npl_l1 - `mu')*covid
gen npl_l1_stress_c = (npl_l1 - `mu')*stress
global LAGC "npl_l1 npl_l1_covid_c npl_l1_stress_c"

quietly summarize gdpg if covid==1
local g1 = r(mean)
quietly summarize gdpg if inrange(year,2017,2019)
local g0 = r(mean)
quietly summarize inf if covid==1
local i1 = r(mean)
quietly summarize inf if inrange(year,2017,2019)
local i0 = r(mean)
local dg = `g1' - `g0'
local di = `i1' - `i0'
display as result "GDPG: 2020-21 = " %5.2f `g1' ", 2017-19 = " %5.2f `g0' ", difference = " %6.3f `dg'
display as result "INF : 2020-21 = " %5.2f `i1' ", 2017-19 = " %5.2f `i0' ", difference = " %6.3f `di'
pwcorr gdpg inf covid stress, obs

* 3a. Main model (centred)
display as result "3a. Main model: COVID, GDPG and the combined effect"
capture drop newid
bootstrap covid=(_b[nim:covid]) gdpg=(_b[nim:gdpg]) inf=(_b[nim:inf])                     ///
          comb_nim=(_b[nim:covid]+_b[nim:gdpg]*(`dg')+_b[nim:inf]*(`di'))                     ///
          comb_npl=(_b[npl:covid]+_b[npl:gdpg]*(`dg')+_b[npl:inf]*(`di')),                    ///
    reps($REPS) seed($SEED) cluster(bankid) idcluster(newid) nodots:                        ///
    reg3 (nim npl $LAGC nim_l1 size cap loan opex div res lgr_l1 state gdpg inf covid stress $MNIM) ///
         (npl nim $LAGC g2_l1 size cap loan opex lgr_l1 state gdpg inf covid stress $MNPL), endog(nim npl)
estat bootstrap, percentile

* 3b. Without GDPG: COVID alone carries the 2020-2021 shift
display as result "3b. GDPG omitted"
capture drop newid
bootstrap covid=(_b[nim:covid]) inf=(_b[nim:inf])                            ///
          comb_nim=(_b[nim:covid]+_b[nim:inf]*(`di')),                         ///
    reps($REPS) seed($SEED) cluster(bankid) idcluster(newid) nodots:         ///
    reg3 (nim npl $LAGC nim_l1 size cap loan opex div res lgr_l1 state inf covid stress $MNIM) ///
         (npl nim $LAGC g2_l1 size cap loan opex lgr_l1 state inf covid stress $MNPL), endog(nim npl)
estat bootstrap, percentile

* 3c. Without COVID: GDPG alone carries the 2020-2021 shift
*     (the centred interaction NPL(t-1) x COVID is kept)
display as result "3c. COVID omitted"
capture drop newid
bootstrap gdpg=(_b[nim:gdpg]) inf=(_b[nim:inf])                              ///
          comb_nim=(_b[nim:gdpg]*(`dg')+_b[nim:inf]*(`di')),                   ///
    reps($REPS) seed($SEED) cluster(bankid) idcluster(newid) nodots:         ///
    reg3 (nim npl $LAGC nim_l1 size cap loan opex div res lgr_l1 state gdpg inf stress $MNIM) ///
         (npl nim $LAGC g2_l1 size cap loan opex lgr_l1 state gdpg inf stress $MNPL), endog(nim npl)
estat bootstrap, percentile
restore

log close
