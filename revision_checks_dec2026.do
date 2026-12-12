* =====================================================================
* revision_checks_dec2026.do
* Additional estimates: regime effects at the mean of NPL(t-1), sensitivity
* of the NPL equation, the system without NCB, bank means recomputed on each
* sample, and initial conditions
*
*   Block 1 : Regime effects (H8a) evaluated at the mean of NPL(t-1)
*   Block 2 : Sensitivity of the NPL equation to the exclusion of NIM(t-1)
*             (union of confidence intervals; Conley, Hansen and Rossi, 2012)
*   Block 3 : Main system without NCB, with long-run effects and eigenvalues
*   Block 4a: Robustness checks with the bank means recomputed on each sample
*             (2017-2023, without compulsory-transfer bank-years, NPL2)
*   Block 4b: Initial conditions (Wooldridge, 2005): NIM and NPL in the year
*             before each bank's first observation added to both equations
*
* Input   : du_lieu_uoc_luong.dta (saved by phan_tich_luan_van.do)
* Output  : log_revision_checks_dec2026.log, uci_npl_equation.csv
* Requires: ivreg2 and ranktest (already installed)
* Run     : cd "~/Desktop/Thesis/Data"
*           do revision_checks_dec2026.do
* Run time: about 15-25 minutes with 999 replications (7 bootstrap runs).
*           Set REPS to 99 below for a quick test.
* =====================================================================
version 14
clear all
set more off
capture log close
log using "log_revision_checks_dec2026.log", replace text

global REPS 999          // bootstrap replications (99 for a quick test)
global SEED 20261128     // same seed as the main do-file

use "du_lieu_uoc_luong.dta", clear

* --- Variable lists (identical to the main do-file) ---
global LAG   "npl_l1 npl_l1_covid npl_l1_stress"
global MAC   "gdpg inf covid stress"
global XNIM  "$LAG nim_l1 size cap loan opex div res lgr_l1 state $MAC"
global XNPL  "$LAG g2_l1 size cap loan opex lgr_l1 state $MAC"
global MNIM  "m_size m_cap m_loan m_opex m_div m_res m_lgr_l1"
global MNPL  "m_size m_cap m_loan m_opex m_lgr_l1"
global MVARS "size cap loan opex div res lgr_l1"

* --- Long-run effects (equation 3.5), same expressions as the main do-file ---
local D "((1-_b[nim:nim_l1])*(1-_b[npl:npl_l1]) - _b[npl:nim]*(_b[nim:npl]+_b[nim:npl_l1]))"
local LR ""
foreach w in opex cap size loan lgr_l1 {
    local LR `LR' LRnim_`w'=(((1-_b[npl:npl_l1])*_b[nim:`w'] + (_b[nim:npl]+_b[nim:npl_l1])*_b[npl:`w'])/`D')
    local LR `LR' LRnpl_`w'=((_b[npl:nim]*_b[nim:`w'] + (1-_b[nim:nim_l1])*_b[npl:`w'])/`D')
}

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

* --- Helper: moduli of the eigenvalues of the dynamic system ---
*     (run right after a reg3 point estimate; must be below 1 for stability)
capture program drop eigencheck
program define eigencheck
    scalar a1 = _b[nim:npl]
    scalar a2 = _b[nim:npl_l1]
    scalar a5 = _b[nim:nim_l1]
    scalar b1 = _b[npl:nim]
    scalar b2 = _b[npl:npl_l1]
    mata: M = luinv((1, -st_numscalar("a1") \ -st_numscalar("b1"), 1))*(st_numscalar("a5"), st_numscalar("a2") \ 0, st_numscalar("b2"))
    display as text "Moduli of the eigenvalues (must be below 1):"
    mata: abs(eigenvalues(M))
end


* =====================================================================
* BLOCK 1. H8a: regime effects at the mean of NPL(t-1)
*   NPL(t-1) is centred inside the interactions only. The model is the same
*   as the main model; only the coefficients on COVID, STRESS and the
*   constant change, and they now measure the regime effects for a bank
*   with the sample-mean NPL(t-1). Same seed, so the bootstrap draws are
*   the same as in the main model.
* =====================================================================
preserve
keep if insample
xtset, clear
quietly summarize npl_l1
local mu = r(mean)
display as result "Mean of NPL(t-1) in the estimation sample = " %6.3f `mu'
gen npl_l1_covid_c  = (npl_l1 - `mu')*covid
gen npl_l1_stress_c = (npl_l1 - `mu')*stress
global LAGC  "npl_l1 npl_l1_covid_c npl_l1_stress_c"
global XNIMC "$LAGC nim_l1 size cap loan opex div res lgr_l1 state $MAC"
global XNPLC "$LAGC g2_l1 size cap loan opex lgr_l1 state $MAC"

display as result "BLOCK 1 - point estimates (COVID and STRESS at the mean of NPL(t-1))"
reg3 (nim npl $XNIMC $MNIM) (npl nim $XNPLC $MNPL), endog(nim npl)
capture drop newid
bootstrap _b, reps($REPS) seed($SEED) cluster(bankid) idcluster(newid) nodots: ///
    reg3 (nim npl $XNIMC $MNIM) (npl nim $XNPLC $MNPL), endog(nim npl)
estimates store b3_centred
display as result "BLOCK 1 - percentile intervals: read the rows nim:covid, nim:stress, npl:covid, npl:stress"
estat bootstrap, percentile
restore


* =====================================================================
* BLOCK 2. Sensitivity of the NPL equation to the exclusion of NIM(t-1)
*   NIM(t-1) may have a direct effect gamma on NPL. For each gamma in
*   [-delta, delta], NPL - gamma*NIM(t-1) is regressed by 2SLS with the
*   same instruments, and the 95% interval of the coefficient on NIM is
*   recorded. The union of these intervals is the 95% interval that is
*   valid if the direct effect lies in [-delta, delta] (union of confidence
*   intervals; Conley, Hansen and Rossi, 2012). delta = 0 reproduces the
*   2SLS interval of column (3) of Table 4.7.
* =====================================================================
preserve
keep if insample
tempname H
postfile `H' double(delta lower upper) using "uci_npl_tmp.dta", replace
foreach d in 0 0.05 0.10 0.25 0.50 1.00 {
    local lo = .
    local hi = -1e10
    forvalues k = 0/40 {
        if `d' == 0 & `k' > 0 continue
        local g = -`d' + 2*`d'*`k'/40
        capture drop ytil
        quietly gen double ytil = npl - `g'*nim_l1
        quietly ivreg2 ytil $XNPL $MNPL (nim = nim_l1 div res m_div m_res), cluster(bankid)
        local l = _b[nim] - invnormal(0.975)*_se[nim]
        local u = _b[nim] + invnormal(0.975)*_se[nim]
        if `l' < `lo' local lo = `l'
        if `u' > `hi' local hi = `u'
    }
    post `H' (`d') (`lo') (`hi')
    display as result "delta = " %5.2f `d' "   union of 95% intervals for NIM -> NPL: [" %7.3f `lo' ", " %7.3f `hi' "]"
}
postclose `H'
use "uci_npl_tmp.dta", clear
display as result "BLOCK 2 - union of confidence intervals"
list, noobs clean
export delimited using "uci_npl_equation.csv", replace
restore
* Benchmark for the size of delta: coefficient on NIM(t-1) when it is
* added to the NPL equation (weakly identified specification)
display as result "BLOCK 2 - benchmark: NIM(t-1) added to the NPL equation (2SLS)"
ivreg2 npl nim_l1 $XNPL $MNPL (nim = div res m_div m_res) if insample, cluster(bankid)


* =====================================================================
* BLOCK 3. Main system without NCB (ticker NVB)
*   The bank means are computed bank by bank, so excluding NCB does not
*   change the means of the other banks.
* =====================================================================
preserve
keep if insample & bank_code != "NVB"
xtset, clear
display as result "BLOCK 3 - point estimates without NCB"
reg3 (nim npl $XNIM $MNIM) (npl nim $XNPL $MNPL), endog(nim npl)
eigencheck
capture drop newid
bootstrap _b, reps($REPS) seed($SEED) cluster(bankid) idcluster(newid) nodots: ///
    reg3 (nim npl $XNIM $MNIM) (npl nim $XNPL $MNPL), endog(nim npl)
estimates store b3_noNCB
display as result "BLOCK 3 - percentile intervals without NCB"
estat bootstrap, percentile
capture drop newid
bootstrap `LR', reps($REPS) seed($SEED) cluster(bankid) idcluster(newid) nodots: ///
    reg3 (nim npl $XNIM $MNIM) (npl nim $XNPL $MNPL), endog(nim npl)
estimates store b3_noNCB_LR
display as result "BLOCK 3 - long-run effects without NCB"
estat bootstrap, percentile
restore


* =====================================================================
* BLOCK 4a. Robustness checks with the bank means recomputed on each sample
* =====================================================================
* (i) 2017-2023
preserve
keep if insample & year <= 2023
xtset, clear
remean
capture drop newid
bootstrap _b, reps($REPS) seed($SEED) cluster(bankid) idcluster(newid) nodots: ///
    reg3 (nim npl $XNIM $MNIM) (npl nim $XNPL $MNPL), endog(nim npl)
estimates store b3_to2023
display as result "BLOCK 4a(i) - 2017-2023, means recomputed"
estat bootstrap, percentile
restore

* (ii) Without the compulsory-transfer bank-years
preserve
keep if insample & transfer == 0
xtset, clear
remean
capture drop newid
bootstrap _b, reps($REPS) seed($SEED) cluster(bankid) idcluster(newid) nodots: ///
    reg3 (nim npl $XNIM $MNIM) (npl nim $XNPL $MNPL), endog(nim npl)
estimates store b3_notransfer
display as result "BLOCK 4a(ii) - without compulsory-transfer bank-years, means recomputed"
estat bootstrap, percentile
restore

* (iii) NPL2 replaces NPL, G2(t-2) excluded from the NIM equation
preserve
capture drop nmiss2      // the dataset may already contain this variable
egen nmiss2 = rowmiss(nim npl2 nim_l1 npl2_l1 g2_l2 size cap loan opex div res lgr_l1 state gdpg inf)
keep if nmiss2 == 0
xtset, clear
remean
capture drop newid
bootstrap _b, reps($REPS) seed($SEED) cluster(bankid) idcluster(newid) nodots: ///
    reg3 (nim npl2 npl2_l1 npl2_l1_covid npl2_l1_stress nim_l1 size cap loan opex div res lgr_l1 state $MAC $MNIM) ///
         (npl2 nim npl2_l1 npl2_l1_covid npl2_l1_stress g2_l2 size cap loan opex lgr_l1 state $MAC $MNPL), ///
         endog(nim npl2)
estimates store b3_npl2
display as result "BLOCK 4a(iii) - NPL2, means recomputed"
estat bootstrap, percentile
restore


* =====================================================================
* BLOCK 4b. Initial conditions (Wooldridge, 2005)
*   NIM0 and NPL0 are the values of NIM and NPL in the year before each
*   bank's first observation in the estimation sample (2016 for most
*   banks; 2018 for Nam A Bank).
* =====================================================================
preserve
bysort bankid: egen int fy = min(cond(insample, year, .))
gen double nim0_t = nim if year == fy - 1
gen double npl0_t = npl if year == fy - 1
bysort bankid: egen double nim0 = max(nim0_t)
bysort bankid: egen double npl0 = max(npl0_t)
keep if insample
xtset, clear
display as result "BLOCK 4b - banks with a missing initial value (should be 0):"
count if missing(nim0, npl0)
display as result "BLOCK 4b - point estimates with initial conditions"
reg3 (nim npl $XNIM $MNIM nim0 npl0) (npl nim $XNPL $MNPL nim0 npl0), endog(nim npl)
eigencheck
capture drop newid
bootstrap _b, reps($REPS) seed($SEED) cluster(bankid) idcluster(newid) nodots: ///
    reg3 (nim npl $XNIM $MNIM nim0 npl0) (npl nim $XNPL $MNPL nim0 npl0), endog(nim npl)
estimates store b3_initial
display as result "BLOCK 4b - percentile intervals with initial conditions"
estat bootstrap, percentile
display as result "BLOCK 4b - joint test of the initial values (bootstrap covariance)"
test [nim]nim0 [nim]npl0 [npl]nim0 [npl]npl0
restore


* =====================================================================
* Summary table (bootstrap standard errors; the percentile intervals used
* in the thesis are in the estat bootstrap output above)
* =====================================================================
capture noisily esttab b3_centred b3_noNCB b3_to2023 b3_notransfer b3_npl2 b3_initial ///
    using "Table_revision_checks_dec2026.rtf", b(3) se(3) star(* 0.10 ** 0.05 *** 0.01) ///
    mtitles("Centred" "No NCB" "2017-2023" "No transfer" "NPL2" "Initial cond.") replace

capture erase "uci_npl_tmp.dta"
log close
