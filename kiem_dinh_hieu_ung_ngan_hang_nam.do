* =====================================================================
* Tests for bank effects and year effects, considered separately
*
* Reads the estimation dataset saved by phan_tich_luan_van.do (block 4),
* so the variables, the winsorising and the estimation sample are exactly
* those of the main model. Run phan_tich_luan_van.do first if that file is
* older than the main do-file. This do-file creates only dummies and means.
*
* Blocks
*   10a. Presence of bank effects     : bank dummies in each equation (LSDV-2SLS)
*   10b. Bank effects vs regressors AND instruments: Mundlak means of the
*        excluded instruments added to each equation (CRE-2SLS)
*   10c. Year effects, separately     : year dummies on top of GDPG, INF,
*        COVID and STRESS
*   10d. The same questions for the system (3SLS, cluster bootstrap):
*        pooled 3SLS without bank means; 3SLS with the means of the
*        instruments added; 3SLS with year effects
*
* Requires: ivreg2, ranktest (already installed for the main do-file)
* Running time: about 10 minutes with 999 replications
* =====================================================================

clear all
set more off
cd "~/Desktop/Thesis/Data"
capture log close _all
log using "log_hieu_ung_ngan_hang_nam.log", replace text
display "Stata version: " c(stata_version)
global REPS 999            // 99 for a quick test
global SEED 20261128

use "du_lieu_uoc_luong.dta", clear

* --- Variable lists: identical to phan_tich_luan_van.do ---
global LAG  "npl_l1 npl_l1_covid npl_l1_stress"
global MAC  "gdpg inf covid stress"
global XNIM "$LAG nim_l1 size cap loan opex div res lgr_l1 state $MAC"
global XNPL "$LAG g2_l1 size cap loan opex lgr_l1 state $MAC"
global MNIM "m_size m_cap m_loan m_opex m_div m_res m_lgr_l1"
global MNPL "m_size m_cap m_loan m_opex m_lgr_l1"
global XNIM_NS "$LAG nim_l1 size cap loan opex div res lgr_l1 $MAC"   // without STATE
global XNPL_NS "$LAG g2_l1 size cap loan opex lgr_l1 $MAC"

* --- New variables ---
* Bank means of the excluded instruments, over the estimation sample (as the other means)
foreach v in g2_l1 nim_l1 {
    capture drop m_`v'
    bysort bankid: egen m_`v' = mean(cond(insample, `v', .))
}
* Bank dummies (bd1 = first bank, used as the base)
capture drop bd*
quietly tabulate bankid, generate(bd)
* Year dummies. With nine estimation years (2017-2025), GDPG, INF, COVID and
* STRESS use four of the eight degrees of freedom of the year effects, so only
* four year dummies can be added. Any four that complete the set give the same
* model and the same test; one dummy per sub-period is used:
foreach y in 2019 2021 2023 2025 {
    capture drop yd`y'
    gen byte yd`y' = (year == `y')
}
global YD "yd2019 yd2021 yd2023 yd2025"
xtset bankid year


* ============ 10a. Presence of bank effects: bank dummies (LSDV-2SLS) ============
* H0: all 26 bank dummies are zero (no bank-specific intercepts).
* Heteroskedasticity-robust Wald test. A cluster-robust test is not used: with
* 26 restrictions and 27 clusters the clustered covariance matrix has rank 26 at
* most and the statistic is unreliable. STATE is absorbed by the dummies.
* NIM equation
ivreg2 nim $XNIM_NS bd2-bd27 (npl = g2_l1) if insample, robust
testparm bd2-bd27
* NPL equation (the bank means of DIV and RES are absorbed by the dummies)
ivreg2 npl $XNPL_NS bd2-bd27 (nim = nim_l1 div res) if insample, robust
testparm bd2-bd27


* ============ 10b. Bank effects vs regressors and instruments (CRE-2SLS) ============
* The main model adds the bank means of the regressors. If the bank effects are
* also correlated with the excluded instruments, the means of the instruments
* belong in the equation as well; a significant mean means that the
* between-bank variation of that instrument is not a valid instrument.
* NIM equation: mean of G2(t-1) added
ivreg2 nim $XNIM $MNIM m_g2_l1 (npl = g2_l1) if insample, cluster(bankid) first
test m_g2_l1                                   // instrument mean
test $MNIM                                     // regressor means
test $MNIM m_g2_l1                             // all means
* NPL equation: means of DIV and RES (used as instruments in the main model) and
* of G2(t-1) added; the instruments are now the within-bank variation only
ivreg2 npl $XNPL $MNPL m_div m_res m_g2_l1 (nim = nim_l1 div res) if insample, cluster(bankid) first
test m_div m_res                               // instrument means
test m_g2_l1
test $MNPL m_div m_res m_g2_l1                 // all means
* Same, with the mean of NIM(t-1) as well (every instrument has its mean)
ivreg2 npl $XNPL $MNPL m_div m_res m_g2_l1 m_nim_l1 (nim = nim_l1 div res) if insample, cluster(bankid) first
test m_div m_res m_nim_l1


* ============ 10c. Year effects, separately from bank effects ============
* H0: GDPG, INF, COVID and STRESS capture all the variation common to the banks
* in a year (the four remaining year dummies are zero).
ivreg2 nim $XNIM $MNIM $YD (npl = g2_l1) if insample, cluster(bankid)
test $YD
ivreg2 npl $XNPL $MNPL $YD (nim = nim_l1 div res m_div m_res) if insample, cluster(bankid)
test $YD


* ============ 10d. The system: 3SLS with cluster bootstrap ============
preserve
keep if insample
xtset, clear              // as in the main do-file, before idcluster()

* (1) Pooled 3SLS: no bank means. Consistent only if the bank effects are
*     uncorrelated with the regressors and the instruments.
capture drop newid
bootstrap _b, reps($REPS) seed($SEED) cluster(bankid) idcluster(newid) nodots: ///
    reg3 (nim npl $XNIM) (npl nim $XNPL), endog(nim npl)
estimates store b3_pooled
estat bootstrap, percentile

* (2) Main model with the means of the instruments added to both equations
capture drop newid
bootstrap _b, reps($REPS) seed($SEED) cluster(bankid) idcluster(newid) nodots: ///
    reg3 (nim npl $XNIM $MNIM m_g2_l1) (npl nim $XNPL $MNPL m_div m_res m_g2_l1), endog(nim npl)
estimates store b3_fullmeans
estat bootstrap, percentile
test [nim]m_g2_l1 [npl]m_div [npl]m_res [npl]m_g2_l1

* (3) Main model with year effects (two-way). The coefficients on GDPG, INF,
*     COVID and STRESS are not interpretable in this specification.
capture drop newid
bootstrap _b, reps($REPS) seed($SEED) cluster(bankid) idcluster(newid) nodots: ///
    reg3 (nim npl $XNIM $MNIM $YD) (npl nim $XNPL $MNPL $YD), endog(nim npl)
estimates store b3_year
estat bootstrap, percentile
test [nim]yd2019 [nim]yd2021 [nim]yd2023 [nim]yd2025 ///
     [npl]yd2019 [npl]yd2021 [npl]yd2023 [npl]yd2025
restore

log close
