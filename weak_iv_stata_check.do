* =====================================================================
* weak_iv_stata_check.do
* Stata check of the weak-identification statistics in Table 4.6 and
* Table D1. Reads du_lieu_uoc_luong.dta (saved by
* phan_tich_luan_van.do); creates no new variables except a bank tag.
* The same statistics were computed by code/06_weak_iv_checks.py;
* this do-file confirms them in Stata 14.1.
*
* Requires: ivreg2, ranktest (already installed), and
*   ssc install weakiv
*   ssc install avar
* =====================================================================
version 14.1
clear all
set more off
capture log close
log using "log_weak_iv_stata_check.log", replace text
use "du_lieu_uoc_luong.dta", clear
xtset bankid year       // needed by xtreg in block 11c

global SEED 20261128
global LAG  "npl_l1 npl_l1_covid npl_l1_stress"
global MAC  "gdpg inf covid stress"
global XNIM "$LAG nim_l1 size cap loan opex div res lgr_l1 state $MAC"
global XNPL "$LAG g2_l1 size cap loan opex lgr_l1 state $MAC"
global XNIM_OV "$LAG nim_l1 size cap loan opex div res state $MAC"
global MNIM "m_size m_cap m_loan m_opex m_div m_res m_lgr_l1"
global MNPL "m_size m_cap m_loan m_opex m_lgr_l1"

* ============ 11a. Anderson-Rubin confidence sets (Table 4.6, Panel B) =====
* weakiv inverts the AR test over a grid. Read the line "AR" under
* "Confidence set". An unbounded set reaches the ends of the grid.
* Note: a numlist may not have 20,001 elements, so the grid has at most
* 1,001 points (step 0.005), and ivreg2 is re-run before every weakiv call,
* because weakiv needs the ivreg2 results to be the last estimates.
global G95 "gridmin(-2.5) gridmax(2.5) gridpoints(1001)"
* Column (1): NIM equation, G2(t-1)
quietly ivreg2 nim $XNIM $MNIM (npl = g2_l1) if insample, cluster(bankid)
capture noisily weakiv, level(95) $G95
quietly ivreg2 nim $XNIM $MNIM (npl = g2_l1) if insample, cluster(bankid)
capture noisily weakiv, level(90) gridmin(-0.5) gridmax(3) gridpoints(701)
* Column (2): over-identified NIM equation
quietly ivreg2 nim $XNIM_OV $MNIM (npl = g2_l1 lgr_l1) if insample, cluster(bankid)
capture noisily weakiv, level(95) $G95
* Column (3): NPL equation
quietly ivreg2 npl $XNPL $MNPL (nim = nim_l1 div res m_div m_res) if insample, cluster(bankid)
capture noisily weakiv, level(95) $G95
* Column (4): NPL equation with NIM(t-1)
quietly ivreg2 npl nim_l1 $XNPL $MNPL (nim = div res m_div m_res) if insample, cluster(bankid)
capture noisily weakiv, level(95) $G95

* ============ 11b. NIM equation without NCB (Table 4.6, Panel C) ==========
* NCB has the ticker NVB. Already confirmed on 09/12 (KP F 13.74 and 6.92,
* AR F(1,25) = 3.23 and F(2,25) = 1.96); only the AR sets remain.
quietly ivreg2 nim $XNIM $MNIM (npl = g2_l1) if insample & bank_code != "NVB", cluster(bankid)
capture noisily weakiv, level(95) $G95
quietly ivreg2 nim $XNIM_OV $MNIM (npl = g2_l1 lgr_l1) if insample & bank_code != "NVB", cluster(bankid)
capture noisily weakiv, level(95) $G95

* ============ 11c. Leave-one-bank-out: FE and CRE (Table D1) ==============
* Full-sample coefficients: FE -0.0637 (0.0171), CRE -0.0507 (0.0153).
tempname H
postfile `H' str3 bank double(b_fe b_cre) using "loo_fe_cre.dta", replace
levelsof bank_code if insample, local(banks)
foreach b of local banks {
    quietly xtreg nim npl $XNIM if insample & bank_code != "`b'", fe vce(cluster bankid)
    local bfe = _b[npl]
    quietly xtreg nim npl $XNIM $MNIM if insample & bank_code != "`b'", re vce(cluster bankid)
    local bcre = _b[npl]
    post `H' ("`b'") (`bfe') (`bcre')
}
postclose `H'
preserve
use "loo_fe_cre.dta", clear
format b_fe b_cre %8.4f
list, sep(0)
restore
* Without NCB, with clustered t-statistics
xtreg nim npl $XNIM if insample & bank_code != "NVB", fe vce(cluster bankid)
xtreg nim npl $XNIM $MNIM if insample & bank_code != "NVB", re vce(cluster bankid)

log close
