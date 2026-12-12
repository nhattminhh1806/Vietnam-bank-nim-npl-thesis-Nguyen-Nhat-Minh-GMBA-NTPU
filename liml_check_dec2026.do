* =====================================================================
* liml_check_dec2026.do
* (A) NPL equation estimated alone by 2SLS and LIML, next to 3SLS
*     (row (6) of Table 4.8 and Table D4)
* (B) First stage of the NIM equation with and without NCB (section 4.3.3)
* Run: cd "~/Desktop/Thesis/Data"   then   do liml_check_dec2026.do
* Requires: ivreg2, ranktest (already installed)
* =====================================================================
capture log close
log using "log_liml_check_dec2026.log", replace text
use du_lieu_uoc_luong.dta, clear
xtset bankid year

global LAG  "npl_l1 npl_l1_covid npl_l1_stress"
global MAC  "gdpg inf covid stress"
global XNIM "$LAG nim_l1 size cap loan opex div res lgr_l1 state $MAC"
global XNPL "$LAG g2_l1 size cap loan opex lgr_l1 state $MAC"
global MNIM "m_size m_cap m_loan m_opex m_div m_res m_lgr_l1"
global MNPL "m_size m_cap m_loan m_opex m_lgr_l1"
global ZNPL "nim_l1 div res m_div m_res"

* ---------------------------------------------------------------------
* (A1) NPL equation by 2SLS (standard errors clustered by bank)
*      Expected: coefficient on nim = -0.040 (row (5) of Table 4.8)
* ---------------------------------------------------------------------
ivreg2 npl $XNPL $MNPL (nim = $ZNPL) if insample, cluster(bankid)
estimates store npl_2sls

* (A2) NPL equation by LIML. Read the row "nim" and the line "LIML kappa"
ivreg2 npl $XNPL $MNPL (nim = $ZNPL) if insample, cluster(bankid) liml
estimates store npl_liml

* (A3) The system by 3SLS and by 2SLS (coefficients only; reg3 standard
*      errors are not clustered). Expected: the coefficient on nim in the
*      NPL equation is identical in the two commands
reg3 (nim npl $XNIM $MNIM) (npl nim $XNPL $MNPL) if insample, endog(nim npl)
reg3 (nim npl $XNIM $MNIM) (npl nim $XNPL $MNPL) if insample, endog(nim npl) 2sls

* ---------------------------------------------------------------------
* (B) First stage of the NIM equation: read the coefficient and standard
*     error of g2_l1 in the table "First-stage regression of npl"
*     Expected: full sample 0.407 (SE 0.221), F 3.41;
*     without NCB 0.125 (SE 0.034), F 13.74
* ---------------------------------------------------------------------
ivreg2 nim $XNIM $MNIM (npl = g2_l1) if insample, cluster(bankid) first
ivreg2 nim $XNIM $MNIM (npl = g2_l1) if insample & bank_code != "NVB", cluster(bankid) first

esttab npl_2sls npl_liml, keep(nim) b(3) se(3) star(* 0.10 ** 0.05 *** 0.01) ///
    mtitles("2SLS" "LIML") stats(N, labels("Observations"))
log close
