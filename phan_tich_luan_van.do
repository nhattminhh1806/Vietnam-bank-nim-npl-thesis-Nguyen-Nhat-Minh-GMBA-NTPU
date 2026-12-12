* =====================================================================
* phan_tich_luan_van.do
* Determinants of NIM and NPL in Vietnamese Listed Commercial Banks
* Nguyen Nhat Minh, MBA in Finance, National Taipei University
*
* Main analysis do-file.
*
* Structure
*   Main model    : 3SLS with bank means (Mundlak / correlated random effects)
*   Robustness A  : 3SLS with bank dummies (LSDV)
*   Robustness B  : first differences + 2SLS, instruments dated t-2 (Anderson-Hsiao)
*   Identification: persistence of group 2 loans; over-identified NIM equation
*                   (LGR(t-1) excluded, Hansen J); recursive system; NIM(t-1) in
*                   the NPL equation; G2(t-2) as excluded variable for NPL2
*   Inference     : cluster bootstrap by bank for 3SLS; ivreg2 with clustering
*                   (Kleibergen-Paap F, Hansen J, C test); wild cluster
*                   bootstrap p-values are computed in Python (05_wild_bootstrap.py)
*
* How to run: type in the Stata Command window   do phan_tich_luan_van.do
* For a quick test, set REPS to 99 below; the results use 999.
*
* User-written commands (install once):
*   ssc install winsor2
*   ssc install estout
*   ssc install xttest3
*   net sj 3-2
*   net install st0039       (xtserial)
*   ssc install ivreg2
*   ssc install ranktest     (required by ivreg2)
*   ssc install boottest     (does not run in Stata 14.1; kept inside capture)
* =====================================================================

* ============ 0. Set-up ============
clear all
set more off
cd "~/Desktop/Thesis/Data"
capture log close _all
log using "log_chuong3_du_lieu.log", replace text
display "Stata version: " c(stata_version)
global REPS 999            // bootstrap replications; 99 for a quick test
global SEED 20261128


* ============ 1. Data ============
* 1a. GDP deflator of Vietnam (World Bank WDI, NY.GDP.DEFL.ZS,
*     retrieved 28/11/2026, last updated 11/11/2026; GDPG and INF were retrieved on 13/07/2026)
clear
input year gdp_deflator
2014 142.879056681767
2015 140.426520946263
2016 142.981631947039
2017 149.219806374716
2018 154.631482454076
2019 158.37855419817
2020 160.702724872318
2021 165.332197431479
2022 172.677631028562
2023 176.416072940636
2024 183.840635215709
2025 189.965765705405
end
save "deflator_wdi.dta", replace

* 1b. Bank data
import excel "du_lieu_luan_van.xlsx", sheet("Data") firstrow clear
merge m:1 year using "deflator_wdi.dta", nogenerate keep(master match)
encode bank_code, gen(bankid)
xtset bankid year
xtdescribe                  // should show 27 banks, 2014-2025


* ============ 2. Items computed from the raw financial statements ============
gen total_operating_income = profit_before_provision + operating_expense
gen non_interest_income    = total_operating_income - (interest_income - interest_expense)
gen avg_ta                 = (total_assets + L.total_assets)/2


* ============ 3. Model variables ============
* UNITS: all ratios are in PER CENT. SIZE is a logarithm and is not multiplied.
gen nim    = 100*(interest_income - interest_expense)/avg_ta
gen npl    = 100*(grp3 + grp4 + grp5)/gross_loans
gen npl2   = 100*(grp2 + grp3 + grp4 + grp5)/gross_loans
gen g2     = 100*grp2/gross_loans
* REAL SIZE: total assets at 2016 prices (deflator 2016 = 100)
gen size     = ln(total_assets/(gdp_deflator/142.981631947039))
gen size_nom = ln(total_assets)          // nominal SIZE: robustness check
gen cap    = 100*total_equity/total_assets
gen loan   = 100*gross_loans/total_assets
gen opex   = 100*operating_expense/avg_ta
gen div    = 100*non_interest_income/avg_ta
gen res    = 100*(cash + sbv_balances)/total_assets
gen lgr    = 100*(gross_loans - L.gross_loans)/L.gross_loans

* --- Lagged variables: must be created BEFORE the keep command ---
gen lgr_l1  = L.lgr
gen npl_l1  = L.npl
gen nim_l1  = L.nim
gen g2_l1   = L.g2
gen g2_l2   = L2.g2          // G2(t-2): excluded variable in the NPL2 check
gen npl2_l1 = L.npl2         // NPL2(t-1): lagged dependent variable in the NPL2 check

gen covid  = inrange(year,2020,2021)
gen stress = inrange(year,2022,2023)
* FORB = 1 if restructured loans could keep their classification at the end of the year
gen forb    = inlist(year,2020,2021,2023,2024)
gen forb_l1 = L.forb

gen transfer = (inlist(bank_code,"VCB","MBB") & year>=2024) | ///
               (inlist(bank_code,"HDB","VPB") & year==2025)

* ============ 3b. Figures for Chapter One - RAW data, before winsorising ============
gen nii_amt  = interest_income - interest_expense
gen npl_amt  = grp3 + grp4 + grp5
gen npl_up   = npl_amt > L.npl_amt if year==2025
preserve
keep if inlist(year,2024,2025)
collapse (sum) nii_amt avg_ta npl_amt gross_loans grp5 npl_up, by(year)
gen nim_agg = 100*nii_amt/avg_ta
gen npl_agg = 100*npl_amt/gross_loans
format nim_agg npl_agg %6.3f
list year nim_agg npl_agg gross_loans npl_amt grp5 npl_up, noobs
display "Growth of gross loans 2025 (%):        " 100*(gross_loans[2]/gross_loans[1]-1)
display "Growth of group 3-5 loans 2025 (%):    " 100*(npl_amt[2]/npl_amt[1]-1)
display "Growth of group 5 loans 2025 (%):      " 100*(grp5[2]/grp5[1]-1)
display "Banks with a higher NPL stock (2025):  " npl_up[2]
restore

keep if year >= 2016
xtdescribe


* ============ 4. Cleaning ============
* Keep the RAW values for the robustness check without winsorisation
global WVARS "nim npl npl2 nim_l1 npl_l1 g2_l1 g2_l2 npl2_l1 size size_nom cap loan opex div res lgr_l1"
foreach v of global WVARS {
    gen `v'_raw = `v'
}

* ---- 4c (a). How many observations winsorising changes, and of which banks ----
foreach v in nim npl npl2 nim_l1 npl_l1 g2_l1 size cap loan opex div res lgr_l1 {
    quietly summarize `v', detail
    local lo = r(p1)
    local hi = r(p99)
    quietly count if `v' < `lo' & !missing(`v')
    local nlo = r(N)
    quietly count if `v' > `hi' & !missing(`v')
    display "`v': " `nlo' " observations below p1, " r(N) " observations above p99"
    list bank_code year `v' if (`v' < `lo' | `v' > `hi') & !missing(`v'), noobs clean
}

winsor2 $WVARS, replace cuts(1 99)

* Logit of NPL (log-odds); the lag is also in logits so that the units agree
gen npl_logit    = ln((npl/100)/(1-npl/100))
gen npl_logit_l1 = ln((npl_l1/100)/(1-npl_l1/100))

* Interaction terms: created AFTER winsorising
gen npl_l1_covid   = npl_l1*covid
gen npl_l1_stress  = npl_l1*stress
gen npl_l1_forb    = npl_l1*forb_l1
gen npl2_l1_covid  = npl2_l1*covid
gen npl2_l1_stress = npl2_l1*stress
gen nlg_l1_covid   = npl_logit_l1*covid
gen nlg_l1_stress  = npl_logit_l1*stress

* --- Estimation sample of the MAIN MODEL ---
egen nmiss = rowmiss(nim npl nim_l1 npl_l1 g2_l1 size cap loan opex div res lgr_l1 state gdpg inf)
gen byte insample = (nmiss == 0)

* --- Bank means (Mundlak), computed over the ESTIMATION SAMPLE ---
foreach v in size cap loan opex div res lgr_l1 {
    bysort bankid: egen m_`v' = mean(cond(insample, `v', .))
}
xtset bankid year
* Save the estimation dataset (winsorised, with the bank means) for the wild
* cluster bootstrap in Python (05_wild_bootstrap.py), because boottest does not
* run in Stata 14.1. The Python script only READS this file and creates no variables.
save "du_lieu_uoc_luong.dta", replace

* --- Variable lists ---
global LAG  "npl_l1 npl_l1_covid npl_l1_stress"
global MAC  "gdpg inf covid stress"
global XNIM "$LAG nim_l1 size cap loan opex div res lgr_l1 state $MAC"
global XNPL "$LAG g2_l1 size cap loan opex lgr_l1 state $MAC"
* Mundlak means: the means of DIV and RES do NOT enter the NPL equation
global MNIM "m_size m_cap m_loan m_opex m_div m_res m_lgr_l1"
global MNPL "m_size m_cap m_loan m_opex m_lgr_l1"
global MALL "m_size m_cap m_loan m_opex m_div m_res m_lgr_l1"
* Variants
global XNIM_NS "$LAG nim_l1 size cap loan opex div res lgr_l1 $MAC"        // without STATE
global XNPL_NS "$LAG g2_l1 size cap loan opex lgr_l1 $MAC"
global XNIM_OV "$LAG nim_l1 size cap loan opex div res state $MAC"         // LGR(t-1) excluded from the NIM equation
* (m_lgr_l1 stays in the NIM equation, so the NIM equation is identified by the
*  within-bank variation of LGR(t-1) together with G2(t-1))
global V7NIM "$LAG size cap loan opex div res $MAC"
global V7NPL "$LAG size cap loan opex lgr_l1 state $MAC"


* ============ 4b. Figures for Chapter Three (section 3.1) ============
xtdescribe
tabulate year
tabulate state
misstable summarize nim npl npl2 nim_l1 npl_l1 g2_l1 size cap loan opex div res lgr_l1
tabulate year insample
count if insample
egen tagbank = tag(bankid) if insample
count if tagbank == 1
egen nmiss_v7 = rowmiss(nim npl npl_l1 size cap loan opex div res lgr_l1 state gdpg inf)
gen byte insample_v7 = (nmiss_v7 == 0)
count if insample_v7

* ---- 4c (b). Persistence of group 2 loans: correlation of G2(t) and G2(t-1) ----
* Raw values for both variables, so that they are treated alike (section 3.2)
pwcorr g2 g2_l1_raw if insample, sig obs
pwcorr g2 g2_l1_raw, sig obs

log close


* ============ 5. Descriptive statistics (Chapter Four, sections 4.1-4.2) ============
capture log close _all
log using "log_chuong4_ket_qua.log", replace text

estpost summarize nim npl npl2 nim_l1 npl_l1 g2_l1 size cap loan opex div res lgr_l1 state gdpg inf
esttab using "Bang4_1_mo_ta.rtf", cells("count mean(fmt(3)) sd(fmt(3)) min(fmt(3)) max(fmt(3))") replace
summarize nim npl npl2 nim_l1 npl_l1 g2_l1 size cap loan opex div res lgr_l1 state gdpg inf if insample
tabstat nim npl npl2, by(year)  statistics(mean sd min max n) format(%7.3f)
tabstat nim npl npl2, by(state) statistics(mean sd min max n) format(%7.3f)

* 5c. Correlations and VIFs (thresholds |r| > 0.8 and VIF > 10)
pwcorr nim npl nim_l1 npl_l1 g2_l1 size cap loan opex div res lgr_l1 if insample, sig star(.05)
* The variables that vary only over time
pwcorr gdpg inf covid stress if insample, sig
quietly reg nim npl $XNIM if insample
estat vif
quietly reg npl nim $XNPL if insample
estat vif
quietly reg nim gdpg inf covid stress if insample
estat vif


* ============ 6. Single-equation estimates (sections 4.3.1-4.3.2) ============
* --- NIM equation ---
reg nim npl $XNIM if insample, vce(cluster bankid)
estimates store ols_nim
xtreg nim npl $XNIM if insample, fe vce(cluster bankid)
estimates store fe_nim
xtreg nim npl $XNIM if insample, re vce(cluster bankid)
estimates store re_nim
quietly xtreg nim npl $XNIM if insample, re
xttest0                                     // Breusch-Pagan LM
quietly xtreg nim npl $XNIM if insample, fe
xttest3                                     // Modified Wald
xtserial nim npl npl_l1 nim_l1 size cap loan opex div res lgr_l1 if insample
* The joint test of the bank means (CRE, clustered) replaces the Hausman test
xtreg nim npl $XNIM $MNIM if insample, re vce(cluster bankid)
estimates store cre_nim
test $MNIM

* --- NPL equation ---
reg npl nim $XNPL if insample, vce(cluster bankid)
estimates store ols_npl
xtreg npl nim $XNPL if insample, fe vce(cluster bankid)
estimates store fe_npl
xtreg npl nim $XNPL if insample, re vce(cluster bankid)
estimates store re_npl
quietly xtreg npl nim $XNPL if insample, re
xttest0
quietly xtreg npl nim $XNPL if insample, fe
xttest3
xtserial npl nim npl_l1 g2_l1 size cap loan opex lgr_l1 if insample
xtreg npl nim $XNPL $MNPL if insample, re vce(cluster bankid)
estimates store cre_npl
test $MNPL


* ============ 7. Endogeneity and instrument strength - ivreg2, clustered (4.3.3) ====
* In the ivreg2 output:
*   "Kleibergen-Paap rk Wald F statistic"  -> strength of the excluded variables (vs 10)
*   "Hansen J statistic"                    -> over-identifying restrictions
*   "endogeneity test of endogenous regressors" (from endog()) -> C test
*   "Anderson-Rubin Wald test" (with first) -> test robust to weak instruments

* --- 7a. Comparison: static specification first proposed ---
ivregress 2sls nim (npl = lgr_l1 state) $V7NIM
estat firststage
estat overid
ivregress 2sls npl (nim = div res) $V7NPL
estat firststage

* Note: the boottest version on SSC is compiled for Stata 19 and does NOT run in
* Stata 14.1. The boottest lines are kept inside capture so that the do-file
* continues; the wild bootstrap p-values come from 05_wild_bootstrap.py.
* --- 7b. NIM equation, main model (CRE): excluded variable G2(t-1), exactly identified ---
ivreg2 nim $XNIM $MNIM (npl = g2_l1) if insample, cluster(bankid) first endog(npl)
capture noisily boottest npl, reps(9999) seed($SEED)

* --- 7c. Over-identified NIM equation: G2(t-1) and LGR(t-1) -> Hansen J ---
ivreg2 nim $XNIM_OV $MNIM (npl = g2_l1 lgr_l1) if insample, cluster(bankid) first endog(npl)
capture noisily boottest npl, reps(9999) seed($SEED)

* --- 7d. NPL equation, main model: NIM(t-1), DIV, RES, m_div, m_res ---
ivreg2 npl $XNPL $MNPL (nim = nim_l1 div res m_div m_res) if insample, cluster(bankid) first endog(nim)
capture noisily boottest nim, reps(9999) seed($SEED)

* --- 7e. NPL equation with NIM(t-1) (Rajan, 1994): only DIV, RES, m_div, m_res ---
ivreg2 npl nim_l1 $XNPL $MNPL (nim = div res m_div m_res) if insample, cluster(bankid) first endog(nim)
capture noisily boottest nim, reps(9999) seed($SEED)


* ============ 8. MAIN MODEL: 3SLS + Mundlak, cluster bootstrap (4.3.4-4.3.5) ====
* Expressions for the long-run effects (section 3.2, equation 3.5)
local D "((1-_b[nim:nim_l1])*(1-_b[npl:npl_l1]) - _b[npl:nim]*(_b[nim:npl]+_b[nim:npl_l1]))"
local LR ""
foreach w in opex cap size loan lgr_l1 {
    local LR `LR' LRnim_`w'=(((1-_b[npl:npl_l1])*_b[nim:`w'] + (_b[nim:npl]+_b[nim:npl_l1])*_b[npl:`w'])/`D')
    local LR `LR' LRnpl_`w'=((_b[npl:nim]*_b[nim:`w'] + (1-_b[nim:nim_l1])*_b[npl:`w'])/`D')
}

preserve
keep if insample
* The panel declaration is removed before the cluster bootstrap; otherwise idcluster
* creates repeated years within a bank and Stata stops with r(451).
* reg3 does not use the panel declaration, so removing it has no other effect.
xtset, clear
capture drop newid

* 8a. Point estimates (no bootstrap) and dynamic stability
reg3 (nim npl $XNIM $MNIM) (npl nim $XNPL $MNPL), endog(nim npl)
scalar a1 = _b[nim:npl]
scalar a2 = _b[nim:npl_l1]
scalar a5 = _b[nim:nim_l1]
scalar b1 = _b[npl:nim]
scalar b2 = _b[npl:npl_l1]
mata:
    A0 = (1, -st_numscalar("a1") \ -st_numscalar("b1"), 1)
    A1 = (st_numscalar("a5"), st_numscalar("a2") \ 0, st_numscalar("b2"))
    M  = luinv(A0)*A1
    printf("Moduli of the eigenvalues (must be below 1 for a stable system):\n")
    abs(eigenvalues(M))
end

* 8b. Main model with cluster bootstrap standard errors
bootstrap _b, reps($REPS) seed($SEED) cluster(bankid) idcluster(newid) nodots: ///
    reg3 (nim npl $XNIM $MNIM) (npl nim $XNPL $MNPL), endog(nim npl)
estimates store b3_main
estat bootstrap, percentile
* Joint test of the bank means
test [nim]m_size [nim]m_cap [nim]m_loan [nim]m_opex [nim]m_div [nim]m_res [nim]m_lgr_l1 ///
     [npl]m_size [npl]m_cap [npl]m_loan [npl]m_opex [npl]m_lgr_l1
* H8b: effect of NPL(t-1) on NIM in each regime
lincom [nim]npl_l1 + [nim]npl_l1_covid
lincom [nim]npl_l1 + [nim]npl_l1_stress

* 8c. Long-run effects (solving the system jointly) with bootstrap intervals
capture drop newid
bootstrap `LR', reps($REPS) seed($SEED) cluster(bankid) idcluster(newid) nodots: ///
    reg3 (nim npl $XNIM $MNIM) (npl nim $XNPL $MNPL), endog(nim npl)
estimates store b3_LR
estat bootstrap, percentile

* 8d. Over-identified specification: LGR(t-1) excluded from the NIM equation
capture drop newid
bootstrap _b, reps($REPS) seed($SEED) cluster(bankid) idcluster(newid) nodots: ///
    reg3 (nim npl $XNIM_OV $MNIM) (npl nim $XNPL $MNPL), endog(nim npl)
estimates store b3_overid
estat bootstrap, percentile

* 8e. Recursive specification: contemporaneous NPL removed from the NIM equation
capture drop newid
bootstrap _b, reps($REPS) seed($SEED) cluster(bankid) idcluster(newid) nodots: ///
    reg3 (nim $XNIM $MNIM) (npl nim $XNPL $MNPL), endog(nim)
estimates store b3_recursive
estat bootstrap, percentile

* 8f. NIM(t-1) in the NPL equation (Rajan, 1994)
capture drop newid
bootstrap _b, reps($REPS) seed($SEED) cluster(bankid) idcluster(newid) nodots: ///
    reg3 (nim npl $XNIM $MNIM) (npl nim nim_l1 $XNPL $MNPL), endog(nim npl)
estimates store b3_rajan
estat bootstrap, percentile

* 8g. The same system estimated by 2SLS equation by equation and by SUR (RQ3)
capture drop newid
bootstrap _b, reps($REPS) seed($SEED) cluster(bankid) idcluster(newid) nodots: ///
    reg3 (nim npl $XNIM $MNIM) (npl nim $XNPL $MNPL), endog(nim npl) 2sls
estimates store b2_main
estat bootstrap, percentile
capture drop newid
bootstrap _b, reps($REPS) seed($SEED) cluster(bankid) idcluster(newid) nodots: ///
    reg3 (nim npl $XNIM $MNIM) (npl nim $XNPL $MNPL), sure
estimates store bsur_main
estat bootstrap, percentile


* ============ 9. Robustness checks (section 4.3.6) ============
* --- Robustness A: 3SLS with bank dummies (LSDV). STATE drops out; H7 cannot be tested.
*     The dummies are rebuilt in every bootstrap replication from newid.
capture program drop lsdv3
program define lsdv3, eclass
    capture drop _bd*
    quietly tabulate newid, generate(_bd)
    drop _bd1
    reg3 (nim npl $XNIM_NS _bd*) (npl nim $XNPL_NS _bd*), endog(nim npl)
end
capture drop newid
gen newid = bankid
lsdv3                                      // point estimates
drop newid
bootstrap _b[nim:npl] _b[nim:npl_l1] _b[nim:npl_l1_covid] _b[nim:nim_l1] _b[nim:size] _b[nim:cap] _b[nim:opex] ///
          _b[npl:nim] _b[npl:npl_l1] _b[npl:g2_l1] _b[npl:size] _b[npl:cap] _b[npl:opex] _b[npl:lgr_l1] `LR', ///
    reps($REPS) seed($SEED) cluster(bankid) idcluster(newid) nodots: lsdv3
estimates store b3_lsdv
estat bootstrap, percentile
restore

* --- Robustness B: Anderson-Hsiao - first differences, 2SLS, instruments dated t-2 ---
* L.npl_l1 = NPL(t-2), L.nim_l1 = NIM(t-2), L.g2_l1 = G2(t-2)
gen ah_npl2_covid  = L.npl_l1*covid
gen ah_npl2_stress = L.npl_l1*stress
* NIM equation
ivreg2 D.nim (D.npl D.npl_l1 D.npl_l1_covid D.npl_l1_stress D.nim_l1 = ///
       L.npl_l1 L.nim_l1 L.g2_l1 ah_npl2_covid ah_npl2_stress) ///
       D.size D.cap D.loan D.opex D.div D.res D.lgr_l1 D.gdpg D.inf D.covid D.stress, ///
       cluster(bankid) first
estimates store ah_nim
* NPL equation
ivreg2 D.npl (D.nim D.npl_l1 D.npl_l1_covid D.npl_l1_stress = ///
       L.nim_l1 L.npl_l1 ah_npl2_covid ah_npl2_stress D.div D.res) ///
       D.g2_l1 D.size D.cap D.loan D.opex D.lgr_l1 D.gdpg D.inf D.covid D.stress, ///
       cluster(bankid) first
estimates store ah_npl
xtset, clear          // as above, before the bootstrap commands below

* --- Other robustness checks: 3SLS + Mundlak + cluster bootstrap ---
* 9a. NPL2 replaces NPL throughout; G2(t-2) is excluded from the NIM equation
egen nmiss2 = rowmiss(nim npl2 nim_l1 npl2_l1 g2_l2 size cap loan opex div res lgr_l1 state gdpg inf)
capture drop newid
bootstrap _b, reps($REPS) seed($SEED) cluster(bankid) idcluster(newid) nodots: ///
    reg3 (nim npl2 npl2_l1 npl2_l1_covid npl2_l1_stress nim_l1 size cap loan opex div res lgr_l1 state $MAC $MNIM) ///
         (npl2 nim npl2_l1 npl2_l1_covid npl2_l1_stress g2_l2 size cap loan opex lgr_l1 state $MAC $MNPL) ///
         if nmiss2==0, endog(nim npl2)
estimates store b3_npl2
estat bootstrap, percentile

* 9b. Without the three state-controlled banks (STATE drops out)
capture drop newid
bootstrap _b, reps($REPS) seed($SEED) cluster(bankid) idcluster(newid) nodots: ///
    reg3 (nim npl $XNIM_NS $MNIM) (npl nim $XNPL_NS $MNPL) if insample & state==0, endog(nim npl)
estimates store b3_private
estat bootstrap, percentile

* 9c. Logit of NPL (both the contemporaneous and the lagged ratio in log-odds)
capture drop newid
bootstrap _b, reps($REPS) seed($SEED) cluster(bankid) idcluster(newid) nodots: ///
    reg3 (nim npl_logit npl_logit_l1 nlg_l1_covid nlg_l1_stress nim_l1 size cap loan opex div res lgr_l1 state $MAC $MNIM) ///
         (npl_logit nim npl_logit_l1 nlg_l1_covid nlg_l1_stress g2_l1 size cap loan opex lgr_l1 state $MAC $MNPL) ///
         if insample, endog(nim npl_logit)
estimates store b3_logit
estat bootstrap, percentile
* Conversion factor to percentage points: 100*p(1-p) at the mean NPL ratio
quietly summarize npl if insample
display "Conversion factor 100*p(1-p) = " 100*(r(mean)/100)*(1-r(mean)/100)

* 9d. Static specification first proposed (comparison, without bank means)
reg3 (nim npl $V7NIM) (npl nim $V7NPL)
estimates store sls3_v7

* 9e. Institutional events: (i) up to 2023; (ii) without the compulsory-transfer bank-years
capture drop newid
bootstrap _b, reps($REPS) seed($SEED) cluster(bankid) idcluster(newid) nodots: ///
    reg3 (nim npl $XNIM $MNIM) (npl nim $XNPL $MNPL) if insample & year<=2023, endog(nim npl)
estimates store b3_pre2024
estat bootstrap, percentile
capture drop newid
bootstrap _b, reps($REPS) seed($SEED) cluster(bankid) idcluster(newid) nodots: ///
    reg3 (nim npl $XNIM $MNIM) (npl nim $XNPL $MNPL) if insample & transfer==0, endog(nim npl)
estimates store b3_notransfer
estat bootstrap, percentile

* 9f. Without NCB (ticker NVB)
capture drop newid
bootstrap _b, reps($REPS) seed($SEED) cluster(bankid) idcluster(newid) nodots: ///
    reg3 (nim npl $XNIM $MNIM) (npl nim $XNPL $MNPL) if insample & bank_code!="NVB", endog(nim npl)
estimates store b3_noNCB
estat bootstrap, percentile

* 9g. FORB(t-1): the weaker-signal channel (section 2.3.10)
capture drop newid
bootstrap _b, reps($REPS) seed($SEED) cluster(bankid) idcluster(newid) nodots: ///
    reg3 (nim npl npl_l1_forb $XNIM $MNIM) (npl nim npl_l1_forb $XNPL $MNPL) if insample, endog(nim npl)
estimates store b3_forb
estat bootstrap, percentile

* 9h. Without winsorisation and 9i. nominal SIZE: replace the variables, then recompute the means
foreach chk in raw nom {
    preserve
    if "`chk'" == "raw" {
        foreach v of global WVARS {
            replace `v' = `v'_raw
        }
        replace npl_l1_covid  = npl_l1*covid
        replace npl_l1_stress = npl_l1*stress
    }
    if "`chk'" == "nom" {
        replace size = size_nom
    }
    foreach v in size cap loan opex div res lgr_l1 {
        drop m_`v'
        bysort bankid: egen m_`v' = mean(cond(insample, `v', .))
    }
    capture drop newid
    bootstrap _b, reps($REPS) seed($SEED) cluster(bankid) idcluster(newid) nodots: ///
        reg3 (nim npl $XNIM $MNIM) (npl nim $XNPL $MNPL) if insample, endog(nim npl)
    estimates store b3_`chk'
    estat bootstrap, percentile
    restore
}


* ============ 10. Export of the results ============
esttab ols_nim fe_nim re_nim cre_nim ols_npl fe_npl re_npl cre_npl using "Bang4_don_phuong_trinh.rtf", ///
    b(3) se(3) star(* 0.10 ** 0.05 *** 0.01) ///
    mtitles("OLS NIM" "FE NIM" "RE NIM" "CRE NIM" "OLS NPL" "FE NPL" "RE NPL" "CRE NPL") replace
esttab b3_main b3_overid b3_recursive b3_rajan using "Bang4_3SLS_chinh.rtf", ///
    b(3) se(3) star(* 0.10 ** 0.05 *** 0.01) ///
    mtitles("3SLS CRE" "LGR excluded" "Recursive" "NIM(t-1) in NPL") replace
esttab b3_main b2_main bsur_main using "Bang4_3SLS_2SLS_SUR.rtf", ///
    b(3) se(3) star(* 0.10 ** 0.05 *** 0.01) mtitles("3SLS" "2SLS" "SUR") replace
esttab b3_lsdv ah_nim ah_npl b3_LR using "Bang4_robustness_AB.rtf", ///
    b(3) se(3) star(* 0.10 ** 0.05 *** 0.01) mtitles("LSDV" "AH NIM" "AH NPL" "Long run") replace
esttab b3_npl2 b3_private b3_logit b3_pre2024 b3_notransfer b3_noNCB b3_raw b3_nom b3_forb sls3_v7 ///
    using "Bang4_robustness.rtf", b(3) se(3) star(* 0.10 ** 0.05 *** 0.01) ///
    mtitles("NPL2" "Private" "Logit" "To 2023" "No transfer" "No NCB" "No winsor" "Nominal SIZE" "FORB" "Static v7") replace

log close
