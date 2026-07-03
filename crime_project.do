capture log close
clear all
set more off

cd "/Users/Alessandro/Desktop/Replication_Materials"

log using "replication_femicide.log", replace

destring fem_rate_tot plow, replace force

scatter fem_rate_int_part plow, mlabel(country) msymbol(circle) title("Femicide Rate vs Plow Positive Crops") xlabel(, grid) ylabel(, grid) || lfit fem_rate_int_part plow

scatter flfp2000 plow_positive_crops, mlabel(country) msymbol(circle) title("Femicide Rate vs Plow Positive Crops") xlabel(, grid) ylabel(, grid) || lfit flfp2000 plow 


***************
*** Table I ***
***************
use "ethnoatlas_dataset.dta", clear
gen cutoff1=60
gen cutoff2=60
use "sccs_dataset.dta", clear



****************************************************************************************************
*** Table III ****
****************************************************************************************************

import excel "df_nat_merged.xlsx", firstrow clear
destring fem_rate_tot plow, replace force
destring fem_rate_int_part plow, replace force

xi: reg fem_rate_tot plow agricultural_suitability tropical_climate large_animals political_hierarchies economic_complexity, r
fitstat
outreg using TableIII.xls, replace coefastr 3aster se
estimates store reg_tableIII_1

xi: reg fem_rate_tot plow agricultural_suitability tropical_climate large_animals political_hierarchies economic_complexity i.continent, r
fitstat
outreg using TableIII.xls, append coefastr 3aster se
estimates store reg_tableIII_2
su fem_rate_int_part if e(sample)==1


***************
*** Table IV ***
***************

import excel "df_nat_merged.xlsx", firstrow clear
destring fem_rate_tot plow, replace force

xi: reg fem_rate_tot plow agricultural_suitability tropical_climate large_animals political_hierarchies economic_complexity ln_income ln_income_squared, r
fitstat
outreg using TableIV.xls, replace coefastr 3aster se
estimates store reg_tableIV_1

xi: reg fem_rate_tot plow agricultural_suitability tropical_climate large_animals political_hierarchies economic_complexity ln_income ln_income_squared i.continent, r
fitstat
outreg using TableIV.xls, append coefastr 3aster se
estimates store reg_tableIV_2
su fem_rate_tot if e(sample)==1



*****************
*** Table VII ***
*****************

import excel "df_nat_merged.xlsx", firstrow clear
destring fem_rate_tot plow, replace force

xi: reg fem_rate_tot plow intensity_agriculture hunting husbandry agricultural_suitability tropical_climate large_animals political_hierarchies economic_complexity ln_income ln_income_squared, r
su fem_rate_tot if e(sample)
fitstat
outreg using TableVII.xls, replace coefastr 3aster se
estimates store reg_tableVII_1

xi: reg fem_rate_tot plow abs_inherit matrilocal patrilocal nuclear_fam extended_fam agricultural_suitability tropical_climate large_animals political_hierarchies economic_complexity ln_income ln_income_squared, r
su fem_rate_tot if e(sample)
fitstat
outreg using TableVII.xls, append coefastr 3aster se
estimates store reg_tableVII_2

xi: reg fem_rate_tot plow year_obs agricultural_suitability tropical_climate large_animals political_hierarchies economic_complexity ln_income ln_income_squared, r
su fem_rate_tot if e(sample)
fitstat
outreg using TableVII.xls, append coefastr 3aster se
estimates store reg_tableVII_3

xi: reg fem_rate_tot plow years_civil_conflict years_interstate_conflict rugged agricultural_suitability tropical_climate large_animals political_hierarchies economic_complexity ln_income ln_income_squared, r
su fem_rate_tot if e(sample)
fitstat
outreg using TableVII.xls, append coefastr 3aster se
estimates store reg_tableVII_4

xi: reg fem_rate_tot plow communist_dummy european_descent agricultural_suitability tropical_climate large_animals political_hierarchies economic_complexity ln_income ln_income_squared, r
su fem_rate_tot if e(sample)
fitstat
outreg using TableVII.xls, append coefastr 3aster se
estimates store reg_tableVII_5

xi: reg fem_rate_tot plow oil_pc agr_va_gdp2000 man_va_gdp2000 serv_va_gdp2000 agricultural_suitability tropical_climate large_animals political_hierarchies economic_complexity ln_income ln_income_squared, r
su fem_rate_tot if e(sample)
fitstat
outreg using TableVII.xls, append coefastr 3aster se
estimates store reg_tableVII_6

xi: reg fem_rate_tot plow cath00 prot00 othchrist00 muslim00 hindu00 agricultural_suitability tropical_climate large_animals political_hierarchies economic_complexity ln_income ln_income_squared, r
su fem_rate_tot if e(sample)
fitstat
outreg using TableVII.xls, append coefastr 3aster se
estimates store reg_tableVII_7

xi: reg fem_rate_tot plow intensity_agriculture hunting husbandry abs_inherit matrilocal patrilocal nuclear_fam extended_fam year_obs years_civil_conflict years_interstate_conflict rugged communist_dummy european_descent oil_pc agr_va_gdp2000 man_va_gdp2000 serv_va_gdp2000 cath00 prot00 othchrist00 muslim00 hindu00 agricultural_suitability tropical_climate large_animals political_hierarchies economic_complexity ln_income ln_income_squared, r
su fem_rate_tot if e(sample)
fitstat
outreg using TableVII.xls, append coefastr 3aster se
estimates store reg_tableVII_8



************************
*** Table VIII, Panel B ***
************************

xi: reg fem_rate_tot plow_negative_crops plow_positive_crops agricultural_suitability tropical_climate large_animals political_hierarchies economic_complexity ln_income ln_income_squared, r
outreg using TableVIIIb.xls, replace coefastr 3aster se
su fem_rate_tot if e(sample)
test plow_negative_crops plow_positive_crops
test plow_negative_crops=plow_positive_crops
estimates store reg_tableVIIIb_1

xi: reg fem_rate_tot plow_negative_crops plow_positive_crops agricultural_suitability tropical_climate large_animals political_hierarchies economic_complexity ln_income ln_income_squared i.continent, r
outreg using TableVIIIb.xls, append coefastr 3aster se
test plow_negative_crops plow_positive_crops
test plow_negative_crops=plow_positive_crops
estimates store reg_tableVIIIb_2


************************
*** Table VIII, Panel C ***
************************

destring fem_rate_tot plow, replace force

xi: ivreg2 fem_rate_tot (plow=plow_negative_crops plow_positive_crops) agricultural_suitability tropical_climate large_animals political_hierarchies economic_complexity ln_income ln_income_squared, r first
outreg using TableVIIIc.xls, replace coefastr 3aster se
estimates store iv_main

xi: ivreg2 fem_rate_tot (plow=plow_negative_crops plow_positive_crops) agricultural_suitability tropical_climate large_animals political_hierarchies economic_complexity ln_income ln_income_squared i.continent, r first
outreg using TableVIIIc.xls, append coefastr 3aster se
estimates store iv_continent




encode continent, gen(continent_num)


********************************************************************************
*** Coefficient plot for all stored models ***
********************************************************************************

coefplot reg_tableIII_1 reg_tableIII_2 reg_tableIV_1 reg_tableIV_2 reg_tableVII_1 reg_tableVII_2 reg_tableVII_3 reg_tableVII_4 reg_tableVII_5 reg_tableVII_6 reg_tableVII_7 reg_tableVII_8  reg_tableVIIIb_1 reg_tableVIIIb_2 iv_main iv_continent, keep(plow)  xline(0)   title("Coefficient Plot: Effect of Plow Across Models")  ciopts(recast(rcap)) yline(0, lstyle(foreground))  xlabel(, grid) ylabel(, grid) level(90)




	
**************************
*** Controls Selection ***
**************************
* Load dataset
import excel "df_nat_merged.xlsx", firstrow clear

* Destring variables
destring fem_rate_tot plow, replace force

* Define controls
global controls agricultural_suitability tropical_climate large_animals political_hierarchies economic_complexity ln_income ln_income_squared intensity_agriculture hunting husbandry abs_inherit matrilocal patrilocal nuclear_fam extended_fam year_obs years_civil_conflict years_interstate_conflict rugged communist_dummy european_descent oil_pc  agr_va_gdp2000 man_va_gdp2000 serv_va_gdp2000 cath00 prot00 othchrist00 muslim00 hindu00 avg_temp2 avg_precip2 slope_soil slope_temp slope_precip soil_temp soil_precip temp_precip



*******************************
*** IV: Controls Selection ***
*******************************
import excel "df_nat_merged.xlsx", firstrow clear
destring fem_rate_tot plow, replace force

* Define controls and instruments
global controls agricultural_suitability tropical_climate large_animals political_hierarchies economic_complexity ln_income ln_income_squared intensity_agriculture hunting husbandry abs_inherit matrilocal patrilocal nuclear_fam extended_fam year_obs years_civil_conflict years_interstate_conflict rugged communist_dummy european_descent oil_pc agr_va_gdp2000 man_va_gdp2000 serv_va_gdp2000 cath00 prot00 othchrist00 muslim00 hindu00 avg_temp2 avg_precip2 slope_soil slope_temp slope_precip soil_temp soil_precip temp_precip
global instruments plow_negative_crops plow_positive_crops

log using "IV_controls_selection.log", replace

*******************************
*** IV: Controls Selection ***
*******************************
import excel "df_nat_merged.xlsx", firstrow clear
destring fem_rate_tot plow, replace force

* Define controls and instruments
global controls agricultural_suitability tropical_climate large_animals political_hierarchies economic_complexity ln_income ln_income_squared intensity_agriculture hunting husbandry abs_inherit matrilocal patrilocal nuclear_fam extended_fam year_obs years_civil_conflict years_interstate_conflict rugged communist_dummy european_descent oil_pc agr_va_gdp2000 man_va_gdp2000 serv_va_gdp2000 cath00 prot00 othchrist00 muslim00 hindu00 avg_temp2 avg_precip2 slope_soil slope_temp slope_precip soil_temp soil_precip temp_precip
global instruments plow_negative_crops plow_positive_crops

log using "IV_controls_selection.log", replace

********************************
* 1. GENERAL-TO-SPECIFIC (AUTOMATED)
********************************


********************************
* 2. SPECIFIC-TO-GENERAL (AUTOMATED)
********************************

********************************
* 3. STEPWISE OLS → IV
********************************

********************************
* 4. LASSO
********************************
cap which lasso2
if _rc ssc install lassopack

lasso2 fem_rate_tot $controls, selection(plugin) rseed(1234)
matrix b = e(b)
local selected_lasso
forvalues i = 1/`=colsof(b)' {
    if b[1,`i'] != 0 local selected_lasso `selected_lasso' `: colnames b[`i']'
}

ivreg2 fem_rate_tot (plow=$instruments) `selected_lasso', r first
estimates store iv_lasso
outreg using IV_controls_selection.xls, append coefastr 3aster se

********************************
* Coefficient plot
********************************
* List stored iv_g2s estimates
local iv_g2s
forvalues i = 1/10 {
    capture estimates dir iv_g2s_`i'
    if !_rc local iv_g2s `iv_g2s' iv_g2s_`i'
}

* List stored iv_s2g estimates
local iv_s2g
forvalues i = 1/10 {
    capture estimates dir iv_s2g_`i'
    if !_rc local iv_s2g `iv_s2g' iv_s2g_`i'
}

* Combine all
local all_models `iv_g2s' `iv_s2g' iv_stepwise iv_lasso

* Plot only stored models
coefplot `all_models', keep(plow) xline(0)    title("IV Coefficients (Control Selection)") ciopts(recast(rcap)) level(90)


log close
