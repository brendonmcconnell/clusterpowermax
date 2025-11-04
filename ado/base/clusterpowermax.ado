program define clusterpowermax, rclass byable(recall)
    syntax, delta(real) sigma(real) rho(real) alpha(real) budget(real) f0(real) f1(real) v0(real) v1(real) ktot_MAX(real) m_MAX(real) k1_MIN(real) myseed(real) numits(real) size(real)
	
	quietly{
	
	set niceness 0

	noi display ""
	noi display "Be patient, this might take a few minutes to run"
	noi display ""
	
    ** STEP 1: Compute max values **
	
    local k0_MAX = floor((`budget' - (1*(`f1' + (`v1'*1))))/(`f0' + (`v0'*1)))
    local k1_MAX = floor((`budget' - (1*(`f0' + (`v0'*1))))/(`f1' + (`v1'*1)))
    local m0_MAX = floor((( (`budget' - (1*(`f1' + (`v1'*1))))/1) - `f0')/`v0')
    local m1_MAX = floor((( (`budget' - (1*(`f0' + (`v0'*1))))/1) - `f1')/`v1')
	// impose k-based capacity constraint
    local k0_MAX = min((`ktot_MAX'-1), `k0_MAX')
    local k1_MAX = min((`ktot_MAX'-1), `k1_MAX')
	// impose m-based capacity constraint
	local m0_MAX = min(`m_MAX', `m0_MAX')
	local m1_MAX = min(`m_MAX', `m1_MAX')

    ** STEP 2: Iterate over feasible values **
	
	clear
	matrix drop _all
	// make m0
	set obs `m0_MAX'
	gen m0 = _n
	
	forvalues m0_val = 1/`m0_MAX' {
		
		preserve
		
		keep if m0 == `m0_val'
		
		// make m1
		gen m1feasible0 = floor((( (`budget' - (1*(`f0' + (`v0'*m0))))/1) - `f1')/`v1')
		gen m1feasible = min(max(1, m1feasible0), `m1_MAX')
		drop m1feasible0
		expand m1feasible
		gen m1 = _n
		drop m1feasible
		sort m1
		
		// make k0
		
		gen k0feasible0 = floor(((`budget' - (1*(`f1' + (`v1'*m1))))/(`f0' + (`v0'*m0))))
		gen k0feasible00 = min(max(1, k0feasible0), `k0_MAX')
		drop k0feasible0
		//now impose k-based capacity constraint, here with the idea that $ktot_MAX-1 can be allocated to k0
		gen k0feasible=min(k0feasible00,(`ktot_MAX'-1))
		drop k0feasible00
		expand k0feasible
		drop k0feasible
		bysort m1: gen k0 = _n
		
		// make k1
		
		gen k1feasible0 = floor(((`budget' - (k0*(`f0' + (`v0'*m0))))/(`f1' + (`v1'*m1))))
		gen k1feasible = min(max(1, k1feasible0), `k1_MAX')
		drop k1feasible0
		gen k1count = k1feasible - `k1_MIN' + 1 // The number of K1 values satisfying the criterion
		replace k1count = max(0, k1count)
		expand k1count
		sort m1 k0
		bysort m1 k0: gen k1 = _n + `k1_MIN' - 1
		drop k1feasible k1count
		// now impose k-based capacity constraint
		keep if k0 + k1 <= `ktot_MAX'
		cap keep if (k0*(`f0' + (`v0'*m0))) + (k1*(`f1' + (`v1'*m1))) <= `budget'
		
		** STEP 3: Compute power and find optimal values **
		
		if _N == 0 {
			scalar power_val = .
			scalar k0_val    = .
			scalar k1_val    = .
			scalar m1_val    = .
			scalar cost_val  = .
			if `m0_val' == 1 {
				matrix optimal_grid = (power_val, k0_val, k1_val, `m0_val', m1_val, cost_val)
			}
			if `m0_val' > 1 {
				matrix optimal_grid_`m0_val' = (power_val, k0_val, k1_val, `m0_val', m1_val, cost_val)
				matrix optimal_grid = optimal_grid \ optimal_grid_`m0_val'
			}
		}
		else {
			gen dof = k0 + k1 - 2
			gen double power = 1 - ttail(dof, ((`delta' / sqrt(`sigma'^2 * (((1 + ((m0 - 1) * `rho')) / (m0 * k0)) + ((1 + ((m1 - 1) * `rho')) / (m1 * k1)))))) - invttail(dof, (`alpha' / 2)))
			format power %32.20g
			summarize power
			local best_power = r(max)
			keep if power == r(max)
			gen cost = (k0*(`f0' + (`v0'*m0))) + (k1*(`f1' + (`v1'*m1)))
			summarize cost
			local best_cost = r(min)
			keep if cost == r(min)
			
			list k0 k1 m0 m1
			local best_k0 = k0[1]
			local best_k1 = k1[1]
			local best_m0 = m0[1]
			local best_m1 = m1[1]
			
			cap drop dof
						
			if `m0_val' == 1 {
				matrix optimal_grid = (`best_power', `best_k0', `best_k1', `best_m0', `best_m1', `best_cost') // First row of the grid search matrix by m0
			}
			if `m0_val' > 1 {
				matrix optimal_grid_`m0_val' = (`best_power', `best_k0', `best_k1', `best_m0', `best_m1', `best_cost')
				matrix optimal_grid = optimal_grid \ optimal_grid_`m0_val'
			}
		}
				
		restore
	} // end of m0 loop
	
	clear
	
	matrix colnames optimal_grid = power k0 k1 m0 m1 cost
	svmat optimal_grid, names(col)
	
	// Find the maximum power
	sum power
	keep if power == r(max)
	// Find the minimum cost
	sum cost
	keep if cost == r(min)
	
	return scalar k0 = k0[1]
    return scalar k1 = k1[1]
    return scalar m0 = m0[1]
    return scalar m1 = m1[1]
    return scalar power = power[1]
    return scalar cost = cost[1]

    return scalar delta = `delta'
    return scalar sigma = `sigma'
    return scalar rho = `rho'
    return scalar alpha = `alpha'
    return scalar budget = `budget'
    return scalar f0 = `f0'
    return scalar f1 = `f1'
    return scalar v0 = `v0'
    return scalar v1 = `v1'
    return scalar ktot_MAX = `ktot_MAX'
    return scalar m_MAX = `m_MAX'
	return scalar k1_MIN = `k1_MIN'
	
	}
	
	list power k0 k1 m0 m1 cost

if `size' == 0 {
	display "--------------------"
	display "You have chosen size(0) so the size of the two-sided t-test that the intervention has no effect has not been estimated"
	display "You can estimate it by changing to size(1)"
}	
	
if `size' == 1 {
	display ""
	display "Now, the size of the two-sided t-test that the intervention has no effect is being estimated by simulation." 
	display "It might take a few  minutes to run"

quietly {
*--------------------------------------------------------------------------------------------
*Estimating the size of a t-test using cluster robust standard errors with the optimal design
*-------------------------------------------------------------------------------------------

	local te=0
	local sd=`sigma'
	local k0=k0
	local k1=k1
	local m0=m0
	local m1=m1

/********************************************************************************/
/* 			2.)		prepare simulation												*/
/********************************************************************************/


tempname memhold
tempfile montec_results
postfile `memhold' reject_t_ancova using `montec_results'


	
		set seed `myseed'
		local one_minus_rho    = 1-`rho'
		local ktot             = `k0' + `k1' 
		local mtot             = `m0' + `m1' 
		local ntot             = (`m0'*`k0' + `m1'*`k1')
		local n0               = (`m0'*`k0')
		local n1               = (`m1'*`k1')
		local dof             = `k0' + `k1' - 2 
		

		local y1mean           = 0

		

/********************************************************************************/
/* 			3.)		run simulation												*/
/********************************************************************************/
		
		
		local it=0

		/*start iterations here*/
		qui while `it'<`numits' {

			local it=`it'+1

			*if mod(`it',1000)==0{
				*noi di "iteration `it'/`numits' -- $S_TIME"
			*}	
			clear
			
			*cluster errors
			set obs `ktot'
			gen cluster=_n
			gen grp= rnormal(0,`sd')
			sum
			local N=r(N)
			di `N'
			gen treat=0
			replace treat=1 if _n>`k0'
			so cluster
			tempfile cluster_error
			save `cluster_error',replace

			clear 
			set obs `ntot'
			gen n=_n
			* Generate clusters
			gen clusterC=floor((n-1)/`m0')+1                    if n<=`n0'
			gen clusterT=floor(((n-1)-`n0')/`m1')+1+`k0'      if n> `n0' 
			gen cluster=.
			replace cluster=clusterC if n<=`n0'
			replace cluster=clusterT if n> `n0'
			so cluster
			*merge in cluster errors
			merge m:1 cluster using `cluster_error'
			tab _m 
			drop _m clusterC clusterT

			gen indv =rnormal(0,`sd')
			gen y1=`y1mean'+ ((sqrt(`rho'))*grp) + ((sqrt(`one_minus_rho'))*indv)
			sum y*
			replace y1=y1+`te' if treat==1
			loneway y1 cluster if treat==0
			local rho=r(rho)
			
			regr y1 treat,cluster(cluster)
			//noi di `e(df_r)'
			//noi di $dof
			
			local t_loop_ancova=_b[treat]/_se[treat]

			local critical_u=invttail(`dof',`alpha'/2)
			local critical_l=invttail(`dof',1-`alpha'/2)
			local reject_t_ancova=(`t_loop_ancova'>`critical_u')|(`t_loop_ancova'<`critical_l')

			post `memhold' (`reject_t_ancova') 
			
			} /* close it loop*/

postclose `memhold'
use `montec_results',clear

sum reject_t_ancova
local simpower = r(mean)


*------------------------------------------
*Displaying Results
*------------------------------------------





if `te'==0 {
	noi display ""
	noi display "The estimated size of the two-sided t-test that the intervention has no effect is: " `simpower'
	noi display " "
	noi display "The size should be close to the alpha parameter that you entered."
 	noi display "If not, additional restrictions might be needed."	
	noi display "Consult section 5.2 of McConnell, B. & Vera-Hernández, M. (2025): More Powerful Cluster Randomized Control Trials."

	else {
	noi display "The power of the test is: " `simpower'
	}
}	

return scalar test_size = `simpower'

}
* closing quietly
	
}	
	
	

	
	quietly clear

end
