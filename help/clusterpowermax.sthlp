*------------------------------------------------------------------*
| . help clusterpowermax                                           |
*------------------------------------------------------------------*

clusterpowermax — Finds the optimal design for a cluster Randomised Controlled Trial that maximizes power under a fixed budget
                  when the costs vary between treatment and control arms. In particular, it finds the optimal number of treatment and control clusters,
                  as well as the optimal number of units to be sampled within treatment and control clusters. It also performs a Montecarlo simulation
	          to estimate the size of the t-test that the intervention has null effect.

  Syntax  
  -------  
   clusterpowermax,  
        delta(real)    treatment effect 
        sigma(real)    total standard deviation of the outcome variable  
        rho(real)      intracluster correlation ρ  
        alpha(real)    significance level of the two-tailed t-test, usually 0.05  
        budget(real)   total budget available  
        f0(real)       fixed cost per control cluster  
        v0(real)       cost per unit in control cluster  
        f1(real)       fixed cost per treatment cluster  
        v1(real)       cost per unit in treatment cluster  
        ktot_MAX(real) maximum total number of clusters (k₀ + k₁)  
        m_MAX(real)    maximum number of units per cluster  
        k1_MIN(real)   minimum number of treatment clusters k₁  
        myseed(real)   random‐number seed for simulations to estimate t-test size at optimum. Choose any number of your preference.  
        numits(real)   number of Monte Carlo iterations to estimate the test size. We advise at least 10000  
        size(integer)  =0 (default, does not perform simulation)  
                       =1 (performs simulation to estimate t-test size at the optimum)  

  Description  
  -----------  
The command implements the methods described in: 
McConnell, Brendon and Vera-Hernández, Marcos (2025): "More Powerful Cluster Randomized Control Trials"


The `clusterpowermax` command performs a grid search over all feasible combinations  
of (m₀, m₁, k₀, k₁) — number of units per control cluster (m₀), number of units per treatment cluster (m1),
number of control clusters (k₀), and number of units of treatment clusters (k₁) — subject to a total budget constraint:  

    C = k₀(f₀ + v₀·m₀) + k₁(f₁ + v₁·m₁) ≤ budget  

The package:  
1. computes upper bounds for (m₀,m₁,k₀,k₁) given budget and capacity limits;  
2. loops over m₀ = 1,…,m₀₍MAX₎, for each m₀ finds feasible m₁, k₀, k₁;  
3. computes analytical power of the two-tailed test for each design;  
4. retains the design that maximizes power;  
5. if `size(1)', simulates data under H₀ (δ=0) to estimate the size of the two-sided t-test. 

Upon completion, `clusterpowermax` returns in r():  

		r(m0)			optimal number of units per cluster in control
		r(k0)			optimal number of clusters in control
		r(m1)			optimal number of units per cluster in treatment
		r(k1)			optimal number of clusters in treatment
		r(power)		optimal power
		r(cost)			optimal cost
		r(delta)		user-input treatment effect size
		r(sigma)		user-input total standard deviation
		r(rho)			user-input intracluster correlation
		r(alpha)		user-input population mean of the outcome variable in the control group
		r(budget)		user-input budget constraint
		r(f0)			user-input fixed cost per control cluster
		r(v0)			user-input variable cost per unit in control cluster
		r(f1)			user-input fixed cost per treatment cluster
		r(v1)			user-input variable cost per unit in treatment cluster
		r(m_MAX)		user-input maximum number of units per cluster
		r(ktot_MAX)		user-input maximum total number of clusters
		r(k1_MIN)		user-input minimum number of treatment clusters
		
		r(test_size)	        size of the test, if size(1) is chosen

		
  Examples  
  --------  
1. The example below provides the results reported in Table 1, column 2, Panel B of McConnell, Brendon and Vera-Hernández, Marcos (2025)
2. It also estimates the size of the t-test reported in the second line of column 5 of Table A2 of McConnell, Brendon and Vera-Hernández, Marcos (2025)
```stata
. clusterpowermax, ///
	delta(0.25) sigma(1) rho(0.27) alpha(0.05) budget(148841) f0(189) f1(1776.4) v0(9.36) v1(9.36) ktot_MAX(300) m_MAX(40) k1_MIN(1) myseed(20) numits(500) size(1)
. return list

  Authors  
  --------  
Jiacheng Fan
Brendon McConnell
Marcos Vera-Hernández

If you use this package, please cite: 
McConnell, Brendon and Vera-Hernández, Marcos (2025): "More Powerful Cluster Randomized Control Trials"