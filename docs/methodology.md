# Technical derivation of the interim PPoS

This note supplements the portfolio report. Notation is for the longitudinal
rule; the mature-only rule follows by restricting observations and parameters
to Week 24.

## Likelihood and conjugate posterior

Let $\theta$ denote the six arm-by-visit means, with independent
$N(0,100)$ priors. For participant $i$, let $O_i$ index available visits,
$y_{i,O_i}$ be their outcomes, and $X_i$ be the observed rows of the mean
design matrix. Let $\Sigma[j,k]=\rho^{|j-k|}$ (unit marginal variance) for
visit indices 1, 2 and 3. The observed outcome likelihood is

$$
y_{i,O_i}\mid\theta \sim N(X_i\theta,\Sigma_{O_iO_i}).
$$

For prior $N(m_0,V_0)$, the posterior is $N(m,V)$, with

$$
V=\left(V_0^{-1}+\sum_i X_i^\top\Sigma_{O_iO_i}^{-1}X_i\right)^{-1},
$$

$$
m=V\left(V_0^{-1}m_0+\sum_iX_i^\top\Sigma_{O_iO_i}^{-1}y_{i,O_i}\right).
$$

Participants with no observed outcomes contribute no likelihood. Patients
not enrolled at interim contribute only through planned future sample counts.
Early treatment differences do not determine the Week 24 treatment difference:
the six means have no imposed trajectory or cross-visit prior correlation.

## Conditional prediction

If Week 24 (indexed $F$) has not yet been observed, the conditional distribution
given the parameter vector and observed visit history is

$$
Y_{i,F}\mid y_{i,O_i},\theta \sim
N\left(\mu_{i,F}+\Sigma_{FO_i}\Sigma_{O_iO_i}^{-1}(y_{i,O_i}-\mu_{i,O_i}),
\ \Sigma_{FF}-\Sigma_{FO_i}\Sigma_{O_iO_i}^{-1}\Sigma_{O_iF}\right).
$$

Here the arm-specific means are linear functions of $\theta$. For pending
participants with no observed visits, and future participants, the conditional
prediction is the marginal endpoint distribution given $\theta$. The observed
Week 24 outcomes are held fixed rather than predicted.

Let $D$ be the final treatment-minus-control mean difference with 100 patients
per arm. Sum the observed and predicted endpoints with arm contrast weights
$+1/100$ or $-1/100$. Conditional on the interim data $\mathcal D_I$ and
$\theta$, this yields

$$
D\mid\theta,\mathcal D_I \sim N(a+b^\top\theta,s^2).
$$

The constant $a$ includes observed values and conditional residual terms, the
vector $b$ records mean-parameter weights, and $s^2$ sums weighted independent
patient conditional residual variances. Integration over the common posterior
gives

$$
D\mid\mathcal D_I \sim N(a+b^\top m,\ s^2+b^\top Vb).
$$

The second variance term preserves the shared parameter uncertainty. Omitting
it would underestimate predictive uncertainty.

The one-sided final test rejects at $D>c_*=z_{0.975}\sqrt{2/100}\approx0.27718$.
Thus, when predictive variance is positive,

$$
\mathrm{PPoS}=1-\Phi\left(\frac{c_*-a-b^\top m}{\sqrt{s^2+b^\top Vb}}\right).
$$

Futility is declared if PPoS is strictly below 0.05 after calibration.
The final test remains the same for all continuing trials. Stopped trials
are counted as non-rejections. For a chosen cutoff, the paired power loss
relative to the fixed reference is the fraction of simulated trials that
would reject if completed but stop at interim; exact binomial Monte Carlo
intervals quantify simulation precision for that fraction.

## Scope

The derivation assumes correctly specified **known** Gaussian covariance. It
is an applied analytic implementation, not a claim to replicate an external
paper or establish a new method. See the report for results and limitations.
