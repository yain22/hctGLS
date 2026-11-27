# From an external control regression to the trial effect

The target is the mean outcome under treatment minus the mean under control in the trial population. External observations contribute on the control side.

### Which regression do the external controls estimate?

Choose a baseline basis $z(x)=(1,h(x)^\top)^\top$. When the external sampling design is informative, fit the control outcome on this basis with inverse inclusion weights. In the reference law $F$, the limiting least-squares projection solves $E_F[z(X)\{Y(0)-z(X)^\top\gamma_U\}]=0$. A custodian can release the fitted coefficients and their joint covariance. Supply the same basis, with the same coding and column order, in both sources.

### How does the regression enter the trial?

Evaluate the fitted function for every trial participant and average. This gives $\widetilde\mu_{0,E}=\bar z_R^\top\widehat\gamma_E$. Its target is the trial average of the reference projection. Its discrepancy $\delta$ is that target minus the trial's true control mean. A positive discrepancy means the projected control mean is too high.

`trial_moments()` forms a vector of treated-arm covariate means and outcome mean, concurrent-control covariate means and outcome mean, and the transported external prediction. The transported prediction uses trial covariates too, so the joint covariance generally has nonzero off-diagonal terms even for independently sampled sources. If a custodian already supplied the coefficients and their covariance, pass them directly as a list with entries `gamma` and `Vgamma`. Consult `?trial_moments` for covariance inputs when sources share sampling variation.

### How much does the external prediction change the answer?

Write $E(Z)=H\theta+b\delta$, where $b$ selects the transported external entry and $f^\top\theta$ is the trial treatment contrast. A fixed fit uses weights $a$ satisfying $H^\top a=f$. Its sampling variance at fixed discrepancy is $a^\top V a$, and its bias is $(a^\top b)\delta$. For a prespecified maximum gap $B$, minimizing $a^\top V a+B^2(a^\top b)^2$ yields the fixed-allowance GLS estimate. Full borrowing sets the fitting allowance to zero. Trial-only GLS gives the external coordinate zero weight.

In the [toy example](../inst/reproduce/toy_example.R) there are no baseline covariates. If $C$ and $E$ are independent estimates of the trial and external control means with variances $v_C$ and $v_E$, and the treated mean is independent of both, the external fraction is $w=v_C/(v_C+v_E+B^2)$. The fitted effect is the treated mean minus $C+w(E-C)$. Here $E<C$, so borrowing increases the estimated effect. The full stack calculates the signed contrast weight when trial covariates induce dependence.

`fixed_interval()` uses the worst permitted bias and the sampling standard error to calibrate the interval. Exact coverage requires the Gaussian model and a specified covariance. Data-adaptive rules estimate a discrepancy using the observed data. The [simulation](../replication/simulation/README.md) and [clinical](../replication/clinical/README.md) code calibrate their intervals through the distribution of the selected estimator.
