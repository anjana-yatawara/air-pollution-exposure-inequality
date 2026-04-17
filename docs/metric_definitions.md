# Metric definitions

This document gives the formal definitions of the seven inequality metrics computed by `src/compute_metrics.py` and `src/compute_metrics_v2.py`, together with the identity that relates the Middle-Group Residual (MGR) to the SII linear fit on a three-stratum partition.

## Notation

For a given state-pollutant-year with $J$ income strata (in this work, the primary sample uses $J = 3$ under the 30/70 partition):

- $Y_k$ = population-weighted mean pollutant concentration of stratum $k$, for $k = 1, \dots, J$. Stratum 1 is the lowest-income stratum; stratum $J$ is the highest-income stratum. Units are the native AQS reporting units for the pollutant (µg/m³ for PM2.5 and SO2; ppm for O3; ppb for NO2; ppm for CO).
- $\pi_k$ = population share of stratum $k$, with $\sum_k \pi_k = 1$.
- $R_k$ = midpoint cumulative population rank of stratum $k$, computed by reversing the stratum order so that the lowest-income stratum receives the highest rank. Concretely, if $\pi^{\text{rev}} = (\pi_J, \pi_{J-1}, \dots, \pi_1)$, then $R_k^{\text{rev}} = \sum_{j < k} \pi_j^{\text{rev}} + \pi_k^{\text{rev}} / 2$, and $R_k = R_{J-k+1}^{\text{rev}}$. This places the lowest-income stratum near $R \approx 1$ and the highest-income stratum near $R \approx 0$, so a positive SII corresponds to higher exposure among lower-income strata.
- $\bar{Y} = \sum_k \pi_k Y_k$ = population-weighted overall mean concentration.
- $\bar{R} = \sum_k \pi_k R_k = 0.5$.

## Equation 1 — Slope Index of Inequality (SII)

The SII is the slope coefficient of the population-weighted ordinary least squares regression of $Y_k$ on $R_k$:

$$
Y_k = \beta_0 + \beta_1 R_k + \varepsilon_k, \qquad \mathrm{SII} = \hat{\beta}_1.
$$

In closed form, with $\mathrm{Var}(R) = \sum_k \pi_k (R_k - \bar{R})^2$ and $\mathrm{Cov}(R, Y) = \sum_k \pi_k (R_k - \bar{R})(Y_k - \bar{Y})$:

$$
\mathrm{SII} = \frac{\mathrm{Cov}(R, Y)}{\mathrm{Var}(R)}.
$$

SII has the units of $Y$. A positive SII means higher exposure among lower-income strata.

## Equation 2 — Relative Index of Inequality (RII)

$$
\mathrm{RII} = \frac{\mathrm{SII}}{\bar{Y}}.
$$

RII is dimensionless. It expresses the SII slope as a fraction of the state-year mean concentration.

## Equation 3 — Relative Concentration Index (RCI)

$$
\mathrm{RCI} = \frac{2}{\bar{Y}} \sum_{k=1}^{J} \pi_k (2 R_k - 1) Y_k.
$$

RCI is the covariance-based relative index of inequality in the Kakwani–Wagstaff form.

## Equation 4 — Distribution-summary metrics

Between-group variance:

$$
\mathrm{BGV} = \sum_{k=1}^{J} \pi_k (Y_k - \bar{Y})^2.
$$

Between-group standard deviation: $\mathrm{BGSD} = \sqrt{\mathrm{BGV}}$.

Theil $T$ index:

$$
\mathrm{Theil} = \sum_{k=1}^{J} \pi_k \, \frac{Y_k}{\bar{Y}} \, \log \frac{Y_k}{\bar{Y}}.
$$

Mean Log Deviation:

$$
\mathrm{MLD} = \sum_{k=1}^{J} \pi_k \, \log \frac{\bar{Y}}{Y_k}.
$$

These three metrics discard the ordering of $R_k$ and treat the strata as an unordered set.

## Equation 5 — Middle-Group Residual (MGR)

MGR is defined on the three-stratum partition ($J = 3$). Let $\hat{Y}_M = \hat{\beta}_0 + \hat{\beta}_1 R_2$ denote the SII-regression prediction at the middle-stratum rank. The MGR is the signed deviation of the observed middle-stratum mean from that prediction, normalized by the overall mean:

$$
\mathrm{MGR} = \frac{Y_2 - \hat{Y}_M}{\bar{Y}}.
$$

Equivalently, using $\hat{\beta}_0 = \bar{Y} - \mathrm{SII} \cdot \bar{R}$ and $\bar{R} = 0.5$:

$$
\mathrm{MGR} = \frac{Y_2 - \bar{Y} - \mathrm{SII} \cdot (R_2 - 0.5)}{\bar{Y}}.
$$

MGR is dimensionless and retains its sign. $\mathrm{MGR} > 0$ indicates that the middle-income stratum is exposed *more* than the SII linear gradient predicts; $\mathrm{MGR} < 0$ indicates the middle stratum is *less* exposed than predicted.

The threshold $|\mathrm{MGR}| > 0.02$ used throughout the manuscript corresponds to a middle-stratum deviation of at least 2% of the state-year mean concentration.

## MGR identity (Appendix A of the manuscript)

The population-weighted least-squares normal equations impose two linear constraints on the three residuals $\hat{e}_k = Y_k - (\hat{\beta}_0 + \hat{\beta}_1 R_k)$:

$$
\sum_{k=1}^{3} \pi_k \hat{e}_k = 0, \qquad \sum_{k=1}^{3} \pi_k R_k \hat{e}_k = 0.
$$

With three strata and two constraints, the three residuals have one degree of freedom: the middle-stratum residual $\hat{e}_2$ determines the two tail residuals through

$$
\hat{e}_1 = -\frac{\pi_2 (R_3 - R_2)}{\pi_1 (R_3 - R_1)} \, \hat{e}_2, \qquad
\hat{e}_3 = -\frac{\pi_2 (R_2 - R_1)}{\pi_3 (R_3 - R_1)} \, \hat{e}_2.
$$

Since $\mathrm{MGR} = \hat{e}_2 / \bar{Y}$, the MGR determines the full residual vector up to the partition-specific rescaling above.

The population-weighted ANOVA-type identity is

$$
\sum_{k=1}^{3} \pi_k (Y_k - \bar{Y})^2
  = \mathrm{SII}^2 \cdot \mathrm{Var}(R_k)
  + \sum_{k=1}^{3} \pi_k \hat{e}_k^2,
$$

decomposing the total between-stratum variance into an SII-explained component and a residual component. The MGR captures the residual component in a single dimensionless summary.

An $L_1$–$L_2$ bound follows from Cauchy–Schwarz applied to $\hat{e}_2^2$:

$$
|\mathrm{MGR}| \leq \frac{1}{\bar{Y}} \left( \sum_{k=1}^{3} \pi_k \hat{e}_k^2 \right)^{1/2} \cdot \frac{1}{\sqrt{\pi_2}}.
$$
