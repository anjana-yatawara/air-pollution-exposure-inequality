# Metric definitions

Notation. The contiguous United States is partitioned into states. Within each
state-pollutant-year, counties are stratified into J ordered groups by
cumulative population share of the county-level rank variable
(median household income for the primary panel; non-White population share for
the race-stratified panel). Let π_g be the population share of stratum g, μ_g
its population-weighted mean concentration, and ȳ = Σ π_g · μ_g the overall
population-weighted mean. The stratum rank midpoint is

    R_g = Σ_{h: rank(h) > rank(g)} π_h + π_g / 2

so that R is decreasing in the underlying rank variable when stratum 1
corresponds to the highest values, and increasing otherwise. Throughout this
file the convention is stratum 1 = lowest income (or lowest non-White share),
stratum J = highest.

## Between-stratum metrics

**Tail-to-tail difference and ratio.** Δ = μ_1 − μ_J and Ratio = μ_1 / μ_J.

**Slope Index of Inequality (SII).** Population-weighted ordinary least
squares slope of stratum mean concentration on stratum rank midpoint:

    SII = Σ π_g · (R_g − R̄) · (μ_g − ȳ)  /  Σ π_g · (R_g − R̄)²

where R̄ = Σ π_g · R_g.

**Relative Index of Inequality (RII).** RII = SII / ȳ. Dimensionless.

**Relative Concentration Index (RCI).**

    RCI = (2 / ȳ) · Σ π_g · (R_g − R̄) · μ_g

**Between-Group Variance and Standard Deviation.**

    BGV = Σ π_g · (μ_g − ȳ)²,    BGSD = √BGV

**Theil T index.**

    Theil = Σ π_g · (μ_g / ȳ) · log(μ_g / ȳ)

**Mean Log Deviation (MLD).**

    MLD = Σ π_g · log(ȳ / μ_g)

## Middle-Group Residual (MGR)

At J = 3 the SII linear fit can be evaluated at every stratum, producing
three fitted values and three residuals e_g = μ_g − [ȳ + SII · (R_g − R̄)].
The MGR is the signed residual at the middle stratum, normalised by the
population-weighted mean concentration:

    MGR = e_2 / ȳ = (μ_2 − [ȳ + SII · (R_2 − R̄)]) / ȳ

**Properties.** At J = 3:

  (i)   MGR is dimensionless and invariant under proportional rescaling of
        all stratum means.
  (ii)  MGR = 0 if and only if μ_1, μ_2, μ_3 lie on a line in R_g.
  (iii) MGR > 0 indicates the middle-income stratum lies above the SII linear
        prediction; MGR < 0 indicates it lies below.
  (iv)  The residual sum of squares from the SII linear fit is determined
        entirely by MGR:

            Σ π_g · e_g² = c(π) · MGR² · ȳ²

        where c(π) = π_M / (1 − π_M) > 0 depends only on the partition
        population shares (π_M is the population share of the middle stratum).
        For the equal-population 30 / 40 / 30 partition this gives
        c(π) = 0.40 / 0.60 = 2/3 ≈ 0.667.

The proof of (iv) follows from the population-weighted OLS first-order
conditions Σ π_g · e_g = 0 and Σ π_g · R_g · e_g = 0, which leave one
residual degree of freedom at J = 3. Solving for e_1 and e_3 in terms of
e_2 and substituting yields the quadratic-in-MGR closed form above, with
c(π) = π_M / (1 − π_M).

## Mean Absolute Interior Residual (MAIR) — generalisation to J ≥ 3

For an arbitrary J-stratum partition, define interior residuals as the SII
residuals at the J − 2 middle strata (g = 2, …, J − 1). The MAIR is the
mean absolute interior residual normalised by ȳ:

    MAIR_J = (1 / (J − 2)) · Σ_{g = 2}^{J − 1} |e_g| / ȳ

At J = 3 the MAIR reduces to |MGR|. At J = 4 and J = 5 it averages absolute
residuals over the interior strata. Higher partition resolutions cannot
artificially reduce the MAIR below the J = 3 |MGR|: a state-year that is
non-linear at J = 3 is non-linear at J ≥ 4 by the same operational test.

## Within-Stratum Slope Heterogeneity (WSSH)

For each stratum g with at least three counties, let ρ_g be the Pearson
correlation between county concentration and county rank within the stratum.
The WSSH is the standard deviation of ρ_g across the partition, normalised
to the unit interval:

    WSSH = sd_g(ρ_g) / √2

**Properties.**

  (i)   WSSH ∈ [0, 1]. Maximum is achieved when one stratum has ρ = +1 and
        another has ρ = −1.
  (ii)  WSSH = 0 if and only if all within-stratum correlations are equal.
  (iii) Sign-flip indicator: WSSH > 0 with at least one positive and one
        negative ρ_g identifies a state-year in which the within-stratum
        gradient direction is heterogeneous across the partition.

## Bootstrap inference

For each state-pollutant-year, the 95% percentile bootstrap interval for SII,
RII, and MGR is constructed by resampling counties with replacement *within
each stratum* and recomputing the population-weighted stratum means and the
metric. The default replicate count is B = 1000. Validity requires at least
three counties in every stratum.

## Temporal trend inference

Cross-state mean RII and mean |MGR| are aggregated to a single annual value
per pollutant. The 24-observation series is regressed on year using ordinary
least squares with Newey-West heteroskedasticity-and-autocorrelation-consistent
standard errors at lag 3. P-values reported as "HAC" use this correction.
