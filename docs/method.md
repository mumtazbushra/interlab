# Method

Notation: p laboratories; laboratory i reports n_i results with mean ȳ_i and variance s_i².

## Precision (ISO 5725-2, clause 7.4)

    T1 = Σ n_i ȳ_i      T2 = Σ n_i ȳ_i²      T3 = Σ n_i      T4 = Σ n_i²      T5 = Σ (n_i − 1) s_i²

    general mean                     m    = T1 / T3
    repeatability variance           s_r² = T5 / (T3 − p)
    between-laboratory variance      s_L² = [ (T2·T3 − T1²) / (T3 (p − 1)) − s_r² ] · [ T3 (p − 1) / (T3² − T4) ]
    reproducibility variance         s_R² = s_L² + s_r²

If s_L² comes out negative it is set to zero. With the same number n of results in every laboratory these reduce to s_r² = mean of the s_i² and s_L² = s_ȳ² − s_r²/n, where s_ȳ² is the variance of the laboratory means.

    repeatability limit      r = 2.8 s_r
    reproducibility limit    R = 2.8 s_R
    RSD_r = 100 s_r / m      RSD_R = 100 s_R / m

## Predicted reproducibility and HorRat

With c the mean as a mass fraction, the predicted reproducibility standard deviation σ is

    σ = 0.22 c             for c < 1.2 × 10⁻⁷
    σ = 0.02 c^0.8495      for 1.2 × 10⁻⁷ ≤ c ≤ 0.138
    σ = 0.01 c^0.5         for c > 0.138

(Horwitz function with the modification of M. Thompson, Analyst 125, 385–386, 2000.)

    HorRat = RSD_R (observed) / RSD_R (predicted)

## Cochran's test (ISO 5725-2, clause 7.3.3)

    C = s_max² / Σ s_i²

Critical value for p laboratories with n results each, at significance level α:

    C_crit = 1 / ( 1 + (p − 1) / F )      F = quantile 1 − α/p of the F distribution with (n − 1) and (p − 1)(n − 1) degrees of freedom

## Grubbs' test for one outlying mean (ISO 5725-2, clause 7.3.4)

    G_high = (ȳ_max − ȳ) / s        G_low = (ȳ − ȳ_min) / s

where ȳ and s are the mean and standard deviation of the p laboratory means. Critical value:

    G_crit = (p − 1)/√p · √( t² / (p − 2 + t²) )      t = quantile 1 − α/(2p) of Student's t with p − 2 degrees of freedom

## Verdicts

A statistic above the 5% critical value is a *straggler*; above the 1% critical value, an *outlier*.

## Distributions

The t and F distributions are computed from the regularized incomplete beta function (continued fraction, Lentz's method); quantiles are found by bisection. The test suite compares the results with printed tables.
