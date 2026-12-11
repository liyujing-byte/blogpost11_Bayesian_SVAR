# Blog Post 11: Bayesian SVAR with MCMC

## Research question
How does an unexpected 25-basis-point monetary tightening affect US output growth, inflation, and interest rates?

## Data
- Source: FRED.
- INDPRO: Industrial Production.
- CPIAUCSL: Consumer Price Index, seasonally adjusted.
- FEDFUNDS: Federal Funds Effective Rate.
- Transformed sample: January 1984–December 2007.
- December 1983 is downloaded to construct the first log change.
- Growth and inflation are monthly, not annualized.
- Saved raw files are reused on subsequent runs.

## Model
- Three-variable VAR with an intercept and six monthly lags.
- Variables are standardized before estimation.
- Conditional matrix-normal / inverse-Wishart prior.
- Prior coefficient means are zero.
- Lag prior row variances are (0.5 / lag)^2.
- Intercept prior row variance is 100.
- Covariance prior: IW(K+2, I).
- Prior settings are explicit and not optimized from the data.

## Structural identification
- Recursive ordering: output growth, inflation, interest rate.
- Output growth and inflation do not respond within the same month to the policy shock.
- The policy rate may respond contemporaneously to both.
- Identification is an assumption, not a consequence of MCMC.

## MCMC
- Chains: 4.
- Iterations per chain: 6000.
- Burn-in per chain: 2000.
- Retained draws per chain: 4000.
- Gibbs updates of coefficients and covariance matrices.
- Rank-normalized R-hat, bulk ESS, tail ESS, and trace plots.
- Diagnostics cover all parameters and selected IRF horizons.

## Impulse responses
- Horizon: 0–24 months.
- Each draw is normalized to a 0.25 percentage-point rate increase.
- Posterior medians and pointwise 95% credible intervals.
- Growth and inflation IRFs are in percentage points.
- Cumulative level IRFs are in 100 times log points.
- Unstable draws are retained and their fraction is reported.

## Run
Open the RStudio project and source blogpost11_all_process.R.
The first run needs internet access for packages and FRED data.

## Files
- data/raw/: saved FRED downloads.
- data/processed/: transformed modeling data.
- results/: posterior draws, diagnostics, settings, and tables.
- figures/: five exported PNG figures.

## Limitations
- Small recursive model; ordering assumptions are restrictive.
- Industrial production is not total GDP.
- Historical pre-crisis sample; effects may differ in later regimes.
- Results depend on prior choices and lag length.
- Lag-length and prior-sensitivity checks are not included here.
- Credible intervals are pointwise, not simultaneous bands.
- MCMC convergence does not establish identification validity.

## Links
- https://fred.stlouisfed.org/series/INDPRO
- https://fred.stlouisfed.org/series/CPIAUCSL
- https://fred.stlouisfed.org/series/FEDFUNDS
- Blog Post: https://liyujing-byte.github.io/website/blog/posts/post11/
- GitHub Repository: https://github.com/liyujing-byte/blogpost11_Bayesian_SVAR
