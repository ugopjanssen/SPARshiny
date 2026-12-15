# SPARshiny

Deep semi-parametric angular-radial (SPAR) models for multivariate extremes, in R with torch,
plus a Shiny app.

SPARshiny models how several variables behave together, including their rare extremes, such as
extreme rainfall, wind or river flow at several places, or in several variables, at once.
Each point is split into a size and a direction:
neural networks learn the threshold and the generalised Pareto tail in every direction, and the
directions are simulated by resampling, smoothed resampling or a GAN. The fitted model can
simulate millions of new points, so you can estimate how often rare combinations happen.

## Install

```r
install.packages("remotes")
remotes::install_github("ugopjanssen/SPARshiny")
```

SPARshiny uses the `torch` package. The first time you load torch it downloads its own files;
if asked, run `torch::install_torch()`.

## Quick start

```r
library(SPARshiny)

pp  <- preprocess_spar(discharge2d)               # scale each variable, centre on the geometric median
fit <- fit_spar(pp$Z, holdout = "block")          # fit, holding out a random 10% block of rows
chk <- check_spar(fit)                            # simulate and compare with the held-out rows
plot_check(chk, "tail")                           # GPD QQ, body, tail or overall
X.sim <- unpreprocess_spar(simulate_spar(fit, n = 1e6), pp)   # one million new points, original units

# compare with Heffernan-Tawn conditional extremes
cmp <- compare_ht(fit, q = 0.9)                   # one Heffernan-Tawn fit per conditioning variable
ht_table(cmp)                                     # alpha and beta for each
plot_compare_ht(cmp, 1:2, "scatter")              # or "chi"
```

The example data are raw weekly maxima of simulated river discharge: `discharge2d` (two
rivers, the app's example) and `discharge4d` (four rivers, in R only; to use it in the app,
save it with `write.csv()` and upload the file).

Positive variables (such as rainfall or wind speed) are mapped with log(exp(x) - 1)
before centring (after a small shift if they contain exact zeros); by default `preprocess_spar()`
treats a column as positive if all its values are 0 or above, or pass `positive = c(TRUE, FALSE, ...)`.

## The app

```r
SPARshiny::run_app()
```

Six steps: **Data** (upload a file or use the example), **Preprocess** (scaling and centring,
with strictly positive variables marked), **Fit** (settings and the fitted threshold, scale and
shape across directions), **Diagnostics** (plots against held-out data), **Results** (the
probability of simultaneous extremes, upper or lower tail, return levels and a download, all
in the original units) and **Compare** (SPARshiny against Heffernan-Tawn conditional
extremes).

## Authors

SPARshiny is a collaboration between Ugo Janssen (lead developer) and Callum Murphy-Barltrop,
as part of OpenEVT. The R torch package and the Shiny app build on the original deepSPAR code.
The method builds on Mackay et al. (2026) and Murphy-Barltrop et al. (2026); see
`vignette("methodology", package = "SPARshiny")` for the full references. The Heffernan-Tawn
code (`R/ht.R`) is Callum's, adapted from the texmex package, from
[github.com/callumbarltrop/SPAR](https://github.com/callumbarltrop/SPAR).

## Citing the package and app

If you use SPARshiny, or results from the app, in your work, please cite:

> Janssen, U. and Murphy-Barltrop, C. J. R. (2026). *SPARshiny: Deep semi-parametric
> angular-radial models for multivariate extremes*. R package version 0.3.0.
> <https://github.com/ugopjanssen/SPARshiny>

In BibTeX:

```bibtex
@Manual{SPARshiny,
  title  = {{SPARshiny}: Deep Semi-Parametric Angular-Radial Models for Multivariate Extremes},
  author = {Ugo Janssen and Callum J. R. Murphy-Barltrop},
  year   = {2026},
  note   = {R package version 0.3.0},
  url    = {https://github.com/ugopjanssen/SPARshiny},
}
```

In R, `citation("SPARshiny")` gives the same reference. Please also cite the papers the method
comes from:

- Mackay, E., Murphy-Barltrop, C. J. R., Richards, J. and Jonathan, P. (2026). Deep learning
  joint extremes of metocean variables using the SPAR model. *Journal of Offshore Mechanics
  and Arctic Engineering*, 148, 021201.
- Murphy-Barltrop, C. J. R., Richards, J., Poschlod, B., Sasse, A. and Zscheischler, J.
  (2026). Exploring climate change effects on concurrent floods and concurrent droughts via
  statistical deep learning. *Water Resources Research*. doi:10.1029/2026WR044519.
  
## Licence

SPARshiny is free to use for non-commercial purposes, such as research, teaching and personal projects, under the [PolyForm Noncommercial License 1.0.0](LICENSE). For commercial use, please contact [OpenEVT](https://openevt.org/).

## Use of AI

Claude Opus 5.5 (Anthropic), an AI assistant, was used extensively in developing SPARshiny,
including to write much of the code and documentation. The authors have checked the
generated code and take full responsibility for the package, the app and their results.
