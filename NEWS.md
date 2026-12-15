# SPARshiny (development version)

## Example data

* `discharge2d` now holds the raw weekly maxima for the Ammer and the Iller (all 78,250
  weeks), instead of a preprocessed 20,000-row subset. Run `preprocess_spar()` on it before
  fitting, as for your own data; the app's example button preprocesses it like an upload.
* New `discharge4d`: the same data for four rivers (Ammer, Iller, Lech, Loisach). It is in
  the package only, not behind the app's example button.

## Package renamed

* The package is now called SPARshiny (it was deepSPAR): use `library(SPARshiny)` and
  `SPARshiny::run_app()`. The app's memory option is now `SPARshiny.max_mb`. The
  method of Mackay et al. is still called deep SPAR in the documentation.

## Smoothed resampling: nudge sizes by cross-validation

* The nudge sizes (kappa for directions, h for the body's s) are now chosen from the
  data by leave-one-out likelihood cross-validation (`cv_nudge_sizes()`), separately for
  the tail and the body. Before, they were fixed values tuned on the discharge data
  (kappa = 500, h = 0.02 at 1,355 years) and scaled by the number of years.
* Only the points being smoothed are used: the choice no longer depends on years or
  observations per year, and the scaling rate now matches the number of variables.
* Cost: the search runs on random subsamples, so it adds about 5 seconds to a fit
  whatever the sample size. On the discharge data the held-out fit is as good as before
  (body slightly better); on simulated 4-variable daily data it is much better.
* `fit_spar()` gains `smooth.args` to fix tail.kappa, body.kappa or body.h by hand.
  The Fit summary in the app shows the chosen values.

## Preprocessing with exact zeros

* `preprocess_spar()` now accepts positive variables with exact zeros. For such a
  variable it uses log(exp(x / sigma + 0.005) - 1), so the log of 0 is never taken
  (`zero.shift`, default 0.005); positive variables without zeros are unchanged. The
  shifts are stored in `pp$shift`. By default, every column that is 0 or above now
  counts as positive.
* `unpreprocess_spar()` subtracts the shift again and sets positive variables that come
  out below 0 to 0, so simulations are never negative and can contain exact zeros. Fits
  saved before this change still convert back as before.
* App: the Preprocess tab ticks variables with zeros, marks them "positive, with zeros
  (shifted)", and only refuses ticked variables with negative values.

## Bug fix

* `fit_gpd()`: after the first training pass, the GPD network now keeps the weights from
  the epoch with the lowest validation loss, and the smaller-learning-rate restarts start
  from there. Before, as in the original Keras code, it kept the epoch before the best one.

## Documentation

* Both vignettes state that the data are treated as IID (no persistence, trend or
  seasonality).
* The app, both vignettes and `ht.R` credit texmex: the Heffernan-Tawn code is Callum's,
  adapted from texmex, and is not original to deepSPAR.

## App

* Results: the **event set** is now a synthetic record of every time step (body and tail)
  for a chosen number of years and any combination of variables, with Year and Step
  columns. It has its own settings and button, separate from the joint probability. A
  progress bar shows the years simulated so far, and a message says when it is ready.
* No formulas in the app: the Preprocess, Results and Compare cards describe the method in
  words and point to the methodology vignette, which has the formulas.
* Fit: with more than two variables, the parameter card is "Histograms of the estimated
  values" and the axis label is "Estimated value".

# deepSPAR 0.3.0

Changes after the meeting with Callum on 4 December 2026.

## New functions

* `return_curves()` and `plot_return_curves()`: joint return curves, the combinations
  (x, y) with Pr(X > x, Y > y) = 1 / (n_y T) (or the lower tail), estimated from a
  simulation of the fitted model. Adapted from Callum's `rainfall_return_curves.R`.
* `from_laplace()`: takes Heffernan-Tawn simulations from Laplace margins back to the
  data scale (empirical below the threshold quantile, GPD above).
* `ht_fit()` gains `constrain` and `v`: Callum's constrained fit (Keef et al., 2013).
  Unconstrained stays the default; v defaults to the larger of 10 and the largest value.

## App

* Results: a downloadable **event set** (every simulated time step with the chosen
  variables all beyond their N-year levels) and **return curves** for any pair.
* Compare: the scatter is on the original scale; the constrained Heffernan-Tawn fit is an
  advanced option.
* Diagnostics: body, tail and overall plots are in the original units.
* Log axes on the Compare scatter and the return curves, for skewed positive data.
* Neural networks are capped at 4 hidden layers and 64 neurons (128 for the GAN):
  larger networks did not fit better.
* A memory guard stops a step with a clear message before the app runs out of memory;
  set the limit with `options(deepSPAR.max_mb = ...)`.
* Clearer Results text (tiles, one-line maths) and axis titles that no longer overlap
  long numbers.
  
# deepSPAR 0.2.0

Changes following feedback from Callum Murphy-Barltrop.

## New functions

* `preprocess_spar()` and `unpreprocess_spar()`: divide each variable by its standard
  deviation, map strictly positive variables with log(exp(x) - 1), and centre the data
  on the joint geometric median (`geometric_median()`); and undo all of this.
* `ht_fit()`, `ht_simulate()` and `to_laplace()`: Heffernan-Tawn conditional extremes,
  fitted once per conditioning variable on Laplace margins, using Callum's code
  (`R/ht.R`, from github.com/callumbarltrop/SPAR).
* `compare_ht()`, `ht_table()` and `plot_compare_ht()`: compare deepSPAR with
  Heffernan-Tawn, with a three-panel simulation plot and chi(u) with one
  Heffernan-Tawn curve per conditioning variable.

## App

* New Preprocess tab, with the transformation written out and before/after plots.
  The model is fitted to the preprocessed data; results are shown in the original units.
* Fit: hold-out options are 10% random rows, a random 10% block of consecutive rows, the
  last 10%, or nothing; the number of hidden layers can be set; the fitted threshold, GPD scale 
  and shape are plotted across directions. Saved fits can no longer be uploaded.
* Diagnostics: plots only, no scores.
* Results: one Upper tail / Lower tail switch; the joint probability is written as an
  equation and stated to be for simultaneous extremes; return levels start at 1 year;
  the chi(u) plot and the model download are removed.
* Compare: rebuilt around Callum's Heffernan-Tawn code, with a short introduction to the
  model. No scores or return levels; texmex is no longer needed by the app.
* Data: unnamed columns become V1, V2, ...; one scatter plot for two variables.

## Fixes

* The GPD network now works with a single hidden layer.

# deepSPAR 0.1.0

* First version: fit_spar(), simulate_spar(), check_spar(), the Shiny app and the
  river example data.
