#' Weekly maximum river discharge for two rivers (example data)
#'
#' Weekly maxima of simulated river discharge for the Ammer and the Iller, in their original
#' (raw) units (m³/s), not preprocessed. These are the first two columns of [discharge4d], and the
#' data loaded by the app's "Or use example data" button. Pass them through
#' [preprocess_spar()] before fitting.
#'
#' @format A data frame with 78,250 rows (about 1,505 years of weekly values) and 2 columns:
#' \describe{
#'   \item{ammer_q_wm}{Ammer, weekly maximum discharge (m³/s).}
#'   \item{iller_q_wm}{Iller, weekly maximum discharge (m³/s).}
#' }
#' @source Hydro-SMILE ensemble discharge simulations for the period 2010-2039, as used in
#'   Murphy-Barltrop et al. (2026), Exploring climate change effects on concurrent floods and
#'   concurrent droughts via statistical deep learning, *Water Resources Research*.
#' @seealso [discharge4d] for all four rivers.
"discharge2d"

#' Weekly maximum river discharge for four rivers (example data)
#'
#' Weekly maxima of simulated river discharge for the Ammer, Iller, Lech and Loisach, in their
#' original (raw) units (m³/s), not preprocessed. It is included in the package to try the model in
#' four dimensions, but is not offered by the app's example button: to use it in the app,
#' save it as a file first, e.g. `write.csv(discharge4d, "discharge4d.csv", row.names = FALSE)`,
#' and upload that.
#'
#' @format A data frame with 78,250 rows (about 1,505 years of weekly values) and 4 columns:
#' \describe{
#'   \item{ammer_q_wm}{Ammer, weekly maximum discharge (m³/s).}
#'   \item{iller_q_wm}{Iller, weekly maximum discharge (m³/s).}
#'   \item{lech_q_wm}{Lech, weekly maximum discharge (m³/s).}
#'   \item{loisach_q_wm}{Loisach, weekly maximum discharge (m³/s).}
#' }
#' @source As for [discharge2d].
#' @seealso [discharge2d] for the Ammer and Iller only.
"discharge4d"
