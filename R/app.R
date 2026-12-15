# Shiny app -----------------------------------------------------------------------------
#
# run_app() opens the app. Every page has inputs on the left and plots on the right.
# Pages: 1 Data, 2 Preprocess, 3 Fit, 4 Diagnostics, 5 Results, 6 Compare, About.

#' Open the SPARshiny app
#'
#' @param ... Passed to shiny::shinyApp(), e.g. options = list(launch.browser = TRUE).
#' @param launch.browser Open the app in your web browser (default `TRUE`). Use `FALSE` to open it in the RStudio window instead.
#' @export
run_app <- function(launch.browser = TRUE, ...) {
  options(shiny.maxRequestSize = 500 * 1024^2)   # allow uploads up to 500 MB (fits and large data sets)
  addResourcePath("deepspar", system.file("app", "www", package = "SPARshiny"))
  shinyApp(ui = app_ui(), server = app_server,
           options = list(launch.browser = launch.browser), ...)
}

#' App look: colours and fonts (internal)
#' @noRd
app_theme <- function() {
  apple <- bslib::font_collection("-apple-system", "BlinkMacSystemFont", "SF Pro Text",
                                  "Inter", "Helvetica Neue", "Arial", "sans-serif")
  bslib::bs_theme(
    version = 5,
    bg = "#FFFFFF", fg = "#1C1C1E",
    primary = "#007AFF", secondary = "#8E8E93",
    success = "#34C759", warning = "#FF9500", danger = "#FF3B30",
    base_font = apple, heading_font = apple,
    "border-radius" = "12px",
    "navbar-bg" = "#0F172A"
  )
}

#' Plot style for the app: light axes, horizontal numbers, no heavy box (internal)
#' @noRd
app_par <- function() {
  par(fg = "#C7C7CC")                     # light axes and boxes (this also changes col...)
  par(col = "#1C1C1E", col.axis = "#6E6E73", col.lab = "#3A3A3C", col.main = "#1C1C1E",
      font.main = 1, las = 1, tcl = -0.2, mgp = c(2.4, 0.6, 0), bty = "l")   # ...so reset col here
}

#' Memory guard: refuse a step whose estimated memory, plus what R already uses, is over the limit (internal)
#'
#' The limit is getOption("SPARshiny.max_mb", 2000) MB. On a small server, set it lower
#' before starting the app, e.g. options(SPARshiny.max_mb = 1000).
#' @noRd
mem_check <- function(mb_needed, what) {
  used <- sum(gc(verbose = FALSE)[, 2])                     # MB that R is using now
  limit <- getOption("SPARshiny.max_mb", 2000)
  if (used + mb_needed > limit) {
    showNotification(sprintf(paste("Not enough memory for %s: it needs about %.0f MB and about %.0f MB",
                                   "are left. Try fewer points to simulate or fewer variables."),
                             what, mb_needed, max(0, limit - used)), type = "error", duration = NULL)
    return(FALSE)
  }
  TRUE
}

#' App layout: one tab per step along the top (internal)
#' @noRd
app_ui <- function() {
  bslib::page_navbar(
    title = tags$span(tags$img(src = "deepspar/openevt_logo.png", alt = "OpenEVT"),
                      tags$span(class = "brand-divider"), "SPARshiny"),
    window_title = "SPARshiny",
    header = tags$head(tags$link(rel = "stylesheet", href = paste0("deepspar/styles.css?v=",
                                                                   as.integer(file.mtime(system.file("app", "www", "styles.css", package = "SPARshiny")))))),
    id = "tabs",
    theme = app_theme(),
    fillable = FALSE,
    bslib::nav_panel("1  Data", data_ui()),
    bslib::nav_panel("2  Preprocess", prep_ui()),
    bslib::nav_panel("3  Fit", fit_ui()),
    bslib::nav_panel("4  Diagnostics", diag_ui()),
    bslib::nav_panel("5  Results", results_ui()),
    bslib::nav_panel("6  Compare", compare_ui()),
    bslib::nav_spacer(),
    bslib::nav_panel("About", about_ui())
  )
}

#' Data page: inputs in the left sidebar, plots on the right (internal)
#' @noRd
data_ui <- function() {
  bslib::layout_sidebar(
    sidebar = bslib::sidebar(
      title = "Your data", width = 340,
      fileInput("file", "Upload data (.csv or .rds)", accept = c(".csv", ".rds")),
      actionButton("example_btn", "Or use example data", icon = icon("table")),
      hr(),
      uiOutput("columns_ui"),
      numericInput("n_y", "Observations per year", value = 52, min = 1),
      helpText("One row per time step, in time order; one column per variable.",
               "Scaling and centring happen on the next tab."),
    ),
    bslib::card(
      bslib::card_header("Summary"),
      verbatimTextOutput("data_summary")
    ),
    bslib::card(
      full_screen = TRUE,
      bslib::card_header("Scatter plot (up to 3,000 points)"),
      plotOutput("data_pairs", height = "620px", width = "620px")
    ),
    bslib::card(
      full_screen = TRUE,
      bslib::card_header("Distribution of each variable"),
      plotOutput("data_hist", height = "260px")
    )
  )
}

#' Preprocess page: which variables are positive on the left, the transformation on the right (internal)
#' @noRd
prep_ui <- function() {
  bslib::layout_sidebar(
    sidebar = bslib::sidebar(
      title = "Preprocess", width = 340,
      checkboxInput("prep_on", "Preprocess before fitting (recommended)", value = TRUE),
      uiOutput("prep_pos_ui"),
      helpText("Tick the variables that cannot be negative, such as rainfall or wind speed.",
               "Variables with exact zeros are shifted slightly so the transformation still works.",
               "Variables with any value below 0 are treated as real-valued.",
               "Results are always shown back in the original units.",
               "Full details of the preprocessing are in the methodology guide, section 'Preprocessing'.")
    ),
    bslib::card(
      bslib::card_header("The transformation"),
      uiOutput("prep_text"),
      tableOutput("prep_table")
    ),
    bslib::card(
      full_screen = TRUE,
      bslib::card_header("Each variable before (top, grey) and after (bottom, blue)"),
      plotOutput("prep_plot", height = "480px", width = "100%")
    )
  )
}

#' Fit page: settings in the left sidebar, fit summary and the fitted parameters on the right (internal)
#' @noRd
fit_ui <- function() {
  methods <- c("Smoothed resampling" = "smoothed", "Resampling" = "resampling", "GAN (slow)" = "GAN")
  bslib::layout_sidebar(
    sidebar = bslib::sidebar(
      title = "Model settings", width = 340,
      sliderInput("tau", "Threshold quantile (tau)", min = 0.6, max = 0.95, value = 0.8, step = 0.01),
      helpText("Points above the threshold are treated as extreme: about 1 - tau of the data."),
      radioButtons("holdout", "Hold out for checking the fit",
                   choices = c("Random 10% (scattered rows)"         = "random",
                               "Random 10% block (consecutive rows)" = "block",
                               "Last 10%"                            = "last",
                               "Nothing (fit on everything)"         = "none"),
                   selected = "block"),
      helpText("With data that run in time, neighbouring rows are alike, so scattered rows",
               "make the check look better than it is. A block avoids that."),
      selectInput("tail_method", "Extreme directions (tail)", methods),
      selectInput("body_method", "Everything below the threshold (body)", methods),
      numericInput("seed", "Random seed", value = 1, min = 1),
      bslib::accordion(
        open = FALSE,
        bslib::accordion_panel(
          "Neural network settings (advanced)",
          helpText("The defaults work well for most data. Change these only if you know why."),
          numericInput("nn_layers", "Threshold and GPD networks: hidden layers", value = 3, min = 1, max = 4),
          numericInput("nn_units", "Threshold and GPD networks: neurons per layer", value = 16, min = 2, max = 64),
          numericInput("gan_layers", "GAN networks: hidden layers", value = 3, min = 1, max = 4),
          numericInput("gan_units", "GAN networks: neurons per layer", value = 64, min = 2, max = 128),
          helpText("The GAN settings are only used when a GAN is picked above. Limits: 4 layers,",
                   "64 neurons (threshold and GPD) and 128 (GAN); larger networks did not fit better.")
        )
      ),
      actionButton("fit_btn", "Fit the model", class = "btn-primary", icon = icon("play"))
    ),
    bslib::card(
      bslib::card_header("Fit summary"),
      verbatimTextOutput("fit_summary")
    ),
    bslib::card(
      full_screen = TRUE,
      bslib::card_header(textOutput("fit_pars_title", inline = TRUE)),
      plotOutput("fit_pars", height = "380px", width = "100%"),
      helpText("With two variables, the angle gives the direction: 0 is only the first variable large,",
               "pi/2 only the second, and pi/4 both large together. With more variables, the",
               "histograms show the spread of the estimated values. A shape below 0 means",
               "the tail has an upper limit in that direction.")
    )
  )
}

#' Diagnostics page: check settings on the left, the 4 main plots on the right (internal)
#' @noRd
diag_ui <- function() {
  bslib::layout_sidebar(
    sidebar = bslib::sidebar(
      title = "Check the fit", width = 340,
      radioButtons("check_data", "Compare the model with",
                   choices = c("The held-out data" = "test", "The fitting data" = "train")),
      selectInput("n_sim", "Points to simulate",
                  choices = c("100,000 (quick)" = 1e5, "1,000,000 (thorough)" = 1e6)),
      helpText("The held-out data were never used for fitting, so they are the fairer test.",
               "Plots are in the original units; the GPD QQ plot is on the exponential scale."),
      actionButton("check_btn", "Run checks", class = "btn-primary", icon = icon("magnifying-glass"))
    ),
    bslib::navset_card_tab(
      full_screen = TRUE,
      title = "Main diagnostics",
      bslib::nav_panel("GPD QQ", plotOutput("diag_qq", height = "550px", width = "550px")),
      bslib::nav_panel("Body", plotOutput("diag_body", height = "800px", width = "800px")),
      bslib::nav_panel("Tail", plotOutput("diag_tail", height = "800px", width = "800px")),
      bslib::nav_panel("Overall", plotOutput("diag_overall", height = "800px", width = "800px"))
    )
  )
}

#' Results page: questions and downloads on the left, answers and plots on the right (internal)
#' @noRd
results_ui <- function() {
  bslib::layout_sidebar(
    sidebar = bslib::sidebar(
      title = "Results", width = 340,
      selectInput("res_n_sim", "Points to simulate",
                  choices = c("1,000,000" = 1e6, "100,000 (quick)" = 1e5)),
      actionButton("sim_btn", "Simulate", class = "btn-primary", icon = icon("dice")),
      hr(),
      radioButtons("res_tail", "Tail", inline = TRUE,
                   choices = c("Upper tail" = "upper", "Lower tail" = "lower")),
      helpText("Used for both the joint probability and the return levels."),
      uiOutput("res_vars_ui"),
      numericInput("res_period", "Each beyond its own N-year level, N =", value = 100, min = 1),
      hr(),
      downloadButton("dl_sim", "Simulated data (CSV)"),
      hr(),
      h5("Event set"),
      helpText("A synthetic record of any length, separate from the joint probability above."),
      numericInput("ev_years", "Years to simulate", value = 1000, min = 1, step = 100),
      uiOutput("ev_vars_ui"),
      actionButton("ev_btn", "Simulate event set", class = "btn-primary", icon = icon("calendar")),
      div(style = "margin-top: 10px;", downloadButton("dl_events", "Event set (CSV)"))
    ),
    bslib::card(
      bslib::card_header("How often do they happen simultaneously?"),
      uiOutput("res_answer")
    ),
    bslib::card(
      full_screen = TRUE,
      bslib::card_header("Return curves: combinations with the same joint return period"),
      uiOutput("res_rc_pair_ui"),
      plotOutput("res_rc", height = "620px", width = "680px"),
      helpText("Each curve joins the points (x, y) where both variables are beyond x and y at the same",
               "time once every N years on average. The dashed curve is estimated from the data alone.")
    ),
    bslib::card(
      full_screen = TRUE,
      bslib::card_header("Return levels: data (points) and model (curve)"),
      plotOutput("res_rl", height = "650px", width = "100%")
    ),
    bslib::card(
      bslib::card_header("Event set: a simulated record of every time step"),
      uiOutput("res_events_info"),
      div(class = "event-table", tableOutput("res_events_head"))
    )
  )
}

#' Compare page: SPARshiny against Heffernan-Tawn conditional extremes (internal)
#' @noRd
compare_ui <- function() {
  bslib::layout_sidebar(
    sidebar = bslib::sidebar(
      title = "Compare", width = 340,
      p(class = "text-muted",
        "Fits Heffernan-Tawn conditional extremes to the same data as SPARshiny, once",
        "conditioning on each variable, and simulates from both models."),
      sliderInput("cmp_q", "Heffernan-Tawn threshold quantile", min = 0.8, max = 0.98,
                  value = 0.9, step = 0.01),
      selectInput("cmp_n_sim", "Points to simulate (each model)",
                  choices = c("100,000" = 1e5, "200,000" = 2e5)),
      bslib::accordion(
        open = FALSE,
        bslib::accordion_panel(
          "Heffernan-Tawn settings (advanced)",
          checkboxInput("cmp_constrain", "Constrained fit (Keef et al., 2013)", value = FALSE),
          helpText("Keeps the fitted model within the limits of perfect positive and negative",
                   "dependence. More correct in theory, but 3 to 8 times slower.")
        )
      ),
      actionButton("cmp_btn", "Fit and compare", class = "btn-primary", icon = icon("scale-balanced")),
      hr(),
      uiOutput("cmp_pair_ui"),
      checkboxInput("cmp_log", "Log axes (only for data above 0)", value = FALSE),
      helpText("The simulation plots are in the original units of the data. chi(q) only",
               "depends on ranks, so it is the same on any scale.")
    ),
    bslib::card(
      bslib::card_header("The Heffernan-Tawn model"),
      uiOutput("cmp_intro"),
      tableOutput("cmp_params")
    ),
    bslib::navset_card_tab(
      full_screen = TRUE,
      title = "Side by side",
      bslib::nav_panel("Simulations", plotOutput("cmp_scatter", height = "460px", width = "100%")),
      bslib::nav_panel("\u03c7(q)", plotOutput("cmp_chi", height = "480px", width = "640px"))
    )
  )
}

#' About page: what SPARshiny is, how to use the app, credits (internal)
#' @noRd
about_ui <- function() {
  div(
    style = "max-width: 1100px; margin: 24px auto; padding: 0 16px;",
    bslib::layout_columns(
      col_widths = c(6, 6, 6, 6),
      bslib::card(
        bslib::card_header("What is SPARshiny?"),
        p("SPARshiny models how several variables behave together, including their rare extremes,",
          "such as extreme rainfall, wind or river flow occurring at several places,",
          "or in several variables, at once."),
        p("Each data point is split into a size (its distance from the centre) and a direction.",
          "Neural networks learn how large an extreme is in each direction, and the directions",
          "themselves are simulated by resampling, smoothed resampling or a GAN."),
        p("The fitted model can then simulate millions of new points, so you can ask how often",
          "rare combinations happen, even ones never seen in the data.")
      ),
      bslib::card(
        bslib::card_header("How to use the app"),
        tags$ol(
          tags$li(strong("Data: "), "upload a .csv or .rds file and tick the variables to model."),
          tags$li(strong("Preprocess: "), "mark positive variables; the data are scaled and centred."),
          tags$li(strong("Fit: "), "choose the settings and press Fit."),
          tags$li(strong("Diagnostics: "), "check the fit on data the model never saw."),
          tags$li(strong("Results: "), "simulate, then ask how often extremes happen together."),
          tags$li(strong("Compare: "), "fit Heffernan-Tawn conditional extremes and compare both models.")
        ),
        p(class = "text-muted",
          "The settings on the Fit tab are for the next fit. The fit summary shows the model in use.")
      ),
      bslib::card(
        bslib::card_header("Documentation"),
        p("Two guides come with the package:"),
        tags$ul(
          tags$li(strong("Methodology: "), "what the model does, step by step, with references."),
          tags$li(strong("App guide: "), "each tab, how to read the results, troubleshooting and a glossary.")
        ),
        p("In R: ", code('vignette("methodology", package = "SPARshiny")'), " and ",
          code('vignette("app-guide", package = "SPARshiny")'), "."),
        p(class = "text-muted", "They will also be on the SPARshiny website once it is online.")
      ),
      bslib::card(
        bslib::card_header("Credits"),
        p("SPARshiny is a collaboration between Ugo Janssen (lead developer) and Callum",
          "Murphy-Barltrop, as part of OpenEVT. The R package and this app build on the",
          "original deepSPAR code."),
        p(strong("Citing SPARshiny."), "If you use SPARshiny, or results from this app, please cite:"),
        p(class = "small", "Janssen, U. and Murphy-Barltrop, C. J. R. (2026).",
          em("SPARshiny: Deep semi-parametric angular-radial models for multivariate extremes."),
          "R package version 0.3.0.",
          tags$a(href = "https://github.com/ugopjanssen/SPARshiny", target = "_blank",
                 "github.com/ugopjanssen/SPARshiny")),
        p("Please also cite Mackay et al. (2026) and Murphy-Barltrop et al. (2026), the papers",
          "the method comes from; the full references are in the methodology guide."),
        p(strong("Use of AI."), "Claude Opus 5.5 (Anthropic), an AI assistant, was used extensively",
          "in developing SPARshiny, including to write much of the code and documentation. The",
          "authors have checked the generated code and take full responsibility for the package,",
          "the app and their results."),
        p(class = "text-muted", "Version ", as.character(utils::packageVersion("SPARshiny")))
      )
    )
  )
}

#' App logic (internal)
#' @noRd
app_server <- function(input, output, session) {



  # Data page -------------------------------------------------------------------------

  raw <- reactiveVal(NULL)

  observeEvent(input$file, {
    ext <- tolower(sub(".*\\.", "", input$file$name))
    if (!ext %in% c("csv", "rds")) {
      showNotification("Please upload a .csv or .rds file", type = "error")
      return()
    }
    if (!mem_check(input$file$size / 1e6 * 10, "this file")) return()
    df <- if (ext == "csv") utils::read.csv(input$file$datapath) else readRDS(input$file$datapath)
    df <- as.data.frame(df)                                 # a matrix becomes a data frame
    bad <- is.na(names(df)) | names(df) == ""
    names(df)[bad] <- paste0("V", which(bad))               # unnamed columns become V1, V2, ...
    raw(df)
  })

  observeEvent(input$example_btn, {
    e <- new.env()
    utils::data("discharge2d", package = "SPARshiny", envir = e)
    raw(e$discharge2d)
    updateNumericInput(session, "n_y", value = 52)
    showNotification("Loaded the example data: 2 rivers, 78,250 weekly maxima (raw values)", type = "message")
  })

  output$columns_ui <- renderUI({
    req(raw())
    num <- names(raw())[sapply(raw(), is.numeric)]
    checkboxGroupInput("cols", "Variables to model", choices = num, selected = num)
  })

  X <- reactive({
    req(input$cols)
    validate(need(length(input$cols) >= 2, "Pick at least two variables"))
    x <- as.matrix(raw()[, input$cols, drop = FALSE])
    n.na <- colSums(is.na(x))
    validate(need(all(n.na == 0), paste0(
      "Missing values in ", paste0(names(n.na)[n.na > 0], " (", n.na[n.na > 0], ")", collapse = ", "),
      ". Remove or fill them in before uploading: see the app guide, section 'Missing values'.")))
    x
  })

  output$data_summary <- renderPrint({
    x <- X()
    cat(nrow(x), "rows,", ncol(x), "variables, about", round(nrow(x) / input$n_y), "years\n\n")
    print(summary(x))
  })

  output$data_pairs <- renderPlot({
    app_par()
    x <- X()
    idx <- sample(nrow(x), min(3000, nrow(x)))
    if (ncol(x) == 2) {                                       # two variables: one plain scatter
      plot(x[idx, 1], x[idx, 2], pch = 16, cex = 0.5, col = rgb(0.2, 0.2, 0.2, 0.4),
           xlab = colnames(x)[1], ylab = colnames(x)[2])
    } else {                                                  # more: every pair
      pairs(x[idx, ], pch = 16, cex = 0.4, col = rgb(0.2, 0.2, 0.2, 0.4), cex.labels = 1.3, gap = 0.5)
    }
  }, res = 110)

  output$data_hist <- renderPlot({
    app_par()
    x <- X()
    old <- par(mfrow = c(1, ncol(x)), mar = c(3, 4, 2, 1))
    on.exit(par(old))
    for (j in seq_len(ncol(x))) {
      hist(x[, j], breaks = 50, main = colnames(x)[j], xlab = "", ylab = "", col = "#007AFF",
           border = "white", cex.main = 1.1)
    }
  }, res = 110)

  # Preprocess page -------------------------------------------------------------------

  output$prep_pos_ui <- renderUI({
    x <- X()
    pos <- colnames(x)[apply(x >= 0, 2, all)]                 # tick the ones that are all 0 or above
    checkboxGroupInput("prep_pos", "Positive variables (0 or above)", choices = colnames(x), selected = pos)
  })

  pp <- reactive({                                            # NULL when preprocessing is off
    x <- X()
    if (!isTRUE(input$prep_on)) return(NULL)
    pos <- colnames(x) %in% input$prep_pos
    validate(need(!any(pos & apply(x < 0, 2, any)),
                  "A ticked variable has values below 0: untick it."))
    preprocess_spar(x, positive = pos)
  })

  output$prep_text <- renderUI({
    validate(need(pp(), "Preprocessing is off: the model will be fitted to the data as they are."))
    tagList(
      p("Each variable is divided by its standard deviation, so all variables are on the same scale.",
        "Positive variables are also stretched near 0, so they can take any value; their",
        "large values are left almost unchanged. A positive variable with exact zeros is first",
        "shifted up by a small amount, so the zeros can be transformed too; simulated values are",
        "never below 0."),
      p("Then all variables are shifted together so that the centre of the data (their geometric",
        "median) is at the origin."),
      p(strong("Full details, with the formulas and the reasons for each step, are in the methodology"),
        strong("guide, section 'Preprocessing':"), code('vignette("methodology", package = "SPARshiny")'), ".")
    )
  })

  output$prep_table <- renderTable({
    req(pp())
    p <- pp()
    data.frame(Variable = names(p$sigma),
               Type = ifelse(!p$positive, "real-valued",
                             ifelse(p$shift > 0, "positive, with zeros (shifted)", "positive")),
               `Standard deviation` = p$sigma,
               `Median shift` = p$centre, check.names = FALSE)
  }, digits = 3)

  output$prep_plot <- renderPlot({
    req(pp())
    app_par()
    x <- X()
    z <- pp()$Z
    old <- par(mfrow = c(2, ncol(x)), mar = c(3, 4, 2, 1))
    on.exit(par(old))
    for (j in seq_len(ncol(x)))
      hist(x[, j], breaks = 50, main = colnames(x)[j], xlab = "", ylab = "",
           col = col_obs(), border = "white")
    for (j in seq_len(ncol(z))) {
      hist(z[, j], breaks = 50, main = paste(colnames(z)[j], "(preprocessed)"), xlab = "", ylab = "",
           col = col_sim(), border = "white")
      abline(v = 0, lty = 2)
    }
  }, res = 110)

  # Fit page --------------------------------------------------------------------------

  fit <- reactiveVal(NULL)
  fit.time <- reactiveVal(NULL)

  observeEvent(input$fit_btn, {
    if (is.null(raw()) || length(input$cols) < 2) {
      showNotification("Upload data and pick at least two variables on the Data tab first",
                       type = "warning")
      return()
    }
    lim <- c(nn_layers = 4, nn_units = 64, gan_layers = 4, gan_units = 128)   # network size limits
    vals <- sapply(names(lim), function(k) input[[k]])
    if (any(is.na(vals)) || any(vals > lim) || any(vals < 1)) {
      showNotification("Neural network settings: at most 4 hidden layers, 64 neurons per layer for the
                        threshold and GPD, and 128 for the GAN.", type = "warning")
      return()
    }
    if (!mem_check(nrow(X()) * ncol(X()) * 8 / 1e6 * 20, "this fit")) return()
    p <- tryCatch(pp(), error = function(e) "bad")          # preprocessing settings (NULL if off)
    if (identical(p, "bad")) {
      showNotification("Fix the Preprocess tab first: a ticked variable has values below 0",
                       type = "warning")
      return()
    }
    Z <- if (is.null(p)) X() else p$Z                       # the data the model is fitted to
    set.seed(input$seed)
    torch_manual_seed(input$seed)
    t0 <- Sys.time()
    f <- tryCatch(
      withProgress(message = "Fitting", value = 0, {
        fit_spar(Z, tau = input$tau, n_y = input$n_y, holdout = input$holdout,
                 tail.method = input$tail_method, body.method = input$body_method,
                 nn.nunits = rep(input$nn_units, input$nn_layers),
                 gan.args = list(n.hidden = input$gan_layers, n.units = input$gan_units),
                 verbose = FALSE,
                 progress = function(i, msg) setProgress(value = (i - 1) / 4, detail = msg))
      }),
      error = function(e) {
        showNotification(paste("Fit failed:", conditionMessage(e)), type = "error", duration = NULL)
        NULL
      })
    if (!is.null(f)) {
      f$pp <- p                                             # keep the settings to go back to original units
      fit(f)
      fit.time(paste("Fitted in", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "minutes"))
      showNotification("Model fitted", type = "message")
    }
  })

  output$fit_summary <- renderPrint({
    validate(need(fit(), "Choose the settings on the left and press 'Fit the model'."))
    f <- fit()
    s <- f$settings
    xi <- nn_predict(f$gpd, f$W[f$R > f$u, , drop = FALSE])[, 2]
    cat(fit.time(), "\n\n")
    cat("Rows used for fitting:", nrow(f$X), "\n")
    cat("Rows held out:", if (is.null(f$X.test)) 0 else nrow(f$X.test), "(", s$holdout, ")\n")
    cat("Preprocessed:", if (is.null(f$pp)) "no" else
      paste0("yes (positive: ",
             if (any(f$pp$positive)) paste(names(which(f$pp$positive)), collapse = ", ") else "none", ")"),
      "\n")
    cat("Threshold quantile:", s$tau, "| share above the threshold:", round(mean(f$R > f$u), 3), "\n")
    cat("Tail directions:", s$tail.method, "| body:", s$body.method, "\n")
    if (s$tail.method == "smoothed" || s$body.method == "smoothed")
      cat("Smoothing (chosen by cross-validation):",
          if (s$tail.method == "smoothed") paste("tail kappa", signif(f$tail$kappa, 3)),
          if (s$tail.method == "smoothed" && s$body.method == "smoothed") "|",
          if (s$body.method == "smoothed") paste("body kappa", signif(f$body$kappa, 3), "and h", signif(f$body$h, 3)),
          "\n")
    cat("GPD shape: from", round(min(xi), 3), "to", round(max(xi), 3),
        if (min(xi) < 0) "(negative in some directions: the tail has an upper limit there)" else "", "\n")
  })

  output$fit_pars_title <- renderText({
    if (!is.null(fit()) && ncol(fit()$X) > 2) "Histograms of the estimated values"
    else "The fitted model across directions"
  })

  output$fit_pars <- renderPlot({
    req(fit())
    app_par()
    plot_gpd_params(fit())
  }, res = 100)

  # Diagnostics page ------------------------------------------------------------------

  chk <- reactiveVal(NULL)
  observeEvent(fit(), chk(NULL))          # a new fit clears old checks

  observeEvent(input$check_btn, {
    if (is.null(fit())) {
      showNotification("Fit a model on the Fit tab first", type = "warning")
      return()
    }
    if (input$check_data == "test" && is.null(fit()$X.test)) {
      showNotification("This model was fitted on everything, so there are no held-out years",
                       type = "warning")
      return()
    }
    if (!mem_check(as.numeric(input$n_sim) * ncol(fit()$X) * 8 / 1e6 * 12, "these checks")) return()
    set.seed(input$seed)
    withProgress(message = "Simulating", value = 0.3, {
      chk(check_spar(fit(), data = input$check_data, n.sim = as.numeric(input$n_sim)))
    })
  })

  output$diag_qq      <- renderPlot({ validate(need(chk(), "Press 'Run checks'.")); app_par(); plot_check(chk(), "gpd_qq") },  res = 110)
  output$diag_body    <- renderPlot({ req(chk()); app_par(); plot_check(chk(), "body") },    res = 90)
  output$diag_tail    <- renderPlot({ req(chk()); app_par(); plot_check(chk(), "tail") },    res = 90)
  output$diag_overall <- renderPlot({ req(chk()); app_par(); plot_check(chk(), "overall") }, res = 90)

  # Results page ----------------------------------------------------------------------

  sim <- reactiveVal(NULL)
  observeEvent(fit(), sim(NULL))          # a new fit clears old simulations

  to_orig <- function(Z) {                                  # back to original units, if preprocessed
    p <- fit()$pp
    if (is.null(p)) Z else unpreprocess_spar(Z, p)
  }

  observeEvent(input$sim_btn, {
    if (is.null(fit())) {
      showNotification("Fit a model on the Fit tab first", type = "warning")
      return()
    }
    if (!mem_check(as.numeric(input$res_n_sim) * ncol(fit()$X) * 8 / 1e6 * 8, "this simulation")) return()
    set.seed(input$seed)
    withProgress(message = "Simulating", value = 0.5, {
      sim(to_orig(simulate_spar(fit(), as.numeric(input$res_n_sim))))
    })
  })

  obs.all <- reactive({
    req(fit())
    to_orig(rbind(fit()$X, fit()$X.test))   # all the data, in original units
  })

  output$res_vars_ui <- renderUI({
    req(fit())
    v <- colnames(fit()$X)
    checkboxGroupInput("res_vars", "Probability of joint simultaneous extremes: which variables?",
                       choices = v, selected = v[1:2])
  })

  output$res_answer <- renderUI({
    validate(need(sim(), "Press 'Simulate' to get results from the fitted model."))
    req(input$res_vars)
    validate(need(length(input$res_vars) >= 2, "Tick at least two variables."))
    upper <- input$res_tail == "upper"
    v <- input$res_vars
    s <- sim()[, v, drop = FALSE]
    k <- ncol(s)
    n_y <- fit()$settings$n_y
    N <- input$res_period
    p.one <- 1 / (N * n_y)                                    # chance for one variable per time step
    levels <- apply(s, 2, stats::quantile, probs = if (upper) 1 - p.one else p.one)
    beyond <- if (upper) sweep(s, 2, levels, ">") else sweep(s, 2, levels, "<")
    prob <- mean(rowSums(beyond) == k)                        # chance all are beyond, at the same time step
    rp.ind <- 1 / (p.one^k * n_y)                             # if the variables were independent
    fmt <- function(x) format(signif(x, 3), big.mark = ",", scientific = FALSE, trim = TRUE)

    if (prob > 0) {
      rp <- 1 / (prob * n_y)
      model.value <- paste("1 in", fmt(rp))
      model.sub <- "years"
      ratio <- rp.ind / rp
      ratio.value <- paste0(fmt(if (ratio >= 1) ratio else 1 / ratio), "\u00d7")
      ratio.sub <- if (ratio >= 1) "more often than if independent" else "less often than if independent"
    } else {
      model.value <- paste("> 1 in", fmt(nrow(s) / n_y))
      model.sub <- "years (never seen in the simulation)"
      ratio.value <- "\u2013"
      ratio.sub <- "not enough simulated events"
    }

    both <- if (k == 2) "both" else paste("all", k)
    names.chips <- lapply(seq_len(k), function(i)
      tagList(if (i > 1) (if (i == k) " and " else ", "), span(class = "chip", v[i])))

    and_join <- function(x) if (length(x) <= 2) paste(x, collapse = " and ") else
      paste0(paste(x[-length(x)], collapse = ", "), " and ", x[length(x)])
    lev <- and_join(paste0(v, " ", round(levels, 2)))

    div(
      div(class = "answer-question",
          "Each of ", names.chips, if (upper) " above" else " below", " its own ",
          strong(paste0(N, "-year level,")), " simultaneously"),
      div(class = "answer-stats",
          div(class = "stat stat-main",
              div(class = "stat-label", "SPARshiny"),
              div(class = "stat-value", model.value),
              div(class = "stat-sub", model.sub)),
          div(class = "stat",
              div(class = "stat-label", "If independent"),
              div(class = "stat-value", paste("1 in", fmt(rp.ind))),
              div(class = "stat-sub", "years")),
          div(class = "stat",
              div(class = "stat-label", "Effect of dependence"),
              div(class = "stat-value", ratio.value),
              div(class = "stat-sub", ratio.sub))),
      div(class = "answer-math",
          p(paste0("The ", N, "-year levels, in your units: ", lev, ".")),
          p(paste0("'Simultaneously' means ", both, " at the same time step, not just in the same year.",
                   " The methodology guide, section 'Using the simulation', has the formulas.")))
    )
  })

  output$res_rl <- renderPlot({
    req(sim())
    app_par()
    plot_return_levels(obs.all(), list(SPARshiny = sim()), upper = input$res_tail == "upper",
                       n_y = fit()$settings$n_y, label.obs = "Data", cols = "#007AFF")
  }, res = 100)

  output$dl_sim <- downloadHandler(
    filename = "deepspar_simulation.csv",
    content = function(file) {
      req(sim())
      utils::write.csv(sim(), file, row.names = FALSE)
    })

  # Event set: a synthetic record of every time step for a chosen number of years.
  # Separate from the joint probability: it has its own button and its own simulation.
  ev <- reactiveVal(NULL)
  observeEvent(fit(), ev(NULL))           # a new fit clears the old event set

  output$ev_vars_ui <- renderUI({
    req(fit())
    v <- colnames(fit()$X)
    checkboxGroupInput("ev_vars", "Variables in the event set", choices = v, selected = v)
  })

  observeEvent(input$ev_btn, {
    if (is.null(fit())) {
      showNotification("Fit a model on the Fit tab first", type = "warning")
      return()
    }
    n_y <- round(fit()$settings$n_y)
    years <- input$ev_years
    if (is.na(years) || years < 1 || years != round(years)) {
      showNotification("Years to simulate: a whole number, 1 or more", type = "warning")
      return()
    }
    n <- years * n_y
    if (!mem_check(n * ncol(fit()$X) * 8 / 1e6 * 8, "this event set")) return()
    set.seed(input$seed)
    t0 <- Sys.time()
    fmt <- function(x) format(round(x), big.mark = ",", scientific = FALSE, trim = TRUE)
    withProgress(message = "Simulating the event set", value = 0, {
      # Simulate in chunks so the progress bar can move; each chunk has the right body/tail mix
      n.chunks <- max(1, min(20, ceiling(n / 5e4)))
      sizes <- diff(round(seq(0, n, length.out = n.chunks + 1)))
      parts <- vector("list", n.chunks)
      for (i in seq_len(n.chunks)) {
        parts[[i]] <- simulate_spar(fit(), sizes[i])
        setProgress(0.9 * i / n.chunks,
                    detail = paste0(fmt(sum(sizes[1:i]) / n_y), " of ", fmt(years), " years"))
      }
      setProgress(0.95, detail = "Back to the original units")
      s <- to_orig(do.call(rbind, parts))
      s <- s[sample(n), , drop = FALSE]                     # simulate_spar() returns body then tail: shuffle
      attr(s, "tail") <- NULL
      ev(list(data = data.frame(Year = rep(seq_len(years), each = n_y), Step = rep(seq_len(n_y), years),
                                s, check.names = FALSE),
              years = years, n_y = n_y))
      setProgress(1)
    })
    secs <- round(as.numeric(difftime(Sys.time(), t0, units = "secs")))
    showNotification(paste0("Event set ready: ", fmt(years), " years (", fmt(n), " rows) in ", secs,
                            " seconds. Download it on the left."), type = "message", duration = 8)
  })

  ev_out <- reactive({                    # the event set with only the ticked variables
    req(ev(), input$ev_vars)
    ev()$data[, c("Year", "Step", input$ev_vars), drop = FALSE]
  })

  output$res_events_info <- renderUI({
    validate(need(ev(), paste("Choose the number of years and the variables on the left, then press",
                              "'Simulate event set'.")))
    validate(need(input$ev_vars, "Tick at least one variable for the event set."))
    e <- ev()
    fmt <- function(x) format(round(x), big.mark = ",", scientific = FALSE, trim = TRUE)
    tagList(
      p(class = "text-muted",
        "A simulated record from the fitted model: every time step, not just the extremes, in your",
        "original units. It is separate from the joint probability above. Each time step is simulated",
        "independently of the one before, so there is no persistence from one step to the next."),
      div(class = "answer-stats",
          div(class = "stat stat-main",
              div(class = "stat-label", "Simulated years"),
              div(class = "stat-value", fmt(e$years))),
          div(class = "stat",
              div(class = "stat-label", "Time steps per year"),
              div(class = "stat-value", fmt(e$n_y))),
          div(class = "stat",
              div(class = "stat-label", "Rows"),
              div(class = "stat-value", fmt(nrow(e$data))))),
      p(style = "margin-top: 16px;", strong("The first 10 rows"),
        span(class = "text-muted", " (download the whole event set on the left)"))
    )
  })

  output$res_events_head <- renderTable({
    utils::head(ev_out(), 10)
  }, digits = 2, hover = TRUE)

  output$dl_events <- downloadHandler(
    filename = function() {
      paste0("deepspar_event_set_", if (is.null(ev())) 0 else ev()$years, "yr.csv")
    },
    content = function(file) {
      validate(need(ev(), "Press 'Simulate event set' first."))
      utils::write.csv(ev_out(), file, row.names = FALSE)
    })

  output$res_rc_pair_ui <- renderUI({
    req(fit())
    v <- colnames(fit()$X)
    div(style = "display: flex; gap: 16px; flex-wrap: wrap;",
        selectInput("rc_a", "First variable", v, v[1]),
        selectInput("rc_b", "Second variable", v, v[2]),
        checkboxGroupInput("rc_periods", "Return periods (years)", c(1, 10, 100, 1000),
                           c(1, 10, 100), inline = TRUE),
        checkboxInput("rc_log", "Log axes (only for data above 0)", value = FALSE))
  })

  output$res_rc <- renderPlot({
    validate(need(sim(), "Press 'Simulate' to draw the return curves."))
    req(input$rc_a, input$rc_b, input$rc_periods)
    validate(need(input$rc_a != input$rc_b, "Pick two different variables."))
    app_par()
    withProgress(message = "Drawing return curves", value = 0.5, {
      plot_return_curves(obs.all(), sim(), c(input$rc_a, input$rc_b),
                         periods = sort(as.numeric(input$rc_periods)), n_y = fit()$settings$n_y,
                         upper = input$res_tail == "upper", log.axes = isTRUE(input$rc_log))
    })
  }, res = 100)

  # Compare page ----------------------------------------------------------------------

  ht.fit <- reactiveVal(NULL)
  cmp <- reactiveVal(NULL)
  observeEvent(fit(), {                   # a new SPARshiny fit needs a new Heffernan-Tawn fit
    ht.fit(NULL)
    cmp(NULL)
  })
  observeEvent(input$cmp_q, ht.fit(NULL)) # so does a new threshold
  observeEvent(input$cmp_constrain, ht.fit(NULL))  # and switching constrained on or off

  observeEvent(input$cmp_btn, {
    if (is.null(fit())) {
      showNotification("Fit a model on the Fit tab first", type = "warning")
      return()
    }
    d <- ncol(fit()$X)
    if (!mem_check(as.numeric(input$cmp_n_sim) * d * 8 / 1e6 * (2 * d + 4) * 2, "this comparison")) return()
    set.seed(input$seed)
    t0 <- Sys.time()
    res <- tryCatch(
      withProgress(message = "Comparing", value = 0, {
        if (is.null(ht.fit())) {
          setProgress(0.2, detail = if (isTRUE(input$cmp_constrain))
            "Fitting Heffernan-Tawn (constrained, slower)" else "Fitting Heffernan-Tawn")
          ht.fit(ht_fit(fit()$X, q = input$cmp_q, constrain = isTRUE(input$cmp_constrain)))
        }
        setProgress(0.5, detail = "Simulating both models")
        compare_ht(fit(), n.sim = as.numeric(input$cmp_n_sim), ht = ht.fit())
      }),
      error = function(e) {
        showNotification(paste("Compare failed:", conditionMessage(e)), type = "error", duration = NULL)
        NULL
      })
    if (!is.null(res)) {
      cmp(res)
      secs <- round(as.numeric(difftime(Sys.time(), t0, units = "secs")))
      showNotification(paste("Comparison done in", secs, "seconds"), type = "message")
    }
  })

  output$cmp_pair_ui <- renderUI({
    req(fit())
    v <- colnames(fit()$X)
    tagList(selectInput("cmp_a", "Plots: first variable", v, v[1]),
            selectInput("cmp_b", "Plots: second variable", v, v[2]))
  })

  output$cmp_intro <- renderUI({
    div(
      p("Heffernan and Tawn (2004) describe what the other variables do when one variable (the",
        "conditioning variable) is above a high threshold. Two parameters per pair do the work:",
        "\u03b1 sets how strongly the other variable follows the conditioning one, and \u03b2 how",
        "fast its spread grows as the conditioning variable gets more extreme."),
      p("Each conditioning variable needs its own fit, and those fits can disagree: the two",
        "Heffernan-Tawn curves in the \u03c7(q) tab estimate the same quantity.",
        "SPARshiny is one model for the whole distribution, body and tail."),
      p(strong("Credit."), "The Heffernan-Tawn fitting is not our own work. It is implemented in the",
        tags$a(href = "https://CRAN.R-project.org/package=texmex", target = "_blank", "texmex"),
        "R package (Southworth, Heffernan and Metcalfe). This app uses Callum Murphy-Barltrop's",
        "code adapted from texmex (",
        tags$a(href = "https://github.com/callumbarltrop/SPAR", target = "_blank", "github.com/callumbarltrop/SPAR"),
        "), so the method and the constrained fit follow texmex."),
      p(class = "text-muted", "The model and its formulas are in the methodology guide, section",
        "'Comparison with Heffernan-Tawn'.")
    )
  })

  output$cmp_params <- renderTable({
    req(cmp())
    tab <- ht_table(cmp())
    names(tab)[3:4] <- c("\u03b1", "\u03b2")                 # alpha and beta as symbols
    tab
  }, digits = 3)

  output$cmp_scatter <- renderPlot({
    validate(need(cmp(), "Press 'Fit and compare'."))
    req(input$cmp_a, input$cmp_b)
    validate(need(input$cmp_a != input$cmp_b, "Pick two different variables."))
    app_par()
    plot_compare_ht(cmp(), pair = c(input$cmp_a, input$cmp_b), which = "scatter",
                    log.axes = isTRUE(input$cmp_log))
  }, res = 100)

  output$cmp_chi <- renderPlot({
    validate(need(cmp(), "Press 'Fit and compare'."))
    req(input$cmp_a, input$cmp_b)
    validate(need(input$cmp_a != input$cmp_b, "Pick two different variables."))
    app_par()
    plot_compare_ht(cmp(), pair = c(input$cmp_a, input$cmp_b), which = "chi")
  }, res = 100)
}
