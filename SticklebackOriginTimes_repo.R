################################################################################
##  STICKLEBACK ORIGIN-TIME ANALYSIS
##
##  Estimates the origin/invasion time of a stickleback clade from its fossil
##  occurrence record using the Adaptive Beta Method (ABM; Wang et al. 2016).
##
##  Outline:
##    1. Load data and configure analyses
##    2. Helper functions + ABM engine
##    3. Batch run     : run_analysis() over all scopes -> tidy results table
##    4. Single run    : diagnostics for one configured analysis
##    5. Figures       : occurrence-through-time plots per basin
##    APPENDIX (opt.)  : teleost-informed-prior sensitivity (off by default)
##
##  NOTE: PBDB teleost informed-prior workflow is in an optional appendix
##  at the bottom. Nothing in sections 1-5 depends on it.
################################################################################


####========================= 1. CONFIG & DATA ==========================####

library(tidyverse)   # dplyr, ggplot2, etc.
library(deeptime)    # geologic timescale axes (coord_geo)

## ---- Single-run selection (drives section 4 diagnostics + figures data) -----
## Which taxonomic scope to inspect interactively:
##   "a.Gasterosteidae.INCLUSIVE"        "b.Gasterosteidae.STRINGENT"
##   "c.Gasterosteus.INCLUSIVE"          "d.Gasterosteus.STRINGENT"
##   "e.Atlantic.Gasterosteus.INCLUSIVE" "f.Atlantic.Gasterosteus.STRINGENT"
ANALYSIS_VERSION <- "a.Gasterosteidae.INCLUSIVE"

## Include Atlantic occurrences (Pacific-only) for analyses a-d?  "exclude" | "include"  
INCLUDE_ATLANTIC <- "exclude"

## Include very recent (subfossil) Holocene occurrences?  "exclude" | "include"
INCLUDE_HOLOCENE <- "exclude"

## Show the ABM diagnostic panels in the single run?  TRUE | FALSE
SHOW_ABM_DIAGNOSTICS <- TRUE

## ---- Load occurrence data ---------------------------------------------------
col_vars <- c("numeric", "numeric", "factor", "logical", "character",
              "factor", "character", "character", "character", "factor",
              "logical", "logical", "logical", "logical", "logical", "logical")

StickleData <- read.csv("stickleback_fossil_occurrences.csv",
                        header = TRUE, colClasses = col_vars)
StickleData <- StickleData[order(StickleData$AGE, decreasing = TRUE), ]
rownames(StickleData) <- NULL

## Named lookup from ANALYSIS_VERSION -> the logical column flagging membership.
VERSION_COLUMNS <- c(
  "a.Gasterosteidae.INCLUSIVE"        = "a.Gasterosteidae.INCLUSIVE",
  "b.Gasterosteidae.STRINGENT"        = "b.Gasterosteidae.STRINGENT",
  "c.Gasterosteus.INCLUSIVE"          = "c.Gasterosteus.INCLUSIVE",
  "d.Gasterosteus.STRINGENT"          = "d.Gasterosteus.STRINGENT",
  "e.Atlantic.Gasterosteus.INCLUSIVE" = "e.Atlantic.Gasterosteus.INCLUSIVE",
  "f.Atlantic.Gasterosteus.STRINGENT" = "f.Atlantic.Gasterosteus.STRINGENT"
)

HOLOCENE_BASE <- 11700    # years; base of the Holocene

## Atlantic-only scopes: include_atlantic == "exclude" is ignored for these.
is_atlantic_only <- function(version)
  startsWith(version, "e.") || startsWith(version, "f.")


####==================== 2. FUNCTIONS & ABM  ======================####

## H occurrence ages -> the H-1 gaps between successive (sorted) ages.
get_gaps <- function(ages) {
  ages <- sort(ages, decreasing = TRUE)   # ensure gaps are non-negative
  -diff(ages)                             # ages[i] - ages[i+1] for all i
}

## Range extension at confidence level C assuming a uniform recovery potential.
range_random <- function(ages, C = 0.95) {
  H <- length(ages)
  R <- max(ages) - min(ages)
  R * ((1 - C)^(-1 / (H - 1)) - 1)
}

## Simple (non-ABM) origin estimates: FAD + mean-gap, plus a uniform-FRP 95% CI.
perform_analysis <- function(data_subset, label) {
  if (nrow(data_subset) < 2) {
    cat("Not enough data to analyze for:", label, "\n")
    return(invisible(NULL))
  }

  FAD              <- max(data_subset$AGE)
  r_ext            <- mean(get_gaps(data_subset$AGE))
  OriginAge_simple <- FAD + r_ext
  Ext95_CI_simple  <- range_random(data_subset$AGE)

  cat("------------------------------------------------\n")
  cat("RESULTS FOR:", label, "\n")
  cat("N (occurrences):", nrow(data_subset), "\n")
  cat("Estimated origin time:", OriginAge_simple / 1e6, "mya\n")
  cat("95% CI upper bound:", (FAD + Ext95_CI_simple) / 1e6, "mya\n")
  cat("------------------------------------------------\n")

  data.frame(FAD = FAD, r_ext = r_ext, Ext95_CI = Ext95_CI_simple)
}

## Pull ABM point estimate + 2-sided CI (Ma) as c(estimate, lower, upper).
abm_origin_Ma <- function(fit) {
  c(estimate = unname(fit[, "th-hat"])             / 1e6,
    lower    = unname(fit[, "2-sided CI (lower)"]) / 1e6,
    upper    = unname(fit[, "2-sided CI (upper)"]) / 1e6)
}

## Run ABM for one analysis and return its theta posterior as a
## data.frame(theta [years], density). 
## Feeds the density curves in the figures and is the basis for Supp. Table S1 
theta_posterior <- function(version,
                            include_atlantic = "exclude", include_holocene = "exclude") {
  d <- build_dataset(version, include_atlantic, include_holocene)
  utils::capture.output(
    fit <- abm38(d$AGE, distance = FALSE, ext = FALSE, conf = 0.95, PLOT = 0)
  )
  post <- attr(fit, "theta_posterior")
  if (is.null(post))
    stop("No theta_posterior on the ABM result -- apply the one-line change to ",
         "the ABM engine (attr(temp, \"theta_posterior\") <- ...).")
  post
}

## ---- Dataset builder --------------------------------------------------------
## Applies the three filters (taxon scope, Holocene, Atlantic) and returns the
## occurrence subset. Shared by the batch runner and the single-run diagnostics
## so the filtering logic is only in one place.
build_dataset <- function(version,
                          include_atlantic = "exclude",
                          include_holocene = "exclude",
                          data = StickleData) {

  flag_col <- VERSION_COLUMNS[[version]]
  if (is.null(flag_col)) stop("Invalid version: ", version)
  d <- data[data[[flag_col]] == TRUE, 1:7]

  if (include_atlantic == "exclude") {
    if (is_atlantic_only(version)) {
      warning("include_atlantic = 'exclude' ignored for Atlantic-only analysis ", version)
    } else {
        d <- d[d$BASIN != "Atlantic", ]
    } 
  } else if (include_atlantic != "include") {
      stop("include_atlantic must be 'include' or 'exclude'.")
  }
  
  if (include_holocene == "exclude") {
    d <- d[d$AGE > HOLOCENE_BASE, ]
  } else if (include_holocene != "include") {
    stop("include_holocene must be 'include' or 'exclude'.")
  }
  
  d
}

## ---- Analysis wrapper -------------------------------------------------------
## Builds the dataset, runs the simple estimators + uninformed ABM, and returns
## a one-row dataframe summarizing the run. Designed to be mapped over a grid.
run_analysis <- function(version,
                         include_atlantic = "exclude",
                         include_holocene = "exclude",
                         conf = 0.95) {

  d <- build_dataset(version, include_atlantic, include_holocene)

  ## whether the Atlantic filter actually took effect ("include" for E/F analyses)
  if ((include_atlantic == "exclude") && !is_atlantic_only(version)){
    atlantic_applied <- "exclude"
  } else {atlantic_applied <- "include"}

  out <- data.frame(
    version          = version,
    include_atlantic = atlantic_applied,
    include_holocene = include_holocene,
    n                = nrow(d),
    FAD_Ma           = NA_real_,
    simple_origin_Ma = NA_real_,
    simple_upr95_Ma  = NA_real_,
    abm_origin_Ma    = NA_real_,
    abm_lower_Ma     = NA_real_,
    abm_upper_Ma     = NA_real_,
    lambda           = NA_real_,
    lambda_sd        = NA_real_,
    stringsAsFactors = FALSE
  )

  if (nrow(d) < 2) {
    warning("Fewer than 2 occurrences for ", version,
            ", (excl_atl=", atlantic_applied, " holocene=", include_holocene, 
            "); estimates skipped.")
    return(out)
  }

  ## simple estimators
  FAD <- max(d$AGE)
  out$FAD_Ma           <- FAD / 1e6
  out$simple_origin_Ma <- (FAD + mean(get_gaps(d$AGE))) / 1e6
  out$simple_upr95_Ma  <- (FAD + range_random(d$AGE, C = conf)) / 1e6

  ## uninformed ABM (suppress its console printout during batch runs)
  utils::capture.output(
    fit <- abm38(d$AGE, distance = FALSE, ext = FALSE, conf = conf, PLOT = 0)
  )
  est <- abm_origin_Ma(fit)
  out$abm_origin_Ma <- est[["estimate"]]
  out$abm_lower_Ma  <- est[["lower"]]
  out$abm_upper_Ma  <- est[["upper"]]
  out$lambda        <- unname(fit[, "L-hat"])
  out$lambda_sd     <- unname(fit[, "L-SD"])

  out
}

## load ABM script (modified from Wang et al. 2016, original available at: https://doi.org/10.5061/dryad.224hj).
source("ABM_Wang_et_al_2016_modified.R")


####================= 3. BATCH RUN -> RESULTS TABLE =====================####
##  Runs every scope, both Atlantic-included and Pacific-only where applicable.
##  This is the reproducible reporting path (no hand-transcribed numbers).

## Build the grid of analyses. A-D get both basin settings; E/F are Atlantic-only.
analysis_grid <- expand.grid(
  version          = names(VERSION_COLUMNS),
  include_atlantic = c("exclude", "include"), # e.g. "include" or c("exclude", "include")
  include_holocene = c("exclude", "include"), # e.g. "include" or c("exclude", "include")
  stringsAsFactors = FALSE
)

## Drop invalid combos: Atlantic-only scopes can't also exclude Atlantic.
analysis_grid <- analysis_grid[
  !((analysis_grid$include_atlantic == "exclude") &
      vapply(analysis_grid$version, is_atlantic_only, logical(1))), ]

## Run them all into one tidy table.
results_table <- purrr::pmap_dfr(analysis_grid, run_analysis)

## Display (rounded) and save (full precision).
print(
  results_table %>%
    mutate(across(where(is.numeric), ~ round(.x, 3))),
  row.names = FALSE
)
write.csv(results_table, "SticklebackABM_results.csv", row.names = FALSE)


####========================= 4. FIGURES ================================####
##  Occurrence-through-time plot per basin, with an origin-estimate strip.

## Stickleback data in Ma
stickle_data <- StickleData %>%
  mutate(AGE_Ma = AGE / 1e6)
  
create_basin_plot_stickleonly <- function(basin_name = NULL, include_holocene = "exclude",
                                          age_ext, bin_size,
                                          posteriors,
                                          hi_col, lo_col,   # e.g. "f.Atlantic.Gasterosteus.STRINGENT", "e.Atlantic.Gasterosteus.INCLUSIVE"
                                          hi_label = "Stringent-analysis occurrences",
                                          lo_label = "Additional inclusive-analysis occurrences",
                                          panel_title,
                                          x_interval = 2,
                                          ridge_frac = 0.3,       # vertical compression of curves
                                          baseline_frac = 0.35) {  # curves sit near mid-axis
    
  # plot all basins if not specified
  if (is.null(basin_name)) basin_name <- unique(stickle_data$BASIN) 
  
  # optionally filter holocene records 
  if (include_holocene == "exclude") stickle_data <- stickle_data %>% filter(AGE_Ma > HOLOCENE_BASE / 1e6)
  
  hi_fidelity_sub <- stickle_data %>%
    filter(BASIN %in% basin_name & .data[[hi_col]]) %>%
    mutate(type = hi_label) %>%
    select(basin = BASIN, age = AGE_Ma, type)

  lo_fidelity_sub <- stickle_data %>%
    filter(BASIN %in% basin_name & .data[[lo_col]] & !.data[[hi_col]]) %>%
    mutate(type = lo_label) %>%
    select(basin = BASIN, age = AGE_Ma, type)

  combined_data <- bind_rows(hi_fidelity_sub, lo_fidelity_sub)
  max_stickleback_age <- max(combined_data$age, na.rm = TRUE)

  age_limit <- max_stickleback_age + age_ext
  counts <- hist(combined_data$age[combined_data$age <= age_limit],
                 breaks = seq(0, age_limit + bin_size, bin_size),
                 plot = FALSE)$counts
  max_height <- max(counts)
  
  ## ---- assemble posterior density curves (in Ma) --------------------------
  ## Convert posterior mass-per-grid-point to density-per-Ma so curves from
  ## analyses with different grids are on a comparable (probability) scale.
  post_full <- purrr::imap_dfr(posteriors, function(p, nm) {
    theta_Ma <- p$theta / 1e6
    spacing  <- mean(diff(sort(theta_Ma)))          # even grid -> constant
    data.frame(estimate = nm, theta_Ma = theta_Ma,
               density = p$density, dens_per_Ma = p$density / spacing)
  })
  post_full$estimate <- factor(post_full$estimate, levels = names(posteriors))
  
  ## baseline near mid-axis, curves compressed; one shared density scale
  baseline  <- max_height * baseline_frac
  in_window <- post_full$theta_Ma <= age_limit
  scale_fac <- (max_height * ridge_frac) / max(post_full$dens_per_Ma[in_window])
  post_full <- post_full %>% mutate(y = baseline + dens_per_Ma * scale_fac)
  post_df   <- post_full %>% filter(theta_Ma <= age_limit)
  
  ## median (= age estimate) + 95% CI from each FULL posterior CDF
  ## median (= age estimate) for each posterior, plus the curve height there
  marker_df <- post_full %>%
    group_by(estimate) %>% arrange(theta_Ma, .by_group = TRUE) %>%
    summarise(
      i_med = which.max(cumsum(density) / sum(density) >= 0.5),
      med   = theta_Ma[i_med],
      y_med = y[i_med],
      .groups = "drop"
    )

  epochs_gray <- deeptime::epochs %>%
    mutate(color = rep(c("grey65", "grey88"), length.out = n()))

  plot <- ggplot() +
    geom_histogram(
      data = combined_data, aes(x = age, fill = type),
      position = "stack", color = "black",
      binwidth = bin_size, boundary = 0, closed = "left", linewidth = 0.2
    ) +
    scale_fill_manual(
      values = setNames(c("grey27", "grey90"), c(hi_label, lo_label)),
      guide  = guide_legend(reverse = TRUE)
    ) +
    #geom_vline(data = lo_fidelity_sub, aes(xintercept = age),
    #           color = "gray55", linetype = "dashed", linewidth = 0.3, alpha = 0.8) +
    #geom_vline(data = hi_fidelity_sub, aes(xintercept = age),
    #           color = "black", linetype = "solid", linewidth = 0.35, alpha = 0.8) +
    ## posterior density curves. Fixed translucent fill (constant, so it does
    ## not create a second fill scale that would clash with the histogram),
    ## with a coloured + linetyped outline mapped per analysis.
    geom_ribbon(data = post_df,
                aes(x = theta_Ma, ymin = baseline, ymax = y, group = estimate),
                fill = "grey50", alpha = 0.18) +
    geom_line(data = post_df,
              aes(x = theta_Ma, y = y, color = estimate, linetype = estimate),
              linewidth = 0.5) +
    geom_segment(data = marker_df,                 # dashed dropline: baseline -> median
                 aes(x = med, xend = med, yend = y_med, color = estimate),
                 y = baseline, linewidth = 0.3, linetype = "dotted",
                 show.legend = FALSE) +
    geom_point(data = marker_df,                   # median marker, sitting on the curve
               aes(x = med, y = y_med, color = estimate), shape = 18, size = 2.6) +
    scale_color_manual(values = c("grey35", "black", "grey55", "grey70"),
                       guide = "none") +
    scale_linetype_manual(values = c("dashed", "solid", "dotdash", "dotted"),
                          guide = "none") +
    
    scale_x_reverse(breaks       = seq(0, ceiling(age_limit), by = x_interval),
                    minor_breaks = seq(0, ceiling(age_limit), by = x_interval/2),
                    guide        = guide_axis(minor.ticks = TRUE)) +
    scale_y_continuous(
      breaks       = seq(0, max_height, by = 5),
      minor_breaks = seq(0, max_height, by = 1),
      guide        = guide_axis(position = "right", minor.ticks = TRUE),
      labels       = function(x) ifelse(x < 0, "", x)
    ) +
 
    coord_geo(
      xlim = c(age_limit, -0.02), ylim = c(0, max_height * 1.05),
      pos = "bottom", dat = epochs_gray, abbrv = TRUE, size = 3, clip = "on"
    ) +
    labs(title = panel_title,
         x = "Time (million years ago)", y = "Occurrence count") +
    theme_classic() +
    theme(plot.margin  = margin(t = 20, r = 10, b = 5, l = 5, unit = "pt"),
          plot.title   = element_text(hjust = 0.5),
          legend.title = element_blank(),
          legend.position   = c(0.80, 0.80),   # inside panel; nudge to taste
          legend.background = element_rect(fill = alpha("white", 0.7), color = NA),
          legend.key        = element_blank(),
          legend.spacing.y  = unit(2, "pt"),
          axis.title.y = element_text(angle = -90),
          axis.title.y.right = element_text(angle = -90))

  plot
}

## ---- Choose which analyses feed each basin's curves -----------------------------
post_atl_incl <- theta_posterior("e.Atlantic.Gasterosteus.INCLUSIVE")
post_atl_stri <- theta_posterior("f.Atlantic.Gasterosteus.STRINGENT")

post_pac_incl <- theta_posterior("a.Gasterosteidae.INCLUSIVE", include_atlantic = "exclude")
post_pac_stri <- theta_posterior("d.Gasterosteus.STRINGENT", include_atlantic = "exclude")

post_global_incl <- theta_posterior("a.Gasterosteidae.INCLUSIVE", include_atlantic = "include")
post_global_stri <- theta_posterior("d.Gasterosteus.STRINGENT", include_atlantic = "include")

## To overlay a teleost-informed sensitivity curve, add another named entry,
## e.g.:  post_pac[["Teleost-informed"]] <- attr(OriginAge_ABM_teleost, "theta_posterior")

## ---- Generate, display, and save --------------------------------------------
## NOTE: the density tail is clipped at age_limit; if a curve looks cut off,
## increase that basin's `age_ext`.

plot_atlantic <- create_basin_plot_stickleonly(
  basin_name = "Atlantic", 
  hi_col = "f.Atlantic.Gasterosteus.STRINGENT",
  lo_col = "e.Atlantic.Gasterosteus.INCLUSIVE",
  hi_label = "stringent occurrences",
  lo_label = "additional inclusive occurrences",
  panel_title = "Atlantic Gasterosteus aculeatus fossil occurrences",
  age_ext = 5, bin_size = 0.25,
  posteriors = list("Atlantic (inclusive) origin posterior" = post_atl_incl,
                    "Atlantic (stringent) origin posterior" = post_atl_stri)
)

plot_pacific <- create_basin_plot_stickleonly(
  basin_name = "Pacific",
  hi_col = "d.Gasterosteus.STRINGENT",
  lo_col = "a.Gasterosteidae.INCLUSIVE",
  hi_label = "stringent Gasterosteus occurrences",
  lo_label = "additional inclusive Gasterosteidae occurrences",
  panel_title = "Pacific Gasterosteidae fossil occurrences",
  age_ext = 25, bin_size = 1,
  x_interval = 10,
  posteriors = list("Gasterosteidae (inclusive) origin posterior" = post_pac_incl,
                    "Gasterosteus (stringent) origin posterior" = post_pac_stri)
)

# adjust legend placement:
plot_atlantic <- plot_atlantic + theme(legend.position = c(0.25, 0.75))
plot_pacific <- plot_pacific + theme(legend.position = c(0.35, 0.82))

print(plot_atlantic)
print(plot_pacific)

library(patchwork)
ggsave("OccThruTime_combined.pdf", plot_pacific / plot_atlantic,
       width = 8, height = 5.3)




####===== 4b. RECOVERY-POTENTIAL OVERLAY (single analysis) =================####
##  Sibling to create_basin_plot_stickleonly(), but for one analysis at a time
##  and overlaying ABM's fitted recovery-potential curve (the
##  reference Beta evaluated at lambda-hat) instead of the theta posterior.
##
##  Purpose: eyeball how well the curve tracks the observed occurrence density. 
##  Toggling include_atlantic / include_holocene lets you see whether a recent, 
##  densely-sampled cluster (Atlantic / Holocene records) produces a discontinuity 
##  the smooth curve cannot follow

## reference-Beta recovery density / CDF on [0,1] (mirror of drefbeta in abm38)
refbeta_density <- function(u, lambda)
  if (lambda <= 0) dbeta(u, 1, 1 - lambda) else dbeta(u, 1 + lambda, 1)

refbeta_cdf <- function(u, lambda)
  if (lambda <= 0) pbeta(u, 1, 1 - lambda) else pbeta(u, 1 + lambda, 1)


create_recovery_plot <- function(version,
                                 include_atlantic = "exclude",
                                 include_holocene = "exclude",
                                 bin_size    = 1,
                                 age_ext     = 15,     # padding beyond theta/FAD (Ma)
                                 x_interval  = 5,
                                 conf        = 0.95,
                                 scale_to    = "full", # "observed" | "full" (see note)
                                 fill_col    = "grey85",
                                 curve_col   = "black",
                                 show_fad    = TRUE,   # light dotted line at the FAD
                                 show_theta  = TRUE,   # diamond at the origin estimate
                                 y_break     = NULL,   # NULL -> auto
                                 panel_title = NULL) {
  
  ## ---- data + ABM fit -------------------------------------------------------
  d <- build_dataset(version, include_atlantic, include_holocene)
  if (nrow(d) < 2) stop("Fewer than 2 occurrences for ", version)
  
  utils::capture.output(
    fit <- abm38(d$AGE, distance = FALSE, ext = FALSE, conf = conf, PLOT = 0)
  )
  lambda   <- unname(fit[, "L-hat"])
  theta_Ma <- unname(fit[, "th-hat"]) / 1e6
  base_Ma  <- min(d$AGE) / 1e6            # youngest occurrence = curve's u = 0
  FAD_Ma   <- max(d$AGE) / 1e6            # oldest occurrence  = end of observed window
  n_occ    <- nrow(d)
  
  occ <- data.frame(age = d$AGE / 1e6)
  
  ## ---- plotting window ------------------------------------------------------
  age_limit  <- max(theta_Ma, FAD_Ma) + age_ext
  counts     <- hist(occ$age, breaks = seq(0, age_limit + bin_size, bin_size),
                     plot = FALSE)$counts
  max_height <- max(counts)
  
  ## ---- fitted recovery-potential curve, as EXPECTED COUNTS ------------------
  ## f(age) integrates to 1 over [base, theta]. Reading the drawn line at a bin's
  ## midpoint gives that bin's expected occurrence count: y = N_c * bin_size * f.
  ##
  ##   scale_to = "observed": N_c chosen so the curve's mass INSIDE the observed
  ##       window [base, FAD] equals n_occ. The curve overlays the bars directly,
  ##       so bumps/clusters the monotone curve misses are obvious. 
  ##   scale_to = "full": N_c = n_occ over the WHOLE [base, theta]. The mass in
  ##       [FAD, theta] is the model's unobserved pre-FAD (range-extension) tail,
  ##       so the curve sits a bit below the bars in the observed window by that
  ##       fraction -- honest about total expected occurrences, less direct to read (default)
  u_fad <- (FAD_Ma - base_Ma) / (theta_Ma - base_Ma)
  F_obs <- refbeta_cdf(u_fad, lambda)
  N_c   <- if (scale_to == "observed") n_occ / max(F_obs, 1e-9) else n_occ
  
  grid <- seq(base_Ma, theta_Ma, length.out = 400)
  u    <- (grid - base_Ma) / (theta_Ma - base_Ma)
  curve_df <- data.frame(
    age = grid,
    y   = N_c * bin_size * refbeta_density(u, lambda) / (theta_Ma - base_Ma)
  )
  
  if (is.null(panel_title))
    panel_title <- paste0(version,
                          "  (\u03bb\u0302 = ", round(lambda, 2),
                          ",  \u03b8 = ", round(theta_Ma, 1), " Ma,  N = ", n_occ, ")")
  
  epochs_gray <- deeptime::epochs %>%
    mutate(color = rep(c("grey65", "grey88"), length.out = n()))
  
  y_top    <- max(max_height, max(curve_df$y)) * 1.05
  if (is.null(y_break)) y_break <- max(1, round(max_height / 6))
  
  ## ---- assemble plot --------------------------------------------------------
  p <- ggplot() +
    geom_histogram(data = occ, aes(x = age),
                   fill = fill_col, color = "black",
                   binwidth = bin_size, boundary = 0, closed = "left",
                   linewidth = 0.2)
  
  if (show_fad)
    p <- p + geom_vline(xintercept = FAD_Ma, linetype = "dotted",
                        linewidth = 0.3, color = "grey45")
  
  p <- p +
    geom_line(data = curve_df, aes(x = age, y = y),
              color = curve_col, linewidth = 0.6)
  
  if (show_theta)
    p <- p + geom_point(aes(x = theta_Ma, y = 0),
                        shape = 18, size = 2.6, color = curve_col)
  
  p +
    scale_x_reverse(breaks       = seq(0, ceiling(age_limit), by = x_interval),
                    minor_breaks = seq(0, ceiling(age_limit), by = x_interval / 2),
                    guide        = guide_axis(minor.ticks = TRUE)) +
    scale_y_continuous(
      breaks       = seq(0, max_height, by = y_break),
      minor_breaks = seq(0, max_height, by = 1),
      guide        = guide_axis(position = "right", minor.ticks = TRUE),
      labels       = function(x) ifelse(x < 0, "", x)
    ) +
    coord_geo(xlim = c(age_limit, -0.02), ylim = c(0, y_top),
              pos = "bottom", dat = epochs_gray, abbrv = TRUE,
              size = 3, clip = "on") +
    labs(title = panel_title,
         x = "Time (million years ago)", y = "Occurrence count") +
    theme_classic() +
    theme(plot.margin = margin(t = 20, r = 10, b = 5, l = 5, unit = "pt"),
          plot.title  = element_text(hjust = 0.5))
}


## ---- Example calls ---

## Pacific-only vs. global for the inclusive family analysis:
## the global run adds the recent Atlantic cluster.
p_pac    <- create_recovery_plot("a.Gasterosteidae.INCLUSIVE", include_atlantic = "exclude",
                                 bin_size = 1, age_ext = 15, x_interval = 10)
p_global <- create_recovery_plot("a.Gasterosteidae.INCLUSIVE", include_atlantic = "include",
                                 bin_size = 1, age_ext = 15, x_interval = 10)

## Pacific-only vs. global for the stringent genus analysis:
## the global run adds the recent Atlantic cluster.
p_genus_pac    <- create_recovery_plot("d.Gasterosteus.STRINGENT", include_atlantic = "exclude",
                                 bin_size = 1, age_ext = 15, x_interval = 10)
p_genus_global <- create_recovery_plot("d.Gasterosteus.STRINGENT", include_atlantic = "include",
                                 bin_size = 1, age_ext = 15, x_interval = 10)

## Atlantic analysis, Holocene excluded vs. included:
p_atl_excl <- create_recovery_plot("e.Atlantic.Gasterosteus.INCLUSIVE",
                                   include_atlantic = "include",
                                   include_holocene = "exclude",
                                   bin_size = 0.25, age_ext = 4, x_interval = 2)
p_atl_incl <- create_recovery_plot("e.Atlantic.Gasterosteus.INCLUSIVE",
                                   include_atlantic = "include",
                                   include_holocene = "include",
                                   bin_size = 0.25, age_ext = 4, x_interval = 2)

print(p_pac);print(p_global)

print(p_genus_pac);print(p_genus_global)

print(p_atl_excl);print(p_atl_incl)

####========== 5. Save Posterior Density from ABM (Supplementary Table S1) =================####
## One block per reported analysis: the six primary runs (Table 3) plus the
## sensitivity runs (Tables A1, A2), so downstream users can adopt either.

ANALYSIS_LABELS <- c(
  "a.Gasterosteidae.INCLUSIVE"        = "A. Gasterosteidae (inclusive)",
  "b.Gasterosteidae.STRINGENT"        = "B. Gasterosteidae (stringent)",
  "c.Gasterosteus.INCLUSIVE"          = "C. Gasterosteus (inclusive)",
  "d.Gasterosteus.STRINGENT"          = "D. Gasterosteus (stringent)",
  "e.Atlantic.Gasterosteus.INCLUSIVE" = "E. Atlantic G. aculeatus (inclusive)",
  "f.Atlantic.Gasterosteus.STRINGENT" = "F. Atlantic G. aculeatus (stringent)"
)

vers <- names(VERSION_COLUMNS)
posterior_grid <- rbind(
  data.frame(version = vers[1:4], include_atlantic = "exclude",  include_holocene = "exclude",
             scope = "primary (Pacific only)",          stringsAsFactors = FALSE),
  data.frame(version = vers[5:6], include_atlantic = "include", include_holocene = "exclude",
             scope = "primary (Atlantic)",              stringsAsFactors = FALSE),
  data.frame(version = vers[1:4], include_atlantic = "include", include_holocene = "exclude",
             scope = "sensitivity (global)",            stringsAsFactors = FALSE),
  data.frame(version = vers[5:6], include_atlantic = "include", include_holocene = "include",
             scope = "sensitivity (Holocene included)", stringsAsFactors = FALSE)
)

supp_tbl <- purrr::pmap_dfr(
  posterior_grid,
  function(version, include_atlantic, include_holocene, scope) {
    p        <- theta_posterior(version, include_atlantic, include_holocene)
    o        <- order(p$theta)
    theta_Ma <- p$theta[o] / 1e6
    mass     <- p$density[o]              # as returned by ABM: sums to 1
    spacing  <- mean(diff(theta_Ma))      # grid is even
    data.frame(
      analysis       = unname(ANALYSIS_LABELS[version]),
      scope          = scope,
      theta_Ma       = theta_Ma,
      prob_mass      = mass,              # sums to 1 within each block
      density_per_Ma = mass / spacing,    # integrates to 1 within each block
      cum_prob       = cumsum(mass),      # for reading off quantiles directly
      stringsAsFactors = FALSE
    )
  }
)

## verify each block is a proper distribution before writing
supp_tbl %>%
  group_by(analysis, scope) %>%
  summarise(total_mass = sum(prob_mass),
            integral   = sum(density_per_Ma) * mean(diff(theta_Ma)),
            .groups = "drop") %>%
  print(n = Inf)

write.csv(supp_tbl, "SticklebackPosteriors_supp.csv", row.names = FALSE)
