# PlottingFunctions.R
# Plotting functions for UpdatedSturgeonModel_Clean
#
# The main notebook loads this file once, in the Libraries chunk:
#   source("PlottingFunctions.R")
# Keep this file in the same folder as the notebook. Each function takes the data 
# and model model settings from the other script and returns a figure.
#
# Libraries:  ggplot2, cowplot (plot_grid), scales (number_format), 
#             RColorBrewer (brewer.pal), dplyr (%>%, group_by, mutate)
#
# Contents
#   Sturgeon material properties
#     plot_E_beam_theory()      Euler-Bernoulli vs Timoshenko E, whole column
#     plot_bending_DV()         dorsoventral bending: E and EI
#     plot_bending_lateral()    lateral bending: E and EI
#     plot_torsion()            torsion: G, GJ and GJ/L
#   Range of motion, extinct taxa
#     plot_sensitivity()               one-at-a-time sensitivity of parameter ranges
#     plot_published_vs_revised()      published angles vs revised ranges
#     plot_what_limits()               column share of stiffness, muscle force for 5 degrees
#     plot_E_published_vs_corrected()  published vs corrected E across ranges


# ============================== Helpers ==============================

# Hide the box (keep the points) for any group with fewer than three data points
flag_small_groups <- function(d, ...) {
  d %>%
    group_by(...) %>%
    mutate(n_group   = n(),
           box_alpha = ifelse(n_group < 3, 0, 1),
           box_line  = ifelse(n_group < 3, NA, "black")) %>%
    ungroup()
}

# Keep the rows of d that match every value in vals (numbers compared with a tolerance)
rows_at <- function(d, vals) {
  keep <- rep(TRUE, nrow(d))
  for (nm in names(vals)) {
    if (is.numeric(d[[nm]])) {
      keep <- keep & abs(d[[nm]] - vals[[nm]]) < 1e-6
    } else {
      keep <- keep & d[[nm]] == vals[[nm]]
    }
  }
  d[keep, ]
}

# Stack lateral and dorsal columns into one long data frame with a "direction" column
stack_directions <- function(d, lat_col, dv_col, value_name = "angle") {
  out <- rbind(
    data.frame(TaxonShort = d$TaxonShort, direction = "Lateral flexion", value = d[[lat_col]]),
    data.frame(TaxonShort = d$TaxonShort, direction = "Extension",       value = d[[dv_col]]))
  out$direction <- factor(out$direction, levels = c("Lateral flexion", "Extension"))
  names(out)[names(out) == "value"] <- value_name
  out
}


# ======================= Sturgeon material properties ======================= #

# Euler-Bernoulli vs Timoshenko E, whole column only, lateral (top) and dorsoventral (bottom)
plot_E_beam_theory <- function(bending) {
  colBend <- filter(bending, dissection == "column")

  # One row per specimen x position x method
  E_long <- rbind(
    data.frame(orientation = colBend$orientation, Position = colBend$Position,
               method = "Euler-Bernoulli", E_val = colBend$E),
    data.frame(orientation = colBend$orientation, Position = colBend$Position,
               method = "Timoshenko", E_val = colBend$E_timo))
  E_long$method <- factor(E_long$method, levels = c("Euler-Bernoulli", "Timoshenko"))
  E_long <- flag_small_groups(E_long, orientation, method, Position)

  ELat <- filter(E_long, orientation == "Lateral")
  EDV  <- filter(E_long, orientation == "Dorso")

  # Fixed colors so each position is the same shade in both panels
  pos_cols <- setNames(brewer.pal(8, "Blues"), paste("Position", 1:8))

  p1 <- ggplot(ELat, aes(x = method, y = E_val/1e6)) +
    geom_boxplot(aes(alpha = box_alpha, colour = box_line,
                     group = interaction(method, Position)),
                 fill = "grey85", outlier.shape = 3, outlier.color = "darkred",
                 outlier.size = 3, position = position_dodge2(preserve = "single")) +
    scale_alpha_identity() +
    scale_colour_identity() +
    geom_jitter(aes(fill = Position),
                position = position_jitterdodge(jitter.width = 0.15, dodge.width = 0.75),
                shape = 21, colour = "black", stroke = 0.3, size = 2) +
    scale_fill_manual(values = pos_cols) +
    xlab(NULL) +
    ylab("Lateral E (MPa)") +
    theme_classic() +
    scale_y_continuous(labels = number_format(accuracy = 0.1)) +
    theme(text = element_text(size = 12),
          legend.position = "top",
          legend.title = element_blank(),
          legend.spacing.x = unit(0.1, "cm"),
          legend.spacing.y = unit(0.1, "cm"),
          legend.key.size = unit(0.25, "cm")) +
    guides(fill = guide_legend(nrow = 2)) +
    annotate("text", x = c(1.40, 2.40), y = max(ELat$E_val)/1e6*1.05,
             label = "n < 3", size = 3.5)

  p2 <- ggplot(EDV, aes(x = method, y = E_val/1e6)) +
    geom_boxplot(aes(alpha = box_alpha, colour = box_line,
                     group = interaction(method, Position)),
                 fill = "grey85", outlier.shape = 3, outlier.color = "darkred",
                 outlier.size = 3, position = position_dodge2(preserve = "single")) +
    scale_alpha_identity() +
    scale_colour_identity() +
    geom_jitter(aes(fill = Position),
                position = position_jitterdodge(jitter.width = 0.15, dodge.width = 0.75),
                shape = 21, colour = "black", stroke = 0.3, size = 2) +
    scale_fill_manual(values = pos_cols) +
    xlab("Beam Theory") +
    ylab("Dorsoventral E (MPa)") +
    theme_classic() +
    scale_y_continuous(labels = number_format(accuracy = 0.1)) +
    theme(text = element_text(size = 12), legend.position = "none") +
    annotate("text", x = c(1.38, 2.38), y = max(EDV$E_val)/1e6*1.05,
             label = "n < 3", size = 3.5)

  plot_grid(p1, p2, ncol = 1, align = "v", axis = "lr", rel_heights = c(1, 0.9))
}


# Dorsoventral bending: E (top) and EI (bottom), by dissection condition and position
plot_bending_DV <- function(bending) {
  SBDVT <- filter(bending, orientation == "Dorso")
  SBDVT <- flag_small_groups(SBDVT, dissection, Position)   # notochord Position 4

  p1 <- ggplot(SBDVT, aes(x = dissection, y = E/1e6)) +
    geom_boxplot(aes(alpha = box_alpha, colour = box_line,
                     group = interaction(dissection, Position)), fill = "grey85",
                 outlier.shape = 3, outlier.color = "darkred", outlier.size = 3,
                 position = position_dodge2(preserve = "single")) +
    scale_alpha_identity() +
    scale_colour_identity() +
    geom_jitter(aes(fill = Position),
                position = position_jitterdodge(jitter.width = 0.15, dodge.width = 0.75),
                shape = 21, colour = "black", stroke = 0.3, size = 2) +
    scale_fill_brewer(palette = "Blues") +
    xlab(NULL) +
    ylab("Flexural Modulus (E, MPa)") +
    theme_classic() +
    scale_y_continuous(labels = number_format(accuracy = 0.01)) +
    theme(text = element_text(size = 12),
          legend.position = "top",
          legend.spacing.x = unit(0.1, "cm"),
          legend.spacing.y = unit(0.1, "cm"),
          legend.key.size = unit(0.25, "cm")) +
    annotate("text", x = 1.28, y = max(SBDVT$E, na.rm = TRUE)/1e6*1.05,
             label = "n < 3", size = 3.5)

  p2 <- ggplot(SBDVT, aes(x = dissection, y = EI)) +
    geom_boxplot(aes(alpha = box_alpha, colour = box_line,
                     group = interaction(dissection, Position)), fill = "grey85",
                 outlier.shape = 3, outlier.color = "darkred", outlier.size = 3,
                 position = position_dodge2(preserve = "single")) +
    scale_alpha_identity() +
    scale_colour_identity() +
    geom_jitter(aes(fill = Position),
                position = position_jitterdodge(jitter.width = 0.15, dodge.width = 0.75),
                shape = 21, colour = "black", stroke = 0.3, size = 2) +
    scale_fill_brewer(palette = "Blues") +
    xlab("Dissection Condition") +
    ylab(expression("Flexural Rigidity (EI, N·m"^2*")")) +
    theme_classic() +
    scale_y_continuous(labels = number_format(accuracy = 0.0001)) +
    theme(text = element_text(size = 12), legend.position = "none") +
    annotate("text", x = 1.28, y = max(SBDVT$EI, na.rm = TRUE)*1.05,
             label = "n < 3", size = 3.5)

  plot_grid(p1, p2, ncol = 1, align = "v", axis = "lr", rel_heights = c(1, 0.9))
}


# Lateral bending: E (top) and EI (bottom), by dissection condition and position
plot_bending_lateral <- function(bending) {
  SBLat <- filter(bending, orientation == "Lateral")
  SBLat <- flag_small_groups(SBLat, dissection, Position)   # column Position 8

  ann1 <- data.frame(dissection = "column", x = 8,
                     y = max(SBLat$E/1e6, na.rm = TRUE)*1.05, label = "n < 3")
  ann2 <- data.frame(dissection = "column", x = 8,
                     y = max(SBLat$EI, na.rm = TRUE)*1.05, label = "n < 3")

  p1 <- ggplot(SBLat, aes(x = Position, y = E/1e6)) +
    geom_boxplot(aes(alpha = box_alpha, colour = box_line),
                 fill = "grey85", position = position_dodge2(preserve = "single"),
                 outlier.shape = 3, outlier.color = "darkred", outlier.size = 3) +
    scale_alpha_identity() +
    scale_colour_identity() +
    geom_jitter(aes(fill = Position),
                position = position_jitterdodge(jitter.width = 0.15, dodge.width = 0.75),
                shape = 21, colour = "black", stroke = 0.3, size = 2) +
    geom_text(data = ann1, aes(x = x, y = y, label = label), size = 3.5, inherit.aes = FALSE) +
    scale_fill_brewer(palette = "Blues") +
    facet_wrap(~ dissection, scales = "free_x", strip.position = "bottom") +
    xlab(NULL) +
    ylab("Flexural Modulus (E, MPa)") +
    theme_classic() +
    scale_y_continuous(labels = number_format(accuracy = 0.01)) +
    theme(text = element_text(size = 12),
          legend.position = "top",
          legend.spacing.x = unit(0.1, "cm"),
          legend.spacing.y = unit(0.01, "cm"),
          legend.key.size = unit(0.2, "cm"),
          axis.text.x = element_blank(),
          axis.ticks.x = element_blank(),
          strip.background = element_blank(),
          strip.placement = "outside")

  p2 <- ggplot(SBLat, aes(x = Position, y = EI)) +
    geom_boxplot(aes(alpha = box_alpha, colour = box_line),
                 fill = "grey85", position = position_dodge2(preserve = "single"),
                 outlier.shape = 3, outlier.color = "darkred", outlier.size = 3) +
    scale_alpha_identity() +
    scale_colour_identity() +
    geom_jitter(aes(fill = Position),
                position = position_jitterdodge(jitter.width = 0.15, dodge.width = 0.75),
                shape = 21, colour = "black", stroke = 0.3, size = 2) +
    geom_text(data = ann2, aes(x = x, y = y, label = label), size = 3.5, inherit.aes = FALSE) +
    scale_fill_brewer(palette = "Blues") +
    facet_wrap(~ dissection, scales = "free_x", strip.position = "bottom") +
    xlab("Dissection Condition") +
    ylab(expression("Flexural Rigidity (EI, N·m"^2*")")) +
    theme_classic() +
    scale_y_continuous(labels = number_format(accuracy = 0.0001)) +
    theme(text = element_text(size = 12),
          legend.position = "none",
          axis.text.x = element_blank(),
          axis.ticks.x = element_blank(),
          strip.background = element_blank(),
          strip.placement = "outside")

  plot_grid(p1, p2, ncol = 1, align = "v", axis = "lr", rel_heights = c(1, 0.85))
}


# Torsion: G (top), GJ (middle) and GJ/L (bottom), by dissection condition and position
plot_torsion <- function(torsion) {
  p1 <- ggplot(torsion, aes(x = dissection, y = G/1e6, fill = Position)) +
    geom_boxplot(aes(group = interaction(dissection, Position)), fill = "grey85",
                 outlier.shape = 3, outlier.color = "darkred", outlier.size = 2.5,
                 position = position_dodge2(preserve = "single")) +
    geom_jitter(aes(fill = Position),
                position = position_jitterdodge(jitter.width = 0.15, dodge.width = 0.75),
                shape = 21, colour = "black", stroke = 0.3, size = 2) +
    scale_fill_brewer(palette = "Blues") +
    xlab(NULL) +
    ylab("Torsional Modulus (G, MPa)") +
    theme_classic() +
    scale_y_continuous(labels = number_format(accuracy = 0.0001)) +
    theme(text = element_text(size = 12),
          legend.position = "top")

  p2 <- ggplot(torsion, aes(x = dissection, y = GJ)) +
    geom_boxplot(aes(group = interaction(dissection, Position)), fill = "grey85",
                 outlier.shape = 3, outlier.color = "darkred", outlier.size = 3,
                 position = position_dodge2(preserve = "single")) +
    geom_jitter(aes(fill = Position),
                position = position_jitterdodge(jitter.width = 0.15, dodge.width = 0.75),
                shape = 21, colour = "black", stroke = 0.3, size = 2) +
    scale_fill_brewer(palette = "Blues") +
    xlab(NULL) +
    ylab(expression("Torsional Rigidity (GJ, N·m"^2*")")) +
    theme_classic() +
    scale_y_continuous(labels = number_format(accuracy = 0.0001)) +
    theme(text = element_text(size = 12),
          legend.position = "none")

  p3 <- ggplot(torsion, aes(x = dissection, y = GJL, fill = Position)) +
    geom_boxplot(aes(group = interaction(dissection, Position)), fill = "grey85",
                 outlier.shape = 3, outlier.color = "darkred", outlier.size = 2.5,
                 position = position_dodge2(preserve = "single")) +
    geom_jitter(aes(fill = Position),
                position = position_jitterdodge(jitter.width = 0.15, dodge.width = 0.75),
                shape = 21, colour = "black", stroke = 0.3, size = 2) +
    scale_fill_brewer(palette = "Blues") +
    xlab("Dissection Condition") +
    ylab("Torsional Stiffness (GJ/L, Nm)") +
    theme_classic() +
    scale_y_continuous(labels = number_format(accuracy = 0.0001)) +
    theme(text = element_text(size = 12),
          legend.position = "none")

  plot_grid(p1, p2, p3, ncol = 1, align = "v", axis = "lr", rel_heights = c(1, 0.9, 0.9))
}


# ===================== Range of motion, extinct taxa =====================
# These plots use 
#   grid_results (every combination of settings, with a TaxonShort column) 
#   central_vals (the central value of each parameters with a range of inputs)
# which are both generated in section 4.

# One-at-a-time sensitivity: 
#   each panel varies one setting
#   all others held at central values
plot_sensitivity <- function(grid_results, central_vals) {
  factors <- list(
    "Muscle stress\n(kPa)"          = "pressure_kPa",
    "Muscle fraction\nof half-oval" = "musc_frac",
    "How E is\ncalculated"          = "E_method",
    "Soft-tissue\nmodulus (MPa)"    = "E_soft_MPa",
    "Notochord\nmodulus"            = "noto")

  sens_plots <- list()
  for (f in names(factors)) {
    col_f <- factors[[f]]
    d <- rows_at(grid_results, central_vals[setdiff(names(central_vals), col_f)])
    if (nrow(d) == 0) {
      message("No rows for '", gsub("\n", " ", f), "': check that its central value is one of its levels")
      next
    }
    d_long <- rbind(
      data.frame(TaxonShort = d$TaxonShort, level = as.character(d[[col_f]]),
                 direction = "Lateral flexion", angle = d$lateral_deg),
      data.frame(TaxonShort = d$TaxonShort, level = as.character(d[[col_f]]),
                 direction = "Extension", angle = d$dorsal_deg))
    d_long$direction <- factor(d_long$direction, levels = c("Lateral flexion", "Extension"))
    n_lev <- length(unique(d_long$level))
    pal <- if (n_lev <= 3) brewer.pal(3, "Set1")[1:n_lev] else brewer.pal(max(n_lev, 3), "Paired")[1:n_lev]

    sens_plots[[f]] <- ggplot(d_long, aes(x = TaxonShort, y = angle, colour = level)) +
      geom_hline(yintercept = 10, linetype = "dashed", colour = "grey60") +
      geom_line(aes(group = TaxonShort), colour = "grey75", linewidth = 0.8) +
      geom_point(size = 2.2, alpha = 0.9) +
      scale_colour_manual(values = pal, name = f) +
      facet_wrap(~ direction) +
      xlab(NULL) + ylab("Angle (degrees)") +
      theme_classic() +
      theme(text = element_text(size = 11),
            axis.text.x = element_text(angle = 35, hjust = 1, face = "italic"),
            legend.position = "right",
            legend.key.size = unit(0.35, "cm"),
            strip.background = element_blank())
  }
  plot_grid(plotlist = sens_plots, ncol = 1, align = "v", axis = "lr")
}


# Published angles (ED Table 2) vs the revised model: 
#   bars: range across all combinations of muscle stresses, fractions, soft-tissue moduli  
#   blue: central settings  
#   black: maximum muscle stress (published in original paper)

plot_published_vs_revised <- function(grid_results, central_vals, musc_max, P_max) {
  # Revised model at the chosen E method, notochord modulus and oval reading
  grid_rev <- rows_at(grid_results, central_vals[c("E_method", "noto", "oval")])

  # Range across all other settings
  rng <- rbind(
    data.frame(direction = "Lateral flexion",
               aggregate(lateral_deg ~ TaxonShort, data = grid_rev, FUN = min),
               hi = aggregate(lateral_deg ~ TaxonShort, data = grid_rev, FUN = max)$lateral_deg),
    data.frame(direction = "Extension",
               setNames(aggregate(dorsal_deg ~ TaxonShort, data = grid_rev, FUN = min),
                        c("TaxonShort", "lateral_deg")),
               hi = aggregate(dorsal_deg ~ TaxonShort, data = grid_rev, FUN = max)$dorsal_deg))
  names(rng)[names(rng) == "lateral_deg"] <- "lo"
  rng$direction <- factor(rng$direction, levels = c("Lateral flexion", "Extension"))

  # Central settings, and maximum muscle force (largest fraction and stress, other settings central)
  cen_long <- stack_directions(rows_at(grid_rev, central_vals[c("E_soft_MPa", "musc_frac", "pressure_kPa")]),
                               "lateral_deg", "dorsal_deg")
  cen_long$series <- "Revised, central settings"
  max_long <- stack_directions(rows_at(grid_rev, list(E_soft_MPa = central_vals$E_soft_MPa,
                                                      musc_frac = round(musc_max, 3),
                                                      pressure_kPa = P_max/1000)),
                               "lateral_deg", "dorsal_deg")
  max_series <- paste0("Revised, max muscle (", round(musc_max, 2),
                       " of muscle area, ", P_max/1000, " kPa)")
  max_long$series <- max_series

  # Published values, Extended Data Table 2
  taxon_levels <- levels(grid_results$TaxonShort)
  pub <- data.frame(TaxonShort = factor(c("Eusthenopteron", "Tiktaalik", "Acanthostega",
                                          "Whatcheeria", "Greererpeton", "Trimerorhachis"),
                                        levels = taxon_levels),
                    lat = c(8.5, 5.5, 2.75, 32, 2, 1),
                    dv  = c(3, 2.25, 0.6, 12, 1.4, 0.25))
  pub_long <- stack_directions(pub, "lat", "dv")
  pub_long$series <- "Published (ED Table 2)"

  series_names <- c("Published (ED Table 2)", "Revised, central settings", max_series)

  ggplot() +
    geom_hline(yintercept = 10, linetype = "dashed", colour = "grey60") +
    geom_linerange(data = rng, aes(x = TaxonShort, ymin = lo, ymax = hi),
                   colour = "#9ecae1", linewidth = 5) +
    geom_point(data = cen_long, aes(x = TaxonShort, y = angle, shape = series,
                                    colour = series), size = 2.5, stroke = 1) +
    geom_point(data = max_long, aes(x = TaxonShort, y = angle, shape = series,
                                    colour = series), size = 2.5) +
    geom_point(data = pub_long, aes(x = TaxonShort, y = angle, shape = series,
                                    colour = series), fill = "#d94801", size = 3) +
    scale_shape_manual(values = setNames(c(23, 16, 16), series_names), name = NULL) +
    scale_colour_manual(values = setNames(c("#d94801", "#08519c", "black"), series_names), name = NULL) +
    guides(colour = guide_legend(nrow = 2), shape = guide_legend(nrow = 2)) +
    labs(caption = paste0("Light blue bars: revised model, range across muscle stress, muscle fraction, and soft-tissue modulus.\n",
                          "Dashed line: ~10 degree small-deflection limit.")) +
    scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.05))) +
    facet_wrap(~ direction) +
    xlab(NULL) + ylab("Angle (degrees)") +
    theme_classic() +
    theme(text = element_text(size = 11),
          axis.text.x = element_text(angle = 35, hjust = 1, face = "italic"),
          legend.position = "top",
          strip.background = element_blank())
}


# Left: column share of neck stiffness, against fish benchmarks.
# Right: % of the available muscle force needed to bend the neck 5 degrees

plot_what_limits <- function(grid_results, central_vals) {
  cen_all <- rows_at(grid_results, central_vals)
  share_long <- stack_directions(cen_all, "col_share_lat", "col_share_dv", "value")
  share_long$value <- 100*share_long$value
  pct_long <- stack_directions(cen_all, "pct_muscle_5deg_lat", "pct_muscle_5deg_dv", "value")
  # Directions in alphabetical order in this figure (Extension first)
  share_long$direction <- as.character(share_long$direction)
  pct_long$direction   <- as.character(pct_long$direction)

  pS <- ggplot(share_long, aes(x = TaxonShort, y = value, colour = direction)) +
    geom_hline(yintercept = 75, linetype = "dotted", colour = "grey40") +
    geom_point(size = 2.5, position = position_dodge(width = 0.5)) +
    annotate("text", x = 0.6, y = 110, label = "hagfish notochord (75%)",
             hjust = 0, size = 3, colour = "grey30") +
    annotate("text", x = 0.6, y = 22.5, label = "bony-fish column, abdomen (17-29%)",
             hjust = 0, size = 3, colour = "grey30") +
    annotate("rect", xmin = -Inf, xmax = Inf, ymin = 17, ymax = 29, alpha = 0.15, fill = "grey50") +
    scale_colour_manual(values = c("Lateral flexion" = "#08519c", "Extension" = "#d94801"), name = NULL) +
    scale_y_log10(labels = number_format(accuracy = 0.1)) +
    xlab(NULL) + ylab("Column share of neck stiffness (%)") +
    theme_classic() +
    theme(text = element_text(size = 11),
          axis.text.x = element_text(angle = 35, hjust = 1, face = "italic"),
          legend.position = "top")

  pM <- ggplot(pct_long, aes(x = TaxonShort, y = value, colour = direction)) +
    geom_hline(yintercept = 100, linetype = "dashed", colour = "grey40") +
    geom_point(size = 2.5, position = position_dodge(width = 0.5)) +
    annotate("text", x = 0.6, y = 140, label = "muscles cannot reach 5 degrees",
             hjust = 0, size = 3, colour = "grey30") +
    scale_colour_manual(values = c("Lateral flexion" = "#08519c", "Extension" = "#d94801"), name = NULL) +
    scale_y_log10(labels = number_format(accuracy = 1)) +
    xlab(NULL) + ylab("Muscle force needed for 5 degrees (% of available)") +
    theme_classic() +
    theme(text = element_text(size = 11),
          axis.text.x = element_text(angle = 35, hjust = 1, face = "italic"),
          legend.position = "top", legend.box = "vertical")

  plot_grid(pS, pM, ncol = 2, align = "h", axis = "tb")
}


# Published vs corrected E, across muscle stress (line type) and muscle fraction (x-axis).
#   uses  cmp (one row per taxon x stress x fraction x model x direction and
#         TaxonShort (already called in Fig. 1)

plot_E_published_vs_corrected <- function(cmp, musc_fracs) {
  cmp$direction    <- factor(cmp$direction, levels = c("Lateral flexion", "Extension"))
  cmp$model        <- factor(cmp$model, levels = c("Published E, column only",
                                                   "Corrected E, column only",
                                                   "Corrected E, column + soft tissue"))
  cmp$pressure_kPa <- factor(cmp$pressure_kPa)

  # Axis labels and line types built from the settings, so they always match them
  frac_labels <- paste0("1/", round(1/musc_fracs))
  stress_lty  <- setNames(c("dotted", "solid", "longdash", "dashed", "dotdash")[seq_along(levels(cmp$pressure_kPa))],
                          levels(cmp$pressure_kPa))

  ggplot(cmp, aes(x = musc_frac, y = angle, colour = model,
                  linetype = pressure_kPa, group = interaction(model, pressure_kPa))) +
    geom_hline(yintercept = 10, linetype = "dashed", colour = "grey60") +
    geom_line(linewidth = 0.7) +
    geom_point(size = 1.6) +
    scale_colour_manual(values = c("Published E, column only" = "#d94801",
                                   "Corrected E, column only" = "grey40",
                                   "Corrected E, column + soft tissue" = "#08519c"),
                        name = NULL) +
    scale_linetype_manual(values = stress_lty, name = "Muscle stress (kPa)") +
    scale_x_continuous(breaks = round(musc_fracs, 2), labels = frac_labels,
                       expand = expansion(mult = 0.15)) +
    scale_y_log10(labels = number_format(accuracy = 0.1)) +
    facet_grid(direction ~ TaxonShort) +
    xlab("Muscle fraction of half-oval") + ylab("Angle (degrees)") +
    theme_classic() +
    theme(text = element_text(size = 11),
          strip.background = element_blank(),
          strip.text.x = element_text(face = "italic"),
          panel.spacing.x = unit(1, "lines"),
          legend.position = "top", legend.box = "vertical")
}
