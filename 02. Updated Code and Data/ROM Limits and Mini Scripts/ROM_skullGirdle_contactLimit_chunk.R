# Skull-shoulder girdle contact limit on lateral flexion
# When the neck bends sideways, the back corner of the skull on the concave side swings
# toward the front of the shoulder girdle. Treat the neck as bending with uniform curvature
# (constant moment, as in the muscle model) over its length L, with the skull rigid at its
# end. The skull's posterolateral corner sits a half-width w from the midline. After the
# neck bends by theta, that corner's position along the body is
#   x = sin(theta) * (L/theta - w)
# so it reaches the plane of the girdle (x = 0) when L/theta = w, i.e.
#   theta_contact = L/w   (radians)
# Inputs, the same for every taxon: gap = neck length L (ED Table 4, length across
# centra) and w = b/2, half the skull width b from Supplementary Fig. 3 (full-dimension
# reading). Assumes the girdle is at least as wide as the skull and that the gap at the
# skull's corner equals the neck length; if the cleithrum or skull extends into the neck
# region laterally, the real gap is smaller and so is the limit. For Eusthenopteron, which
# has no head-shoulder separation, this is the limit IF its anterior-most region were free,
# matching how the paper treats that region (ED Table 2 footnote).
contact <- data.frame(Taxon = taxa$Taxon,
                      TaxonShort = taxon_short[match(taxa$Taxon, taxon_order)],
                      gap_cm = taxa$length_cm,
                      b_cm = taxa$musc_a_cm,
                      half_width_cm = taxa$musc_a_cm/2)
contact$contact_rad <- contact$gap_cm/contact$half_width_cm
contact$contact_deg <- contact$contact_rad*180/pi
contact$limit_deg   <- pmin(contact$contact_deg, 90)      # a head can't turn past 90 degrees
contact_table <- contact[, c("TaxonShort", "gap_cm", "b_cm", "half_width_cm", "contact_rad",
                             "contact_deg", "limit_deg")]
contact_table[, -1] <- signif(contact_table[, -1], 3)
contact_table

# Published values vs. revised ranges, with the contact limit applied to lateral flexion
grid_lim <- subset(neck_results, oval == names(oval_readings)[1])
grid_lim$TaxonShort <- factor(taxon_short[match(grid_lim$Taxon, taxon_order)], levels = taxon_short)
grid_lim$limit_deg  <- contact$limit_deg[match(grid_lim$Taxon, contact$Taxon)]
grid_lim$lat_limited <- pmin(grid_lim$lateral_deg, grid_lim$limit_deg)

rng_lim <- rbind(
  data.frame(direction = "Lateral flexion",
             TaxonShort = levels(grid_lim$TaxonShort),
             lo = tapply(grid_lim$lat_limited, grid_lim$TaxonShort, min),
             hi = tapply(grid_lim$lat_limited, grid_lim$TaxonShort, max)),
  data.frame(direction = "Extension",
             TaxonShort = levels(grid_lim$TaxonShort),
             lo = tapply(grid_lim$dorsal_deg, grid_lim$TaxonShort, min),
             hi = tapply(grid_lim$dorsal_deg, grid_lim$TaxonShort, max)))
rng_lim$TaxonShort <- factor(rng_lim$TaxonShort, levels = taxon_short)

cen_lim <- subset(grid_lim, E_soft_MPa == E_soft_central/1e6 & musc_frac == round(musc_central, 3) &
                    pressure_kPa == P_central/1000)
cen_long_lim <- rbind(
  data.frame(TaxonShort = cen_lim$TaxonShort, direction = "Lateral flexion", angle = cen_lim$lat_limited),
  data.frame(TaxonShort = cen_lim$TaxonShort, direction = "Extension",       angle = cen_lim$dorsal_deg))
lim_marks <- data.frame(TaxonShort = factor(contact$TaxonShort, levels = taxon_short),
                        direction = "Lateral flexion", angle = contact$limit_deg)
lim_marks <- lim_marks[!is.na(lim_marks$angle), ]
pub_lim <- data.frame(TaxonShort = factor(rep(taxon_short, 2), levels = taxon_short),
                      direction = rep(c("Lateral flexion", "Extension"), each = 6),
                      angle = c(8.5, 5.5, 2.75, 32, 2, 1, 3, 2.25, 0.6, 12, 1.4, 0.25))
for (nm in c("rng_lim", "cen_long_lim", "lim_marks", "pub_lim")) {
  x <- get(nm); x$direction <- factor(x$direction, levels = c("Lateral flexion", "Extension")); assign(nm, x)
}
cen_long_lim$series <- "Revised, central settings"
pub_lim$series      <- "Published (ED Table 2)"
lim_marks$series    <- "Skull-girdle contact limit"

PubVsNewLimited <- ggplot() +
  geom_hline(yintercept = 10, linetype = "dashed", colour = "grey60") +
  geom_linerange(data = rng_lim, aes(x = TaxonShort, ymin = lo, ymax = hi),
                 colour = "#9ecae1", linewidth = 5) +
  geom_point(data = lim_marks, aes(x = TaxonShort, y = angle, shape = series, colour = series),
             size = 6) +
  geom_point(data = cen_long_lim, aes(x = TaxonShort, y = angle, shape = series, colour = series),
             size = 2.5) +
  geom_point(data = pub_lim, aes(x = TaxonShort, y = angle, shape = series, colour = series),
             fill = "#d94801", size = 3) +
  scale_shape_manual(values = c("Published (ED Table 2)" = 23, "Revised, central settings" = 16,
                                "Skull-girdle contact limit" = 95), name = NULL) +
  scale_colour_manual(values = c("Published (ED Table 2)" = "#d94801", "Revised, central settings" = "#08519c",
                                 "Skull-girdle contact limit" = "black"), name = NULL) +
  scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.05))) +
  facet_wrap(~ direction) +
  xlab(NULL) + ylab("Angle (degrees)") +
  labs(caption = paste0("Light blue bars: revised model (column + soft tissue), range across muscle stress,\n",
                        "muscle fraction, and soft-tissue modulus. Lateral flexion capped at the skull-girdle contact angle (black bar);\n",
                        "Eusthenopteron has no head-shoulder separation, so no cap. Dashed line: ~10 degrees.")) +
  theme_classic() +
  theme(text = element_text(size = 11),
        plot.caption = element_text(size = 8.5),
        axis.text.x = element_text(angle = 35, hjust = 1, face = "italic"),
        legend.position = "top",
        strip.background = element_blank())
PubVsNewLimited
#ggsave("ROM_published_vs_revised_contactLimit.png", plot = PubVsNewLimited, width = 8.5, height = 5, units = "in")

# Same comparison for the column-only model (no soft tissue): corrected E, updated muscle
# area, updated line of action, bending about the notochord (StepAxis, from the column-only
# chunk), with lateral flexion capped at the skull-girdle contact angle. Values above 90
# degrees (Eusthenopteron lateral, which has no free neck to cap) are drawn at 90 and labelled.
col_lim <- subset(step, model == "axis")
col_lim$limit_deg <- contact$limit_deg[match(col_lim$TaxonShort, contact$TaxonShort)]
col_lim$angle_limited <- ifelse(col_lim$direction == "Lateral flexion",
                                pmin(col_lim$angle, col_lim$limit_deg), col_lim$angle)
rng_c <- aggregate(angle_limited ~ TaxonShort + direction, data = col_lim, FUN = range)
rng_c <- data.frame(TaxonShort = rng_c$TaxonShort, direction = rng_c$direction,
                    lo = rng_c$angle_limited[, 1], hi = rng_c$angle_limited[, 2])
cen_c <- subset(col_lim, abs(musc_frac - round(musc_central, 3)) < 1e-6 & pressure_kPa == P_central/1000)
cen_c$series <- "Revised, central settings"
over_c <- subset(rng_c, hi > 90)

ColumnLimited <- ggplot() +
  geom_hline(yintercept = 10, linetype = "dashed", colour = "grey60") +
  # bars whose whole range is at the cap get a small visible height
  geom_linerange(data = rng_c, aes(x = TaxonShort,
                                   ymin = pmin(ifelse(hi - lo < 1, lo - 1.5, lo), 87),
                                   ymax = pmin(ifelse(hi - lo < 1, hi + 1.5, hi), 90)),
                 colour = "#9ecae1", linewidth = 5) +
  geom_point(data = lim_marks, aes(x = TaxonShort, y = angle, shape = series, colour = series), size = 6) +
  geom_point(data = cen_c, aes(x = TaxonShort, y = pmin(angle_limited, 90), shape = series, colour = series),
             size = 2.5) +
  geom_point(data = pub_lim, aes(x = TaxonShort, y = angle, shape = series, colour = series),
             fill = "#d94801", size = 3) +
  geom_text(data = over_c, aes(x = TaxonShort, y = 90, label = paste0("max ", signif(hi, 2))),
            vjust = -0.6, size = 2.8) +
  scale_shape_manual(values = c("Published (ED Table 2)" = 23, "Revised, central settings" = 16,
                                "Skull-girdle contact limit" = 95), name = NULL) +
  scale_colour_manual(values = c("Published (ED Table 2)" = "#d94801", "Revised, central settings" = "#08519c",
                                 "Skull-girdle contact limit" = "black"), name = NULL) +
  scale_y_continuous(limits = c(0, 100), breaks = seq(0, 90, 15)) +
  facet_wrap(~ direction) +
  xlab(NULL) + ylab("Angle (degrees)") +
  labs(title = "Column only (no soft tissue), lateral flexion capped at skull-girdle contact",
       caption = paste0("Light blue bars: range across muscle stress and muscle fraction.\n",
                        "Corrected E, updated muscle area, line of action, bending about the notochord.\n",
                        "Black bars: skull-girdle contact angle, theta = L/(b/2) from neck length and skull width (Supp. Fig. 3).")) +
  theme_classic() +
  theme(text = element_text(size = 11),
        plot.title = element_text(size = 11),
        plot.caption = element_text(size = 8.5),
        axis.text.x = element_text(angle = 35, hjust = 1, face = "italic"),
        legend.position = "top",
        strip.background = element_blank())
ColumnLimited
#ggsave("ROM_columnOnly_contactLimit.png", plot = ColumnLimited, width = 8.5, height = 5, units = "in")
