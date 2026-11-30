# I was curious about how things would change if we limited range of motion to
# when the head would theoretically come into contact with the body. This would 
# be the case if there were no limit on bending due to material properties, only
# the physical tissue blocking rotation. This is true for a lot of extant 
# critters like scaleless elongate fishes, salamanders, hagfish, etc.

# Neck stiffness and mobility from the actual vertebral cross-sections ("CT-style" 
# layer model) Updated 11/23 to match the neck model in SturgeonDataPlottingCode.Rmd.
#
# TO RUN: first run SturgeonDataPlottingCode.Rmd through section 2 ("Original
# column-only model"). This script uses these objects from the notebook:
#   - Model settings: noto_source, E_noto_hagfish, E_soft_vals, E_soft_central, 
#     pressures,P_central, musc_fracs, musc_central, oval_readings, insertion_at
#   - SturgeonBending (with E and E_timo), taxa (Taxon, L, musc_a_cm, musc_b_cm)
# It also reads ExtinctTaxa_SectionGeometry.csv (must be in the working directory).
#
# Geometry comes from Extended Data Fig. 2 (scale bars = 1 cm), measured in
# ExtinctTaxa_SectionGeometry.csv:
#   - anterior view = cross-sectional slice: bone area, notochord area, and 
#     second moments of the bone about notochord center (I_bone_lat, I_bone_dv)
#   - lateral view = how continuous the bone is along the neck at each height
#     (cont_*; joint fraction = 1 - continuity)
#
# Each horizontal layer of bone is rigid bone in series with soft joint tissue, 
# so a layer's effective stiffness scales with 1/(joint fraction at that height). 
# Summing over the slice gives:
#   S = sum[ distance^2 * dA / joint_fraction ]   (S_lat, S_dv)
#
# The sturgeon (Fig. 1D slice, scaled to the tested Position 1 columns, with 
# continuity from Fig. 1a) is treated the same: 
#   E_joint = (EI_column_measured - EI_notochord) / S_sturgeon
#   fossil EI_column = E_noto * pi*D^4/64 + E_joint * S_fossil
#
# Neck: column + soft tissue, about notochord axis, with neural spine tip at the 
# dorsal surface of the oval:
#   axis = [top of oval] - [spine height above notochord]
#
# Muscle force = muscle stress x fraction x muscle area, where the muscle area 
# is the area of the lateral half of the oval (lateral flexion) or the segment 
# of the oval above the notochord (extension), minus the area of the vertebral 
# column in that region.
#
# Head rotation: muscle runs from the notochord at the base of the neck to the 
# skull, a distance (c) from the notochord axis, so:
#   theta = F*c*cos(phi)*L/(2*EI), phi = atan(c/L).

# --- Read in Data --- #
geo <- read.csv("ExtinctTaxa_SectionGeometry.csv", check.names = FALSE)
st_geo <- geo[grepl("sturgeon", geo$Taxon), ]
geo    <- geo[!grepl("sturgeon", geo$Taxon), ]

# --- Calibrate joint tissue from sturgeon Position 1 --- #
P1col  <- subset(SturgeonBending, dissection == "column"    & Position == "Position 1")
P1noto <- subset(SturgeonBending, dissection == "notochord" & Position == "Position 1")
d_st   <- mean(P1noto$diameter[P1noto$orientation == "Lateral"], na.rm = TRUE)/1000   # m
I_noto_st <- pi*d_st^4/64
E_noto_use <- if (noto_source == "hagfish") E_noto_hagfish else
                mean(P1noto$E, na.rm = TRUE)                    # Pa

E_joint <- c()
for (o in c("Lateral", "Dorso")) {
  EI_col_st <- mean(P1col$E_timo[P1col$orientation == o]*P1col$I[P1col$orientation == o], 
                    na.rm = TRUE)
  S_st <- ifelse(o == "Lateral", st_geo$S_lat_cm4, st_geo$S_dv_cm4)*1e-8  # cm^4 -> m^4
  E_joint[o] <- (EI_col_st - E_noto_use*I_noto_st)/S_st
}
E_joint      # effective modulus of the joint tissue (Pa)

# --- Fossil columns and necks ---
# Supp. Fig. 3 a and b are full skull height and width
oval_full <- oval_readings[[1]]    

ct_results <- data.frame()
for (Es in E_soft_vals) {       # loop through range of soft tissue E values 
  for (mf in musc_fracs) {      # loop through range of muscle fractions
    for (P in pressures) {      # loop through range of muscle pressures
      for (i in 1:nrow(geo)) {  # loop through all of the fosiil geometries
        tx <- geo$Taxon[i]
        ti <- match(tx, taxa$Taxon)
        L  <- taxa$L[ti]

        # 1) Column stiffness (notochord + joint tissue weighted by bone continuity)
        D   <- geo$D_noto_cm[i]/100
        I_n <- pi*D^4/64
        EIcol_lat <- E_noto_use*I_n + E_joint[["Lateral"]]*geo$S_lat_cm4[i]*1e-8
        EIcol_dv  <- E_noto_use*I_n + E_joint[["Dorso"]]  *geo$S_dv_cm4[i]*1e-8

        # 2) Neck oval and bending axis
        sv <- taxa$musc_b_cm[ti]/100*ifelse(oval_full, 0.5, 1)  # vertical semi-axis (m)
        sl <- taxa$musc_a_cm[ti]/100*ifelse(oval_full, 0.5, 1)  # lateral semi-axis (m)
        A_body <- pi*sv*sl                                      # area
          # notochord axis, above oval center
        y_ax <- sv - geo$top_above_noto_cm[i]/100               
          # Check if making the notocord the center of bending keeps the vertebral
          # column witnin the area of the oval and adjust if needed
        fits <- (y_ax - geo$noto_above_bottom_cm[i]/100) >= -sv
        
        # 3) Neck stiffness = column + soft tissue, about the notochord axis
        I_env_lat  <- geo$I_bone_lat_cm4[i]*1e-8 + I_n  # column envelope
        I_env_dv   <- geo$I_bone_dv_cm4[i]*1e-8  + I_n
        I_body_lat <- pi*sv*sl^3/4
        I_body_dv  <- pi*sv^3*sl/4 + A_body*y_ax^2      # oval about notochord axis
        EIneck_lat <- EIcol_lat + Es*(I_body_lat - I_env_lat)
        EIneck_dv  <- EIcol_dv  + Es*(I_body_dv  - I_env_dv)

        # 4) Muscle area and force
        A_col      <- (geo$A_bone_cm2[i] + geo$A_noto_cm2[i])*1e-4
          # lateral half of oval minus half of column area
        A_musc_lat <- max(A_body/2 - A_col/2, 0)    
        t_ax <- max(min(y_ax/sv, 1), -1)
        A_oval_above <- sv*sl*(pi/2 - asin(t_ax) - t_ax*sqrt(1 - t_ax^2))
        A_col_above  <- (geo$A_bone_above_noto_cm2[i] + geo$A_noto_cm2[i]/2)*1e-4
          # above the notochord minus column above
        A_musc_dv    <- max(A_oval_above - A_col_above, 0)    
        F_lat <- P*mf*A_musc_lat
        F_dv  <- P*mf*A_musc_dv

        # 5) Muscle line of action and head rotation
        d_lat <- 4*sl/(3*pi)                      # centroid of lateral half
        y_bar <- if (t_ax < 1) 
                      sv*(2/3)*(1-t_ax^2)^1.5/(acos(t_ax) - t_ax*sqrt(1-t_ax^2)) 
                 else sv
        d_dv  <- y_bar - y_ax                     # centroid of muscle above axis
        c_lat <- if (insertion_at == "rim") sl        else d_lat
        c_dv  <- if (insertion_at == "rim") sv - y_ax else d_dv
        lateral_deg <- F_lat*c_lat*cos(atan(c_lat/L))*L/(2*EIneck_lat)*180/pi
        dorsal_deg  <- F_dv *c_dv *cos(atan(c_dv /L))*L/(2*EIneck_dv )*180/pi

        ct_results <- rbind(ct_results, data.frame(
          E_soft_MPa = Es/1e6, musc_frac = round(mf, 3), pressure_kPa = P/1000,
          Taxon = tx, column_fits = fits,
          EIcol_lat = EIcol_lat, EIcol_dv = EIcol_dv,
          col_share_lat = EIcol_lat/EIneck_lat, col_share_dv = EIcol_dv/EIneck_dv,
          muscle_force_lat_N = F_lat, muscle_force_dv_N = F_dv,
          lateral_deg = lateral_deg, dorsal_deg = dorsal_deg))
      }
    }
  }
}
ct_results[, -c(1:5)] <- signif(ct_results[, -c(1:5)], 3)

# Display central settings (full table is in ct_results)
subset(ct_results, E_soft_MPa == E_soft_central/1e6 & 
                   musc_frac == round(musc_central, 3) &
                   pressure_kPa == P_central/1000)
