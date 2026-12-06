##################################################################################
## Fig 1: Projected Shoot Area (A), Growth Rate Boxplots (B), Growth Rate vs SWHC (C)
## In format for paper
## + Supplemental tables (xlsx) for A, B and C (see section at the bottom)
##
###################################################################################
#Import libraries
library(tidyverse)
library(car)
library(patchwork)   # needs ggplot2 >= 3.5.0 for legend.position.inside
library(multcompView) # multcompLetters() for the Tukey letters in B
library(openxlsx)     # NEW: writes the supplemental tables (install.packages("openxlsx") if needed)

#Import Data
PS2_all <- read_csv("data/PS2_all.csv") %>%
  mutate(Treatment = factor(Treatment, levels = c("20%", "40%", "60%", "80%", "100%")),
         Timepoint = factor(Timepoint, levels = c("Early", "Late")),
         Year      = factor(Year, levels = c(2010, 2014)),
         Site      = factor(Site, levels = c("Oregon", "California")))

GR_all <- read_csv("data/GR_all.csv") %>%
  mutate(SWHC      = parse_number(Treatment),                        # 20, 40, ... 100 for regression in C
         Treatment = factor(Treatment, levels = c("20%", "40%", "60%", "80%", "100%")),
         Timepoint = factor(Timepoint, levels = c("Early", "Late")),
         Year      = factor(Year, levels = c(2010, 2014)),
         Site      = factor(Site, levels = c("Oregon", "California")))

#Overall model
mod_PSA <- lm(PSA ~ Site * Year + Treatment, data = PS2_all,
              contrasts = list(Site = "contr.sum", Year = "contr.sum", Treatment = "contr.sum"))
Anova(mod_PSA, type = 3)

############################################################################################################
#Shared theme (used by A, B and C)

fig_theme <- theme_bw() + theme(
  panel.grid = element_blank(),
  panel.border = element_rect(color = "black", fill = NA, linewidth = 0.8),
  panel.spacing = unit(0.8, "lines"),
  axis.text = element_text(size = 12, face = "bold"),
  axis.text.y = element_text(size = 12, face = "bold", margin = margin(r = 1)),
  axis.title = element_text(color = "black", size = 14, face = "bold"),
  axis.title.y = element_text(color = "black", size = 14, face = "bold", margin = margin(r = 2)),
  axis.ticks.length = unit(3, "pt"),
  legend.title = element_blank(),
  legend.text = element_text(size = 11, face = "bold"),
  legend.key.size = unit(1, "lines"),
  legend.margin = margin(0, 0, 0, 0),
  legend.spacing.y = unit(0, "pt"),
  legend.justification = c(0, 0.5),
  strip.text = element_text(size = 14, face = "bold"),
  strip.background = element_blank(),
  plot.tag = element_text(size = 24, face = "bold", hjust = 0, vjust = 1),
  plot.tag.location = "plot",
  plot.tag.position = c(0.005, 1),
  plot.margin = margin(t = 0, r = 5, b = 0, l = 5)
)

# Larger x and y tick labels, plus a little more space between the y-axis title and the axis (B and C only)
tick_size_BC <- 15   # >>> tick label size for B and C; adjust here <<<
ytitle_gap_BC <- 7   # >>> gap (pt) between the y-axis title and the tick labels in B and C; adjust here <<<
tick_theme_BC <- theme(
  axis.text.x = element_text(size = tick_size_BC, face = "bold"),
  axis.text.y = element_text(size = tick_size_BC, face = "bold", margin = margin(r = 1)),
  axis.title.y = element_text(color = "black", size = 14, face = "bold", margin = margin(r = ytitle_gap_BC))
)

# Larger x tick labels for the A panels
tick_size_A <- 15    # >>> x tick label size for A; adjust here <<<
tick_theme_A <- theme(
  axis.text.x = element_text(size = tick_size_A, face = "bold")
)

# Larger y tick labels for all three A graphs
tick_size_A_y <- 13  # >>> y tick label size for all of A; adjust here <<<
tick_theme_A_y <- theme(
  axis.text.y = element_text(size = tick_size_A_y, face = "bold", margin = margin(r = 1))
)

# Extra gap between the y-axis title and the tick labels on the upper A graph
ytitle_gap_A <- 8    # >>> gap (pt) for the upper A graph's y title; adjust here <<<

# Pull the y titles of the middle (-log(P)) and lower (R2) A graphs in toward the axis
ytitle_gap_A_lower <- -4   # >>> pt; negative moves the title inward. Try -2 for less, -6 for more <<<

############################################################################################################
#Fig 1A - Projected Shoot Area over time, with P-values and adjusted R2 across TOE

PSA_summ <- PS2_all %>%
  group_by(Site, Year, Treatment, TOE) %>%
  summarise(mean_PSA = mean(PSA, na.rm = TRUE),
            se_PSA   = sd(PSA, na.rm = TRUE) / sqrt(sum(!is.na(PSA))),
            .groups = "drop")

PSA_plot <- ggplot(PSA_summ, aes(x = TOE, y = mean_PSA, color = Treatment, fill = Treatment, group = Treatment)) +
  geom_ribbon(aes(ymin = mean_PSA - se_PSA, ymax = mean_PSA + se_PSA), alpha = 0.2, color = NA) +
  geom_vline(xintercept = 410, color = "black", linetype = "11",
             linewidth = 0.5, alpha = 0.6, show.legend = FALSE) +
  geom_line(linewidth = 0.9) +
  facet_grid(Year ~ Site) +
  scale_color_viridis_d() +
  scale_fill_viridis_d() +
  labs(x = NULL, y = "Projected Shoot Area", tag = "A") +
  fig_theme + tick_theme_A + tick_theme_A_y +
  theme(axis.title.y = element_text(color = "black", size = 14, face = "bold",
                                    margin = margin(r = ytitle_gap_A)),
        legend.position = "inside",
        legend.position.inside = c(0.99, 0.01),   # bottom right of California 2014; adjust x/y here
        legend.justification = c(1, 0),
        legend.background = element_blank())

fit_one <- function(d) {
  m <- lm(PSA ~ Site * Year + Treatment, data = d,
          contrasts = list(Site = "contr.sum", Year = "contr.sum", Treatment = "contr.sum"))
  a <- as.data.frame(Anova(m, type = 3)) %>%
    rownames_to_column("Term") %>%
    filter(Term %in% c("Site", "Year", "Treatment", "Site:Year")) %>%
    select(Term, P = `Pr(>F)`)
  a$adjR2 <- summary(m)$adj.r.squared
  a
}

toe_stats <- PS2_all %>%
  group_by(TOE) %>%
  group_modify(~ tryCatch(fit_one(.x),
                          error = function(e) tibble(Term = NA_character_, P = NA_real_, adjR2 = NA_real_))) %>%
  ungroup() %>%
  filter(!is.na(Term)) %>%
  mutate(Term = factor(Term, levels = c("Site:Year", "Treatment", "Site", "Year")),
         negLogP = -log10(P))

term_cols   <- c("Site:Year" = "royalblue3", "Treatment" = "#D95F02",
                 "Site" = "#7570B3", "Year" = "#E7298A")
term_labels <- c("Site:Year" = "Site*Year", "Treatment" = "Treatment",
                 "Site" = "Site", "Year" = "Year")

#Middle: -log10(P); its legend is drawn inside the R2 graph below, so none here
P_plot <- ggplot(toe_stats, aes(x = TOE, y = negLogP, color = Term)) +
  geom_hline(yintercept = -log10(0.05), color = "black", linetype = "11", linewidth = 0.8) +
  geom_vline(xintercept = 410, color = "black", linetype = "11",
             linewidth = 0.5, alpha = 0.6, show.legend = FALSE) +
  geom_line(linewidth = 0.9, linetype = "solid") +
  scale_color_manual(values = term_cols, labels = term_labels) +
  labs(x = NULL, y = "-log(P)") +
  fig_theme + tick_theme_A_y +
  theme(legend.position = "none",
        axis.title.y = element_text(color = "black", size = 14, face = "bold",
                                    margin = margin(r = ytitle_gap_A_lower)),
        axis.text.x = element_blank(),
        axis.ticks.x = element_blank())

#Bottom: adjusted R2, carrying the legend for the P-value lines above it.
#The invisible layer (all-NA y, so nothing is drawn) only exists to create the legend entries.
R2_plot <- toe_stats %>% distinct(TOE, adjR2) %>%
  ggplot(aes(x = TOE, y = adjR2)) +
  geom_vline(xintercept = 410, color = "black", linetype = "11",
             linewidth = 0.5, alpha = 0.6, show.legend = FALSE) +
  geom_line(linewidth = 0.9) +
  geom_line(data = toe_stats %>% mutate(adjR2 = NA_real_),
            aes(color = Term), linewidth = 0.9, na.rm = TRUE) +
  scale_color_manual(values = term_cols, labels = term_labels) +
  labs(x = "Time of Experiment (h)", y = expression(bold(R^2))) +
  fig_theme + tick_theme_A + tick_theme_A_y +
  theme(axis.title.y = element_text(color = "black", size = 14, face = "bold",
                                    margin = margin(r = ytitle_gap_A_lower)),
        legend.position = "inside",
        legend.position.inside = c(0.995, 0.93),   # upper right of R2; adjust x/y here
        legend.justification = c(1, 1),
        legend.background = element_blank(),
        legend.text = element_text(size = 10, face = "bold"),
        legend.key.size = unit(0.85, "lines"),
        legend.key.width = unit(1.2, "lines"))

col_A <- (PSA_plot / P_plot / R2_plot) + plot_layout(heights = c(4, 1, 1))

############################################################################################################
#Fig 1B - Growth rate box plots with Tukey letters
#Tukey: one ANOVA per Site x Timepoint panel across all 10 Treatment x Year groups

gr_letters <- GR_all %>%
  mutate(tgrp = paste(Treatment, Year, sep = "_")) %>%
  group_by(Site, Timepoint) %>%
  group_modify(function(d, key) {
    fit <- aov(GR ~ tgrp, data = d)
    tk  <- TukeyHSD(fit)$tgrp[, "p adj"]
    L   <- multcompLetters(tk)$Letters
    tibble(tgrp = names(L), Letters = unname(L))
  }) %>%
  ungroup()

# Letters sit just above the top of each box's data (including outliers)
y_rng <- diff(range(GR_all$GR, na.rm = TRUE))

GR_letter_pos <- GR_all %>%
  mutate(tgrp = paste(Treatment, Year, sep = "_")) %>%
  group_by(Site, Timepoint, Treatment, Year, tgrp) %>%
  summarise(top = max(GR, na.rm = TRUE), .groups = "drop") %>%
  left_join(gr_letters, by = c("Site", "Timepoint", "tgrp")) %>%
  mutate(y = top + 0.03 * y_rng)

# Shared y range with headroom at the top, where the legend sits (California, Late panel)
y_lo <- min(GR_all$GR, na.rm = TRUE) - 0.02 * y_rng
y_hi <- max(GR_all$GR, na.rm = TRUE) + 0.30 * y_rng

# Hand-drawn legend, stacked vertically (2014 above 2010), top right of the California / Late panel only
lb_site <- factor("California", levels = levels(GR_all$Site))
lb_time <- factor("Late",       levels = levels(GR_all$Timepoint))
key_h   <- 0.045 * y_rng                                   # half-height of each legend key
lb_mid14 <- y_hi - 0.07 * y_rng                            # >>> move legend up/down: edit these two rows <<<
lb_mid10 <- y_hi - 0.22 * y_rng
key_x0 <- 4.40; key_x1 <- 4.75; txt_x <- 4.82              # >>> move legend left/right: edit these <<<

lb_keys <- tibble(Site = lb_site, Timepoint = lb_time,
                  Year = c("2014", "2010"),
                  xmin = key_x0, xmax = key_x1,
                  mid  = c(lb_mid14, lb_mid10),
                  ymin = mid - key_h, ymax = mid + key_h)

Fig1B <- ggplot(GR_all, aes(x = Treatment, y = GR, fill = Year)) +
  geom_boxplot(position = position_dodge(width = 0.8), linewidth = 0.6, outlier.size = 1.2,
               fatten = 1) +                                   # median line same thickness as the box outline
  geom_text(data = GR_letter_pos,
            aes(x = Treatment, y = y, label = Letters, group = Year),
            position = position_dodge(width = 0.8),
            size = 5, fontface = "bold", vjust = 0, inherit.aes = FALSE) +
  # legend layers: colored key, horizontal median line through its middle, then the label
  geom_rect(data = lb_keys, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax, fill = Year),
            color = "black", linewidth = 0.6, inherit.aes = FALSE, show.legend = FALSE) +
  geom_segment(data = lb_keys, aes(x = xmin, xend = xmax, y = mid, yend = mid),
               color = "black", linewidth = 0.6, inherit.aes = FALSE) +
  geom_text(data = lb_keys, aes(x = txt_x, y = mid, label = Year),
            size = 5.5, fontface = "bold", hjust = 0, vjust = 0.5, inherit.aes = FALSE) +
  facet_grid(Timepoint ~ Site) +
  scale_fill_manual(values = c("2010" = "skyblue3", "2014" = "#FF7700")) +
  scale_y_continuous(breaks = c(0, 5, 10, 15, 20)) +
  coord_cartesian(ylim = c(y_lo, y_hi)) +
  labs(x = "% Soil Water-Holding Capacity", y = "Growth Rate", tag = "B") +
  fig_theme + tick_theme_BC +
  theme(legend.position = "none")

############################################################################################################
#Fig 1C - Growth rate regressed on % Soil Water-Holding Capacity within each Site x Year group, Early and Late

# One group per Site x Year; color = Year (2010 skyblue3, 2014 #FF7700), a unique shape for each of the four groups,
# and linetype = Site (California solid, Oregon dashed)
grp_levels <- c("California 2014", "California 2010", "Oregon 2014", "Oregon 2010")
grp_cols   <- c("California 2014" = "#FF7700", "California 2010" = "skyblue3",
                "Oregon 2014"     = "#FF7700", "Oregon 2010"     = "skyblue3")
grp_shapes <- c("California 2014" = 17,   # filled triangle
                "California 2010" = 16,   # filled circle
                "Oregon 2014"     = 15,   # filled square
                "Oregon 2010"     = 18)   # filled diamond
grp_lines  <- c("California 2014" = "solid",  "California 2010" = "solid",
                "Oregon 2014"     = "dashed", "Oregon 2010"     = "dashed")

GR_C <- GR_all %>%
  mutate(grp = factor(paste(Site, Year), levels = grp_levels))

gr_head <- max(GR_C$GR, na.rm = TRUE) * 1.45

# Text size shared by BOTH legends (points legend in the theme, line legend in geom_text)
legend_txt_pt <- 15   # >>> legend text size in pt, used by both legends; adjust here <<<

# Line legend, hand-drawn in the white space of the Early (left) panel only
# (a ggplot legend cannot be placed in a single facet panel, so it is built from data, as in Fig 1B)
ln_leg <- tibble(grp       = factor(grp_levels, levels = grp_levels),
                 Timepoint = factor("Early", levels = levels(GR_all$Timepoint)),
                 y         = gr_head * (0.955 - 0.085 * (seq_along(grp_levels) - 1)))  # >>> row spacing: edit 0.085 <<<
ln_x0 <- 21; ln_x1 <- 33; ln_txt <- 35    # >>> line start, line end, text start (x units, % SWHC); adjust here <<<

# Points legend (ggplot legend, top right of the Late panel): the four shapes in their year colors
pt_guide <- guide_legend(ncol = 1, override.aes = list(size = 4.2, linetype = 0))

Fig1C <- ggplot(GR_C, aes(x = SWHC, y = GR, color = grp, shape = grp)) +
  geom_point(size = 2.8, alpha = 0.7) +
  geom_smooth(aes(linetype = grp), method = "lm", se = FALSE, formula = y ~ x, linewidth = 0.8,
              show.legend = FALSE) +
  # hand-drawn line legend (Early panel only): line in the group's line type and color, then the group name
  geom_segment(data = ln_leg, aes(x = ln_x0, xend = ln_x1, y = y, yend = y, color = grp, linetype = grp),
               linewidth = 1.1, inherit.aes = FALSE, show.legend = FALSE) +
  geom_text(data = ln_leg, aes(x = ln_txt, y = y, label = grp),
            size = legend_txt_pt / .pt, fontface = "bold", hjust = 0, vjust = 0.5,
            color = "black", inherit.aes = FALSE) +
  facet_wrap(~ Timepoint) +
  scale_color_manual(values = grp_cols,   breaks = grp_levels, name = NULL) +
  scale_shape_manual(values = grp_shapes, breaks = grp_levels, name = NULL) +
  scale_linetype_manual(values = grp_lines, breaks = grp_levels, name = NULL) +
  scale_x_continuous(breaks = c(20, 40, 60, 80, 100)) +
  scale_y_continuous(breaks = c(0, 5, 10, 15, 20)) +
  guides(color = pt_guide, shape = pt_guide, linetype = "none") +
  coord_cartesian(ylim = c(0, gr_head)) +
  labs(x = "% Soil Water-Holding Capacity", y = "Growth Rate", tag = "C") +
  fig_theme + tick_theme_BC +
  theme(legend.position = "inside",
        legend.position.inside = c(0.99, 0.97),   # top right of the Late panel; adjust x/y here
        legend.justification = c(1, 1),
        legend.background = element_rect(fill = "white", color = NA),
        legend.text = element_text(size = legend_txt_pt, face = "bold", color = "black"),
        legend.key.size = unit(1.5, "lines"),
        legend.spacing.y = unit(2, "pt"))

col_BC <- (Fig1B / Fig1C) + plot_layout(heights = c(1.7, 1.3))

############################################################################################################
#Combine: A on the left, B over C on the right

Fig1 <- (col_A | col_BC) + plot_layout(widths = c(1, 1.15))
Fig1

dir.create("paper_graphs", showWarnings = FALSE)
ggsave("paper_graphs/Fig1.pdf", Fig1, width = 18, height = 11, units = "in", device = "pdf")


############################################################################################################
############################################################################################################
## NEW: SUPPLEMENTAL TABLES (xlsx) -> paper_tables/
##   Fig1A_table.xlsx            one row per TOE: raw P for each term + adjusted R2
##   Fig1B_ANOVA_table.xlsx      full Type III ANOVA of GR, Early block above Late block
##   Fig1C_regression_table.xlsx slope, P-value (slope) and R2 for each Timepoint x Site x Year group
##
## Rounding: Slope, Sum Sq, F value -> 2 decimals, BUT a value that would show as 0.00 is given at
##             2 significant figures instead (e.g. 0.0034), so nothing is ever displayed as 0.00
##           R2 and adjR2 -> 2 decimals; anything < 0.01 is shown as "<0.01"
##           Df -> integer
##           P-value: >= 0.01 -> 2 decimals; 0.001 to < 0.01 -> 3 decimals; < 0.001 -> "<0.001"
############################################################################################################

# Make sure openxlsx is installed and loaded (needed here even if the top of the script was not re-run)
if (!requireNamespace("openxlsx", quietly = TRUE)) install.packages("openxlsx")
library(openxlsx)

dir.create("paper_tables", showWarnings = FALSE)

hdr_style  <- createStyle(textDecoration = "bold", border = "TopBottom", borderStyle = "thin",
                          halign = "center")                  # rule above and below the header row
end_style  <- createStyle(border = "bottom", borderStyle = "thin")   # rule below the last row
lab_style  <- createStyle(textDecoration = "bold", fontSize = 13)
term_style <- createStyle(textDecoration = "bold", halign = "center")
int_style  <- createStyle(numFmt = "0", halign = "center")
txt_style  <- createStyle(halign = "center")                   # formatted values are stored as text; all cells centered

# P-value formatter (returns text so trailing zeros are kept, e.g. "0.50", "0.00960")
fmt_p <- function(p) {
  out <- rep(NA_character_, length(p))
  ok  <- !is.na(p)
  out[ok & p >= 0.01]            <- sprintf("%.2f", p[ok & p >= 0.01])
  mid <- ok & p >= 0.001 & p < 0.01
  out[mid]                       <- sprintf("%.3f", p[mid])      # 3 decimal places, e.g. 0.00467 -> "0.005"
  out[ok & p < 0.001]            <- "<0.001"
  out
}

# Slope / Sum Sq / F value: 2 decimals, but a value that would print as 0.00 keeps 2 significant figures
fmt_num <- function(x) {
  out  <- rep(NA_character_, length(x))
  ok   <- !is.na(x)
  tiny <- ok & x != 0 & round(x, 2) == 0
  norm <- ok & !tiny
  out[norm] <- sprintf("%.2f", x[norm])
  out[tiny] <- formatC(signif(x[tiny], 2), format = "fg", digits = 2, flag = "#")
  out
}

# R2 / adjR2: 2 decimals, anything below 0.01 shown as "<0.01"
fmt_r2 <- function(x) {
  out <- rep(NA_character_, length(x))
  ok  <- !is.na(x)
  out[ok & x < 0.01]  <- "<0.01"
  out[ok & x >= 0.01] <- sprintf("%.2f", x[ok & x >= 0.01])
  out
}

############################################################################################################
#Table 1A - one row per TOE. Columns: TOE, Site:Year, Treatment, Site, Year (raw P-values), adjR2
#Uses toe_stats, which comes from the same per-TOE Type III model used for the figure

tab_1A <- toe_stats %>%
  select(TOE, Term, P, adjR2) %>%
  pivot_wider(names_from = Term, values_from = P) %>%
  select(TOE, `Site:Year`, Treatment, Site, Year, adjR2) %>%
  rename(`Site*Year` = `Site:Year`) %>%
  arrange(TOE) %>%
  mutate(across(c(`Site*Year`, Treatment, Site, Year), fmt_p),
         adjR2 = fmt_r2(adjR2))

wb1 <- createWorkbook()
addWorksheet(wb1, "Fig1A", gridLines = FALSE)
writeData(wb1, "Fig1A", tab_1A, headerStyle = hdr_style)
addStyle(wb1, "Fig1A", txt_style,  rows = 2:(nrow(tab_1A) + 1), cols = 1:6, gridExpand = TRUE)
setColWidths(wb1, "Fig1A", cols = 1:ncol(tab_1A), widths = c(7, 11, 11, 9, 9, 9))
addStyle(wb1, "Fig1A", end_style, rows = nrow(tab_1A) + 1, cols = 1:ncol(tab_1A), gridExpand = TRUE, stack = TRUE)
saveWorkbook(wb1, "paper_tables/Fig1A_table.xlsx", overwrite = TRUE)

############################################################################################################
#Table 1B - full Type III ANOVA: GR ~ Site * Year + Treatment, fit separately for Early and Late
#Laid out like the Anova() console output: Term | Sum Sq | Df | F value | Pr(>F)
#Sum contrasts are used (as in fit_one) so the Type III tests are valid. No Tukey output.

wb2 <- createWorkbook()
addWorksheet(wb2, "Fig1B_ANOVA", gridLines = FALSE)

row_now <- 1
for (tp in c("Early", "Late")) {
  d <- GR_all %>% filter(Timepoint == tp)
  m <- lm(GR ~ Site * Year + Treatment, data = d,
          contrasts = list(Site = "contr.sum", Year = "contr.sum", Treatment = "contr.sum"))
  a <- as.data.frame(Anova(m, type = 3))
  
  tab_B <- tibble(Term       = sub(":", "*", rownames(a)),
                  `Sum Sq`   = fmt_num(a[["Sum Sq"]]),
                  Df         = as.integer(a[["Df"]]),
                  `F value`  = fmt_num(a[["F value"]]),
                  `Pr(>F)`   = fmt_p(a[["Pr(>F)"]]))
  
  first <- row_now + 2
  last  <- row_now + 1 + nrow(tab_B)
  
  # label row (e.g. "Early"), then header + ANOVA rows directly beneath it
  writeData(wb2, "Fig1B_ANOVA", paste0(tp, " -- Type III ANOVA, GR ~ Site * Year + Treatment"),
            startRow = row_now, startCol = 1)
  addStyle(wb2, "Fig1B_ANOVA", lab_style, rows = row_now, cols = 1)
  
  writeData(wb2, "Fig1B_ANOVA", tab_B, startRow = row_now + 1, startCol = 1,
            headerStyle = hdr_style, na.string = "")        # Residuals F and P are blank, as in Anova()
  addStyle(wb2, "Fig1B_ANOVA", term_style, rows = first:last, cols = 1)
  addStyle(wb2, "Fig1B_ANOVA", int_style,  rows = first:last, cols = 3,          gridExpand = TRUE)
  addStyle(wb2, "Fig1B_ANOVA", txt_style,  rows = first:last, cols = c(2, 4, 5), gridExpand = TRUE)
  
  addStyle(wb2, "Fig1B_ANOVA", end_style, rows = last, cols = 1:5, gridExpand = TRUE, stack = TRUE)
  
  row_now <- row_now + nrow(tab_B) + 4                      # one blank row between blocks
}
setColWidths(wb2, "Fig1B_ANOVA", cols = 1:5, widths = c(13, 10, 6, 9, 9))
saveWorkbook(wb2, "paper_tables/Fig1B_ANOVA_table.xlsx", overwrite = TRUE)

############################################################################################################
#Table 1C - simple regression GR ~ SWHC within each Timepoint x Site x Year group
#Slope, P-value of the slope, and plain R2 (n is added for reference)

fit_reg <- function(d) {
  m  <- lm(GR ~ SWHC, data = d)
  sm <- summary(m)
  tibble(n     = nobs(m),
         Slope = coef(sm)["SWHC", "Estimate"],
         P     = coef(sm)["SWHC", "Pr(>|t|)"],
         R2    = sm$r.squared)
}

tab_1C <- GR_C %>%
  group_by(Timepoint, grp) %>%
  group_modify(~ fit_reg(.x)) %>%
  ungroup() %>%
  arrange(Timepoint, grp) %>%
  rename(Group = grp, `P-value` = P) %>%
  mutate(Group     = as.character(Group),
         Timepoint = as.character(Timepoint),
         n         = as.integer(n),
         Slope     = fmt_num(Slope),
         R2        = fmt_r2(R2),
         `P-value` = fmt_p(`P-value`))

wb3 <- createWorkbook()
addWorksheet(wb3, "Fig1C", gridLines = FALSE)
writeData(wb3, "Fig1C", tab_1C, headerStyle = hdr_style)
addStyle(wb3, "Fig1C", txt_style,  rows = 2:(nrow(tab_1C) + 1), cols = 1:2,        gridExpand = TRUE)
addStyle(wb3, "Fig1C", int_style,  rows = 2:(nrow(tab_1C) + 1), cols = 3,          gridExpand = TRUE)
addStyle(wb3, "Fig1C", txt_style,  rows = 2:(nrow(tab_1C) + 1), cols = 4:6,        gridExpand = TRUE)
setColWidths(wb3, "Fig1C", cols = 1:ncol(tab_1C), widths = c(10, 16, 5, 8, 9, 7))
addStyle(wb3, "Fig1C", end_style, rows = nrow(tab_1C) + 1, cols = 1:ncol(tab_1C), gridExpand = TRUE, stack = TRUE)
saveWorkbook(wb3, "paper_tables/Fig1C_regression_table.xlsx", overwrite = TRUE)

message("Tables written to paper_tables/")