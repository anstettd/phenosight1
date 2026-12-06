library(tidyverse)
library(car)
library(patchwork)

# ---- Data -----------------------------------------------------------------
PS2_all <- read_csv("data/PS2_all.csv") %>%
  mutate(Treatment = factor(Treatment, levels = c("20%", "40%", "60%", "80%", "100%")),
         Timepoint = factor(Timepoint, levels = c("Early", "Late")),
         Year = factor(Year, levels = c(2010, 2014)),
         Site = factor(Site, levels = c("Oregon", "California")))

# ---- Lag-2 predictors (24 h = 2 steps of 12 TOE) --------------------------
lag_hours <- 24

lagged <- PS2_all %>%
  select(Population, Treatment, Site, Year, TOE, ChlIdx, AriIdx) %>%
  mutate(TOE = TOE + lag_hours) %>%
  rename(ChlIdx_lag2 = ChlIdx, AriIdx_lag2 = AriIdx)

PS2_lag <- PS2_all %>%
  left_join(lagged, by = c("Population", "Treatment", "Site", "Year", "TOE"))

PS2_early_lagged <- PS2_lag %>% filter(Timepoint == "Early")
PS2_late_lagged  <- PS2_lag %>% filter(Timepoint == "Late")

# ---- Models ---------------------------------------------------------------
# Sum contrasts so the Type III tests are valid (we are testing a Site x Year interaction)
sum_contr <- list(Site = "contr.sum", Year = "contr.sum", Treatment = "contr.sum")

lm_chl_early <- lm(Fv.Fm ~ ChlIdx_lag2 + Site * Year + Treatment, data = PS2_early_lagged, contrasts = sum_contr)
lm_ari_early <- lm(Fv.Fm ~ AriIdx_lag2 + Site * Year + Treatment, data = PS2_early_lagged, contrasts = sum_contr)
lm_chl_late  <- lm(Fv.Fm ~ ChlIdx_lag2 + Site * Year + Treatment, data = PS2_late_lagged,  contrasts = sum_contr)
lm_ari_late  <- lm(Fv.Fm ~ AriIdx_lag2 + Site * Year + Treatment, data = PS2_late_lagged,  contrasts = sum_contr)

Anova(lm_chl_early, type = 3)
Anova(lm_ari_early, type = 3)
Anova(lm_chl_late,  type = 3)
Anova(lm_ari_late,  type = 3)

# ---- Theme ----------------------------------------------------------------
tag_y <- 0.955   # >>> vertical position of the A / B tags (1 = very top); lower number = lower <<<
tag_x <- 0.005   # >>> horizontal position of the tags <<<

fig_theme <- theme_bw() + theme(
  panel.grid = element_blank(),
  axis.text = element_text(size = 10, face = "bold"),
  axis.text.y = element_text(size = 11, face = "bold", margin = margin(r = 1)),
  axis.title = element_text(color = "black", size = 14, face = "bold"),
  axis.title.y = element_text(color = "black", size = 14, face = "bold", margin = margin(r = 2)),
  axis.ticks.length = unit(2, "pt"),
  legend.title = element_blank(),
  legend.text = element_text(size = 11, face = "bold"),
  legend.key.size = unit(1, "lines"),
  legend.margin = margin(0, 0, 0, 0),
  legend.spacing.y = unit(0, "pt"),
  strip.text = element_text(size = 12, face = "bold"),
  strip.background = element_blank(),
  # A / B tags sit inside each plot, level with the 20%, 40%... strip labels
  plot.tag = element_text(size = 14, face = "bold", hjust = 0, vjust = 0.5),
  plot.tag.location = "plot",
  plot.tag.position = c(tag_x, tag_y),
  plot.margin = margin(t = 0, r = 5, b = 0, l = 5)
)

# Colour = Year (2010 skyblue3, 2014 orange) for BOTH sites
# Linetype = Site (California solid, Oregon dashed)
grp_levels <- c("California 2014", "California 2010", "Oregon 2014", "Oregon 2010")
grp_cols   <- c("California 2014" = "#FF7700", "California 2010" = "skyblue3",
                "Oregon 2014"     = "#FF7700", "Oregon 2010"     = "skyblue3")
grp_lines  <- c("California 2014" = "solid",  "California 2010" = "solid",
                "Oregon 2014"     = "dashed", "Oregon 2010"     = "dashed")

# ---- Plot function --------------------------------------------------------
# Columns = % WHC treatment; Oregon and California share each panel (4 lines: Site x Year)
# early = TRUE -> no x-axis title, no legend, tag "A Early" (top row)
# early = FALSE -> x-axis title, vertical legend inside bottom right, tag "B Late" (bottom row)
make_xy <- function(data, xvar, xlab, early = FALSE) {
  d <- data %>%
    filter(!is.na(.data[[xvar]]), !is.na(Fv.Fm)) %>%
    mutate(grp = factor(paste(Site, Year), levels = grp_levels))
  
  p <- ggplot(d, aes(x = .data[[xvar]], y = Fv.Fm,
                     color = grp, fill = grp, linetype = grp, group = grp)) +
    geom_smooth(method = "lm", se = TRUE, alpha = 0.15, linewidth = 0.9) +
    facet_grid(. ~ Treatment) +
    scale_color_manual(values = grp_cols,  breaks = grp_levels, name = NULL) +
    scale_fill_manual(values = grp_cols,   breaks = grp_levels, name = NULL) +
    scale_linetype_manual(values = grp_lines, breaks = grp_levels, name = NULL) +
    scale_x_continuous(n.breaks = 3) +
    fig_theme
  
  if (early) {
    p <- p + labs(x = NULL, y = "Fv/Fm", tag = "A Early") +
      theme(legend.position = "none")
  } else {
    p <- p + labs(x = xlab, y = "Fv/Fm", tag = "B Late") +
      theme(legend.position = "inside",
            legend.position.inside = c(0.99, 0.02),   # bottom right; adjust x/y here
            legend.justification.inside = c(1, 0),
            legend.direction = "vertical",
            legend.background = element_blank(),
            legend.key.width = unit(2, "lines"))
  }
  p
}

# ---- Individual plots -----------------------------------------------------
p_chl_early <- make_xy(PS2_early_lagged, "ChlIdx_lag2", "Chlorophyll Index (24 h prior)", early = TRUE)
p_chl_late  <- make_xy(PS2_late_lagged,  "ChlIdx_lag2", "Chlorophyll Index (24 h prior)")
p_ari_early <- make_xy(PS2_early_lagged, "AriIdx_lag2", "Anthocyanin Index (24 h prior)", early = TRUE)
p_ari_late  <- make_xy(PS2_late_lagged,  "AriIdx_lag2", "Anthocyanin Index (24 h prior)")

# ---- Combine: A (Early) on top, B (Late) below, tightly stacked ----------------
Fig_chl <- p_chl_early / p_chl_late
Fig_ari <- p_ari_early / p_ari_late

Fig_chl
Fig_ari

# ---- Save -----------------------------------------------------------------
dir.create("paper_graphs/z_Extra", showWarnings = FALSE, recursive = TRUE)

ggsave("paper_graphs/Fig3_fvfm_chlidx_early_late.pdf",        plot = Fig_chl, width = 14, height = 6.5, units = "in")
ggsave("paper_graphs/z_Extra/fvfm_aridx_early_late.pdf", plot = Fig_ari, width = 14, height = 6.5, units = "in")


############################################################################################################
############################################################################################################
## NEW: SUPPLEMENTAL TABLES (xlsx) -> paper_tables/
##   Fig3_ChlIdx_ANOVA_table.xlsx   full Type III ANOVA of Fv/Fm ~ ChlIdx (24 h prior) + Site * Year + Treatment,
##                                  Early block above Late block (uses lm_chl_early and lm_chl_late above)
##
## Rounding: Sum Sq, F value -> 2 decimals, BUT a value that would show as 0.00 is given at
##             2 significant figures instead (e.g. 0.0034), so nothing is ever displayed as 0.00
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

# P-value formatter (returns text so trailing zeros are kept, e.g. "0.50", "0.005")
fmt_p <- function(p) {
  out <- rep(NA_character_, length(p))
  ok  <- !is.na(p)
  out[ok & p >= 0.01]            <- sprintf("%.2f", p[ok & p >= 0.01])
  mid <- ok & p >= 0.001 & p < 0.01
  out[mid]                       <- sprintf("%.3f", p[mid])      # 3 decimal places, e.g. 0.00467 -> "0.005"
  out[ok & p < 0.001]            <- "<0.001"
  out
}

# Sum Sq / F value: 2 decimals, but a value that would print as 0.00 keeps 2 significant figures
fmt_num <- function(x) {
  out  <- rep(NA_character_, length(x))
  ok   <- !is.na(x)
  tiny <- ok & x != 0 & round(x, 2) == 0
  norm <- ok & !tiny
  out[norm] <- sprintf("%.2f", x[norm])
  out[tiny] <- formatC(signif(x[tiny], 2), format = "fg", digits = 2, flag = "#")
  out
}

############################################################################################################
#Fig 3 table - full Type III ANOVA for the ChlIdx models, Early above Late
#Laid out like the Anova() console output: Term | Sum Sq | Df | F value | Pr(>F)
#Models were fit above with sum contrasts, so the Type III tests are valid. No post-hoc output.

chl_models <- list(Early = lm_chl_early, Late = lm_chl_late)

wb <- createWorkbook()
addWorksheet(wb, "Fig3_ChlIdx_ANOVA", gridLines = FALSE)

row_now <- 1
for (tp in names(chl_models)) {
  a <- as.data.frame(Anova(chl_models[[tp]], type = 3))
  
  tab_3 <- tibble(Term       = rownames(a),
                  `Sum Sq`   = fmt_num(a[["Sum Sq"]]),
                  Df         = as.integer(a[["Df"]]),
                  `F value`  = fmt_num(a[["F value"]]),
                  `Pr(>F)`   = fmt_p(a[["Pr(>F)"]])) %>%
    mutate(Term = case_when(Term == "ChlIdx_lag2" ~ "ChlIdx (24 h prior)",   # paper-ready predictor name
                            Term == "Site:Year"   ~ "Site*Year",
                            TRUE                  ~ Term))
  
  first <- row_now + 2
  last  <- row_now + 1 + nrow(tab_3)
  
  # label row (e.g. "Early"), then header + ANOVA rows directly beneath it
  writeData(wb, "Fig3_ChlIdx_ANOVA",
            paste0(tp, " -- Type III ANOVA, Fv/Fm ~ ChlIdx (24 h prior) + Site * Year + Treatment"),
            startRow = row_now, startCol = 1)
  addStyle(wb, "Fig3_ChlIdx_ANOVA", lab_style, rows = row_now, cols = 1)
  
  writeData(wb, "Fig3_ChlIdx_ANOVA", tab_3, startRow = row_now + 1, startCol = 1,
            headerStyle = hdr_style, na.string = "")        # Residuals F and P are blank, as in Anova()
  addStyle(wb, "Fig3_ChlIdx_ANOVA", term_style, rows = first:last, cols = 1)
  addStyle(wb, "Fig3_ChlIdx_ANOVA", int_style,  rows = first:last, cols = 3,          gridExpand = TRUE)
  addStyle(wb, "Fig3_ChlIdx_ANOVA", txt_style,  rows = first:last, cols = c(2, 4, 5), gridExpand = TRUE)
  addStyle(wb, "Fig3_ChlIdx_ANOVA", end_style,  rows = last, cols = 1:5, gridExpand = TRUE, stack = TRUE)
  
  row_now <- row_now + nrow(tab_3) + 4                      # one blank row between blocks
}
setColWidths(wb, "Fig3_ChlIdx_ANOVA", cols = 1:5, widths = c(19, 10, 6, 9, 9))
saveWorkbook(wb, "paper_tables/Fig3_ChlIdx_ANOVA_table.xlsx", overwrite = TRUE)

message("Tables written to paper_tables/")