################################################################################
#  MAIHDA — TABLES AND FIGURES                                                 #
#                                                                              #
#  Table 1, Table 2, Tables S1/S2, Figures 1, 2, S1                            #
#  and the assembled Word document.                                            #
#                                                                              #
#
################################################################################

# ── Packages (user library) ──
user_lib <- file.path(Sys.getenv("HOME"), "R_libs")
if (!dir.exists(user_lib)) dir.create(user_lib, recursive = TRUE)
.libPaths(c(user_lib, .libPaths()))

pkgs <- c("dplyr", "ggplot2", "cowplot", "officer", "flextable", "haven", "ragg")
new_pkgs <- pkgs[!sapply(pkgs, requireNamespace, quietly = TRUE)]
if (length(new_pkgs) > 0) {
  install.packages(new_pkgs, lib = user_lib, repos = "https://cloud.r-project.org")
}

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(cowplot)
  library(officer)
  library(flextable)
  library(haven)
})

# Headless raster device (the compute nodes have no X11)
if (capabilities("cairo")) options(bitmapType = "cairo")
save_png <- function(path, plot, width, height, dpi = 600) {
  if (requireNamespace("ragg", quietly = TRUE)) {
    ggsave(path, plot, width = width, height = height, dpi = dpi,
           device = ragg::agg_png)
  } else {
    ggsave(path, plot, width = width, height = height, dpi = dpi)
  }
}

# ── Paths (cluster) ──
BASEDIR  <- "/shared/home1/c.wppjw/SHRN/Gambling maihda"
base_dir <- file.path(BASEDIR, "Output", "v0.15")
out_dir  <- base_dir
src_path <- file.path(BASEDIR, "Data", "Gambling_JW_2023_25 source data.dta")

FONT_NAME <- "Arial"
FONT_SIZE <- 11
# ══════════════════════════════════════════════════════════════════════════════
# TABLE 1: Sample characteristics (MID subsample)
# ══════════════════════════════════════════════════════════════════════════════
cat("═══ TABLE 1 ═══\n")

strat_ever <- read.csv(file.path(base_dir, "gamble_ever", "step7_pooled_stratum_dataset.csv"),
                       stringsAsFactors = FALSE)

N <- sum(strat_ever$strataN)

gender_tbl <- strat_ever %>%
  group_by(gender2) %>%
  summarise(n = sum(strataN), .groups = "drop") %>%
  mutate(pct = round(100 * n / N, 1), variable = "gender2", category = gender2) %>%
  select(variable, category, n, pct)

eth_tbl <- strat_ever %>%
  group_by(ethnicity_5) %>%
  summarise(n = sum(strataN), .groups = "drop") %>%
  mutate(pct = round(100 * n / N, 1), variable = "ethnicity_5", category = ethnicity_5) %>%
  select(variable, category, n, pct)

fas_tbl <- strat_ever %>%
  group_by(fas2_tertile) %>%
  summarise(n = sum(strataN), .groups = "drop") %>%
  mutate(pct = round(100 * n / N, 1), variable = "fas2_tertile", category = fas2_tertile) %>%
  select(variable, category, n, pct)

src <- read_dta(src_path)
src <- as.data.frame(src)
src$year <- as.numeric(src$year)
src$grade <- as.numeric(src$grade)
src$bet98 <- as.integer(src$bet98)
src$bet99 <- as.integer(src$bet99)
src$gambleever <- as.integer(src$gambleever)
src$onlinegambling <- as.integer(src$onlinegambling)
src <- src[(src$year == 2025 & src$grade >= 7 & src$grade <= 11) |
           (src$year == 2023 & src$grade >= 10 & src$grade <= 11), ]
bet_mask <- (src$bet98 == 1 | src$bet99 == 1)
bet_mask[is.na(bet_mask)] <- FALSE
mid_src <- src[!bet_mask, ]

# School year (grade): complete data, taken directly from the source file
grade_tbl <- mid_src %>%
  group_by(grade) %>%
  summarise(n = n(), .groups = "drop") %>%
  mutate(pct = round(100 * n / nrow(mid_src), 1),
         variable = "grade", category = as.character(grade)) %>%
  select(variable, category, n, pct)

yr_tbl <- mid_src %>%
  group_by(year) %>%
  summarise(n = n(), .groups = "drop") %>%
  mutate(pct = round(100 * n / nrow(mid_src), 1),
         variable = "year", category = as.character(year)) %>%
  select(variable, category, n, pct)

n_ever <- sum(mid_src$gambleever == 1, na.rm = TRUE)
n_online <- sum(mid_src$onlinegambling == 1, na.rm = TRUE)
prev_tbl <- data.frame(
  variable = c("gambleever", "onlinegambling"),
  category = c("Yes", "Yes"),
  n = c(n_ever, n_online),
  pct = c(round(100 * n_ever / nrow(mid_src), 1),
          round(100 * n_online / nrow(mid_src), 1))
)

desc_all <- bind_rows(gender_tbl, eth_tbl, fas_tbl, grade_tbl, yr_tbl, prev_tbl)
write.csv(desc_all, file.path(out_dir, "table1_descriptives.csv"), row.names = FALSE)

t1_rows <- list()
add_t1 <- function(var, cat, n_val, pct_val) {
  t1_rows[[length(t1_rows) + 1]] <<- data.frame(
    Variable = var, Category = cat,
    n = format(n_val, big.mark = ","),
    `%` = sprintf("%.1f", pct_val),
    stringsAsFactors = FALSE, check.names = FALSE
  )
}

gender_order <- c("Boy", "Girl", "Gender diverse")
desc_gender <- desc_all %>% filter(variable == "gender2")
for (g in gender_order) {
  row <- desc_gender %>% filter(category == g)
  if (nrow(row) == 0) row <- desc_gender %>% filter(category == "Neither")
  var_label <- ifelse(g == gender_order[1], "Gender identity", "")
  add_t1(var_label, g, row$n, row$pct)
}

eth_order <- c("White British", "Black/Black British", "Asian/Asian British",
               "Mixed/Multiple", "Other")
desc_eth <- desc_all %>% filter(variable == "ethnicity_5")
for (e in eth_order) {
  row <- desc_eth %>% filter(category == e)
  var_label <- ifelse(e == eth_order[1], "Ethnicity", "")
  add_t1(var_label, e, row$n, row$pct)
}

fas_order <- c("Low", "Medium", "High")
desc_fas <- desc_all %>% filter(variable == "fas2_tertile")
for (f in fas_order) {
  row <- desc_fas %>% filter(category == f)
  var_label <- ifelse(f == fas_order[1], "Family affluence (FAS III)", "")
  add_t1(var_label, f, row$n, row$pct)
}

desc_grade <- desc_all %>% filter(variable == "grade")
grade_order <- sort(as.numeric(desc_grade$category))
for (g in grade_order) {
  row <- desc_grade %>% filter(category == as.character(g))
  var_label <- ifelse(g == grade_order[1], "School year", "")
  add_t1(var_label, paste0("Year ", g), row$n, row$pct)
}

desc_year <- desc_all %>% filter(variable == "year")
for (y in c("2023", "2025")) {
  row <- desc_year %>% filter(category == y)
  var_label <- ifelse(y == "2023", "Survey year", "")
  add_t1(var_label, y, row$n, row$pct)
}

row_ever <- desc_all %>% filter(variable == "gambleever")
add_t1("Gambled in the past seven days", "Yes", row_ever$n, row_ever$pct)
row_online <- desc_all %>% filter(variable == "onlinegambling")
add_t1("Higher-risk gambling in past seven days", "Yes", row_online$n, row_online$pct)

t1_df <- do.call(rbind, t1_rows)

ft1 <- flextable(t1_df) %>%
  font(fontname = FONT_NAME, part = "all") %>%
  fontsize(size = FONT_SIZE, part = "all") %>%
  bold(part = "header") %>%
  align(j = 1:2, align = "left", part = "all") %>%
  align(j = 3:4, align = "center", part = "all") %>%
  padding(padding.top = 2, padding.bottom = 2,
          padding.left = 3, padding.right = 3, part = "all") %>%
  border_remove() %>%
  hline_top(border = fp_border(color = "black", width = 1.5), part = "header") %>%
  hline_bottom(border = fp_border(color = "black", width = 1), part = "header") %>%
  hline_bottom(border = fp_border(color = "black", width = 1.5), part = "body") %>%
  width(width = c(2.5, 2.0, 1.0, 0.8))

cat("Table 1 built.\n")

# ══════════════════════════════════════════════════════════════════════════════
# TABLE 2: Combined model results
# ══════════════════════════════════════════════════════════════════════════════
cat("═══ TABLE 2 ═══\n")

merchant <- read.csv(file.path(base_dir, "merchant_table2_MID.csv"),
                     stringsAsFactors = FALSE, check.names = FALSE)
colnames(merchant) <- c("Statistic", "M1", "M2", "M3", "M1 ", "M2 ", "M3 ")

n_cols <- ncol(merchant)
data_cols <- 2:n_cols

is_section <- apply(merchant[, data_cols, drop = FALSE], 1, function(row) {
  all(trimws(row) == "")
})

ft2 <- flextable(merchant) %>%
  font(fontname = FONT_NAME, part = "all") %>%
  fontsize(size = FONT_SIZE, part = "all") %>%
  bold(part = "header") %>%
  align(j = 1, align = "left", part = "all") %>%
  align(j = data_cols, align = "center", part = "all") %>%
  padding(padding.top = 1, padding.bottom = 1,
          padding.left = 2, padding.right = 2, part = "all") %>%
  border_remove() %>%
  hline_top(border = fp_border(color = "black", width = 1.5), part = "header") %>%
  hline_bottom(border = fp_border(color = "black", width = 1), part = "header") %>%
  hline_bottom(border = fp_border(color = "black", width = 1.5), part = "body")

section_rows <- which(is_section)
if (length(section_rows) > 0) {
  ft2 <- ft2 %>% bold(i = section_rows, j = 1) %>%
    italic(i = section_rows, j = 1)
}

ft2 <- ft2 %>%
  add_header_row(
    values = c("", "Gambled in the past seven days",
               "Higher-risk gambling in past seven days"),
    colwidths = c(1, 3, 3),
    top = TRUE
  ) %>%
  bold(part = "header") %>%
  align(align = "center", part = "header") %>%
  align(j = 1, align = "left", part = "header") %>%
  hline_top(border = fp_border(color = "black", width = 1.5), part = "header") %>%
  hline(i = 1, border = fp_border(color = "black", width = 1), part = "header")

ft2 <- ft2 %>%
  vline(j = 4, border = fp_border(color = "grey70", width = 0.5), part = "all")

ft2 <- ft2 %>% width(width = c(2.2, 1.1, 1.1, 1.1, 1.1, 1.1, 1.1))

cat("Table 2 built.\n")

# ══════════════════════════════════════════════════════════════════════════════
# TABLES S1 & S2
# ══════════════════════════════════════════════════════════════════════════════
cat("═══ TABLES S1 & S2 ═══\n")

build_stratum_table <- function(csv_path, table_label) {
  dat <- read.csv(csv_path, stringsAsFactors = FALSE)
  dat$gender2[dat$gender2 == "Neither"] <- "Gender diverse"
  dat <- dat %>% arrange(prob_pred_B)
  dat$rank <- 1:nrow(dat)

  tab <- data.frame(
    Rank = dat$rank,
    Gender = dat$gender2,
    Ethnicity = dat$ethnicity_5,
    Affluence = dat$fas2_tertile,
    N = format(dat$strataN, big.mark = ","),
    `Obs %` = sprintf("%.1f", dat$obs_mean * 100),
    `Pred % (95% CI)` = sprintf("%.1f (%.1f, %.1f)",
                                 dat$prob_pred_B * 100,
                                 dat$prob_lower_B * 100,
                                 dat$prob_upper_B * 100),
    `Int. effect pp (95% CI)` = ifelse(
      dat$prob_interaction_sig == "significant",
      sprintf("%+.1f (%+.1f, %+.1f)*",
              dat$prob_interaction * 100,
              dat$prob_interaction_lower * 100,
              dat$prob_interaction_upper * 100),
      sprintf("%+.1f (%+.1f, %+.1f)",
              dat$prob_interaction * 100,
              dat$prob_interaction_lower * 100,
              dat$prob_interaction_upper * 100)
    ),
    stringsAsFactors = FALSE, check.names = FALSE
  )

  ft <- flextable(tab) %>%
    font(fontname = FONT_NAME, part = "all") %>%
    fontsize(size = FONT_SIZE, part = "all") %>%
    bold(part = "header") %>%
    align(j = 1, align = "center", part = "all") %>%
    align(j = 2:4, align = "left", part = "all") %>%
    align(j = 5:8, align = "center", part = "all") %>%
    padding(padding.top = 1, padding.bottom = 1,
            padding.left = 2, padding.right = 2, part = "all") %>%
    border_remove() %>%
    hline_top(border = fp_border(color = "black", width = 1.5), part = "header") %>%
    hline_bottom(border = fp_border(color = "black", width = 1), part = "header") %>%
    hline_bottom(border = fp_border(color = "black", width = 1.5), part = "body") %>%
    width(width = c(0.5, 1.1, 1.5, 0.8, 0.7, 0.6, 1.5, 2.0))

  cat(sprintf("  %s: %d strata\n", table_label, nrow(tab)))
  ft
}

ft_s1 <- build_stratum_table(
  file.path(base_dir, "gamble_ever", "step7_pooled_stratum_dataset.csv"),
  "Table S1")
ft_s2 <- build_stratum_table(
  file.path(base_dir, "gamble_online", "step7_pooled_stratum_dataset.csv"),
  "Table S2")

# ══════════════════════════════════════════════════════════════════════════════
# FIGURES (600 dpi, large for landscape pages)
# ══════════════════════════════════════════════════════════════════════════════
cat("═══ FIGURES ═══\n")

eth_short <- c("White British" = "White British", "Black/Black British" = "Black",
               "Asian/Asian British" = "Asian", "Mixed/Multiple" = "Mixed",
               "Other" = "Other")
fas_short <- c("Low" = "Low", "Medium" = "Med", "High" = "High")

make_forest <- function(csv_path, panel_label) {
  dat <- read.csv(csv_path, stringsAsFactors = FALSE)
  dat$gender2[dat$gender2 == "Neither"] <- "Gender diverse"
  dat$eth_part  <- eth_short[dat$ethnicity_5]
  dat$rest_part <- paste0(" ", dat$gender2, " ", fas_short[dat$fas2_tertile])
  dat$label_plain <- paste0(dat$eth_part, dat$rest_part)
  dat <- dat %>% arrange(prob_pred_B)
  dat$label_plain <- factor(dat$label_plain, levels = dat$label_plain)
  eth_ordered <- dat$eth_part
  rest_ordered <- dat$rest_part
  lvls <- levels(dat$label_plain)
  label_fn <- function(breaks) {
    lapply(breaks, function(b) {
      idx <- match(b, lvls)
      if (is.na(idx)) return(b)
      bquote(bold(.(eth_ordered[idx])) * .(rest_ordered[idx]))
    })
  }
  dat$gender_colour <- factor(dat$gender2, levels = c("Boy", "Girl", "Gender diverse"))
  dat$fas_shape <- factor(dat$fas2_tertile, levels = c("Low", "Medium", "High"))
  pwgm <- mean(dat$prob_pred_B)

  x_max <- max(dat$prob_upper_B * 100)

  ggplot(dat, aes(x = prob_pred_B * 100, y = label_plain,
                  colour = gender_colour, shape = fas_shape)) +
    geom_vline(xintercept = pwgm * 100, linetype = "dashed", colour = "grey50") +
    geom_pointrange(aes(xmin = prob_lower_B * 100, xmax = prob_upper_B * 100),
                    size = 0.5, linewidth = 0.45) +
    scale_colour_manual(values = c("Boy" = "#E41A1C", "Girl" = "#377EB8",
                                   "Gender diverse" = "#4DAF4A"),
                        name = "Gender") +
    scale_shape_manual(values = c("Low" = 15, "Medium" = 16, "High" = 17),
                       name = "FAS Tertile") +
    scale_y_discrete(labels = label_fn) +
    scale_x_continuous(expand = expansion(mult = c(0, 0.05), add = c(1.5, 0))) +
    coord_cartesian(xlim = c(0, x_max)) +
    labs(x = "Predicted prevalence (%)", y = NULL, subtitle = panel_label) +
    theme_minimal(base_size = 11) +
    theme(axis.text.y = element_text(size = 8, margin = margin(r = 1)),
          axis.text.x = element_text(size = 9),
          axis.title.x = element_text(size = 10),
          panel.grid.major.y = element_blank(),
          panel.grid.minor.y = element_blank(),
          legend.position = "right",
          legend.box = "vertical",
          legend.text = element_text(size = 9),
          legend.title = element_text(size = 10),
          plot.subtitle = element_text(size = 12, face = "bold"),
          plot.margin = margin(5, 10, 5, 12))
}

p1a <- make_forest(file.path(base_dir, "gamble_ever", "step7_pooled_stratum_dataset.csv"),
                   "A: Gambled in the past seven days")
p1b <- make_forest(file.path(base_dir, "gamble_online", "step7_pooled_stratum_dataset.csv"),
                   "B: Higher-risk gambling in past seven days")

legend <- get_legend(p1a + theme(legend.position = "bottom",
                                  legend.box = "horizontal",
                                  legend.text = element_text(size = 10),
                                  legend.title = element_text(size = 11),
                                  legend.background = element_rect(fill = "white", colour = NA),
                                  legend.key = element_rect(fill = "white", colour = NA)))
p1a <- p1a + theme(legend.position = "none")
p1b <- p1b + theme(legend.position = "none")

fig1 <- plot_grid(
  plot_grid(p1a, p1b, ncol = 2, rel_widths = c(1, 1)),
  legend, ncol = 1, rel_heights = c(1, 0.05)
) + theme(plot.background = element_rect(fill = "white", colour = NA))

save_png(file.path(out_dir, "figure1_tiled_forest.png"), fig1,
       width = 13.0, height = 6.69, dpi = 600)
cat("Saved: figure1_tiled_forest.png\n")

# Figure 2
make_interaction <- function(csv_path, panel_label) {
  dat <- read.csv(csv_path, stringsAsFactors = FALSE)
  dat$gender2[dat$gender2 == "Neither"] <- "Gender diverse"
  if (!"label" %in% names(dat)) {
    dat$label <- paste0(eth_short[dat$ethnicity_5], " ",
                        dat$gender2, " ", fas_short[dat$fas2_tertile])
  }
  dat <- dat %>% arrange(prob_interaction)
  dat$rank <- 1:nrow(dat)
  dat$smart_label <- ifelse(dat$prob_interaction_sig == "significant", dat$label, "")

  sig_dat <- dat %>% filter(smart_label != "")
  neg_sig <- sig_dat %>% filter(prob_interaction < 0) %>% arrange(prob_interaction)
  pos_sig <- sig_dat %>% filter(prob_interaction >= 0) %>% arrange(prob_interaction)
  n_neg <- nrow(neg_sig)
  n_pos <- nrow(pos_sig)

  # Stack the leader-line labels, keeping them clear of the dashed zero line so the
  # text never sits on top of it (matters when a stratum sits close to zero).
  if (n_neg > 0) {
    # stack upward in the same order as the points so leader lines never cross,
    # starting low enough that the topmost label still clears the zero line
    y_start <- min(min(neg_sig$prob_interaction * 100) - 1, -2 - 1.6 * (n_neg - 1))
    neg_sig$y_target <- seq(from = y_start, by = 1.6, length.out = n_neg)
  }
  if (n_pos > 0) {
    y_start <- min(pos_sig$prob_interaction * 100) - 0.5
    if (y_start < 2) y_start <- 2
    pos_sig$y_target <- seq(from = y_start, by = 1.6, length.out = n_pos)
  }

  p <- ggplot(dat, aes(x = rank, y = prob_interaction * 100)) +
    geom_hline(yintercept = 0, linetype = "dashed", colour = "grey50") +
    geom_pointrange(aes(ymin = prob_interaction_lower * 100,
                        ymax = prob_interaction_upper * 100,
                        colour = prob_interaction_sig), size = 0.45, linewidth = 0.4) +
    scale_colour_manual(values = c("significant" = "red", "not significant" = "grey40"),
                        name = "Interaction")

  x_left_anchor  <- -10
  x_right_anchor <- 52

  if (n_neg > 0) {
    p <- p +
      geom_segment(data = neg_sig,
                   aes(x = rank, xend = x_left_anchor + 1,
                       y = prob_interaction * 100, yend = y_target),
                   colour = "grey50", linewidth = 0.2) +
      geom_text(data = neg_sig,
                aes(x = x_left_anchor, y = y_target, label = smart_label),
                size = 2.7, fontface = "bold", hjust = 1, colour = "black")
  }
  if (n_pos > 0) {
    p <- p +
      geom_segment(data = pos_sig,
                   aes(x = rank, xend = x_right_anchor - 1,
                       y = prob_interaction * 100, yend = y_target),
                   colour = "grey50", linewidth = 0.2) +
      geom_text(data = pos_sig,
                aes(x = x_right_anchor, y = y_target, label = smart_label),
                size = 2.7, fontface = "bold", hjust = 0, colour = "black")
  }

  p + scale_x_continuous(breaks = seq(0, 45, 10)) +
    labs(x = "Stratum rank", y = "Interaction effect (percentage points)",
         subtitle = panel_label) +
    theme_minimal(base_size = 11) +
    coord_cartesian(xlim = c(-34, 80), clip = "off") +
    theme(axis.text = element_text(size = 9),
          axis.title = element_text(size = 10),
          legend.position = "bottom",
          legend.text = element_text(size = 9),
          legend.title = element_text(size = 10),
          plot.subtitle = element_text(size = 12, face = "bold"),
          plot.margin = margin(5, 14, 5, 14))
}

p2a <- make_interaction(file.path(base_dir, "gamble_ever", "step7_pooled_stratum_dataset.csv"),
                        "A: Gambled in the past seven days")
p2b <- make_interaction(file.path(base_dir, "gamble_online", "step7_pooled_stratum_dataset.csv"),
                        "B: Higher-risk gambling in past seven days")

fig2 <- plot_grid(p2a, p2b, ncol = 1, rel_heights = c(1, 1))

save_png(file.path(out_dir, "figure2_tiled_interactions.png"), fig2,
       width = 12.0, height = 6.17, dpi = 600)
cat("Saved: figure2_tiled_interactions.png\n")

# Figure S1
make_triptych <- function(csv_path, row_label) {
  strat_dat <- read.csv(csv_path, stringsAsFactors = FALSE)
  strat_dat$diff <- strat_dat$prob_pred_B - strat_dat$prob_fixed_B
  mean_fixed <- mean(strat_dat$prob_fixed_B)
  mean_total <- mean(strat_dat$prob_pred_B)
  mean_diff  <- mean(strat_dat$diff)

  x_max <- ceiling(max(strat_dat$prob_fixed_B, strat_dat$prob_pred_B) * 100) / 100
  bw    <- x_max / 15

  prob_x_scale <- list(
    scale_x_continuous(expand = expansion(mult = c(0, 0.03))),
    coord_cartesian(xlim = c(0, x_max))
  )

  pA <- ggplot(strat_dat, aes(x = prob_fixed_B)) +
    geom_histogram(fill = "grey70", colour = "grey40",
                   binwidth = bw, boundary = 0) +
    geom_vline(xintercept = mean_fixed, colour = "red", linewidth = 0.8) +
    prob_x_scale +
    labs(x = "Predicted probability", y = "Count",
         subtitle = "A: Fixed effects") +
    theme_minimal(base_size = 11) +
    theme(plot.subtitle = element_text(size = 11, face = "bold"),
          axis.text = element_text(size = 9),
          axis.title = element_text(size = 10),
          plot.margin = margin(5, 10, 5, 5))

  pB <- ggplot(strat_dat, aes(x = prob_pred_B)) +
    geom_histogram(fill = "grey70", colour = "grey40",
                   binwidth = bw, boundary = 0) +
    geom_vline(xintercept = mean_total, colour = "red", linewidth = 0.8) +
    prob_x_scale +
    labs(x = "Predicted probability", y = "Count",
         subtitle = "B: Total model (with random effects)") +
    theme_minimal(base_size = 11) +
    theme(plot.subtitle = element_text(size = 11, face = "bold"),
          axis.text = element_text(size = 9),
          axis.title = element_text(size = 10),
          plot.margin = margin(5, 10, 5, 5))

  pC <- ggplot(strat_dat, aes(x = diff)) +
    geom_histogram(fill = "grey70", colour = "grey40", bins = 15) +
    geom_vline(xintercept = mean_diff, colour = "red", linewidth = 0.8) +
    labs(x = "Difference (total - fixed)", y = "Count",
         subtitle = "C: Difference") +
    theme_minimal(base_size = 11) +
    theme(plot.subtitle = element_text(size = 11, face = "bold"),
          axis.text = element_text(size = 9),
          axis.title = element_text(size = 10),
          plot.margin = margin(5, 10, 5, 5))

  panels <- plot_grid(pA, pB, pC, ncol = 3, rel_widths = c(1, 1, 1),
                      align = "h", axis = "tb")

  # Row heading spanning the full width so the outcome label is never clipped
  row_head <- ggdraw() +
    draw_label(row_label, fontface = "bold", size = 12, x = 0, hjust = 0) +
    theme(plot.margin = margin(0, 0, 0, 7))

  plot_grid(row_head, panels, ncol = 1, rel_heights = c(0.09, 1))
}

row_ever   <- make_triptych(file.path(base_dir, "gamble_ever", "step7_pooled_stratum_dataset.csv"),
                            "Gambled in the past seven days")
row_online <- make_triptych(file.path(base_dir, "gamble_online", "step7_pooled_stratum_dataset.csv"),
                            "Higher-risk gambling")

figS1 <- plot_grid(row_ever, row_online, ncol = 1, rel_heights = c(1, 1)) +
  theme(plot.background = element_rect(fill = "white", colour = NA))

save_png(file.path(out_dir, "figureS1_shrinkage_histograms.png"), figS1,
       width = 10.8, height = 4.97, dpi = 600)
cat("Saved: figureS1_shrinkage_histograms.png\n")

# ══════════════════════════════════════════════════════════════════════════════
# ASSEMBLE WORD DOCUMENT — matching v0.10 formatting
# ══════════════════════════════════════════════════════════════════════════════
cat("═══ ASSEMBLING WORD DOCUMENT ═══\n")

N_fmt <- format(N, big.mark = ",")

add_bold_para <- function(doc, text) {
  p <- body_add_par(doc, "", style = "Normal")
  fpar_obj <- fpar(ftext(text, prop = fp_text(font.family = FONT_NAME,
                                               font.size = FONT_SIZE, bold = TRUE)))
  doc <- body_add_fpar(doc, fpar_obj, style = "Normal")
  doc
}

add_notes_para <- function(doc, text) {
  fpar_obj <- fpar(ftext(text, prop = fp_text(font.family = FONT_NAME,
                                               font.size = FONT_SIZE, bold = FALSE)))
  doc <- body_add_fpar(doc, fpar_obj, style = "Normal")
  doc
}

doc <- read_docx()

# ── Table 1 ──
doc <- add_bold_para(doc, paste0("Table 1. Sample characteristics (N = ", N_fmt, ")"))
doc <- body_add_flextable(doc, ft1)
doc <- add_notes_para(doc,
  paste0("FAS III = Family Affluence Scale III. FAS tertiles computed from continuous ",
         "Higher-risk gambling comprised spending own money in the ",
         "past seven days on either a gambling machine in a betting shop, a casino, or ",
         "on the web or an app."))
doc <- body_add_par(doc, "", style = "Normal")

# ── Table 2 (landscape) ──
doc <- body_end_section_portrait(doc)

doc <- add_bold_para(doc, paste0(
  "Table 2. Logistic MAIHDA model results for gambling among high-school students ",
  "at the intersection of gender, ethnicity and household-level affluence (N = ", N_fmt, ")"))
doc <- body_add_flextable(doc, ft2)
doc <- add_notes_para(doc, paste0(
  "Model 1 = null (intercept + stratum RE). Model 2 = survey year + school year (fixed) ",
  "+ stratum and school REs. Model 3 = additive main effects + survey year + school year ",
  "(fixed) + stratum and school REs. ",
  "Intercept shown as exponentiated coefficient [95% CI]. Odds ratios shown as OR [95% CI]. ",
  "Reference categories: Girl, White British, High FAS, Year 2023, school Year 7. ",
  "PCV = proportional change in variance. Higher-risk gambling ",
  "comprised spending own money in the past seven days on either a gambling machine in ",
  "a betting shop, a casino, or on the web or an app."))

doc <- body_end_section_landscape(doc)

# ── Figure 1 (landscape) ──
doc <- add_bold_para(doc,
  "Figure 1. Predicted prevalence by intersectional stratum estimated from model 3")
doc <- body_add_img(doc, file.path(out_dir, "figure1_tiled_forest.png"),
                    width = 9.70, height = 4.99)
doc <- add_notes_para(doc, paste0(
  "Panel A: gambled in the past seven days. Panel B: higher risk gambling in past ",
  "seven days (comprising gambling using machine in a betting shop, a casino, or on ",
  "the web or an app). Each point represents one of 45 intersectional strata, ranked ",
  "by predicted prevalence. Horizontal lines show 95% confidence intervals. The ",
  "dashed vertical line indicates the precision-weighted prevalence. Point colour ",
  "indicates gender identity (red = boy, blue = girl, green = gender diverse); point ",
  "shape indicates household affluence tertile (square = low, circle = medium, ",
  "triangle = high); bold axis labels indicate ethnicity."))

doc <- body_end_section_landscape(doc)

# ── Figure 2 (landscape) ──
doc <- add_bold_para(doc,
  "Figure 2. Predicted stratum interaction effects on the probability scale from model 3 ranked low to high")
doc <- body_add_img(doc, file.path(out_dir, "figure2_tiled_interactions.png"),
                    width = 9.70, height = 4.99)
doc <- add_notes_para(doc, paste0(
  "Panel A: gambled in the past seven days. Panel B: higher risk gambling (comprising ",
  "gambling using machine in a betting shop, a casino, or on the web or an app). Each ",
  "point represents the difference between the total predicted probability (fixed plus ",
  "stratum random effect) and the additive-only prediction for each stratum, in ",
  "percentage points. Vertical lines show 95% confidence intervals. Red points indicate ",
  "strata with significant intersectional interaction effects (95% CI excluding zero). ",
  "Labelled strata are identified by their intersectional composition."))

doc <- body_end_section_landscape(doc)

# ── Supplementary material ──
doc <- add_bold_para(doc, "Supplementary material")

# ── Table S1 (landscape) ──
doc <- body_end_section_portrait(doc)

doc <- add_bold_para(doc, paste0(
  "Table S1. Predicted prevalence and interaction effects for all 45 intersectional ",
  "strata: gambled in past seven days (Model 3)"))
doc <- body_add_flextable(doc, ft_s1)
doc <- add_notes_para(doc, paste0(
  "Notes: Ranked by predicted prevalence from Model 3 (lowest to highest). ",
  "Pred % = predicted prevalence with 95% confidence interval. Int. effect = ",
  "interaction effect on the probability scale in percentage points (difference ",
  "between total predicted probability and additive-only prediction). * = significant ",
  "interaction. Obs % = observed prevalence. Affluence = Family Affluence Scale III tertile."))

doc <- body_end_section_landscape(doc)

# ── Table S2 (landscape) ──
doc <- add_bold_para(doc, paste0(
  "Table S2. Predicted prevalence and interaction effects for all 45 intersectional ",
  "strata: higher risk gambling (Model 3)"))
doc <- body_add_flextable(doc, ft_s2)
doc <- add_notes_para(doc, paste0(
  "Notes: Ranked by predicted prevalence from Model 3 (lowest to highest). ",
  "Pred % = predicted prevalence with 95% confidence interval. Int. effect = ",
  "interaction effect on the probability scale in percentage points (difference ",
  "between total predicted probability and additive-only prediction). * = significant ",
  "interaction. Obs % = observed prevalence. Affluence = Family Affluence Scale III. ",
  "Higher risk gambling comprised gambling using machine in a betting shop, a casino, ",
  "or on the web or an app."))

doc <- body_end_section_landscape(doc)

# ── Figure S1 (landscape) ──
doc <- add_bold_para(doc,
  "Figure S1. Predicted probabilities of gambling from model 3 fixed effects and total model estimates")
doc <- body_add_img(doc, file.path(out_dir, "figureS1_shrinkage_histograms.png"),
                    width = 9.70, height = 4.46)
doc <- add_notes_para(doc, paste0(
  "Notes: Histograms of predicted probabilities estimated from the (A) fixed effects ",
  "and (B) total model (fixed plus random effects) portions of Model 3, and (C) the ",
  "difference between total model and fixed effects estimates. Panel A represents the ",
  "additive-only predictions based on gender identity, ethnicity, family affluence, ",
  "survey year and school year. Panel B incorporates the stratum-level random intercept, which adjusts ",
  "predictions toward the grand mean (shrinkage). Panel C illustrates the magnitude and ",
  "direction of these adjustments: values near zero indicate strata well-described by ",
  "additive main effects alone, while larger deviations indicate intersectional ",
  "interaction effects. The red vertical line indicates the mean across all 45 strata. ",
  "The tighter distribution in Panel B relative to Panel A reflects the shrinkage ",
  "property of the multilevel model. Higher risk gambling comprised gambling using ",
  "machine in a betting shop, a casino, or on the web or an app."))

doc <- body_end_section_landscape(doc)

docx_path <- file.path(out_dir, "manuscript_tables_figures_v0.15.docx")
print(doc, target = docx_path)
cat(sprintf("\nSAVED: %s\n", docx_path))
