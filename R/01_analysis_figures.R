# =============================================================================
# 01_analysis_figures.R
# Post-processing for the rice speed-breeding + GS simulation.
# Reproduces Figures 2-5 and the Welch-ANOVA / Games-Howell statistics from
# output_rice_all.txt, and prints a check against the paper's headline numbers.
#
# NOTE: the authors' Script.pdf ends at write.table(); the figures/stats below
# are reconstructed from the paper's Methods and figure descriptions, not from
# the original code. Absolute numbers will vary slightly run-to-run (stochastic);
# the scheme *ranking* is what should reproduce.
#
# Run AFTER full_simulation.R. Expects output_rice_all.txt in the working dir.
# =============================================================================

suppressMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
})

# ---- config -----------------------------------------------------------------
# Locate output_rice_all.txt whether the script is run from R/ or project root.
cand <- c("output_rice_all.txt", file.path("R", "output_rice_all.txt"))
infile <- cand[file.exists(cand)][1]
if (is.na(infile)) stop("Could not find output_rice_all.txt. Run full_simulation.R first.")
# Put figures/tables under <project>/output regardless of where we run from.
proj_root <- if (basename(getwd()) == "R") file.path("..") else "."
outdir   <- file.path(proj_root, "output")
fig_dir  <- file.path(outdir, "figures")
tab_dir  <- file.path(outdir, "tables")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(tab_dir, recursive = TRUE, showWarnings = FALSE)

grid_years <- seq(0, 20, by = 2)           # common 2-year calendar grid

# The 5 headline schemes (script label -> paper name), in plotting order + colours
main_levels <- c("Trad.",
                 "Trad_GS",
                 "Speed Breeding + GS_Trad",
                 "Speed Breeding + GS_F2",
                 "Speed Breeding + GS_R_F2 + 400")
paper_names <- c("TR_PEM_PSUn", "TR_PEM_GSF3", "SB_SSD_GSF3",
                 "SB_SSD_GSF2", "SB_SSD_GSF2R")
names(paper_names) <- main_levels
scheme_cols <- c(TR_PEM_PSUn = "#E69F00",  # orange
                 TR_PEM_GSF3 = "#0072B2",  # blue
                 SB_SSD_GSF3 = "#D55E00",  # red
                 SB_SSD_GSF2 = "#CC79A7",  # purple
                 SB_SSD_GSF2R = "#009E73") # green

# ---- load -------------------------------------------------------------------
dat <- read.table(infile, header = TRUE, stringsAsFactors = FALSE)
stopifnot(all(c("method","rep","cycle","PM","PM_max","PM_min",
                "F2_mean","Va","Ac","Variety","Years") %in% names(dat)))

# Year-0 baseline (resultsC0 rows, cycle == 0, one per method, rep == 1).
base0 <- dat %>% filter(cycle == 0)
# Common year-0 anchor values (identical across schemes: same pop.trad).
y0 <- base0 %>% distinct(PM, PM_max, PM_min, F2_mean, Va, Ac, Variety) %>% slice(1)

# Per-cycle records (cycle >= 1); assign calendar year = cycle * Years.
cyc <- dat %>%
  filter(cycle >= 1) %>%
  mutate(year = cycle * Years)

# -----------------------------------------------------------------------------
# Standardize each metric onto the 2-year grid, per scheme x replicate, via
# piecewise-linear interpolation; then aggregate across replicates.
# -----------------------------------------------------------------------------
metrics <- c("PM", "Variety", "Va", "Ac", "PM_max", "PM_min", "F2_mean")

interp_one <- function(df, metric) {
  # df: one scheme x rep, cycle>=1. Prepend the shared year-0 baseline value.
  x <- c(0, df$year)
  yv <- c(y0[[metric]], df[[metric]])
  o <- order(x); x <- x[o]; yv <- yv[o]
  # collapse any duplicate years (shouldn't happen) by averaging
  ux <- unique(x)
  if (length(ux) < length(x)) yv <- tapply(yv, x, mean)[as.character(ux)]
  approx(ux, yv, xout = grid_years, rule = 2)$y
}

standardized <- lapply(metrics, function(m) {
  cyc %>%
    group_by(method, rep) %>%
    group_modify(~ tibble(year = grid_years, value = interp_one(.x, m))) %>%
    ungroup() %>%
    mutate(metric = m)
}) %>% bind_rows()

# Aggregate: mean and 95% CI across replicates.
agg <- standardized %>%
  group_by(method, metric, year) %>%
  summarise(mean = mean(value),
            se   = sd(value) / sqrt(n()),
            lo   = mean - 1.96 * se,
            hi   = mean + 1.96 * se,
            .groups = "drop")

# Keep only the 5 headline schemes for the main figures; relabel to paper names.
agg_main <- agg %>%
  filter(method %in% main_levels) %>%
  mutate(scheme = factor(paper_names[method], levels = paper_names))

write.csv(agg_main, file.path(tab_dir, "standardized_trajectories.csv"),
          row.names = FALSE)

# -----------------------------------------------------------------------------
# FIGURE 2 : trajectories of PM, best line (Variety), Va, accuracy (Ac)
# -----------------------------------------------------------------------------
panel <- function(mtc, ylab) {
  d <- agg_main %>% filter(metric == mtc)
  ggplot(d, aes(year, mean, colour = scheme, fill = scheme)) +
    geom_ribbon(aes(ymin = lo, ymax = hi), alpha = 0.15, colour = NA) +
    geom_line(linewidth = 0.7) + geom_point(size = 1.1) +
    scale_colour_manual(values = scheme_cols) +
    scale_fill_manual(values = scheme_cols) +
    labs(x = "Years", y = ylab, colour = "Scheme", fill = "Scheme") +
    theme_bw(base_size = 11)
}

p2a <- panel("PM",      "Population mean")
p2b <- panel("Variety", "The best line")
p2c <- panel("Va",      "Va")
p2d <- panel("Ac",      "Accuracy")

# Save panels individually and, if patchwork is available, a 2x2 composite.
ggsave(file.path(fig_dir, "Figure2a_population_mean.png"), p2a, width = 6, height = 4, dpi = 300)
ggsave(file.path(fig_dir, "Figure2b_best_line.png"),       p2b, width = 6, height = 4, dpi = 300)
ggsave(file.path(fig_dir, "Figure2c_Va.png"),              p2c, width = 6, height = 4, dpi = 300)
ggsave(file.path(fig_dir, "Figure2d_accuracy.png"),        p2d, width = 6, height = 4, dpi = 300)
if (requireNamespace("patchwork", quietly = TRUE)) {
  library(patchwork)
  fig2 <- (p2a + p2b) / (p2c + p2d) + plot_layout(guides = "collect")
  ggsave(file.path(fig_dir, "Figure2_composite.png"), fig2, width = 11, height = 8, dpi = 300)
}

# -----------------------------------------------------------------------------
# FIGURE 3 : multiparent genetic range (PM_min-PM_max band), F2 mean (dashed),
#            best pure line (Variety, solid red), faceted by scheme.
# -----------------------------------------------------------------------------
range_df <- agg_main %>%
  select(scheme, metric, year, mean) %>%
  pivot_wider(names_from = metric, values_from = mean)

p3 <- ggplot(range_df, aes(x = year)) +
  geom_ribbon(aes(ymin = PM_min, ymax = PM_max, fill = scheme), alpha = 0.25) +
  geom_line(aes(y = PM), colour = "black", linewidth = 0.7) +
  geom_line(aes(y = F2_mean), colour = "blue", linetype = "dashed", linewidth = 0.6) +
  geom_line(aes(y = Variety), colour = "red", linewidth = 0.7) +
  scale_fill_manual(values = scheme_cols, guide = "none") +
  facet_wrap(~ scheme) +
  labs(x = "Years", y = "Genetic value",
       subtitle = "Band = PM_min-PM_max; black = multiparent mean (PM); blue dashed = F2 mean; red = best pure line") +
  theme_bw(base_size = 11)
ggsave(file.path(fig_dir, "Figure3_genetic_range.png"), p3, width = 11, height = 7, dpi = 300)

# -----------------------------------------------------------------------------
# RESPONSE TO SELECTION over 20 years (per scheme x replicate)
#   response = PM(year 20) - PM(year 0)         -> Figure 4
#   annual % = ((PM20 - PM0) / PM0) * 100 / 20  -> Figure 5
# -----------------------------------------------------------------------------
resp <- standardized %>%
  filter(metric == "PM", year %in% c(0, 20)) %>%
  select(method, rep, year, value) %>%
  pivot_wider(names_from = year, values_from = value, names_prefix = "y") %>%
  mutate(response   = y20 - y0,
         annual_pct = (y20 - y0) / y0 * 100 / 20) %>%
  filter(method %in% main_levels) %>%
  mutate(scheme = factor(paper_names[method], levels = paper_names))

# Figure 4 : response after 20 years (violin + box + mean)
p4 <- ggplot(resp, aes(scheme, response, colour = scheme, fill = scheme)) +
  geom_violin(alpha = 0.15, colour = NA) +
  geom_boxplot(width = 0.15, alpha = 0.3, outlier.size = 0.5) +
  stat_summary(fun = mean, geom = "point", size = 2.5, colour = "black") +
  scale_colour_manual(values = scheme_cols, guide = "none") +
  scale_fill_manual(values = scheme_cols, guide = "none") +
  labs(x = "Scheme", y = "Response to selection after 20 years") +
  theme_bw(base_size = 11) + theme(axis.text.x = element_text(angle = 20, hjust = 1))
ggsave(file.path(fig_dir, "Figure4_response_20yr.png"), p4, width = 7, height = 5, dpi = 300)

# Figure 5 : annual rate of response (%/year)
p5 <- ggplot(resp, aes(scheme, annual_pct, colour = scheme, fill = scheme)) +
  geom_violin(alpha = 0.15, colour = NA) +
  geom_boxplot(width = 0.15, alpha = 0.3, outlier.size = 0.5) +
  stat_summary(fun = mean, geom = "point", size = 2.5, colour = "black") +
  scale_colour_manual(values = scheme_cols, guide = "none") +
  scale_fill_manual(values = scheme_cols, guide = "none") +
  labs(x = "Scheme", y = "Response to selection / year (%)") +
  theme_bw(base_size = 11) + theme(axis.text.x = element_text(angle = 20, hjust = 1))
ggsave(file.path(fig_dir, "Figure5_annual_rate.png"), p5, width = 7, height = 5, dpi = 300)

# -----------------------------------------------------------------------------
# STATISTICS : Welch's one-way ANOVA + Games-Howell post-hoc on 20-yr response
# -----------------------------------------------------------------------------
welch <- oneway.test(response ~ scheme, data = resp, var.equal = FALSE)

games_howell <- function(y, g) {
  g <- factor(g); lev <- levels(g); cb <- combn(seq_along(lev), 2)
  ns <- tapply(y, g, length); ms <- tapply(y, g, mean); vs <- tapply(y, g, var)
  do.call(rbind, lapply(seq_len(ncol(cb)), function(k) {
    a <- cb[1, k]; b <- cb[2, k]
    se <- sqrt(vs[a]/ns[a] + vs[b]/ns[b])
    t  <- abs(ms[b] - ms[a]) / se
    df <- (vs[a]/ns[a] + vs[b]/ns[b])^2 /
          ((vs[a]/ns[a])^2/(ns[a]-1) + (vs[b]/ns[b])^2/(ns[b]-1))
    p  <- ptukey(t * sqrt(2), nmeans = length(lev), df = df, lower.tail = FALSE)
    data.frame(group1 = lev[a], group2 = lev[b],
               diff = as.numeric(ms[b] - ms[a]), se = as.numeric(se),
               t = as.numeric(t), df = as.numeric(df), p.adj = as.numeric(p))
  }))
}
gh <- games_howell(resp$response, resp$scheme)

# -----------------------------------------------------------------------------
# SUMMARY TABLE + verification against the paper's reported values
# -----------------------------------------------------------------------------
summary_tbl <- resp %>%
  group_by(scheme) %>%
  summarise(mean_response   = mean(response),
            mean_annual_pct = mean(annual_pct),
            sd_response     = sd(response), .groups = "drop")

# Paper values (Figure 4 response; Figure 5 %/year). SB_SSD_GSF2R = full recovery.
paper_ref <- tibble(
  scheme        = factor(paper_names, levels = paper_names),
  paper_response = c(2.34, 2.62, 2.13, 2.16, 3.53),
  paper_annual   = c(2.32, 2.59, 2.11, 2.13, 3.48)
)
verify <- left_join(summary_tbl, paper_ref, by = "scheme") %>%
  mutate(resp_diff = round(mean_response - paper_response, 3))

write.csv(summary_tbl, file.path(tab_dir, "response_summary.csv"), row.names = FALSE)
write.csv(gh,          file.path(tab_dir, "games_howell.csv"),     row.names = FALSE)

cat("\n================= Welch ANOVA (20-yr response) =================\n")
print(welch)
cat("\n================= Response summary vs paper ====================\n")
print(as.data.frame(verify), digits = 3)
cat("\n(Your cumulative-response ranking should match the paper: GSF2R highest,",
    "\n TR_PEM_GSF3 > TR_PEM_PSUn > the two non-recovery SB schemes.",
    "\n Absolute values vary run-to-run; differences within ~0.1-0.3 are normal.)\n")
cat("\n================= Games-Howell post-hoc ========================\n")
print(gh, digits = 3, row.names = FALSE)

cat("\nFigures written to: ", normalizePath(fig_dir), "\n")
cat("Tables written to : ", normalizePath(tab_dir), "\n")
