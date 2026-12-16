# ==================================================================
# 01 - PUNCTA THRESHOLD VALIDATION (Supplementary Figure 1, A-E)
# ==================================================================
# What does this script do?
#   It checks whether the two thresholds used in the puncta analysis
#   are appropriate:
#     - Distance threshold  : an S1R and a VAChT punctum are "paired" if
#                             their centres of mass are <= 1.0 um apart
#     - Intensity threshold : a punctum is valid if its normalized
#                             intensity is >= 1.2
#
# Input : Puncta_Coloc_Analyze_Final.xlsx (Sheet1)
#
# How to run it (RStudio, Windows)
#   1. Open this file in RStudio (File > Open File)
#   2. Press Ctrl + Shift + Enter to run the whole script
#   3. Select the Excel file in the window that opens
#      (if you do not see it, it may be BEHIND RStudio: press Alt + Tab)
#   4. Wait until the console shows "DONE"
#
# Output: a folder called "Threshold_Validation_DATE", created next to
#   the Excel file, with the figure (PDF, PNG, TIFF), the result tables
#   (Excel) and the R and package versions.
# ==================================================================


# ------------------------------------------------------------------
# 1. SETTINGS  (change values only here, if needed)
# ------------------------------------------------------------------
intensity_main <- 1.2     # intensity threshold
distance_main  <- 1.0     # distance threshold (um)
n_perm         <- 1000    # number of random reassignments (panels A and B)
n_perm_sens    <- 200     # number of random reassignments (panel D)
seed           <- 20261105  # same number = same result in every run


# ------------------------------------------------------------------
# 2. PACKAGES  (missing ones are installed automatically on first run)
# ------------------------------------------------------------------
# readxl      : reads Excel files       writexl : writes Excel files
# dplyr       : data handling           ggplot2 : plots
# patchwork   : combines the panels     glmmTMB : mixed models (GLMM)
# systemfonts : finds installed fonts   ragg    : saves PNG and TIFF
packages <- c("readxl", "writexl", "dplyr", "ggplot2",
              "patchwork", "glmmTMB", "ragg", "systemfonts")

# Use a personal library, so that no administrator rights are needed
user_lib <- Sys.getenv("R_LIBS_USER")
if (nzchar(user_lib)) {
  dir.create(user_lib, recursive = TRUE, showWarnings = FALSE)
  .libPaths(c(user_lib, .libPaths()))
}

missing_packages <- packages[!vapply(packages, requireNamespace,
                                     logical(1), quietly = TRUE)]
if (length(missing_packages) > 0) {
  message("Installing packages: ", paste(missing_packages, collapse = ", "))
  if (.Platform$OS.type == "windows") {
    # "binary" = ready-made packages; Rtools is not needed
    install.packages(missing_packages, repos = "https://cloud.r-project.org",
                     type = "binary")
  } else {
    install.packages(missing_packages, repos = "https://cloud.r-project.org")
  }
}
still_missing <- packages[!vapply(packages, requireNamespace,
                                  logical(1), quietly = TRUE)]
if (length(still_missing) > 0) {
  stop("These packages could not be installed: ", paste(still_missing, collapse = ", "),
       "\nCheck the internet connection or ask your IT department.")
}
suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(patchwork)
  library(glmmTMB)
})


# ------------------------------------------------------------------
# 3. SELECT AND READ THE EXCEL FILE
# ------------------------------------------------------------------
if (interactive()) {
  message("Select Puncta_Coloc_Analyze_Final.xlsx in the window that opens.")
  input_file <- file.choose()
} else {
  input_file <- commandArgs(trailingOnly = TRUE)[1]
}

raw <- as.data.frame(readxl::read_excel(input_file, sheet = "Sheet1",
                                        guess_max = 10000))
names(raw) <- trimws(names(raw))

# Are all required columns present?
needed <- c("Case", "Group", "Region", "Cell ID", "Obj1_Index", "Obj2_Index",
            "CoM Distance", "S1R Puncta Mean Norm", "VAChT Puncta Mean Norm",
            "Obj1_Coord_X", "Obj2_Coord_X", "Obj1_Coord_Y", "Obj2_Coord_Y")
absent <- setdiff(needed, names(raw))
if (length(absent) > 0) {
  stop("Columns not found in the Excel file: ", paste(absent, collapse = ", "),
       "\nMake sure that you selected the correct file.")
}


# ------------------------------------------------------------------
# 4. PREPARE THE DATA
#    Obj1 = S1R, Obj2 = VAChT. Each row is one candidate S1R-VAChT pair.
# ------------------------------------------------------------------
dat <- raw %>%
  transmute(
    Region  = factor(trimws(Region), levels = c("Lumb", "Med"),
                     labels = c("Lumbar", "Medulla")),
    Group   = trimws(Group),
    Group   = factor(ifelse(Group %in% c("Ctrl", "Control"), "Control", Group),
                     levels = c("Control", "ALS")),
    Case    = trimws(as.character(Case)),
    Cell    = trimws(as.character(`Cell ID`)),
    S1R_ID  = Obj1_Index,               VAChT_ID  = Obj2_Index,
    S1R_int = `S1R Puncta Mean Norm`,   VAChT_int = `VAChT Puncta Mean Norm`,
    Distance = `CoM Distance`,
    S1R_X   = Obj1_Coord_X,  S1R_Y   = Obj1_Coord_Y,
    VAChT_X = Obj2_Coord_X,  VAChT_Y = Obj2_Coord_Y
  ) %>%
  filter(!is.na(Region), !is.na(Group)) %>%
  mutate(CaseID = paste(Region, Group, Case, sep = "_"),
         Neuron = paste(CaseID, Cell, sep = "_"))

if (anyNA(dat[, c("S1R_int", "VAChT_int", "Distance")])) {
  stop("Empty cells in an intensity or distance column. Check the Excel file.")
}

# Check 1: medulla Control Case 26 cells that were copied by mistake
copied_cells <- paste("Medulla_Control_26", c(8, 9, 12, 13, 24:28), sep = "_")
if (any(dat$Neuron %in% copied_cells)) {
  stop("This Excel file still contains the Case 26 cells copied by mistake. ",
       "Select Puncta_Coloc_Analyze_Final.xlsx.")
}

# Check 2: number of neurons
#   Expected: Lumbar 147 Control / 79 ALS, Medulla 91 Control / 64 ALS
sample_size <- dat %>% group_by(Region, Group) %>%
  summarise(Cases = n_distinct(CaseID), Neurons = n_distinct(Neuron),
            Rows = n(), .groups = "drop")
cat("\n===== SAMPLE SIZE =====\n")
print(as.data.frame(sample_size), row.names = FALSE)
if (!identical(as.integer(sample_size$Neurons), c(147L, 79L, 91L, 64L))) {
  warning("Neuron numbers differ from the expected ones (147 / 79 / 91 / 64). ",
          "Make sure that you selected the correct Excel file.", immediate. = TRUE)
}

control <- filter(dat, Group == "Control")


# ------------------------------------------------------------------
# 5. HELPER FUNCTIONS
# ------------------------------------------------------------------

# Percentage of valid S1R puncta that are paired
#   thresholds : distance thresholds to test
#   v          : VAChT punctum assigned to each row (observed data: 1, 2, 3...)
percent_paired <- function(d, int_thr, thresholds,
                           dist = d$Distance, v = seq_len(nrow(d))) {
  s1r_key   <- paste(d$Neuron, d$S1R_ID)
  s1r_ok    <- d$S1R_int >= int_thr
  vacht_ok  <- d$VAChT_int[v] >= int_thr
  total_s1r <- length(unique(s1r_key[s1r_ok]))
  # each S1R punctum counts once, with its nearest valid partner
  ok      <- which(s1r_ok & vacht_ok)
  ok      <- ok[order(dist[ok])]
  nearest <- dist[ok][!duplicated(s1r_key[ok])]
  vapply(thresholds, function(t) 100 * sum(nearest <= t) / total_s1r, numeric(1))
}

# Randomly reassign VAChT puncta to S1R puncta WITHIN the same neuron
shuffle_within_neuron <- function(d) {
  rows <- split(seq_len(nrow(d)), d$Neuron)
  v <- integer(nrow(d))
  v[unlist(rows, use.names = FALSE)] <- unlist(
    lapply(rows, function(i) if (length(i) > 1) sample(i) else i),
    use.names = FALSE)
  v
}

# Distance after random reassignment
new_distance <- function(d, v) {
  sqrt((d$S1R_X - d$VAChT_X[v])^2 + (d$S1R_Y - d$VAChT_Y[v])^2)
}

# Number of apposed pairs per neuron (neurons with 0 pairs included)
pairs_per_neuron <- function(d, int_thr, dist_thr) {
  d %>%
    mutate(Paired = S1R_int >= int_thr & VAChT_int >= int_thr &
             Distance <= dist_thr) %>%
    group_by(Region, Group, CaseID, Neuron) %>%
    summarise(Pairs = n_distinct(S1R_ID[Paired]),
              S1R_total   = n_distinct(S1R_ID[S1R_int >= int_thr]),
              VAChT_total = n_distinct(VAChT_ID[VAChT_int >= int_thr]),
              .groups = "drop")
}

# ALS / Control ratio: negative binomial GLMM with case as random effect.
# If this model does not converge, a Poisson GLMM is used.
als_control_ratio <- function(counts) {
  good <- function(f) !is.null(f) && isTRUE(f$sdr$pdHess)
  used <- "NB2"
  fit <- tryCatch(suppressWarnings(
    glmmTMB(Pairs ~ Group + (1 | CaseID), family = nbinom2, data = counts)),
    error = function(e) NULL)
  if (!good(fit)) {
    used <- "Poisson"
    fit <- tryCatch(suppressWarnings(
      glmmTMB(Pairs ~ Group + (1 | CaseID), family = poisson, data = counts)),
      error = function(e) NULL)
  }
  if (!good(fit)) {
    return(data.frame(Ratio = NA, CI_low = NA, CI_high = NA, P = NA, Model = "failed"))
  }
  b <- summary(fit)$coefficients$cond["GroupALS", ]
  data.frame(Ratio   = exp(b[["Estimate"]]),
             CI_low  = exp(b[["Estimate"]] - 1.96 * b[["Std. Error"]]),
             CI_high = exp(b[["Estimate"]] + 1.96 * b[["Std. Error"]]),
             P = b[["Pr(>|z|)"]], Model = used)
}


# ------------------------------------------------------------------
# 6. PANELS A AND B: DISTANCE THRESHOLD (Control only)
# ------------------------------------------------------------------
set.seed(seed)
cat("\nCalculating panels A and B (", n_perm, " repetitions)...\n", sep = "")
distance_grid <- seq(0.1, 3, by = 0.1)
distances <- list()
curve     <- list()

for (reg in levels(dat$Region)) {
  d <- filter(control, Region == reg)
  observed_ok <- d$S1R_int >= intensity_main & d$VAChT_int >= intensity_main

  chance    <- matrix(NA_real_, n_perm, length(distance_grid))
  rand_dist <- vector("list", n_perm)
  for (b in seq_len(n_perm)) {
    v  <- shuffle_within_neuron(d)
    nd <- new_distance(d, v)
    chance[b, ] <- percent_paired(d, intensity_main, distance_grid, nd, v)
    # the first 200 repetitions are enough for the histogram
    if (b <= 200) {
      ok <- d$S1R_int >= intensity_main & d$VAChT_int[v] >= intensity_main
      rand_dist[[b]] <- nd[ok]
    }
  }

  distances[[reg]] <- bind_rows(
    data.frame(Region = reg, Type = "Observed", Distance = d$Distance[observed_ok]),
    data.frame(Region = reg, Type = "Random label", Distance = unlist(rand_dist)))

  curve[[reg]] <- data.frame(
    Region = reg, Threshold_um = distance_grid,
    Observed_pct = percent_paired(d, intensity_main, distance_grid),
    Chance_pct   = colMeans(chance),
    Chance_low   = apply(chance, 2, quantile, 0.025),
    Chance_high  = apply(chance, 2, quantile, 0.975)) %>%
    mutate(Observed_minus_chance = Observed_pct - Chance_pct)
  cat("  ", reg, "done\n")
}
distances <- bind_rows(distances)
curve     <- bind_rows(curve)

distance_summary <- distances %>% group_by(Region, Type) %>%
  summarise(Median_um = median(Distance),
            Pct_within_threshold = 100 * mean(Distance <= distance_main),
            .groups = "drop")


# ------------------------------------------------------------------
# 7. PANEL C: INTENSITY DISTRIBUTION (Control + ALS, each punctum once)
# ------------------------------------------------------------------
objects <- bind_rows(
  dat %>% distinct(Neuron, S1R_ID, .keep_all = TRUE) %>%
    transmute(Marker = "S1R", Intensity = S1R_int),
  dat %>% distinct(Neuron, VAChT_ID, .keep_all = TRUE) %>%
    transmute(Marker = "VAChT", Intensity = VAChT_int))

intensity_summary <- objects %>% group_by(Marker) %>%
  summarise(Objects = n(), Excluded = sum(Intensity < intensity_main),
            Excluded_pct = 100 * mean(Intensity < intensity_main), .groups = "drop")


# ------------------------------------------------------------------
# 8. PANELS D AND E: DO THE RESULTS DEPEND ON THE THRESHOLDS?
#    Everything is recalculated for intensity 1.0-1.5 and distance 0.5-1.5 um
# ------------------------------------------------------------------
cat("\nCalculating panels D and E...\n")
settings <- rbind(
  data.frame(Intensity = c(1.0, 1.1, 1.2, 1.3, 1.4, 1.5), Distance = distance_main),
  data.frame(Intensity = intensity_main, Distance = c(0.5, 0.75, 1.25, 1.5)))

sensitivity <- list()
for (i in seq_len(nrow(settings))) {
  int_thr  <- settings$Intensity[i]
  dist_thr <- settings$Distance[i]
  for (reg in levels(dat$Region)) {
    d  <- filter(dat, Region == reg)
    dc <- filter(d, Group == "Control")
    counts <- pairs_per_neuron(d, int_thr, dist_thr)
    cc     <- filter(counts, Group == "Control")
    chance_pct <- mean(replicate(n_perm_sens, {
      v <- shuffle_within_neuron(dc)
      percent_paired(dc, int_thr, dist_thr, new_distance(dc, v), v)
    }))
    obs_pct <- 100 * sum(cc$Pairs) / sum(cc$S1R_total)
    sensitivity[[length(sensitivity) + 1]] <- cbind(
      data.frame(Region = reg, Intensity_threshold = int_thr,
                 Distance_threshold_um = dist_thr,
                 Control_S1R_paired_pct   = obs_pct,
                 Control_VAChT_paired_pct = 100 * sum(cc$Pairs) / sum(cc$VAChT_total),
                 Control_chance_pct = chance_pct,
                 Fold_over_chance   = obs_pct / chance_pct),
      als_control_ratio(counts))
  }
}
sensitivity <- bind_rows(sensitivity) %>%
  arrange(Region, Distance_threshold_um, Intensity_threshold)


# ------------------------------------------------------------------
# 9. PRINT THE RESULTS IN THE CONSOLE
# ------------------------------------------------------------------
cat("\n===== A. DISTANCE =====\n")
print(as.data.frame(distance_summary), digits = 3, row.names = FALSE)
cat("\n===== B. THRESHOLD CURVE (0.5, 1, 1.5, 3 um) =====\n")
print(curve[round(curve$Threshold_um, 1) %in% c(0.5, 1, 1.5, 3), ],
      digits = 3, row.names = FALSE)
cat("\n===== C. PUNCTA BELOW THE INTENSITY THRESHOLD =====\n")
print(as.data.frame(intensity_summary), digits = 3, row.names = FALSE)
cat("\n===== D-E. SENSITIVITY =====\n")
print(sensitivity, digits = 3, row.names = FALSE)


# ------------------------------------------------------------------
# 10. FIGURE
# ------------------------------------------------------------------
# Font: Arial on Windows; otherwise Liberation Sans
font <- if ("Arial" %in% systemfonts::system_fonts()$family) "Arial" else "Liberation Sans"
if (.Platform$OS.type == "windows") {
  grDevices::windowsFonts(Arial = grDevices::windowsFont("Arial"))
}

my_theme <- theme_classic(base_size = 9, base_family = font) +
  theme(strip.background = element_blank(),
        strip.text  = element_text(face = "bold", size = 9),
        axis.text   = element_text(colour = "black"),
        plot.tag    = element_text(face = "bold", size = 12),
        legend.position = "top", legend.title = element_blank(),
        legend.key.size = unit(3.5, "mm"), legend.margin = margin(0, 0, 0, 0),
        legend.box = "vertical", legend.spacing.y = unit(0, "mm"),
        panel.spacing = unit(4, "mm"))
region_cols <- c(Lumbar = "#1B7837", Medulla = "#5AAE61")
um <- "(\u00b5m)"   # micrometre sign

pA <- ggplot(distances, aes(Distance, fill = Type)) +
  geom_histogram(aes(y = after_stat(density)), binwidth = 0.1, boundary = 0,
                 position = "identity", alpha = 0.6) +
  geom_vline(xintercept = distance_main, linetype = "dashed") +
  facet_wrap(~ Region) + coord_cartesian(xlim = c(0, 4)) +
  scale_fill_manual(values = c(Observed = "#1B7837", `Random label` = "grey55")) +
  labs(x = paste("S1R\u2013VAChT centre-of-mass distance", um), y = "Density", tag = "A") +
  my_theme

pB <- ggplot(curve, aes(Threshold_um)) +
  geom_ribbon(aes(ymin = Chance_low, ymax = Chance_high), fill = "grey80") +
  geom_line(aes(y = Chance_pct, colour = "Chance", linetype = "Chance")) +
  geom_line(aes(y = Observed_pct, colour = "Observed", linetype = "Observed")) +
  geom_line(aes(y = Observed_minus_chance, colour = "Observed minus chance",
                linetype = "Observed minus chance")) +
  geom_vline(xintercept = distance_main, linetype = "dashed") +
  facet_wrap(~ Region) + coord_cartesian(ylim = c(0, 100)) +
  scale_colour_manual(values = c(Chance = "grey40", Observed = "#1B7837",
                                 `Observed minus chance` = "#B2182B"), name = NULL) +
  scale_linetype_manual(values = c(Chance = "solid", Observed = "solid",
                                   `Observed minus chance` = "dashed"), name = NULL) +
  labs(x = paste("Distance threshold", um), y = "S1R puncta paired (%)", tag = "B") +
  my_theme

pC <- ggplot(objects, aes(Intensity)) +
  geom_histogram(binwidth = 0.1, boundary = 0, fill = "grey60") +
  geom_vline(xintercept = intensity_main, linetype = "dashed") +
  facet_wrap(~ Marker) + coord_cartesian(xlim = c(0, 5)) +
  labs(x = "Normalized intensity", y = "Objects", tag = "C") + my_theme

sens_plot <- filter(sensitivity, Distance_threshold_um == distance_main)

pD <- ggplot(sens_plot, aes(Intensity_threshold, colour = Region)) +
  geom_vline(xintercept = intensity_main, linetype = "dashed") +
  geom_line(aes(y = Control_S1R_paired_pct, linetype = "Observed")) +
  geom_point(aes(y = Control_S1R_paired_pct), size = 1.6) +
  geom_line(aes(y = Control_chance_pct, linetype = "Chance")) +
  scale_colour_manual(values = region_cols) +
  scale_linetype_manual(values = c(Observed = "solid", Chance = "dotted")) +
  guides(colour = guide_legend(order = 1), linetype = guide_legend(order = 2)) +
  coord_cartesian(ylim = c(0, 100)) +
  labs(x = "Intensity threshold", y = "Control S1R paired (%)", tag = "D") + my_theme

pE <- ggplot(sens_plot, aes(Intensity_threshold, Ratio, colour = Region)) +
  geom_hline(yintercept = 1, colour = "grey60") +
  geom_vline(xintercept = intensity_main, linetype = "dashed") +
  geom_line() + geom_point(size = 1.6) +
  scale_colour_manual(values = region_cols) +
  scale_y_continuous(breaks = seq(0, 1.25, 0.25)) +
  coord_cartesian(ylim = c(0, 1.25)) +
  labs(x = "Intensity threshold", y = "ALS / Control, apposed pairs", tag = "E") + my_theme

figure <- (pA | pB) / (pC | pD | pE)


# ------------------------------------------------------------------
# 11. SAVE
# ------------------------------------------------------------------
out_dir <- file.path(dirname(normalizePath(input_file)),
                     paste0("Threshold_Validation_", Sys.Date()))
dir.create(out_dir, showWarnings = FALSE)
if (!dir.exists(out_dir)) stop("Could not create the output folder: ", out_dir)
out <- function(x) file.path(out_dir, x)

ggsave(out("Threshold_Validation_Figure.pdf"), figure, width = 180, height = 150,
       units = "mm", device = grDevices::cairo_pdf)
ggsave(out("Threshold_Validation_Figure.png"), figure, width = 180, height = 150,
       units = "mm", dpi = 300, device = ragg::agg_png)
ggsave(out("Threshold_Validation_Figure.tiff"), figure, width = 180, height = 150,
       units = "mm", dpi = 600, device = ragg::agg_tiff, compression = "lzw")

writexl::write_xlsx(list(
  Sample_size = sample_size, A_distance = distance_summary, B_curve = curve,
  C_intensity = intensity_summary, DE_sensitivity = sensitivity),
  out("Threshold_Validation_Results.xlsx"))

# R and package versions (for the Methods section of the paper)
writeLines(capture.output(sessionInfo()), out("R_and_package_versions.txt"))

if (interactive()) print(figure)   # show the figure in RStudio
cat("\nDONE. Results saved in:\n", out_dir, "\n")
