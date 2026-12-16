# ==================================================================
# 05 - S1R-SSC PER MOTOR NEURON BY TDP-43 STATUS (Figure 6)
# ==================================================================
# What does this script do?
#   It compares the number of subsurface cisterns (SSC) per motor neuron
#   between three groups, separately in the lumbar spinal cord and the
#   medulla:
#     Control, normal TDP-43   (TDP-43 column = "N")
#     ALS, normal TDP-43       (TDP-43 column = "N")
#     ALS, TDP-43 pathology    (TDP-43 column = "Path")
#   Neurons with another label ("Excl" etc.) are not analysed.
#   Neurons without any SSC (count = 0) are included.
#   Lumbar ALS Cases 15 and 117 are excluded (unsuitable cases).
#
#   Statistics: one count model per region (generalized linear mixed
#   model, GLMM), SSC ~ Group + (1 | Case)
#     - Case is a random effect, because neurons from the same case are
#       not independent.
#     - Six model types are fitted: Poisson, negative binomial (NB2) and
#       Conway-Maxwell-Poisson, each with and without zero inflation.
#       Models that fail the simulation checks (dispersion, number of
#       zeros) are dropped and the one with the lowest AIC is used.
#     - The variation between cases can be the same for Control and ALS,
#       or different; the version with the lower AIC is used.
#     - Group effect: likelihood-ratio test.
#     - ratio = mean of the second group / mean of the first group;
#       Holm correction across the 3 comparisons of each region.
#   Sensitivity analyses (Excel file only): adjusted for soma size, small
#     neurons removed, outliers removed, and tests on the case means.
#
#   Bar     = mean estimated by the model, zeros included
#   Whisker = 95% confidence interval
#   Circle  = mean of one case
#
# Input : SSC_TDP-43_Analyze_Final.xlsx (sheet "Analyzed data")
#
# How to run it (RStudio, Windows)
#   1. Open this file in RStudio (File > Open File)
#   2. Press Ctrl + A, then Ctrl + Enter to run the whole script
#   3. Select SSC_TDP-43_Analyze_Final.xlsx in the window that opens
#      (if you do not see it, it may be BEHIND RStudio: press Alt + Tab)
#   4. Wait until the console shows "DONE". The finished figure then opens
#      at full size. Use the saved files for the paper, not the Plots tab.
#
# Output: a folder called "SSC_TDP43_DATE", created next to the Excel
#   file, with the figure (PDF, PNG, TIFF), the result tables (Excel) and
#   the R and package versions.
# ==================================================================


# ------------------------------------------------------------------
# 1. SETTINGS  (change values only here, if needed)
# ------------------------------------------------------------------
exclude_cases <- c("Lumbar_ALS_15", "Lumbar_ALS_117")   # unsuitable cases
n_sim         <- 1000      # simulations for the model checks
seed          <- 20261102  # same number = same result in every run


# ------------------------------------------------------------------
# 2. PACKAGES  (missing ones are installed automatically)
# ------------------------------------------------------------------
# readxl      : reads Excel files       writexl : writes Excel files
# dplyr       : data handling           ggplot2 : plots
# glmmTMB     : count mixed models      emmeans : model means
# systemfonts : finds installed fonts   ragg    : saves PNG and TIFF
packages <- c("readxl", "writexl", "dplyr", "ggplot2", "glmmTMB",
              "emmeans", "ragg", "systemfonts")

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
  library(glmmTMB)
  library(emmeans)
})
options(contrasts = c("contr.treatment", "contr.poly"))


# ------------------------------------------------------------------
# 3. SELECT AND READ THE EXCEL FILE
# ------------------------------------------------------------------
if (interactive()) {
  message("Select SSC_TDP-43_Analyze_Final.xlsx in the window that opens.")
  input_file <- file.choose()
} else {
  input_file <- commandArgs(trailingOnly = TRUE)[1]
}

sheets <- readxl::excel_sheets(input_file)
sheet  <- sheets[tolower(trimws(sheets)) == "analyzed data"]
if (length(sheet) != 1) {
  stop("Sheet \"Analyzed data\" not found. ",
       "Make sure that you selected SSC_TDP-43_Analyze_Final.xlsx.")
}
raw <- as.data.frame(readxl::read_excel(input_file, sheet = sheet, col_types = "text"))
names(raw) <- trimws(names(raw))

# Are all required columns present?
needed <- c("Section", "Control", "Case", "Cell #", "Size (um)", "TDP-43", "Total SSC")
absent <- setdiff(needed, names(raw))
if (length(absent) > 0) {
  stop("Columns not found in the Excel file: ", paste(absent, collapse = ", "),
       "\nMake sure that you selected SSC_TDP-43_Analyze_Final.xlsx.")
}


# ------------------------------------------------------------------
# 4. PREPARE THE DATA
# ------------------------------------------------------------------
regions <- c("Lumbar", "Medulla")
groups  <- c("Control, normal TDP-43", "ALS, normal TDP-43", "ALS, TDP-43 pathology")

all_neurons <- raw %>%
  transmute(
    Region  = factor(trimws(Section), levels = c("Lumb", "Med"), labels = regions),
    Disease = ifelse(trimws(Control) %in% c("Ctrl", "Control"), "Control", trimws(Control)),
    Case    = trimws(Case),
    Cell    = trimws(`Cell #`),
    Size_um = suppressWarnings(as.numeric(`Size (um)`)),
    Label   = tolower(trimws(`TDP-43`)),
    SSC     = suppressWarnings(as.numeric(`Total SSC`))) %>%
  filter(!is.na(Region)) %>%
  mutate(CaseID = paste(Region, Disease, Case, sep = "_"),
         Group  = case_when(Disease == "Control" & Label == "n"    ~ groups[1],
                            Disease == "ALS"     & Label == "n"    ~ groups[2],
                            Disease == "ALS"     & Label == "path" ~ groups[3]),
         Group  = factor(Group, levels = groups)) %>%
  filter(!CaseID %in% exclude_cases)

not_analysed <- filter(all_neurons, is.na(Group) | is.na(SSC))
neurons <- all_neurons %>% filter(!is.na(Group), !is.na(SSC)) %>%
  mutate(CaseID = factor(CaseID),
         isControl = as.numeric(Disease == "Control"),
         isALS     = as.numeric(Disease == "ALS"))

sample_size <- neurons %>% group_by(Region, Group) %>%
  summarise(Cases = n_distinct(CaseID), Neurons = n(), Total_SSC = sum(SSC),
            Raw_mean = mean(SSC), Median = median(SSC),
            Without_SSC_pct = 100 * mean(SSC == 0), .groups = "drop")
cat("\n===== SAMPLE SIZE =====\n")
print(as.data.frame(sample_size), digits = 3, row.names = FALSE)
cat("Neurons not analysed (label Excl or unclear):", nrow(not_analysed), "\n")

# Check: expected neurons, Lumbar 139 / 41 / 79, Medulla 99 / 72 / 43
if (!identical(as.integer(sample_size$Neurons), c(139L, 41L, 79L, 99L, 72L, 43L))) {
  warning("Neuron numbers differ from the expected ones ",
          "(139 / 41 / 79 and 99 / 72 / 43). ",
          "Make sure that you selected the correct Excel file.", immediate. = TRUE)
}


# ------------------------------------------------------------------
# 5. STATISTICAL FUNCTIONS
# ------------------------------------------------------------------
families <- list("Poisson" = poisson(), "NB2" = nbinom2(), "COMPoisson" = compois(),
                 "ZI-Poisson" = poisson(), "ZI-NB2" = nbinom2(), "ZI-COMPoisson" = compois())
case_same     <- "(1 | CaseID)"                                    # same variation
case_separate <- "(0 + isControl | CaseID) + (0 + isALS | CaseID)" # different variation

fit_model <- function(fixed, random, family, d, zero_part = ~ Group) {
  glmmTMB(as.formula(paste("SSC ~", fixed, "+", random)),
          ziformula = if (startsWith(family, "ZI-")) zero_part else ~ 0,
          family = families[[family]], data = d,
          control = glmmTMBControl(optCtrl = list(iter.max = 2000, eval.max = 2000)))
}
try_model <- function(...) {
  m <- tryCatch(suppressWarnings(fit_model(...)), error = function(e) NULL)
  ok <- !is.null(m) && isTRUE(m$fit$convergence == 0) && isTRUE(m$sdr$pdHess)
  if (ok) m else NULL
}

# Simulate new data from a model and compare them with the real data:
# is the spread right (dispersion) and is the number of zeros right?
# p >= 0.05 = no sign of a problem
simulation_checks <- function(model, y) {
  sims <- as.matrix(simulate(model, nsim = n_sim))
  mu   <- fitted(model)
  two_sided <- function(sim, obs) min(1, 2 * min(mean(sim >= obs), mean(sim <= obs)))
  c(dispersion = two_sided(apply(sims, 2, function(s) var(s - mu)), var(y - mu)),
    zeros      = two_sided(colSums(sims == 0), sum(y == 0)))
}

# Choose the model type, then the structure of the case variation
choose_model <- function(d) {
  models <- list()
  tab    <- list()
  for (f in names(families)) {
    m <- try_model("Group", case_same, f, d)
    if (is.null(m)) next
    chk <- simulation_checks(m, d$SSC)
    models[[f]] <- m
    tab[[f]] <- data.frame(Family = f, Case_variation = "same", AIC = AIC(m),
                           Dispersion_p = chk[["dispersion"]], Zeros_p = chk[["zeros"]])
  }
  if (length(models) == 0) stop("No count model converged.")
  tab <- bind_rows(tab)
  passed <- tab$Dispersion_p >= 0.05 & tab$Zeros_p >= 0.05
  if (!any(passed)) passed[] <- TRUE
  family <- tab$Family[passed][which.min(tab$AIC[passed])]
  result <- list(model = models[[family]], family = family, random = case_same)

  separate <- try_model("Group", case_separate, family, d)
  if (!is.null(separate)) {
    tab <- bind_rows(tab, data.frame(Family = family, Case_variation = "separate",
                                     AIC = AIC(separate)))
    # a difference below 0.01 is a tie: keep the simpler model
    if (AIC(separate) < AIC(result$model) - 0.01) {
      result$model  <- separate
      result$random <- case_separate
    }
  }
  used <- if (result$random == case_same) "same" else "separate"
  tab$Used <- tab$Family == family & tab$Case_variation == used
  c(result, list(checks = tab))
}

comparisons <- list("ALS normal vs Control"       = c(-1, 1, 0),
                    "ALS pathology vs Control"    = c(-1, 0, 1),
                    "ALS pathology vs ALS normal" = c(0, -1, 1))

# Group means (zeros included) and the three ratios with 95% CI
group_results <- function(model, region, analysis) {
  e <- regrid(emmeans(model, ~ Group, component = "response"), transform = "log")
  m <- as.data.frame(summary(e, infer = c(TRUE, FALSE)))
  # columns: Group, log mean, SE, df, lower limit, upper limit
  means <- data.frame(Region = region, Analysis = analysis, Group = m$Group,
                      Mean = exp(m[[2]]), CI_low = exp(m[[5]]), CI_high = exp(m[[6]]))
  k <- as.data.frame(summary(contrast(e, comparisons, adjust = "none"),
                             infer = c(TRUE, TRUE), type = "link"))
  # columns: contrast, log ratio, SE, df, lower limit, upper limit, z, p
  ratios <- data.frame(Region = region, Analysis = analysis, Comparison = k$contrast,
                       Ratio = exp(k[[2]]), CI_low = exp(k[[5]]), CI_high = exp(k[[6]]),
                       P_unadjusted = k$p.value, P_Holm = p.adjust(k$p.value, "holm"))
  list(means = means, ratios = ratios)
}


# ------------------------------------------------------------------
# 6. RUN THE ANALYSIS
# ------------------------------------------------------------------
cat("\nFitting the models (this can take a few minutes)...\n")
set.seed(seed)
effects <- means <- ratios <- checks <- removed <- list()

for (r in regions) {
  d   <- droplevels(filter(neurons, Region == r))
  sel <- choose_model(d)
  checks[[r]] <- cbind(Region = r, sel$checks)

  # overall group effect: model with Group against model without Group
  null <- fit_model("1", sel$random, sel$family, d, zero_part = ~ 1)
  lrt  <- anova(null, sel$model)
  effects[[r]] <- data.frame(Region = r, Model = sel$family, Chi_square = lrt$Chisq[2],
                             DF = attr(logLik(sel$model), "df") - attr(logLik(null), "df"),
                             P = lrt$`Pr(>Chisq)`[2])

  main <- group_results(sel$model, r, "Main")
  means[[r]]  <- main$means
  ratios[[r]] <- main$ratios

  # sensitivity analyses, with the same type of model
  refit <- function(data, analysis, fixed = "Group") {
    m <- try_model(fixed, sel$random, sel$family, droplevels(data))
    if (is.null(m)) {
      message("Sensitivity analysis did not converge: ", r, ", ", analysis)
      return(NULL)
    }
    group_results(m, r, analysis)$ratios
  }
  # a) adjusted for soma size
  ratios[[paste(r, "size")]] <- refit(filter(d, Size_um > 0), "Adjusted for soma size",
                                      "Group + log(Size_um)")
  # b) without neurons smaller than the 10th percentile of the controls
  limit <- quantile(d$Size_um[d$Disease == "Control"], 0.10, na.rm = TRUE, names = FALSE)
  small <- is.na(d$Size_um) | d$Size_um < limit
  ratios[[paste(r, "small")]] <- refit(d[!small, ], "Small neurons removed")
  # c) without outliers (more than Q3 + 1.5 x IQR) among ALS neurons with
  #    normal TDP-43
  y     <- d$SSC[d$Group == groups[2]]
  fence <- quantile(y, 0.75, names = FALSE) + 1.5 * IQR(y)
  high  <- d$Group == groups[2] & d$SSC > fence
  if (any(high)) {
    ratios[[paste(r, "outliers")]] <- refit(d[!high, ], "Outliers removed")
  }
  removed[[r]] <- data.frame(Region = r, Size_limit_um = limit, Small_neurons = sum(small),
                             Outlier_limit_SSC = fence, Outliers = sum(high))
  cat("  ", r, "done\n")
}
effects <- bind_rows(effects)
means   <- bind_rows(means)
ratios  <- bind_rows(ratios)
checks  <- bind_rows(checks)
removed <- bind_rows(removed)

# Case level: one mean per case. Welch t-test against controls; paired
# t-test for the two neuron groups of the same ALS cases
case_means <- neurons %>% group_by(Region, Group, CaseID) %>%
  summarise(Neurons = n(), Mean_SSC = mean(SSC),
            Without_SSC_pct = 100 * mean(SSC == 0), .groups = "drop")
case_tests <- bind_rows(lapply(regions, function(r) {
  g <- lapply(groups, function(k) {
    x <- filter(case_means, Region == r, Group == k)
    setNames(x$Mean_SSC, as.character(x$CaseID))
  })
  both <- intersect(names(g[[2]]), names(g[[3]]))
  data.frame(Region = r, Comparison = names(comparisons),
             Test = c("Welch t-test", "Welch t-test", "Paired t-test"),
             P = c(t.test(g[[2]], g[[1]])$p.value, t.test(g[[3]], g[[1]])$p.value,
                   t.test(g[[3]][both], g[[2]][both], paired = TRUE)$p.value))
}))

cat("\n===== MODELS =====\n")
print(checks, digits = 5, row.names = FALSE)
cat("\n===== GROUP EFFECT =====\n")
print(effects, digits = 4, row.names = FALSE)
cat("\n===== MEAN SSC PER NEURON =====\n")
print(means, digits = 3, row.names = FALSE)
cat("\n===== COMPARISONS BETWEEN GROUPS (Holm) =====\n")
print(ratios, digits = 3, row.names = FALSE)
cat("\n===== CASE LEVEL =====\n")
print(case_tests, digits = 3, row.names = FALSE)


# ------------------------------------------------------------------
# 7. FIGURE
# ------------------------------------------------------------------
# Font: Arial on Windows; otherwise Liberation Sans
font <- if ("Arial" %in% systemfonts::system_fonts()$family) "Arial" else "Liberation Sans"
if (.Platform$OS.type == "windows") {
  grDevices::windowsFonts(Arial = grDevices::windowsFont("Arial"))
}
# exact p values with three decimals, the same style in all figures
format_p <- function(p) {
  ifelse(p < 0.0001, "p < 0.0001", ifelse(p < 0.001, "p < 0.001", sprintf("p = %.3f", p)))
}
group_colours <- setNames(c("#2166AC", "#92C5DE", "#D6604D"), groups)

bars <- means %>% mutate(Region = factor(Region, levels = regions),
                         Group = factor(Group, levels = groups), X = as.numeric(Group))
dots <- case_means %>% mutate(X = as.numeric(Group))

# Brackets with ratio and p value, above the highest element of each region
tops  <- bind_rows(select(bars, Region, Y = CI_high), select(dots, Region, Y = Mean_SSC))
y_max <- max(tops$Y)
tops  <- tops %>% group_by(Region) %>% summarise(Top = max(Y), .groups = "drop")
bracket_position <- data.frame(Comparison = names(comparisons),
                               X1 = c(1, 1, 2), X2 = c(2, 3, 3), Level = c(0, 2, 1))
brackets <- ratios %>% filter(Analysis == "Main") %>%
  mutate(Region = factor(Region, levels = regions)) %>%
  left_join(bracket_position, by = "Comparison") %>%
  left_join(tops, by = "Region") %>%
  mutate(Y = Top + y_max * (0.07 + 0.12 * Level),
         Label = paste0("ratio ", sprintf("%.2f", Ratio), ", ", format_p(P_Holm)))
tick  <- 0.02 * y_max
y_top <- max(brackets$Y) + 0.17 * y_max
effect_text <- effects %>%
  mutate(Region = factor(Region, levels = regions),
         Label = paste0("Group effect: \u03c7\u00b2(", DF, ") = ",
                        sprintf("%.2f", Chi_square), ", ", format_p(P)))

figure <- ggplot(bars, aes(X, Mean)) +
  geom_col(aes(fill = Group), width = 0.6, colour = "black", linewidth = 0.25) +
  geom_errorbar(aes(ymin = CI_low, ymax = CI_high), width = 0.15, linewidth = 0.4) +
  geom_point(data = dots, aes(X, Mean_SSC), shape = 21, size = 1.7, fill = "white",
             colour = "black", stroke = 0.4,
             position = position_jitter(width = 0.12, height = 0, seed = 1)) +
  geom_segment(data = brackets, aes(x = X1, xend = X2, y = Y, yend = Y), linewidth = 0.3) +
  geom_segment(data = brackets, aes(x = X1, xend = X1, y = Y, yend = Y - tick), linewidth = 0.3) +
  geom_segment(data = brackets, aes(x = X2, xend = X2, y = Y, yend = Y - tick), linewidth = 0.3) +
  geom_text(data = brackets, aes((X1 + X2) / 2, Y + tick, label = Label),
            family = font, size = 2.5, vjust = 0) +
  geom_text(data = effect_text, aes(2, y_top, label = Label),
            family = font, size = 2.6, vjust = 1) +
  facet_wrap(~ Region, nrow = 1) +
  scale_fill_manual(values = group_colours, guide = "none") +
  scale_x_continuous(breaks = 1:3, expand = expansion(add = 0.5),
                     labels = c("Control\nnormal TDP-43", "ALS\nnormal TDP-43",
                                "ALS\nTDP-43 pathology")) +
  scale_y_continuous(limits = c(0, y_top), expand = expansion(mult = c(0, 0.02))) +
  labs(x = NULL, y = "SSC per neuron") +
  theme_classic(base_size = 10, base_family = font) +
  theme(strip.background = element_blank(),
        strip.text = element_text(face = "bold", size = 12),
        axis.text  = element_text(colour = "black", size = 7.5),
        panel.spacing = unit(9, "mm"))


# ------------------------------------------------------------------
# 8. SAVE
# ------------------------------------------------------------------
out_dir <- file.path(dirname(normalizePath(input_file)), paste0("SSC_TDP43_", Sys.Date()))
dir.create(out_dir, showWarnings = FALSE)
if (!dir.exists(out_dir)) stop("Could not create the output folder: ", out_dir)
out <- function(x) file.path(out_dir, x)

fig_width  <- 180   # mm
fig_height <- 100   # mm
ggsave(out("SSC_TDP43_Figure.pdf"), figure, width = fig_width, height = fig_height,
       units = "mm", device = grDevices::cairo_pdf)
ggsave(out("SSC_TDP43_Figure.png"), figure, width = fig_width, height = fig_height,
       units = "mm", dpi = 300, device = ragg::agg_png)
ggsave(out("SSC_TDP43_Figure.tiff"), figure, width = fig_width, height = fig_height,
       units = "mm", dpi = 600, device = ragg::agg_tiff, compression = "lzw")

writexl::write_xlsx(list(
  Sample_size = sample_size, Group_effect = effects, Model_means = means,
  Comparisons = ratios, Model_checks = checks, Removed_in_sensitivity = removed,
  Case_level_tests = case_tests, Case_means = case_means,
  Neurons_analysed = select(neurons, Region, Group, Case, Cell, Size_um, SSC),
  Neurons_not_analysed = not_analysed),
  out("SSC_TDP43_Results.xlsx"))

# R and package versions (for the Methods section of the paper)
writeLines(capture.output(sessionInfo()), out("R_and_package_versions.txt"))

# Show the figure in its correct proportions (the Plots tab of RStudio
# would otherwise squeeze it to the shape of the tab)
show_figure <- function(plot) {
  capture <- ragg::agg_capture(width = fig_width, height = fig_height,
                               units = "mm", res = 300)
  print(plot)
  image <- capture()
  invisible(dev.off())
  grid::grid.newpage()
  grid::grid.raster(image)
}
if (interactive()) {
  show_figure(figure)                           # Plots tab
  utils::browseURL(out("SSC_TDP43_Figure.png")) # full size
}
cat("\nDONE. Results saved in:\n", out_dir, "\n")
