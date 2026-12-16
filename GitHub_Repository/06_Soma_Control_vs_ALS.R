# ==================================================================
# 06 - SOMA AREA, CONTROL vs ALS, BY NEURON CLASS (Figure 7B)
# ==================================================================
# What does this script do?
#   It compares the soma area of control and ALS neurons within three
#   neuron classes, separately in the lumbar spinal cord and the medulla:
#     Double positive     ("Double+" in the Excel file)
#     Double negative     ("Double-" in the Excel file)
#     NeuN-only positive  ("Only NeuN+" in the Excel file)
#
#   Main model (per region): log(soma area) ~ Group * Class + (1 | Case)
#     Linear mixed model. The case is a random effect, because neurons
#     from the same case are not independent. The area is log-transformed
#     because it is right-skewed.
#   Tests
#     a) ALS vs Control within each class (shown in the figure); Holm
#        correction across the 3 classes of each region
#     b) Group x Class interaction: does the ALS/Control difference depend
#        on the class? (F test, and 3 pairwise contrasts with Holm)
#     Degrees of freedom: Satterthwaite.
#   Sensitivity analyses (Excel file only)
#     - the same model + (1 | Case:Class), which allows the differences
#       between classes to vary from case to case
#     - the interaction test repeated without one case at a time
#
#   Bar     = geometric mean estimated by the main model
#   Whisker = 95% confidence interval
#   Circle  = geometric mean of one case
#
# Input : Soma_Analyze_Final.xlsx (Sheet1)
#
# How to run it (RStudio, Windows)
#   1. Open this file in RStudio (File > Open File)
#   2. Press Ctrl + A, then Ctrl + Enter to run the whole script
#   3. Select Soma_Analyze_Final.xlsx in the window that opens
#      (if you do not see it, it may be BEHIND RStudio: press Alt + Tab)
#   4. Wait until the console shows "DONE". The finished figure then opens
#      at full size. Use the saved files for the paper, not the Plots tab.
#
# Output: a folder called "Soma_Control_vs_ALS_DATE", created next to the
#   Excel file, with the figure (PDF, PNG, TIFF), the model check plots,
#   the result tables (Excel) and the R and package versions.
# ==================================================================


# ------------------------------------------------------------------
# 1. PACKAGES  (missing ones are installed automatically)
# ------------------------------------------------------------------
# readxl      : reads Excel files       writexl  : writes Excel files
# dplyr       : data handling           ggplot2  : plots
# lme4        : linear mixed models     lmerTest : p values for lme4
# emmeans     : means and comparisons   ragg     : saves PNG and TIFF
# systemfonts : finds installed fonts
packages <- c("readxl", "writexl", "dplyr", "ggplot2", "lme4", "lmerTest",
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
  library(lmerTest)   # also loads lme4
  library(emmeans)
})
options(contrasts = c("contr.sum", "contr.poly"))
emm_options(lmer.df = "satterthwaite")


# ------------------------------------------------------------------
# 2. SELECT AND READ THE EXCEL FILE
# ------------------------------------------------------------------
if (interactive()) {
  message("Select Soma_Analyze_Final.xlsx in the window that opens.")
  input_file <- file.choose()
} else {
  input_file <- commandArgs(trailingOnly = TRUE)[1]
}

raw <- as.data.frame(readxl::read_excel(input_file, sheet = 1, col_types = "text"))
names(raw) <- trimws(names(raw))

# Are all required columns present?
needed <- c("Group", "Case", "Region", "Class", "Area (um^2)")
absent <- setdiff(needed, names(raw))
if (length(absent) > 0) {
  stop("Columns not found in the Excel file: ", paste(absent, collapse = ", "),
       "\nMake sure that you selected Soma_Analyze_Final.xlsx.")
}


# ------------------------------------------------------------------
# 3. PREPARE THE DATA
# ------------------------------------------------------------------
regions <- c("Lumbar", "Medulla")
class_names <- c("Double+"    = "Double positive",
                 "Double-"    = "Double negative",
                 "Only NeuN+" = "NeuN-only positive")

all_neurons <- raw %>%
  transmute(Region = factor(trimws(Region), levels = c("Lumb", "Med"), labels = regions),
            Group  = factor(ifelse(trimws(Group) %in% c("Ctrl", "Control"),
                                   "Control", trimws(Group)), levels = c("Control", "ALS")),
            Case   = trimws(Case),
            Class_raw = trimws(Class),
            Class  = factor(unname(class_names[Class_raw]), levels = class_names),
            Area   = as.numeric(`Area (um^2)`)) %>%
  filter(!is.na(Region), !is.na(Group)) %>%
  mutate(CaseID = paste(Region, Group, Case, sep = "_"))

# Neurons without one of the three classes ("null") are not analysed
excluded <- filter(all_neurons, is.na(Class))
neurons  <- all_neurons %>% filter(!is.na(Class)) %>%
  mutate(LogArea = log(Area), CaseID = factor(CaseID))

if (any(!is.finite(neurons$LogArea))) {
  stop("Missing, zero or negative soma areas. Check the Excel file.")
}
if (any(neurons$CaseID == "Lumbar_Control_102")) {
  stop("Lumbar Control Case 102 must not be in the soma analysis. ",
       "Select Soma_Analyze_Final.xlsx.")
}

sample_size <- neurons %>% group_by(Region, Group, Class) %>%
  summarise(Cases = n_distinct(CaseID), Neurons = n(),
            Median_area_um2 = median(Area), .groups = "drop")
cat("\n===== SAMPLE SIZE =====\n")
print(as.data.frame(sample_size), digits = 4, row.names = FALSE)
cat("Neurons without class (excluded):", nrow(excluded), "\n")

# Check: expected neurons (double positive / double negative / NeuN-only)
#   Lumbar : Control 116 / 76 / 147, ALS 32 / 53 / 45
#   Medulla: Control  84 / 24 /  32, ALS 61 / 17 / 53
if (!identical(as.integer(sample_size$Neurons),
               c(116L, 76L, 147L, 32L, 53L, 45L, 84L, 24L, 32L, 61L, 17L, 53L))) {
  warning("Neuron numbers differ from the expected ones. ",
          "Make sure that you selected Soma_Analyze_Final.xlsx.", immediate. = TRUE)
}

# Geometric mean of each case and class (circles in the figure)
case_means <- neurons %>% group_by(Region, Group, Case, Class) %>%
  summarise(Neurons = n(), Geometric_mean_um2 = exp(mean(LogArea)), .groups = "drop")


# ------------------------------------------------------------------
# 4. STATISTICAL MODELS
# ------------------------------------------------------------------
class_pairs <- list("Double positive vs Double negative"    = c(1, -1, 0),
                    "Double positive vs NeuN-only positive" = c(1, 0, -1),
                    "Double negative vs NeuN-only positive" = c(0, 1, -1))

fit_model <- function(d, type = "Main") {
  formula <- if (type == "Main") {
    LogArea ~ Group * Class + (1 | CaseID)
  } else {
    LogArea ~ Group * Class + (1 | CaseID) + (1 | CaseID:Class)
  }
  lmer(formula, data = droplevels(d), REML = TRUE)
}
f_tests <- function(model) {
  f <- as.data.frame(anova(model, type = 3, ddf = "Satterthwaite"))
  data.frame(Effect = trimws(rownames(f)), F_value = f$`F value`,
             DF1 = f$NumDF, DF2 = f$DenDF, P = f$`Pr(>F)`)
}

analyse_region <- function(region, type) {
  d <- filter(neurons, Region == region)
  model <- fit_model(d, type)
  id <- data.frame(Region = region, Model = type)

  # geometric means with 95% confidence intervals, back on the um2 scale
  e <- as.data.frame(summary(emmeans(model, ~ Group | Class), infer = c(TRUE, FALSE)))
  means <- cbind(id, data.frame(Group = e$Group, Class = e$Class,
                                Geometric_mean_um2 = exp(e$emmean),
                                CI_low = exp(e$lower.CL), CI_high = exp(e$upper.CL)))

  # a) ALS vs Control within each class; ratio = ALS / Control
  diff <- contrast(emmeans(model, ~ Group | Class), list("ALS / Control" = c(-1, 1)))
  p <- as.data.frame(summary(diff, infer = c(TRUE, TRUE), by = NULL, adjust = "none"))
  within_class <- cbind(id, data.frame(
    Class = p$Class, Ratio_ALS_Control = exp(p$estimate), CI_low = exp(p$lower.CL),
    CI_high = exp(p$upper.CL), DF = p$df, P_unadjusted = p$p.value,
    P_Holm = p.adjust(p$p.value, "holm")))

  # b) interaction contrasts: ALS/Control ratio of one class divided by
  #    the ALS/Control ratio of another class
  k <- as.data.frame(summary(contrast(diff, class_pairs, by = NULL, adjust = "none"),
                             infer = c(TRUE, TRUE)))
  interaction <- cbind(id, data.frame(
    Classes = names(class_pairs), Ratio_of_ratios = exp(k$estimate),
    CI_low = exp(k$lower.CL), CI_high = exp(k$upper.CL), DF = k$df,
    P_unadjusted = k$p.value, P_Holm = p.adjust(k$p.value, "holm")))

  checks <- cbind(id, data.frame(Neurons = nrow(d), Cases = n_distinct(d$CaseID),
                                 Singular_fit = isSingular(model),
                                 Residual_SD = sigma(model), AIC = AIC(model)))
  list(model = model, overall = cbind(id, f_tests(model)), means = means,
       within_class = within_class, interaction = interaction, checks = checks)
}

cat("\nFitting the models...\n")
runs <- list()
for (type in c("Main", "Sensitivity")) {
  for (region in regions) runs[[paste(type, region)]] <- analyse_region(region, type)
}
collect <- function(part) bind_rows(lapply(runs, `[[`, part))
overall      <- collect("overall")
means        <- collect("means")
within_class <- collect("within_class")
interaction  <- collect("interaction")
checks       <- collect("checks")

# Interaction test without one case at a time
leave_one_out <- bind_rows(lapply(regions, function(region) {
  d <- droplevels(filter(neurons, Region == region))
  bind_rows(lapply(levels(d$CaseID), function(case) {
    f <- f_tests(suppressMessages(fit_model(filter(d, CaseID != case))))
    f <- f[f$Effect == "Group:Class", ]
    data.frame(Region = region, Case_left_out = case, F_value = f$F_value,
               DF1 = f$DF1, DF2 = f$DF2, P_interaction = f$P)
  }))
}))

cat("\n===== OVERALL TESTS =====\n")
print(overall, digits = 4, row.names = FALSE)
cat("\n===== GEOMETRIC MEANS (um2) =====\n")
print(means, digits = 4, row.names = FALSE)
cat("\n===== ALS vs CONTROL WITHIN EACH CLASS (Holm) =====\n")
print(within_class, digits = 4, row.names = FALSE)
cat("\n===== GROUP x CLASS INTERACTION CONTRASTS (Holm) =====\n")
print(interaction, digits = 3, row.names = FALSE)
cat("\n===== INTERACTION WITHOUT ONE CASE AT A TIME =====\n")
print(leave_one_out, digits = 3, row.names = FALSE)


# ------------------------------------------------------------------
# 5. FIGURE (main model)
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

colours <- c("Control Double positive"    = "#1B7837", "ALS Double positive"    = "#A6DBA0",
             "Control Double negative"    = "#2166AC", "ALS Double negative"    = "#92C5DE",
             "Control NeuN-only positive" = "#762A83", "ALS NeuN-only positive" = "#C2A5CF")
x_position <- function(group, class) {
  match(class, class_names) + ifelse(group == "Control", -0.2, 0.2)
}
bars <- means %>% filter(Model == "Main") %>%
  mutate(Region = factor(Region, levels = regions), X = x_position(Group, Class),
         Type = factor(paste(Group, Class), levels = names(colours)))
dots <- case_means %>% mutate(X = x_position(Group, Class))

# One bracket per class, just above the highest element of that class
tops <- bind_rows(select(bars, Region, Class, Y = CI_high),
                  select(dots, Region, Class, Y = Geometric_mean_um2))
y_max <- max(tops$Y)
tick  <- 0.015 * y_max
brackets <- tops %>% group_by(Region, Class) %>%
  summarise(Y = max(Y) + 0.05 * y_max, .groups = "drop") %>%
  left_join(within_class %>% filter(Model == "Main") %>%
              mutate(Region = factor(Region, levels = regions)) %>%
              select(Region, Class, P_Holm), by = c("Region", "Class")) %>%
  mutate(X = match(Class, class_names), Label = format_p(P_Holm))

figure <- ggplot(bars, aes(X, Geometric_mean_um2)) +
  geom_col(aes(fill = Type), width = 0.38, colour = "black", linewidth = 0.25) +
  geom_errorbar(aes(ymin = CI_low, ymax = CI_high), width = 0.12, linewidth = 0.35) +
  geom_point(data = dots, shape = 21, size = 1.5, fill = "white",
             colour = "black", stroke = 0.35,
             position = position_jitter(width = 0.07, height = 0, seed = 1)) +
  geom_segment(data = brackets, aes(x = X - 0.2, xend = X + 0.2, y = Y, yend = Y),
               linewidth = 0.3) +
  geom_segment(data = brackets, aes(x = X - 0.2, xend = X - 0.2, y = Y, yend = Y - tick),
               linewidth = 0.3) +
  geom_segment(data = brackets, aes(x = X + 0.2, xend = X + 0.2, y = Y, yend = Y - tick),
               linewidth = 0.3) +
  geom_text(data = brackets, aes(X, Y + tick, label = Label), family = font,
            size = 2.6, vjust = 0) +
  facet_wrap(~ Region, nrow = 1) +
  scale_fill_manual(values = colours, breaks = names(colours), name = NULL) +
  scale_x_continuous(breaks = 1:3, expand = expansion(add = 0.35),
                     labels = c("Double\npositive", "Double\nnegative", "NeuN-only\npositive")) +
  scale_y_continuous(limits = c(0, max(brackets$Y) + 0.12 * y_max),
                     expand = expansion(mult = c(0, 0.02))) +
  guides(fill = guide_legend(ncol = 3, byrow = FALSE)) +
  labs(x = NULL, y = "Soma area (\u00b5m\u00b2)") +
  theme_classic(base_size = 10, base_family = font) +
  theme(strip.background = element_blank(),
        strip.text = element_text(face = "bold", size = 12),
        axis.text  = element_text(colour = "black", size = 8),
        legend.position = "bottom", legend.text = element_text(size = 8),
        legend.key.size = unit(4, "mm"), panel.spacing = unit(9, "mm"))


# ------------------------------------------------------------------
# 6. SAVE
# ------------------------------------------------------------------
out_dir <- file.path(dirname(normalizePath(input_file)),
                     paste0("Soma_Control_vs_ALS_", Sys.Date()))
dir.create(out_dir, showWarnings = FALSE)
if (!dir.exists(out_dir)) stop("Could not create the output folder: ", out_dir)
out <- function(x) file.path(out_dir, x)

fig_width  <- 180   # mm
fig_height <- 110   # mm
ggsave(out("Soma_Control_vs_ALS_Figure.pdf"), figure, width = fig_width,
       height = fig_height, units = "mm", device = grDevices::cairo_pdf)
ggsave(out("Soma_Control_vs_ALS_Figure.png"), figure, width = fig_width,
       height = fig_height, units = "mm", dpi = 300, device = ragg::agg_png)
ggsave(out("Soma_Control_vs_ALS_Figure.tiff"), figure, width = fig_width,
       height = fig_height, units = "mm", dpi = 600, device = ragg::agg_tiff,
       compression = "lzw")

# Model checks: left = residuals should scatter evenly around 0,
#               right = points should lie close to the line
ragg::agg_png(out("Model_checks.png"), width = 180, height = 170, units = "mm", res = 200)
par(mfrow = c(2, 2), mar = c(4, 4, 2.5, 1))
for (region in regions) {
  m <- runs[[paste("Main", region)]]$model
  plot(fitted(m), residuals(m), xlab = "Fitted log(area)", ylab = "Residual",
       main = paste(region, "- residuals"))
  abline(h = 0, lty = 2)
  qqnorm(residuals(m), main = paste(region, "- normal Q-Q plot"))
  qqline(residuals(m))
}
invisible(dev.off())

writexl::write_xlsx(list(
  Sample_size = sample_size, Case_means = case_means, Overall_tests = overall,
  Geometric_means = means, ALS_vs_Control_Holm = within_class,
  Interaction_contrasts = interaction, Leave_one_case_out = leave_one_out,
  Model_checks = checks, Excluded_neurons = excluded),
  out("Soma_Control_vs_ALS_Results.xlsx"))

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
  show_figure(figure)                                     # Plots tab
  utils::browseURL(out("Soma_Control_vs_ALS_Figure.png")) # full size
}
cat("\nDONE. Results saved in:\n", out_dir, "\n")
