# ==================================================================
# 03 - SOMA AREA OF THREE NEURON CLASSES IN CONTROLS (Figure 7A)
# ==================================================================
# What does this script do?
#   It compares the soma area of three neuron classes in control cases,
#   separately in the lumbar spinal cord and the medulla:
#     Double positive     ("Double+" in the Excel file)
#     Double negative     ("Double-" in the Excel file)
#     NeuN-only positive  ("Only NeuN+" in the Excel file)
#
#   Main model (per region): log(soma area) ~ Class + (1 | Case)
#     Linear mixed model. The case is a random effect, because neurons
#     from the same case are not independent. The area is log-transformed
#     because it is right-skewed.
#   P values: Satterthwaite degrees of freedom, Holm correction across
#     the 3 comparisons of each region.
#   Sensitivity model: the same model + (1 | Case:Class). It allows the
#     difference between classes to vary from case to case.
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
#   4. Wait until the console shows "DONE"
#
# Output: a folder called "Control_Soma_Class_DATE", created next to the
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
# 3. PREPARE THE DATA (control neurons only)
# ------------------------------------------------------------------
class_names <- c("Double+"    = "Double positive",
                 "Double-"    = "Double negative",
                 "Only NeuN+" = "NeuN-only positive")

control_all <- raw %>%
  transmute(Group = trimws(Group), Case = trimws(Case),
            Region = factor(trimws(Region), levels = c("Lumb", "Med"),
                            labels = c("Lumbar", "Medulla")),
            Class_raw = trimws(Class),
            Class = factor(unname(class_names[Class_raw]), levels = class_names),
            Area  = as.numeric(`Area (um^2)`)) %>%
  filter(Group %in% c("Control", "Ctrl"), !is.na(Region))

# Neurons without one of the three classes ("null") are not analysed
excluded <- filter(control_all, is.na(Class))
control  <- control_all %>% filter(!is.na(Class)) %>%
  mutate(LogArea = log(Area), CaseID = factor(paste(Region, Case, sep = "_")))

if (any(!is.finite(control$LogArea))) {
  stop("Missing, zero or negative soma areas. Check the Excel file.")
}
if (any(control$CaseID == "Lumbar_102")) {
  stop("Lumbar Control Case 102 must not be in the soma analysis. ",
       "Select Soma_Analyze_Final.xlsx.")
}

sample_size <- control %>% group_by(Region, Class) %>%
  summarise(Cases = n_distinct(CaseID), Neurons = n(),
            Median_area_um2 = median(Area), .groups = "drop")
cat("\n===== SAMPLE SIZE =====\n")
print(as.data.frame(sample_size), digits = 4, row.names = FALSE)
cat("Neurons without class (excluded):", nrow(excluded), "\n")

# Check: expected neurons per class
#   Lumbar 116 / 76 / 147 (5 cases), Medulla 84 / 24 / 32 (3 cases)
if (!identical(as.integer(sample_size$Neurons), c(116L, 76L, 147L, 84L, 24L, 32L))) {
  warning("Neuron numbers differ from the expected ones. ",
          "Make sure that you selected Soma_Analyze_Final.xlsx.", immediate. = TRUE)
}

# Geometric mean of each case and class (circles in the figure)
case_means <- control %>% group_by(Region, Case, Class) %>%
  summarise(Neurons = n(), Geometric_mean_um2 = exp(mean(LogArea)), .groups = "drop")


# ------------------------------------------------------------------
# 4. STATISTICAL MODELS
# ------------------------------------------------------------------
comparisons <- list("Double positive vs Double negative"    = c(1, -1, 0),
                    "Double positive vs NeuN-only positive" = c(1, 0, -1),
                    "Double negative vs NeuN-only positive" = c(0, 1, -1))

analyse_region <- function(region, type) {
  d <- filter(control, Region == region)
  formula <- if (type == "Main") {
    LogArea ~ Class + (1 | CaseID)
  } else {
    LogArea ~ Class + (1 | CaseID) + (1 | CaseID:Class)
  }
  model <- lmer(formula, data = d, REML = TRUE)

  # overall difference between the three classes (F test)
  f <- as.data.frame(anova(model, ddf = "Satterthwaite"))
  overall <- data.frame(Region = region, Model = type, F_value = f$`F value`,
                        DF1 = f$NumDF, DF2 = f$DenDF, P = f$`Pr(>F)`)

  # geometric means with 95% confidence intervals, back on the um2 scale
  emm <- emmeans(model, ~ Class)
  e <- as.data.frame(summary(emm, infer = c(TRUE, FALSE)))
  means <- data.frame(Region = region, Model = type, Class = e$Class,
                      Geometric_mean_um2 = exp(e$emmean),
                      CI_low = exp(e$lower.CL), CI_high = exp(e$upper.CL))

  # the three comparisons; ratio = first class / second class
  p <- as.data.frame(summary(contrast(emm, comparisons, adjust = "none"),
                             infer = c(TRUE, TRUE)))
  pairs <- data.frame(Region = region, Model = type, Comparison = p$contrast,
                      Ratio = exp(p$estimate), CI_low = exp(p$lower.CL),
                      CI_high = exp(p$upper.CL), DF = p$df,
                      P_unadjusted = p$p.value,
                      P_Holm = p.adjust(p$p.value, method = "holm"))

  checks <- data.frame(Region = region, Model = type, Neurons = nrow(d),
                       Cases = n_distinct(d$CaseID),
                       Singular_fit = isSingular(model),
                       Residual_SD = sigma(model), AIC = AIC(model))
  list(model = model, overall = overall, means = means, pairs = pairs, checks = checks)
}

runs <- list()
for (type in c("Main", "Sensitivity")) {
  for (region in levels(control$Region)) {
    runs[[paste(type, region)]] <- analyse_region(region, type)
  }
}
collect <- function(part) bind_rows(lapply(runs, `[[`, part))
overall <- collect("overall")
means   <- collect("means") %>%
  mutate(Region = factor(Region, levels = levels(control$Region)),
         Class  = factor(Class, levels = class_names))
pairs   <- collect("pairs")
checks  <- collect("checks")

cat("\n===== OVERALL CLASS EFFECT =====\n")
print(overall, digits = 4, row.names = FALSE)
cat("\n===== GEOMETRIC MEANS (um2) =====\n")
print(means, digits = 4, row.names = FALSE)
cat("\n===== COMPARISONS BETWEEN CLASSES (Holm) =====\n")
print(pairs, digits = 3, row.names = FALSE)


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
class_colours <- setNames(c("#1B7837", "#2166AC", "#762A83"), class_names)

bars <- means %>% filter(Model == "Main") %>% mutate(X = as.numeric(Class))
dots <- case_means %>% mutate(X = as.numeric(Class))

# Brackets with p values, stacked above the highest bar of each region
tops <- bind_rows(select(bars, Region, Y = CI_high),
                  select(dots, Region, Y = Geometric_mean_um2))
y_max <- max(tops$Y)
tops  <- tops %>% group_by(Region) %>% summarise(Top = max(Y), .groups = "drop")
bracket_position <- data.frame(Comparison = names(comparisons),
                               X1 = c(1, 1, 2), X2 = c(2, 3, 3), Level = c(0, 2, 1))
brackets <- pairs %>% filter(Model == "Main") %>%
  mutate(Region = factor(Region, levels = levels(control$Region))) %>%
  left_join(bracket_position, by = "Comparison") %>%
  left_join(tops, by = "Region") %>%
  mutate(Y = Top + y_max * (0.06 + 0.11 * Level), Label = format_p(P_Holm))
tick <- 0.02 * y_max

figure <- ggplot(bars, aes(X, Geometric_mean_um2)) +
  geom_col(aes(fill = Class), width = 0.6, colour = "black", linewidth = 0.25) +
  geom_errorbar(aes(ymin = CI_low, ymax = CI_high), width = 0.15, linewidth = 0.4) +
  geom_point(data = dots, shape = 21, size = 1.7, fill = "white",
             colour = "black", stroke = 0.4,
             position = position_jitter(width = 0.12, height = 0, seed = 1)) +
  geom_segment(data = brackets, aes(x = X1, xend = X2, y = Y, yend = Y), linewidth = 0.3) +
  geom_segment(data = brackets, aes(x = X1, xend = X1, y = Y, yend = Y - tick), linewidth = 0.3) +
  geom_segment(data = brackets, aes(x = X2, xend = X2, y = Y, yend = Y - tick), linewidth = 0.3) +
  geom_text(data = brackets, aes(x = (X1 + X2) / 2, y = Y + tick, label = Label),
            family = font, size = 2.6, vjust = 0) +
  facet_wrap(~ Region, nrow = 1) +
  scale_fill_manual(values = class_colours, guide = "none") +
  scale_x_continuous(breaks = 1:3, expand = expansion(add = 0.5),
                     labels = c("Double\npositive", "Double\nnegative", "NeuN-only\npositive")) +
  scale_y_continuous(limits = c(0, max(brackets$Y) + 0.14 * y_max),
                     expand = expansion(mult = c(0, 0.02))) +
  labs(x = NULL, y = "Soma area (\u00b5m\u00b2)") +
  theme_classic(base_size = 10, base_family = font) +
  theme(strip.background = element_blank(),
        strip.text = element_text(face = "bold", size = 12),
        axis.text  = element_text(colour = "black", size = 8),
        panel.spacing = unit(9, "mm"))


# ------------------------------------------------------------------
# 6. SAVE
# ------------------------------------------------------------------
out_dir <- file.path(dirname(normalizePath(input_file)),
                     paste0("Control_Soma_Class_", Sys.Date()))
dir.create(out_dir, showWarnings = FALSE)
if (!dir.exists(out_dir)) stop("Could not create the output folder: ", out_dir)
out <- function(x) file.path(out_dir, x)

ggsave(out("Control_Soma_Class_Figure.pdf"), figure, width = 180, height = 100,
       units = "mm", device = grDevices::cairo_pdf)
ggsave(out("Control_Soma_Class_Figure.png"), figure, width = 180, height = 100,
       units = "mm", dpi = 300, device = ragg::agg_png)
ggsave(out("Control_Soma_Class_Figure.tiff"), figure, width = 180, height = 100,
       units = "mm", dpi = 600, device = ragg::agg_tiff, compression = "lzw")

# Model checks: left = residuals should scatter evenly around 0,
#               right = points should lie close to the line
ragg::agg_png(out("Model_checks.png"), width = 180, height = 170, units = "mm", res = 200)
par(mfrow = c(2, 2), mar = c(4, 4, 2.5, 1))
for (region in levels(control$Region)) {
  m <- runs[[paste("Main", region)]]$model
  plot(fitted(m), residuals(m), xlab = "Fitted log(area)", ylab = "Residual",
       main = paste(region, "- residuals"))
  abline(h = 0, lty = 2)
  qqnorm(residuals(m), main = paste(region, "- normal Q-Q plot"))
  qqline(residuals(m))
}
invisible(dev.off())

writexl::write_xlsx(list(Sample_size = sample_size, Case_means = case_means,
                         Overall_effect = overall, Geometric_means = means,
                         Comparisons_Holm = pairs, Model_checks = checks,
                         Excluded_neurons = excluded),
                    out("Control_Soma_Class_Results.xlsx"))

# R and package versions (for the Methods section of the paper)
writeLines(capture.output(sessionInfo()), out("R_and_package_versions.txt"))

if (interactive()) print(figure)   # show the figure in RStudio
cat("\nDONE. Results saved in:\n", out_dir, "\n")
