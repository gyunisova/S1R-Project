# ==================================================================
# 04 - S1R AND VAChT PUNCTA, CONTROL vs ALS (Figure 5)
# ==================================================================
# What does this script do?
#   It compares control and ALS motor neurons, separately in the lumbar
#   spinal cord and the medulla:
#     Panel A: percentage of S1R and VAChT puncta that are paired
#     Panel B: number of apposed pairs, unpaired S1R puncta and unpaired
#              VAChT puncta per neuron
#
#   Valid punctum : normalized intensity >= 1.2
#   Paired        : S1R and VAChT puncta are both valid AND their
#                   centres of mass are <= 1.0 um apart
#   Unpaired      : valid punctum that is not paired
#   Each punctum is counted once per neuron.
#
#   Statistics (generalized linear mixed models, GLMM)
#     Panel A: binomial GLMM, paired/unpaired ~ Group + (1 | Case) + (1 | Neuron)
#              OR = odds ratio, ALS / Control; Holm correction across
#              S1R and VAChT within each region
#     Panel B: count GLMM, puncta ~ Group + (1 | Case)
#              ratio = ALS / Control; Holm correction across the three
#              outcomes within each region
#              Poisson, negative binomial (NB2) and Conway-Maxwell-Poisson
#              models are fitted. Models that fail the simulation checks
#              (dispersion, number of zeros) are dropped and the one with
#              the lowest AIC is used.
#   Additional analyses (Excel file only): total puncta, pairs adjusted
#     for soma area, and Welch t-tests on the case means.
#
#   Bar     = mean estimated by the model
#   Whisker = 95% confidence interval
#   Circle  = one case
#
# Input : Puncta_Coloc_Analyze_Final.xlsx (Sheet1)
#
# How to run it (RStudio, Windows)
#   1. Open this file in RStudio (File > Open File)
#   2. Press Ctrl + A, then Ctrl + Enter to run the whole script
#   3. Select Puncta_Coloc_Analyze_Final.xlsx in the window that opens
#      (if you do not see it, it may be BEHIND RStudio: press Alt + Tab)
#   4. Wait until the console shows "DONE". The finished figure then opens
#      at full size. Use the saved files for the paper, not the Plots tab.
#
# Output: a folder called "Puncta_Control_vs_ALS_DATE", created next to
#   the Excel file, with the figure (PDF, PNG, TIFF), the result tables
#   (Excel) and the R and package versions.
# ==================================================================


# ------------------------------------------------------------------
# 1. SETTINGS  (change values only here, if needed)
# ------------------------------------------------------------------
intensity_threshold <- 1.2       # a punctum is valid if intensity >= 1.2
distance_threshold  <- 1.0       # paired if distance <= 1.0 um
n_sim               <- 1000      # simulations for the model checks
seed                <- 20261114  # same number = same result in every run


# ------------------------------------------------------------------
# 2. PACKAGES  (missing ones are installed automatically)
# ------------------------------------------------------------------
# readxl      : reads Excel files        writexl   : writes Excel files
# dplyr       : data handling            ggplot2   : plots
# lme4        : binomial mixed models    glmmTMB   : count mixed models
# emmeans     : model means              patchwork : combines the panels
# systemfonts : finds installed fonts    ragg      : saves PNG and TIFF
packages <- c("readxl", "writexl", "dplyr", "ggplot2", "lme4", "glmmTMB",
              "emmeans", "patchwork", "ragg", "systemfonts")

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
  library(lme4)
  library(glmmTMB)
  library(emmeans)
  library(patchwork)
})
options(contrasts = c("contr.treatment", "contr.poly"))   # Control = reference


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
needed <- c("Case", "Group", "Region", "Cell ID", "Cell Area (um^2)",
            "Obj1_Index", "Obj2_Index", "CoM Distance",
            "S1R Puncta Mean Norm", "VAChT Puncta Mean Norm")
absent <- setdiff(needed, names(raw))
if (length(absent) > 0) {
  stop("Columns not found in the Excel file: ", paste(absent, collapse = ", "),
       "\nMake sure that you selected the correct file.")
}


# ------------------------------------------------------------------
# 4. PREPARE THE DATA
#    Obj1 = S1R, Obj2 = VAChT. Each row is one candidate S1R-VAChT pair.
# ------------------------------------------------------------------
regions <- c("Lumbar spinal cord", "Medulla")

dat <- raw %>%
  transmute(
    Region    = factor(trimws(Region), levels = c("Lumb", "Med"), labels = regions),
    Group     = factor(ifelse(trimws(Group) %in% c("Ctrl", "Control"),
                              "Control", trimws(Group)), levels = c("Control", "ALS")),
    Case      = trimws(as.character(Case)),
    Cell      = trimws(as.character(`Cell ID`)),
    Soma_area = `Cell Area (um^2)`,
    S1R_ID    = Obj1_Index,
    VAChT_ID  = Obj2_Index,
    S1R_int   = `S1R Puncta Mean Norm`,
    VAChT_int = `VAChT Puncta Mean Norm`,
    Distance  = `CoM Distance`) %>%
  filter(!is.na(Region), !is.na(Group)) %>%
  mutate(CaseID   = paste(Region, Group, Case, sep = "_"),
         NeuronID = paste(CaseID, Cell, sep = "_"))

if (anyNA(dat[, c("S1R_int", "VAChT_int", "Distance")])) {
  stop("Empty cells in an intensity or distance column. Check the Excel file.")
}

# Check: medulla Case 26 cells that were copied by mistake must be absent
copied_cells <- paste("Medulla_Control_26", c(8, 9, 12, 13, 24:28), sep = "_")
if (any(dat$NeuronID %in% copied_cells)) {
  stop("This Excel file still contains the Case 26 cells copied by mistake. ",
       "Select Puncta_Coloc_Analyze_Final.xlsx.")
}

# Count each punctum once per neuron
neurons <- dat %>%
  mutate(S1R_valid   = S1R_int   >= intensity_threshold,
         VAChT_valid = VAChT_int >= intensity_threshold,
         Paired      = S1R_valid & VAChT_valid & Distance <= distance_threshold) %>%
  group_by(Region, Group, CaseID, NeuronID) %>%
  summarise(Soma_area    = first(Soma_area),
            S1R_total    = n_distinct(S1R_ID[S1R_valid]),
            VAChT_total  = n_distinct(VAChT_ID[VAChT_valid]),
            S1R_paired   = n_distinct(S1R_ID[Paired]),
            VAChT_paired = n_distinct(VAChT_ID[Paired]), .groups = "drop") %>%
  mutate(S1R_unpaired   = S1R_total - S1R_paired,
         VAChT_unpaired = VAChT_total - VAChT_paired,
         CaseID = factor(CaseID), NeuronID = factor(NeuronID)) %>%
  as.data.frame()

# One-to-one pairs: paired S1R must equal paired VAChT in every neuron
if (any(neurons$S1R_paired != neurons$VAChT_paired)) {
  stop("Paired S1R and paired VAChT differ in some neurons. Check the Excel file.")
}
neurons$Pairs <- neurons$S1R_paired

sample_size <- neurons %>% group_by(Region, Group) %>%
  summarise(Cases = n_distinct(CaseID), Neurons = n(), .groups = "drop")
cat("\n===== SAMPLE SIZE =====\n")
print(as.data.frame(sample_size), row.names = FALSE)

# Check: expected neurons, Lumbar 147 Control / 79 ALS, Medulla 91 / 64
if (!identical(as.integer(sample_size$Neurons), c(147L, 79L, 91L, 64L))) {
  warning("Neuron numbers differ from the expected ones (147 / 79 / 91 / 64). ",
          "Make sure that you selected the correct Excel file.", immediate. = TRUE)
}


# ------------------------------------------------------------------
# 5. PANEL A: PERCENTAGE OF PAIRED PUNCTA (binomial GLMM)
# ------------------------------------------------------------------
# The message "boundary (singular) fit" may appear here. It is not an error:
# the remaining variation between neurons is estimated as zero.
cat("\nFitting the models of panel A...\n")
markers <- c("S1R", "VAChT")

# one row per neuron and marker; neurons without valid puncta of that
# marker have no percentage and are left out
pairing <- bind_rows(lapply(markers, function(m) {
  data.frame(neurons[, c("Region", "Group", "CaseID", "NeuronID")], Marker = m,
             Paired   = neurons[[paste0(m, "_paired")]],
             Unpaired = neurons[[paste0(m, "_unpaired")]])
})) %>% filter(Paired + Unpaired > 0)

pairing_tests <- list()
pairing_means <- list()
for (r in regions) for (m in markers) {
  d <- droplevels(filter(pairing, Region == r, Marker == m))
  model <- glmer(cbind(Paired, Unpaired) ~ Group + (1 | CaseID) + (1 | NeuronID),
                 family = binomial, data = d,
                 control = glmerControl(optimizer = "bobyqa",
                                        optCtrl = list(maxfun = 1e5)))
  b <- coef(summary(model))["GroupALS", ]
  pairing_tests[[paste(r, m)]] <- data.frame(
    Region = r, Marker = m, Neurons = nrow(d),
    Odds_ratio = exp(b[["Estimate"]]),
    CI_low  = exp(b[["Estimate"]] - 1.96 * b[["Std. Error"]]),
    CI_high = exp(b[["Estimate"]] + 1.96 * b[["Std. Error"]]),
    P_unadjusted = b[["Pr(>|z|)"]])
  e <- as.data.frame(summary(emmeans(model, ~ Group, type = "response")))
  pairing_means[[paste(r, m)]] <- data.frame(
    Region = r, Marker = m, Group = e$Group, Paired_pct = 100 * e$prob,
    CI_low = 100 * e$asymp.LCL, CI_high = 100 * e$asymp.UCL)
}
pairing_tests <- bind_rows(pairing_tests) %>% group_by(Region) %>%
  mutate(P_Holm = p.adjust(P_unadjusted, "holm")) %>% ungroup() %>% as.data.frame()
pairing_means <- bind_rows(pairing_means)


# ------------------------------------------------------------------
# 6. PANEL B: PUNCTA PER NEURON (count GLMM)
# ------------------------------------------------------------------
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

families <- list(Poisson = poisson(), NB2 = nbinom2(), COMPoisson = compois())

# Fit all families, keep those that pass the checks, use the lowest AIC
# (if none passes, all are kept; see sheet B_model_checks in the Excel file)
fit_counts <- function(formula, d) {
  models <- list()
  tab    <- list()
  for (f in names(families)) {
    m <- tryCatch(suppressWarnings(
      glmmTMB(formula, family = families[[f]], data = d)), error = function(e) NULL)
    if (is.null(m) || !isTRUE(m$fit$convergence == 0) || !isTRUE(m$sdr$pdHess)) next
    chk <- simulation_checks(m, d$y)
    models[[f]] <- m
    tab[[f]] <- data.frame(Family = f, AIC = AIC(m), Dispersion_p = chk[["dispersion"]],
                           Zeros_p = chk[["zeros"]])
  }
  if (length(models) == 0) stop("No count model converged.")
  tab <- bind_rows(tab)
  passed <- tab$Dispersion_p >= 0.05 & tab$Zeros_p >= 0.05
  if (!any(passed)) passed[] <- TRUE
  best <- tab$Family[passed][which.min(tab$AIC[passed])]
  tab$Used <- tab$Family == best
  list(model = models[[best]], family = best, checks = tab)
}

# ALS / Control ratio with 95% CI and p value
als_ratio <- function(model) {
  b <- summary(model)$coefficients$cond["GroupALS", ]
  data.frame(Ratio   = exp(b[["Estimate"]]),
             CI_low  = exp(b[["Estimate"]] - 1.96 * b[["Std. Error"]]),
             CI_high = exp(b[["Estimate"]] + 1.96 * b[["Std. Error"]]),
             P_unadjusted = b[["Pr(>|z|)"]])
}

outcomes <- c(Pairs = "Apposed pairs", S1R_unpaired = "Unpaired S1R",
              VAChT_unpaired = "Unpaired VAChT",
              S1R_total = "Total S1R", VAChT_total = "Total VAChT")
main_outcomes <- unname(outcomes[1:3])   # shown in the figure

cat("Fitting the models of panel B (this can take a minute)...\n")
set.seed(seed)
count_tests  <- list()
count_means  <- list()
count_checks <- list()
for (r in regions) for (o in names(outcomes)) {
  d <- droplevels(filter(neurons, Region == r))
  d$y <- d[[o]]
  fit <- fit_counts(y ~ Group + (1 | CaseID), d)
  key <- paste(r, o)
  count_tests[[key]] <- cbind(
    data.frame(Region = r, Outcome = outcomes[[o]], Family = fit$family,
               Control_raw_mean = mean(d$y[d$Group == "Control"]),
               ALS_raw_mean     = mean(d$y[d$Group == "ALS"])),
    als_ratio(fit$model))
  e <- as.data.frame(summary(emmeans(fit$model, ~ Group, type = "response")))
  # columns: Group, mean, SE, df, lower limit, upper limit
  count_means[[key]] <- data.frame(Region = r, Outcome = outcomes[[o]], Group = e$Group,
                                   Mean = e[[2]], CI_low = e[[5]], CI_high = e[[6]])
  count_checks[[key]] <- cbind(Region = r, Outcome = outcomes[[o]], fit$checks)
}
# Holm correction: three main outcomes together, the two totals separately
count_tests <- bind_rows(count_tests) %>%
  group_by(Region, Main = Outcome %in% main_outcomes) %>%
  mutate(P_Holm = p.adjust(P_unadjusted, "holm")) %>%
  ungroup() %>% select(-Main) %>% as.data.frame()
count_means  <- bind_rows(count_means)
count_checks <- bind_rows(count_checks)


# ------------------------------------------------------------------
# 7. ADDITIONAL ANALYSES
# ------------------------------------------------------------------
# 7a. Are fewer pairs explained by a different soma size?
area_adjusted <- bind_rows(lapply(regions, function(r) {
  d <- droplevels(filter(neurons, Region == r))
  d$y <- d$Pairs
  d$LogArea <- as.numeric(scale(log(d$Soma_area)))
  fit <- fit_counts(y ~ Group + LogArea + (1 | CaseID), d)
  cbind(Region = r, Outcome = "Apposed pairs, adjusted for soma area",
        Family = fit$family, als_ratio(fit$model))
}))

# 7b. Case level: one value per case, Welch t-test (3 vs 4 cases)
case_pairing <- pairing %>% group_by(Region, Marker, Group, CaseID) %>%
  summarise(Value = 100 * sum(Paired) / sum(Paired + Unpaired), .groups = "drop") %>%
  mutate(Outcome = paste(Marker, "paired (%)"))
case_counts <- bind_rows(lapply(names(outcomes), function(o) {
  neurons %>% group_by(Region, Group, CaseID) %>%
    summarise(Value = mean(.data[[o]]), .groups = "drop") %>%
    mutate(Outcome = outcomes[[o]])
}))
case_values <- bind_rows(select(case_pairing, Region, Outcome, Group, CaseID, Value),
                         select(case_counts,  Region, Outcome, Group, CaseID, Value))
case_tests <- case_values %>% group_by(Region, Outcome) %>%
  summarise(Control_mean = mean(Value[Group == "Control"]),
            ALS_mean     = mean(Value[Group == "ALS"]),
            P_Welch      = t.test(Value[Group == "Control"], Value[Group == "ALS"])$p.value,
            .groups = "drop") %>% as.data.frame()

cat("\n===== PANEL A: PAIRED PUNCTA, ALS vs CONTROL =====\n")
print(pairing_tests, digits = 3, row.names = FALSE)
cat("\n===== PANEL B: PUNCTA PER NEURON, ALS vs CONTROL =====\n")
print(count_tests, digits = 3, row.names = FALSE)
cat("\n===== PAIRS ADJUSTED FOR SOMA AREA =====\n")
print(area_adjusted, digits = 3, row.names = FALSE)
cat("\n===== CASE LEVEL (Welch t-test) =====\n")
print(case_tests, digits = 3, row.names = FALSE)


# ------------------------------------------------------------------
# 8. FIGURE
# ------------------------------------------------------------------
# Font: Arial on Windows; otherwise Liberation Sans
font <- if ("Arial" %in% systemfonts::system_fonts()$family) "Arial" else "Liberation Sans"
if (.Platform$OS.type == "windows") {
  grDevices::windowsFonts(Arial = grDevices::windowsFont("Arial"))
}
format_p <- function(p) {
  ifelse(p < 0.0001, "p < 0.0001", ifelse(p < 0.001, "p < 0.001", sprintf("p = %.3f", p)))
}
as_region <- function(x) factor(as.character(x), levels = regions)

my_theme <- theme_classic(base_size = 10, base_family = font) +
  theme(strip.background = element_blank(),
        strip.text  = element_text(face = "bold", size = 11),
        axis.text   = element_text(colour = "black", size = 8),
        plot.tag    = element_text(face = "bold", size = 13),
        legend.position = "bottom", legend.text = element_text(size = 8),
        legend.key.size = unit(4, "mm"), panel.spacing = unit(5, "mm"))

# ---- Panel A ----
colours_A <- c("S1R paired"   = "#1B7837", "S1R unpaired"   = "#A6DBA0",
               "VAChT paired" = "#B2182B", "VAChT unpaired" = "#F4A582")
x_A <- c("S1R Control" = 1, "S1R ALS" = 1.8, "VAChT Control" = 3, "VAChT ALS" = 3.8)

means_A <- pairing_means %>%
  mutate(Region = as_region(Region), X = x_A[paste(Marker, Group)])
bars_A <- bind_rows(
  means_A %>% transmute(Region, X, Percent = Paired_pct, Type = paste(Marker, "paired")),
  means_A %>% transmute(Region, X, Percent = 100 - Paired_pct,
                        Type = paste(Marker, "unpaired"))) %>%
  mutate(Type  = factor(Type, levels = names(colours_A)),
         Stack = factor(grepl("unpaired", Type), levels = c(TRUE, FALSE)))
dots_A <- case_pairing %>% mutate(X = x_A[paste(Marker, Group)])
text_A <- pairing_tests %>%
  mutate(Region = as_region(Region), X1 = ifelse(Marker == "S1R", 1, 3),
         Label = paste0("OR ", sprintf("%.2f", Odds_ratio), "\n", format_p(P_Holm)))

panel_A <- ggplot(bars_A, aes(X, Percent)) +
  geom_col(aes(fill = Type, group = Stack), width = 0.7, colour = "black", linewidth = 0.25) +
  geom_errorbar(data = means_A, inherit.aes = FALSE,
                aes(x = X, ymin = CI_low, ymax = CI_high), width = 0.15, linewidth = 0.4) +
  geom_point(data = dots_A, aes(X, Value), shape = 21, fill = "white", size = 1.6,
             stroke = 0.4, position = position_jitter(width = 0.08, height = 0, seed = 1)) +
  geom_text(data = means_A, aes(X, 4, label = sprintf("%.0f%%", Paired_pct)),
            colour = "white", fontface = "bold", family = font, size = 2.7, vjust = 0) +
  geom_segment(data = text_A, aes(x = X1, xend = X1 + 0.8, y = 103, yend = 103),
               linewidth = 0.3) +
  geom_text(data = text_A, aes(X1 + 0.4, 104.5, label = Label), family = font,
            size = 2.6, vjust = 0, lineheight = 0.9) +
  facet_wrap(~ Region) +
  scale_fill_manual(values = colours_A, name = NULL) +
  # second x axis on top: names of the markers
  scale_x_continuous(breaks = unname(x_A), labels = c("Control", "ALS", "Control", "ALS"),
                     sec.axis = dup_axis(breaks = c(1.4, 3.4), labels = c("S1R", "VAChT"),
                                         name = NULL)) +
  scale_y_continuous(breaks = seq(0, 100, 20), expand = c(0, 0)) +
  coord_cartesian(ylim = c(0, 117), clip = "off") +
  labs(x = NULL, y = "Puncta (%)", tag = "A") + my_theme +
  theme(axis.line.x.top = element_blank(), axis.ticks.x.top = element_blank(),
        axis.text.x.top = element_text(face = "bold", size = 9))

# ---- Panel B ----
colours_B <- c("Apposed pairs Control"  = "#1B7837", "Apposed pairs ALS"  = "#5AAE61",
               "Unpaired S1R Control"   = "#A6DBA0", "Unpaired S1R ALS"   = "#D9F0D3",
               "Unpaired VAChT Control" = "#F4A582", "Unpaired VAChT ALS" = "#FDDBC7")
position_B <- function(outcome, group) {
  match(outcome, main_outcomes) + ifelse(group == "Control", -0.2, 0.2)
}
bars_B <- count_means %>% filter(Outcome %in% main_outcomes) %>%
  mutate(Region = as_region(Region), X = position_B(Outcome, Group),
         Type = factor(paste(Outcome, Group), levels = names(colours_B)))
dots_B <- case_counts %>% filter(Outcome %in% main_outcomes) %>%
  mutate(X = position_B(Outcome, Group))
top_B <- max(bars_B$CI_high, dots_B$Value)
text_B <- count_tests %>% filter(Outcome %in% main_outcomes) %>%
  mutate(Region = as_region(Region), X = match(Outcome, main_outcomes),
         Label = paste0("ratio ", sprintf("%.2f", Ratio), "\n", format_p(P_Holm)))

panel_B <- ggplot(bars_B, aes(X, Mean)) +
  geom_col(aes(fill = Type), width = 0.38, colour = "black", linewidth = 0.25) +
  geom_errorbar(aes(ymin = CI_low, ymax = CI_high), width = 0.12, linewidth = 0.4) +
  geom_point(data = dots_B, aes(X, Value), shape = 21, fill = "white", size = 1.6,
             stroke = 0.4, position = position_jitter(width = 0.05, height = 0, seed = 1)) +
  geom_segment(data = text_B, aes(x = X - 0.2, xend = X + 0.2,
                                  y = 1.08 * top_B, yend = 1.08 * top_B), linewidth = 0.3) +
  geom_text(data = text_B, aes(X, 1.1 * top_B, label = Label), family = font,
            size = 2.6, vjust = 0, lineheight = 0.9) +
  facet_wrap(~ Region) +
  scale_fill_manual(values = colours_B, name = NULL) +
  scale_x_continuous(breaks = 1:3,
                     labels = c("Apposed\npairs", "Unpaired\nS1R", "Unpaired\nVAChT")) +
  scale_y_continuous(expand = c(0, 0)) +
  coord_cartesian(ylim = c(0, 1.3 * top_B), clip = "off") +
  guides(fill = guide_legend(nrow = 2)) +
  labs(x = NULL, y = "Puncta per neuron", tag = "B") + my_theme

figure <- panel_A / panel_B


# ------------------------------------------------------------------
# 9. SAVE
# ------------------------------------------------------------------
out_dir <- file.path(dirname(normalizePath(input_file)),
                     paste0("Puncta_Control_vs_ALS_", Sys.Date()))
dir.create(out_dir, showWarnings = FALSE)
if (!dir.exists(out_dir)) stop("Could not create the output folder: ", out_dir)
out <- function(x) file.path(out_dir, x)

fig_width  <- 180   # mm
fig_height <- 214   # mm
ggsave(out("Puncta_Control_vs_ALS_Figure.pdf"), figure, width = fig_width,
       height = fig_height, units = "mm", device = grDevices::cairo_pdf)
ggsave(out("Puncta_Control_vs_ALS_Figure.png"), figure, width = fig_width,
       height = fig_height, units = "mm", dpi = 300, device = ragg::agg_png)
ggsave(out("Puncta_Control_vs_ALS_Figure.tiff"), figure, width = fig_width,
       height = fig_height, units = "mm", dpi = 600, device = ragg::agg_tiff,
       compression = "lzw")

writexl::write_xlsx(list(
  Sample_size = sample_size, A_tests = pairing_tests, A_model_means = pairing_means,
  B_tests = count_tests, B_model_means = count_means, B_model_checks = count_checks,
  Area_adjusted_pairs = area_adjusted, Case_level_tests = case_tests,
  Case_values = case_values, Per_neuron = neurons),
  out("Puncta_Control_vs_ALS_Results.xlsx"))

# R and package versions (for the Methods section of the paper)
writeLines(capture.output(sessionInfo()), out("R_and_package_versions.txt"))

# Show the figure in its correct proportions. The Plots tab of RStudio would
# otherwise squeeze it to the shape of the tab and the text would overlap.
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
  utils::browseURL(out("Puncta_Control_vs_ALS_Figure.png"))  # full size
}
cat("\nDONE. Results saved in:\n", out_dir, "\n")
