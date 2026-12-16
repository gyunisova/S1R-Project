# ==================================================================
# 02 - PAIRED AND UNPAIRED PUNCTA IN CONTROL CASES (Figure 2)
# ==================================================================
# What does this script do?
#   For each control case it calculates the percentage of S1R and VAChT
#   puncta that are paired or unpaired, and draws one bar per marker.
#
#   Valid punctum : normalized intensity >= 1.2
#   Paired        : S1R and VAChT puncta are both valid AND their
#                   centres of mass are <= 1.0 um apart
#   Unpaired      : valid punctum that is not paired
#   Each punctum is counted once per neuron.
#
#   Bar     = puncta pooled across all neurons of the case
#   Whisker = 95% confidence interval of the paired percentage,
#             obtained by resampling the neurons of the case (bootstrap)
#   n       = number of neurons
#
# Input : Puncta_Coloc_Analyze_Final.xlsx (Sheet1)
#
# How to run it (RStudio, Windows)
#   1. Open this file in RStudio (File > Open File)
#   2. Press Ctrl + A, then Ctrl + Enter to run the whole script
#   3. Select the Excel file in the window that opens
#      (if you do not see it, it may be BEHIND RStudio: press Alt + Tab)
#   4. Wait until the console shows "DONE"
#
# Output: a folder called "Control_Puncta_ByCase_DATE", created next to
#   the Excel file, with the figure (PDF, PNG, TIFF), the result tables
#   (Excel) and the R and package versions.
# ==================================================================


# ------------------------------------------------------------------
# 1. SETTINGS  (change values only here, if needed)
# ------------------------------------------------------------------
intensity_threshold <- 1.2     # a punctum is valid if intensity >= 1.2
distance_threshold  <- 1.0     # paired if distance <= 1.0 um
n_boot              <- 2000    # number of bootstrap resamples
seed                <- 1       # same number = same result in every run


# ------------------------------------------------------------------
# 2. PACKAGES  (missing ones are installed automatically)
# ------------------------------------------------------------------
# readxl      : reads Excel files       writexl : writes Excel files
# dplyr       : data handling           ggplot2 : plots
# systemfonts : finds installed fonts   ragg    : saves PNG and TIFF
packages <- c("readxl", "writexl", "dplyr", "ggplot2", "ragg", "systemfonts")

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
            "CoM Distance", "S1R Puncta Mean Norm", "VAChT Puncta Mean Norm")
absent <- setdiff(needed, names(raw))
if (length(absent) > 0) {
  stop("Columns not found in the Excel file: ", paste(absent, collapse = ", "),
       "\nMake sure that you selected the correct file.")
}


# ------------------------------------------------------------------
# 4. PREPARE THE DATA (control neurons only)
#    Obj1 = S1R, Obj2 = VAChT. Each row is one candidate S1R-VAChT pair.
# ------------------------------------------------------------------
control <- raw %>%
  transmute(
    Region    = factor(trimws(Region), levels = c("Lumb", "Med"),
                       labels = c("Lumbar spinal cord", "Medulla")),
    Group     = trimws(Group),
    Case      = as.numeric(Case),
    Cell      = trimws(as.character(`Cell ID`)),
    S1R_ID    = Obj1_Index,
    VAChT_ID  = Obj2_Index,
    S1R_int   = `S1R Puncta Mean Norm`,
    VAChT_int = `VAChT Puncta Mean Norm`,
    Distance  = `CoM Distance`) %>%
  filter(Group %in% c("Ctrl", "Control"), !is.na(Region))

if (anyNA(control[, c("S1R_int", "VAChT_int", "Distance")])) {
  stop("Empty cells in an intensity or distance column. Check the Excel file.")
}

# Check: medulla Case 26 cells that were copied by mistake must be absent
copied <- control$Region == "Medulla" & control$Case == 26 &
  control$Cell %in% c(8, 9, 12, 13, 24:28)
if (any(copied)) {
  stop("This Excel file still contains the Case 26 cells copied by mistake. ",
       "Select Puncta_Coloc_Analyze_Final.xlsx.")
}


# ------------------------------------------------------------------
# 5. COUNT PUNCTA PER NEURON
# ------------------------------------------------------------------
control <- control %>%
  mutate(S1R_valid   = S1R_int   >= intensity_threshold,
         VAChT_valid = VAChT_int >= intensity_threshold,
         Paired      = S1R_valid & VAChT_valid & Distance <= distance_threshold)

# n_distinct() counts each punctum once per neuron
neurons <- bind_rows(
  control %>% group_by(Region, Case, Cell) %>%
    summarise(Marker = "S1R", Total = n_distinct(S1R_ID[S1R_valid]),
              Paired = n_distinct(S1R_ID[Paired]), .groups = "drop"),
  control %>% group_by(Region, Case, Cell) %>%
    summarise(Marker = "VAChT", Total = n_distinct(VAChT_ID[VAChT_valid]),
              Paired = n_distinct(VAChT_ID[Paired]), .groups = "drop")) %>%
  mutate(Unpaired = Total - Paired) %>%
  arrange(Region, Case, Marker, as.numeric(Cell))


# ------------------------------------------------------------------
# 6. PERCENTAGE PER CASE WITH BOOTSTRAP 95% CONFIDENCE INTERVAL
# ------------------------------------------------------------------
# Draw the neurons of a case again and again (with replacement) and
# recalculate the paired percentage each time
bootstrap_ci <- function(paired, total) {
  pct <- replicate(n_boot, {
    i <- sample.int(length(paired), replace = TRUE)
    100 * sum(paired[i]) / sum(total[i])
  })
  quantile(pct, c(0.025, 0.975), na.rm = TRUE, names = FALSE)
}

set.seed(seed)
cases <- neurons %>%
  group_by(Region, Case, Marker) %>%
  group_modify(function(d, key) {
    ci <- bootstrap_ci(d$Paired, d$Total)
    data.frame(Neurons = nrow(d), Total = sum(d$Total),
               Paired = sum(d$Paired), Unpaired = sum(d$Unpaired),
               Paired_pct   = 100 * sum(d$Paired) / sum(d$Total),
               Unpaired_pct = 100 * sum(d$Unpaired) / sum(d$Total),
               CI_low = ci[1], CI_high = ci[2])
  }) %>%
  ungroup()

# Mean of the three cases in each region
region_means <- cases %>% group_by(Region, Marker) %>%
  summarise(Cases = n(), Neurons = sum(Neurons),
            Mean_paired_pct = mean(Paired_pct), SD_paired_pct = sd(Paired_pct),
            Mean_unpaired_pct = mean(Unpaired_pct), .groups = "drop")

cat("\n===== RESULTS PER CASE =====\n")
print(as.data.frame(cases), digits = 3, row.names = FALSE)
cat("\n===== MEAN OF CASES PER REGION =====\n")
print(as.data.frame(region_means), digits = 3, row.names = FALSE)

# Check: number of neurons
#   Expected: Cases 76, 102, 131 = 46, 29, 72; Cases 10, 26, 31 = 31, 16, 44
n_found <- cases$Neurons[cases$Marker == "S1R"]
if (!identical(as.integer(n_found), c(46L, 29L, 72L, 31L, 16L, 44L))) {
  warning("Neuron numbers differ from the expected ones (46 / 29 / 72 and 31 / 16 / 44). ",
          "Make sure that you selected the correct Excel file.", immediate. = TRUE)
}


# ------------------------------------------------------------------
# 7. FIGURE
# ------------------------------------------------------------------
# Font: Arial on Windows; otherwise Liberation Sans
font <- if ("Arial" %in% systemfonts::system_fonts()$family) "Arial" else "Liberation Sans"
if (.Platform$OS.type == "windows") {
  grDevices::windowsFonts(Arial = grDevices::windowsFont("Arial"))
}

fill_colours <- c("S1R paired"   = "#1B7837", "S1R unpaired"   = "#A6DBA0",
                  "VAChT paired" = "#B2182B", "VAChT unpaired" = "#F4A582")

# Horizontal position: cases at 1, 2, 3; S1R bar left, VAChT bar right
plot_data <- cases %>%
  group_by(Region) %>%
  mutate(Position = match(Case, sort(unique(Case)))) %>%
  ungroup() %>%
  mutate(X = Position + ifelse(Marker == "S1R", -0.2, 0.2))

bars <- bind_rows(
  plot_data %>% transmute(Region, X, Percent = Paired_pct,
                          Type = paste(Marker, "paired")),
  plot_data %>% transmute(Region, X, Percent = Unpaired_pct,
                          Type = paste(Marker, "unpaired"))) %>%
  mutate(Type  = factor(Type, levels = names(fill_colours)),
         # unpaired first = drawn on top of the paired part
         Stack = factor(grepl("unpaired", Type), levels = c(TRUE, FALSE)))

case_labels <- plot_data %>% distinct(Region, Case, Position, Neurons) %>%
  mutate(Label = paste0("Case ", Case, "\n(n = ", Neurons, ")"))

figure <- ggplot(bars, aes(X, Percent)) +
  geom_col(aes(fill = Type, group = Stack), width = 0.38,
           colour = "black", linewidth = 0.2) +
  geom_errorbar(data = plot_data, inherit.aes = FALSE,
                aes(x = X, ymin = CI_low, ymax = CI_high),
                width = 0.14, linewidth = 0.4) +
  # percentage inside the paired part of the bar
  geom_text(data = plot_data, inherit.aes = FALSE,
            aes(x = X, y = 9, label = sprintf("%.0f%%", Paired_pct)),
            colour = "white", fontface = "bold", family = font, size = 2.3, vjust = 0) +
  # case number and number of neurons below the axis
  geom_text(data = case_labels, inherit.aes = FALSE,
            aes(x = Position, y = -3, label = Label),
            family = font, size = 2.5, vjust = 1, lineheight = 0.95) +
  facet_wrap(~ Region, nrow = 1) +
  scale_fill_manual(values = fill_colours, breaks = names(fill_colours), name = NULL) +
  scale_x_continuous(breaks = NULL, expand = expansion(add = 0.5)) +
  scale_y_continuous(breaks = seq(0, 100, 20), expand = c(0, 0)) +
  coord_cartesian(ylim = c(0, 100), clip = "off") +
  labs(x = NULL, y = "Puncta (%)", title = "Control") +
  guides(fill = guide_legend(nrow = 1)) +
  theme_classic(base_size = 10, base_family = font) +
  theme(plot.title   = element_text(face = "bold", hjust = 0.5, size = 12),
        strip.background = element_blank(),
        strip.text   = element_text(face = "bold", size = 11),
        axis.text    = element_text(colour = "black", size = 8),
        legend.position = "bottom", legend.text = element_text(size = 8),
        legend.key.size = unit(4, "mm"), legend.box.spacing = unit(12, "mm"),
        panel.spacing = unit(7, "mm"), plot.margin = margin(5, 6, 4, 5))


# ------------------------------------------------------------------
# 8. SAVE
# ------------------------------------------------------------------
out_dir <- file.path(dirname(normalizePath(input_file)),
                     paste0("Control_Puncta_ByCase_", Sys.Date()))
dir.create(out_dir, showWarnings = FALSE)
if (!dir.exists(out_dir)) stop("Could not create the output folder: ", out_dir)
out <- function(x) file.path(out_dir, x)

ggsave(out("Control_Puncta_ByCase_Figure.pdf"), figure, width = 180, height = 95,
       units = "mm", device = grDevices::cairo_pdf)
ggsave(out("Control_Puncta_ByCase_Figure.png"), figure, width = 180, height = 95,
       units = "mm", dpi = 300, device = ragg::agg_png)
ggsave(out("Control_Puncta_ByCase_Figure.tiff"), figure, width = 180, height = 95,
       units = "mm", dpi = 600, device = ragg::agg_tiff, compression = "lzw")

writexl::write_xlsx(list(Per_case = cases, Region_means = region_means,
                         Per_neuron = neurons),
                    out("Control_Puncta_ByCase_Results.xlsx"))

# R and package versions (for the Methods section of the paper)
writeLines(capture.output(sessionInfo()), out("R_and_package_versions.txt"))

if (interactive()) print(figure)   # show the figure in RStudio
cat("\nDONE. Results saved in:\n", out_dir, "\n")
