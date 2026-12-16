# ==================================================================
# 00 - SOFTWARE VERSIONS AND CITATIONS OF THE FINAL ANALYSES
# ==================================================================
# What does this script do?
#   It collects the software information of the final analyses:
#     - versions : read from the files "R_and_package_versions.txt"
#                  (sessionInfo) that scripts 01-06 saved when they ran
#     - citations: taken from citation() of the installed packages
#   It also checks that the installed versions are the same as the
#   versions used in the analyses. It does NOT install or update anything.
#
# When to run it?
#   AFTER all final analyses, on the SAME computer, and before any R or
#   package update.
#
# How to run it (RStudio, Windows)
#   1. Open this file in RStudio (File > Open File)
#   2. Press Ctrl + A, then Ctrl + Enter to run the whole script
#   3. Select ONE of the analysis Excel files. The result folders of the
#      analyses must be in the same folder as this Excel file.
#      (if you do not see the window, press Alt + Tab)
#   4. Wait until the console shows "DONE", and read the CHECK lines
#
# Output: a folder called "Software_versions_citations_DATE" with
#   Software_table.xlsx    versions, purpose and citations
#   Methods_sentence.txt   text for the Methods section
#   Citations.txt          full output of citation()
#   Citations.bib          for EndNote, Zotero or Mendeley
#   sessionInfo_DATE.txt   R session with all packages loaded
#   Analysis_sessionInfo   folder with a copy of the original files
# ==================================================================


# ------------------------------------------------------------------
# 1. SETTINGS
# ------------------------------------------------------------------
# Result folders of the final analyses (names without the date)
analyses <- c("Threshold_Validation" = "Threshold validation (Supplementary Figure 1)",
              "Control_Puncta_ByCase" = "Control puncta by case (Figure 2)",
              "Control_Soma_Class" = "Control soma area (Figure 7A)",
              "Puncta_Control_vs_ALS" = "Puncta, Control vs ALS (Figure 5)",
              "SSC_TDP43" = "S1R-SSC and TDP-43 (Figure 6)",
              "Soma_Control_vs_ALS" = "Soma area, Control vs ALS (Figure 7B)")

# Packages that the analysis scripts use, and what they are used for
purpose <- c(lme4        = "linear and binomial mixed models",
             lmerTest    = "F tests and Satterthwaite degrees of freedom",
             glmmTMB     = "mixed models for counts",
             emmeans     = "model-based means and contrasts",
             ggplot2     = "figures",
             patchwork   = "combination of figure panels",
             dplyr       = "data handling",
             readxl      = "reading Excel files",
             writexl     = "writing Excel files",
             ragg        = "export of figures",
             systemfonts = "fonts in figures")

# Packages named in the Methods section; the others are in the table only
in_methods <- c("lme4", "lmerTest", "glmmTMB", "emmeans", "ggplot2")


# ------------------------------------------------------------------
# 2. FIND THE sessionInfo FILES OF THE ANALYSES
# ------------------------------------------------------------------
user_lib <- Sys.getenv("R_LIBS_USER")
if (nzchar(user_lib) && dir.exists(user_lib)) .libPaths(c(user_lib, .libPaths()))

if (interactive()) {
  message("Select one of the analysis Excel files in the window that opens.")
  input_file <- file.choose()
} else {
  input_file <- commandArgs(trailingOnly = TRUE)[1]
}
main_dir <- dirname(normalizePath(input_file))

absent <- names(purpose)[!vapply(names(purpose), requireNamespace,
                                 logical(1), quietly = TRUE)]
if (length(absent) > 0) {
  stop("Not installed: ", paste(absent, collapse = ", "),
       "\nRun this script on the computer used for the final analyses.")
}

# Newest result folder of each analysis
find_file <- function(name) {
  folders <- list.dirs(main_dir, recursive = FALSE)
  folders <- folders[grepl(paste0("^", name, "_[0-9]{4}-[0-9]{2}-[0-9]{2}$"),
                           basename(folders))]
  files <- file.path(sort(folders, decreasing = TRUE), "R_and_package_versions.txt")
  files <- files[file.exists(files)]
  if (length(files) == 0) NA_character_ else files[1]
}
files <- vapply(names(analyses), find_file, character(1))
if (all(is.na(files))) {
  stop("No R_and_package_versions.txt found next to this Excel file:\n", main_dir,
       "\nSelect the Excel file that is in the same folder as the result folders.")
}


# ------------------------------------------------------------------
# 3. READ THE VERSIONS AND COMPARE THEM WITH THE INSTALLED ONES
# ------------------------------------------------------------------
read_versions <- function(file) {
  text  <- readLines(file, warn = FALSE)
  items <- unlist(strsplit(text, "[[:space:]]+"))
  items <- items[grepl("^[A-Za-z][A-Za-z0-9.]*_[0-9][0-9.-]*$", items)]
  versions <- setNames(sub("^.*_", "", items), sub("_.*$", "", items))
  r_line <- grep("^R version", text, value = TRUE)[1]
  c(R = sub("^R version ([0-9.]+).*$", "\\1", r_line), versions)
}
used <- lapply(files[!is.na(files)], read_versions)

software  <- c("R", names(purpose))
installed <- c(R = as.character(getRversion()),
               vapply(names(purpose), function(p) packageDescription(p)$Version, ""))
by_analysis <- sapply(used, function(v) unname(v[software]))
by_analysis <- matrix(by_analysis, nrow = length(software),
                      dimnames = list(software, names(used)))
version_used <- apply(by_analysis, 1, function(v) paste(unique(v[!is.na(v)]), collapse = " / "))

status <- ifelse(version_used == "", "not used in the analyses found",
          ifelse(grepl(" / ", version_used), "DIFFERENT VERSIONS BETWEEN ANALYSES",
          ifelse(version_used != installed, "INSTALLED VERSION DIFFERS", "same version")))


# ------------------------------------------------------------------
# 4. CITATIONS
# ------------------------------------------------------------------
citations <- c(list(R = citation()), lapply(setNames(nm = names(purpose)), citation))

# Short form, for example "Bates et al., 2015"
short_citation <- function(entry) {
  authors <- vapply(entry$author, function(a) {
    if (length(a$family)) paste(a$family, collapse = " ") else paste(a$given, collapse = " ")
  }, "")
  who <- if (length(authors) > 2) paste(authors[1], "et al.") else
    paste(authors, collapse = " and ")
  paste0(who, ", ", entry$year)
}
link_of <- function(entry) {
  if (!is.null(entry$doi)) paste0("https://doi.org/", entry$doi) else
    if (!is.null(entry$url)) sub("[ ,].*$", "", entry$url[1]) else ""
}
each <- function(cit, f) vapply(seq_along(cit), function(i) f(cit[[i]]), "")
full_text <- function(entry) {
  gsub("[[:space:]]+", " ", paste(format(entry, style = "text"), collapse = " "))
}

table <- data.frame(
  Software = software, Version_used = unname(version_used),
  Version_installed = unname(installed), Check = unname(status),
  Purpose = c("statistical computing", unname(purpose)),
  In_text = vapply(citations, function(x) paste(each(x, short_citation), collapse = "; "), ""),
  Link = vapply(citations, function(x) paste(each(x, link_of), collapse = " ; "), ""),
  Reference = vapply(citations, function(x) paste(each(x, full_text), collapse = "  ||  "), ""),
  row.names = NULL)

analysis_table <- data.frame(Software = software, by_analysis, row.names = NULL,
                             check.names = FALSE)
files_table <- data.frame(Analysis = unname(analyses), Folder = names(analyses),
                          File = ifelse(is.na(files), "NOT FOUND", basename(dirname(files))))

# Methods sentence (versions used in the analyses, first citation only)
item <- function(p) {
  sprintf("%s (version %s; %s) for %s", p, version_used[[p]],
          short_citation(citations[[p]][[1]]), purpose[[p]])
}
named <- in_methods[version_used[in_methods] != ""]
items <- vapply(named, item, "")
if (length(items) > 1) items[length(items)] <- paste("and", items[length(items)])
methods <- paste0(
  "Statistical analyses were performed in R (version ", version_used[["R"]], "; ",
  short_citation(citations$R[[1]]), ") using the packages ",
  paste(items, collapse = if (length(items) > 2) ", " else " "),
  ". The complete list of packages with versions and citations, and the session ",
  "information of each analysis, are provided with the analysis scripts ",
  "([GitHub/Zenodo link]).")


# ------------------------------------------------------------------
# 5. SAVE
# ------------------------------------------------------------------
out_dir <- file.path(main_dir, paste0("Software_versions_citations_", Sys.Date()))
copy_dir <- file.path(out_dir, "Analysis_sessionInfo")
dir.create(copy_dir, recursive = TRUE, showWarnings = FALSE)
if (!dir.exists(copy_dir)) stop("Could not create the output folder: ", out_dir)
out <- function(x) file.path(out_dir, x)
save_text <- function(text, file) {
  con <- file(out(file), open = "wb")
  on.exit(close(con))
  writeLines(enc2utf8(text), con, sep = "\r\n", useBytes = TRUE)
}

writexl::write_xlsx(list(Software = table, Versions_by_analysis = analysis_table,
                         Analyses = files_table), out("Software_table.xlsx"))
save_text(methods, "Methods_sentence.txt")
save_text(unlist(lapply(names(citations), function(p) {
  c(paste0("===== ", p, " ", installed[[p]], " ====="),
    paste(each(citations[[p]], full_text), collapse = "\n\n"), "")
})), "Citations.txt")

# BibTeX: give every reference a key, for example "lme4_1"
save_text(unlist(lapply(names(citations), function(p) {
  lapply(seq_along(citations[[p]]), function(i) {
    bib <- as.character(toBibtex(citations[[p]][[i]]))
    bib[1] <- sub("\\{.*$", paste0("{", p, "_", i, ","), bib[1])
    c(bib, "")
  })
})), "Citations.bib")

found <- names(files)[!is.na(files)]
invisible(file.copy(files[found], file.path(copy_dir, paste0(found, "_sessionInfo.txt")),
                    overwrite = TRUE))

suppressPackageStartupMessages(
  for (p in rev(names(purpose))) library(p, character.only = TRUE))
info <- capture.output(sessionInfo())
if (exists("RStudio.Version")) {
  rstudio <- try(as.character(RStudio.Version()$version), silent = TRUE)
  if (!inherits(rstudio, "try-error")) info <- c(paste("RStudio", rstudio), "", info)
}
save_text(info, paste0("sessionInfo_", Sys.Date(), ".txt"))


# ------------------------------------------------------------------
# 6. SUMMARY
# ------------------------------------------------------------------
cat("\n===== ANALYSES =====\n")
print(files_table[, c("Analysis", "File")], row.names = FALSE, right = FALSE)
cat("\n===== SOFTWARE =====\n")
print(table[, c("Software", "Version_used", "Version_installed", "Check")],
      row.names = FALSE, right = FALSE)
cat("\n===== METHODS SENTENCE =====\n")
cat(strwrap(methods, 78), sep = "\n")

cat("\n===== CHECK =====\n")
if (anyNA(files)) {
  cat("WARNING: no result folder found for:\n",
      paste0("  - ", analyses[is.na(files)], "\n"), sep = "")
} else cat("OK: all analyses were found.\n")
if (any(status != "same version")) {
  cat("WARNING: look at the column 'Check' above. Run the affected analysis\n",
      "scripts again, then run this script again.\n", sep = "")
} else cat("OK: the same versions were used in all analyses and are installed now.\n")
cat("\nDONE. Results saved in:\n", out_dir, "\n")
