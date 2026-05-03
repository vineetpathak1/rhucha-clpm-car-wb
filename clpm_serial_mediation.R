# Serial mediation CLPM: CAR -> Attachment -> ER -> WB (three-wave longitudinal)
library(tidyverse)
library(lavaan)
library(glue)

# read data
df <- read_csv("ri_clpm_simulated_data_100_athletes.csv")

# reshape to wide
wide <- df %>%
  pivot_wider(
    id_cols = ID,
    names_from = Time,
    values_from = c(CAR, WB, Attachment, ER),
    names_glue = "{.value}_{Time}"
  )

print(glue("Rows: {nrow(wide)} ; columns: {paste(colnames(wide), collapse=', ')}"))

# Corrected 3-wave longitudinal mediation CLPM model string
# - Autoregressive paths for all variables
# - Lagged mediation structure allowing parallel and serial paths
model <- '\n  # Autoregressive paths\n  CAR_T2 ~ a1*CAR_T1\n  CAR_T3 ~ a2*CAR_T2\n\n  Attachment_T2 ~ aa1*Attachment_T1 + b1*CAR_T1\n  Attachment_T3 ~ aa2*Attachment_T2 + b2*CAR_T2\n\n  ER_T2 ~ er1*ER_T1 + c1*CAR_T1\n  ER_T3 ~ er2*ER_T2 + d1*Attachment_T2 + c2*CAR_T2\n\n  WB_T2 ~ wb1*WB_T1 + e1*ER_T2\n  WB_T3 ~ wb2*WB_T2 + e2*ER_T3 + h1*Attachment_T2 + g1*CAR_T2\n\n  # Full covariances at T1\n  CAR_T1 ~~ Attachment_T1 + ER_T1 + WB_T1\n  Attachment_T1 ~~ ER_T1 + WB_T1\n  ER_T1 ~~ WB_T1\n\n  # Residual covariances at T2\n  CAR_T2 ~~ Attachment_T2 + ER_T2 + WB_T2\n  Attachment_T2 ~~ ER_T2 + WB_T2\n  ER_T2 ~~ WB_T2\n\n  # Residual covariances at T3\n  CAR_T3 ~~ Attachment_T3 + ER_T3 + WB_T3\n  Attachment_T3 ~~ ER_T3 + WB_T3\n  ER_T3 ~~ WB_T3\n\n  # Indirect / total effects (labels)\n  # CAR -> Attachment -> WB (via Attachment_T2 -> WB_T3)
  ind_att := b1 * h1\n  # CAR -> ER -> WB (via ER_T2 -> WB_T2/3 path to WB_T3 through wb2)
  ind_er  := c1 * e1\n  # CAR -> Attachment -> ER -> WB (serial: Attachment_T2 -> ER_T3 -> WB_T3)
  ind_serial := b1 * d1 * e2\n  # Direct transmission component (CAR_T1 -> CAR_T2 -> WB_T3)
  direct_via_CAR2 := a1 * g1\n  total_effect := ind_att + ind_er + ind_serial + direct_via_CAR2\n'

# Fit model (FIML for missing)
# Interactive breakpoint for debugging: when you `source()` this file in an interactive R session
# the call below will pause execution and drop you into the R debugger.
# browser()
fit <- sem(model, data = wide, missing = "fiml")

# Save results
res_file <- "clpm_serial_mediation_results.txt"
out_text <- capture.output(summary(fit, fit.measures = TRUE, standardized = TRUE, rsquare = TRUE))
writeLines(out_text, con = res_file)
saveRDS(fit, file = "clpm_serial_mediation_fit.rds")

cat("Wrote results to", res_file, "and saved fit object to clpm_serial_mediation_fit.rds\n")

# ---------------- Interpretation: print regression equations and indirect effects ----------------
library(dplyr)
library(glue)

pe <- parameterEstimates(fit, standardized = TRUE) %>% as_tibble()

# Helper: significance marker
sig_marker <- function(p) {
  dplyr::case_when(
    is.na(p) ~ "(ns)",
    p < 0.001 ~ "***",
    p < 0.01  ~ "**",
    p < 0.05  ~ "*",
    TRUE      ~ "(ns)"
  )
}

# Prepare regression rows (op == "~")
regs <- pe %>%
  filter(op == "~") %>%
  mutate(
    est_use = ifelse(!is.na(std.all), std.all, est),
    est_fmt = sprintf("%.3f", round(est_use, 3)),
    sig = sig_marker(pvalue),
    term_str = paste0(est_fmt, "*", rhs, " ", sig)
  ) %>%
  group_by(lhs) %>%
  mutate(term_order = row_number()) %>%
  ungroup()

# Build equations grouped by lhs
equations_tbl <- regs %>%
  group_by(lhs) %>%
  summarize(
    equation = paste0(lhs[1], " = ", paste(term_str, collapse = " + ")),
    .groups = "drop"
  ) %>%
  mutate(
    time_group = dplyr::case_when(
      grepl("_T2$", lhs) ~ "Time 1 → Time 2",
      grepl("_T3$", lhs) ~ "Time 2 → Time 3",
      TRUE ~ "Other"
    )
  )

group_order <- c("Time 1 → Time 2", "Time 2 → Time 3", "Other")
equations_by_group <- equations_tbl %>%
  mutate(time_group = factor(time_group, levels = group_order)) %>%
  arrange(time_group, lhs)

# Prepare output lines
out_lines <- character()
for (grp in group_order) {
  eqs <- equations_by_group %>% filter(as.character(time_group) == grp)
  if (nrow(eqs) == 0) next
  out_lines <- c(out_lines, grp)
  out_lines <- c(out_lines, eqs$equation)
  out_lines <- c(out_lines, "")
}

# Indirect effects (labels defined with :=)
indirects <- pe %>%
  filter(op == ":=") %>%
  mutate(
    est_fmt = sprintf("%.3f", round(est, 3)),
    sig = sig_marker(pvalue),
    line = paste0(lhs, " = ", est_fmt, " ", sig)
  )

if (nrow(indirects) > 0) {
  out_lines <- c(out_lines, "Indirect effects")
  out_lines <- c(out_lines, indirects$line)
  out_lines <- c(out_lines, "")
}

# Legend
out_lines <- c(out_lines, "*** p < 0.001, ** p < 0.01, * p < 0.05, (ns) not significant")

# Print and save
cat(paste(out_lines, collapse = "\n"), "\n")
writeLines(out_lines, con = "clpm_equations.txt")

