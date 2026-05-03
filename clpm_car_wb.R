# CLPM analysis: CAR <-> WB across T1,T2,T3
library(tidyverse)
library(lavaan)

# read data (assumes file in working dir)
df <- read_csv("ri_clpm_simulated_data_100_athletes.csv")

# reshape to wide: CAR_T1, CAR_T2, CAR_T3, WB_T1, WB_T2, WB_T3
wide <- df %>%
  pivot_wider(id_cols = ID, names_from = Time, values_from = c(CAR, WB),
              names_glue = "{.value}_{Time}")

# quick check
print(glue::glue("Rows: {nrow(wide)} ; columns: {paste(colnames(wide), collapse=', ')}"))
print(head(wide))

# Define 3-wave CLPM model for CAR and WB
model <- '\n  # autoregressive and cross-lagged paths\n  CAR_T2 ~ a1*CAR_T1 + b1*WB_T1\n  WB_T2  ~ c1*WB_T1  + d1*CAR_T1\n\n  CAR_T3 ~ a2*CAR_T2 + b2*WB_T2\n  WB_T3  ~ c2*WB_T2  + d2*CAR_T2\n\n  # covariances at each wave\n  CAR_T1 ~~ WB_T1\n  CAR_T2 ~~ WB_T2\n  CAR_T3 ~~ WB_T3\n\n  # allow variances\n  CAR_T1 ~~ CAR_T1\n  WB_T1 ~~ WB_T1\n'

# Fit the model (use FIML for missing if any)
fit <- sem(model, data = wide, missing = "fiml")

# Summarize and save results
out <- summary(fit, fit.measures = TRUE, standardized = TRUE, rsquare = TRUE)
cat("\n--- lavaan summary (printed above) ---\n")

# Also write a text summary to file
sink("clpm_car_wb_results.txt")
print(out)
sink()

cat("Results written to clpm_car_wb_results.txt\n")
