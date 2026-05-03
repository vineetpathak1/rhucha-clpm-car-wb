# CLPM analysis with Attachment and ER as time-varying covariates
library(tidyverse)
library(lavaan)
library(glue)

# read data
df <- read_csv("ri_clpm_simulated_data_100_athletes.csv")

# reshape to wide for CAR, WB, Attachment, ER
wide <- df %>%
  pivot_wider(id_cols = ID, names_from = Time, values_from = c(CAR, WB, Attachment, ER),
              names_glue = "{.value}_{Time}")

print(glue("Rows: {nrow(wide)} ; columns: {paste(colnames(wide), collapse=', ')}"))

# Define CLPM model including time-varying covariates Attachment and ER
model <- '\n  # autoregressive and cross-lagged paths with covariates\n  CAR_T2 ~ a1*CAR_T1 + b1*WB_T1 + att1*Attachment_T1 + er1*ER_T1\n  WB_T2  ~ c1*WB_T1  + d1*CAR_T1 + att2*Attachment_T1 + er2*ER_T1\n\n  CAR_T3 ~ a2*CAR_T2 + b2*WB_T2 + att3*Attachment_T2 + er3*ER_T2\n  WB_T3  ~ c2*WB_T2  + d2*CAR_T2 + att4*Attachment_T2 + er4*ER_T2\n\n  # covariances at each wave\n  CAR_T1 ~~ WB_T1\n  CAR_T2 ~~ WB_T2\n  CAR_T3 ~~ WB_T3\n\n  # allow variances\n  CAR_T1 ~~ CAR_T1\n  WB_T1 ~~ WB_T1\n'

# Fit model
fit <- sem(model, data = wide, missing = "fiml")

# Print and save results without overwriting previous file
out_text <- capture.output(summary(fit, fit.measures = TRUE, standardized = TRUE, rsquare = TRUE))
res_file <- "clpm_car_wb_with_covariates_results.txt"
writeLines(out_text, con = res_file)

# Save R object for later
saveRDS(fit, file = "clpm_car_wb_with_covariates_fit.rds")

cat("Wrote results to", res_file, "and saved fit object to clpm_car_wb_with_covariates_fit.rds\n")
