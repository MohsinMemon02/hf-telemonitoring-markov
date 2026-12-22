# =====================================================================
# Model validation: tests with known answers
# =====================================================================
source("R/hf_markov.R")

# 1. No effect, no cost: the two arms must be identical
r1 <- run_hf_model(modifyList(l_params, list(rr_hosp_TM = 1, rr_death_TM = 1, c_TM = 0)))
stopifnot(abs(r1["Cost_TM"] - r1["Cost_UC"]) < 1e-6,
          abs(r1["QALY_TM"] - r1["QALY_UC"]) < 1e-9)

# 2. No effect, with cost: extra cost, zero QALY gain
r2 <- run_hf_model(modifyList(l_params, list(rr_hosp_TM = 1, rr_death_TM = 1)))
stopifnot(r2["Cost_TM"] > r2["Cost_UC"],
          abs(r2["QALY_TM"] - r2["QALY_UC"]) < 1e-9)

# 3. Hospitalisation effect only: saves money, small QALY gain
r3 <- run_hf_model(modifyList(l_params, list(rr_death_TM = 1, c_TM = 0)))
stopifnot(r3["Cost_TM"] < r3["Cost_UC"],
          r3["QALY_TM"] > r3["QALY_UC"])

# 4. HF patients must never outlive the general Dutch population (guideline section 4.5)
s_gen <- cumprod(c(1, exp(-get_r_bg(n_cycles) * cycle_length)))  # general-population survival
alive_TM <- rowSums(m_M_TM[, c("Stable", "Hosp")])
stopifnot(all(alive_TM <= s_gen + 1e-12))
cat(sprintf("Life expectancy from age %d: general population %.2f y, telemonitoring %.2f y, usual care %.2f y\n",
            n_age_init,
            sum(s_gen * v_wcc) * cycle_length,
            sum(alive_TM * v_wcc) * cycle_length,
            sum(rowSums(m_M_UC[, 1:2]) * v_wcc) * cycle_length))

# 5. Calibration must hit its trial targets, also for non-base-case inputs
for (target in list(list(r_SD = 0.0921, rr_death_TM = 0.68),
                    list(r_SD = 0.1395, rr_death_TM = 0.94))) {
  p  <- modifyList(l_params, target)
  re <- calibrate_r_exc(p$r_SD, p$r_SH, p$hr_HospD, p$hr_readmit)
  rr <- calibrate_rr_exc(p$rr_death_TM, p$rr_hosp_TM, re, p$r_SH, p$hr_HospD, p$hr_readmit)
  y_UC <- yr1_death_rate(make_P_array(p$r_SH, re, p$hr_HospD, p$hr_readmit, n = 12))
  y_TM <- yr1_death_rate(make_P_array(p$r_SH, re, p$hr_HospD, p$hr_readmit, p$rr_hosp_TM, rr, n = 12))
  stopifnot(abs(y_UC - p$r_SD) < 1e-8,
            abs(y_TM / y_UC - p$rr_death_TM) < 1e-8)
}


cat("All validation tests passed.\n")
