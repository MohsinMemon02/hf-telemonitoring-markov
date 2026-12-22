# =====================================================================
# Scenario analyses (Zorginstituut 2024 guideline, section 4.7.2.3)
# =====================================================================
source("R/hf_markov.R")

run_scenario <- function(changes = list(), horizon_years = 30) {
  old_n <- n_cycles
  n_cycles <<- horizon_years / cycle_length        # temporarily change the horizon
  on.exit(n_cycles <<- old_n)                       # always restore it
  r <- run_hf_model(modifyList(l_params, changes))
  c(Inc_cost = unname(r["Cost_TM"] - r["Cost_UC"]),
    Inc_QALY = unname(r["QALY_TM"] - r["QALY_UC"]),
    ICER     = unname(r["ICER"]))
}

scenarios <- list(
  "Base case"                                = list(changes = list(),                       years = 30),
  "No discounting"                           = list(changes = list(d_c = 0, d_e = 0),       years = 30),
  "Time horizon 1 year (trial duration)"     = list(changes = list(),                       years = 1),
  "Time horizon 15 years (halfway)"          = list(changes = list(),                       years = 15),
  "HR death after admission 3.15 (Solomon Table 2)" = list(changes = list(hr_HospD = 3.15), years = 30),
  "Telemonitoring cost EUR 114/month (Sydow 2022)"  = list(changes = list(c_TM = 114),      years = 30),
  "Telemonitoring cost EUR 274/month (Mokri high)"  = list(changes = list(c_TM = 274),      years = 30),
  "Admission rate 0.30 (Mokri-derived)"      = list(changes = list(r_SH = 0.30),            years = 30),
  "Admission rate 0.69 (TIM-HF2-derived)"    = list(changes = list(r_SH = 0.69),            years = 30),
  "Effect wanes over 3 years (Mokri et al.)" = list(changes = list(waning = 1),             years = 30)
)

df_scen <- do.call(rbind, lapply(names(scenarios), function(s)
  data.frame(Scenario = s, t(run_scenario(scenarios[[s]]$changes, scenarios[[s]]$years)))))

df_scen$Inc_cost <- round(df_scen$Inc_cost)
df_scen$Inc_QALY <- round(df_scen$Inc_QALY, 4)
df_scen$ICER     <- round(df_scen$ICER)
df_scen

stopifnot(n_cycles == 360)                          # check the horizon was restored
write.csv(df_scen, "output/scenarios.csv", row.names = FALSE)
