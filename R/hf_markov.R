# =====================================================================
# Markov cohort model: home telemonitoring vs usual care in heart failure
# Structure adapted from DARTH's time-independent cSTM tutorial
# (Alarid-Escudero et al., Medical Decision Making)
# =====================================================================

rm(list = ls())

# ---- 01 Setup ----
cycle_length   <- 1/12                            # 1 month, in years
n_age_init     <- 70   # TIM-HF2 (Koehler et al. 2018): mean age 70
n_age_max      <- 100
n_cycles       <- (n_age_max - n_age_init) / cycle_length   # 360 monthly cycles
v_names_states <- c("Stable", "Hosp", "Dead")
n_states       <- length(v_names_states)
v_names_str    <- c("Usual care", "Telemonitoring")
n_str          <- length(v_names_str)

# ---- 02 Model inputs (annual rates unless stated) ----
r_SH    <- 0.5   # Derived: midpoint of TIM-HF2 (~0.69) and Mokri et al. 2024 (~0.30); see README
r_SH_lo <- 0.3
r_SH_hi <- 0.7
r_SD    <- 0.1134  # TIM-HF2 all-cause death rate: calibration TARGET for year-1 cohort mortality
r_SD_lo <- 0.0921  # 95% CI lower
r_SD_hi <- 0.1395  # 95% CI upper


hr_HospD      <- 6.18  # Solomon et al. 2007 (CHARM), Table 3: HR death, first month after HF discharge
hr_HospD_lo   <- 4.81
hr_HospD_hi   <- 7.93
hr_readmit    <- 3.34  # Calibrated to 13% 30-day HF readmission (range 11.1-15.0%, Salimian et al. 2024, VOCAL-AHF)
hr_readmit_lo <- 2.82
hr_readmit_hi <- 3.90


# Telemonitoring effects: Inglis et al. 2015, Cochrane CD007228,
# non-invasive telemonitoring vs usual care (RR applied to rates)
rr_death_TM    <- 0.80   #Cochrane all-cause RR: calibration TARGET for the total year-1 effect
rr_death_TM_lo <- 0.68   # 95% CI lower
rr_death_TM_hi <- 0.94   # 95% CI upper
rr_hosp_TM     <- 0.71   # HF-related hospitalisation, 8 studies, moderate quality
rr_hosp_TM_lo  <- 0.60
rr_hosp_TM_hi  <- 0.83

# Discounting (Dutch guideline; Zorginstituut costing guideline section 4.2)
d_c <- 0.03          # costs
d_e <- 0.015         # QALYs

waning <- 0   # 0 = effect lasts for life (base case); 1 = wanes: 100% yr 1, 70% yr 2, 30% yr 3, 0% after (Mokri et al.)

# ---- 03 Background mortality (CBS 2025, StatLine table 37360ned) ----
df_bg      <- read.csv("data/background_mortality_nl_2025.csv")
get_r_bg <- function(n) {                                  # background rate for cycles 1..n
  v_age <- floor(n_age_init + (0:(n - 1)) * cycle_length)
  df_bg$r_bg[match(pmin(v_age, max(df_bg$age)), df_bg$age)]
}

# ---- 04 Transition matrices: one per cycle, because mortality rises with age ----
make_P <- function(p_SH, p_SD, p_HD, p_HH) {
  m <- matrix(0, n_states, n_states, dimnames = list(v_names_states, v_names_states))
  m["Stable", "Dead"]   <- p_SD
  m["Stable", "Hosp"]   <- (1 - p_SD) * p_SH
  m["Stable", "Stable"] <- (1 - p_SD) * (1 - p_SH)
  m["Hosp", "Dead"]     <- p_HD
  m["Hosp", "Hosp"]     <- (1 - p_HD) * p_HH
  m["Hosp", "Stable"]   <- (1 - p_HD) * (1 - p_HH)
  m["Dead", "Dead"]     <- 1
  m
}

# Death rate in Stable = HF excess (x telemonitoring effect) + CBS background at current age

# Share of the telemonitoring effect that remains in each cycle
get_waning <- function(n, on) {
  if (!on) return(rep(1, n))
  yr <- floor((0:(n - 1)) * cycle_length + 1e-9)      # year index 0, 1, 2, ... (1e-9 guards rounding)
  c(1, 0.7, 0.3, 0)[pmin(yr, 3) + 1]
}

make_P_array <- function(r_SH, r_exc, hr_HospD, hr_readmit, rr_hosp = 1, rr_exc = 1, n = n_cycles, v_w = rep(1, n)) {
  pr   <- function(r) 1 - exp(-r * cycle_length)
  r_bg <- get_r_bg(n)
  a_P  <- array(0, dim = c(n_states, n_states, n),
                dimnames = list(v_names_states, v_names_states, NULL))
  for (t in 1:n) {
    rh_t    <- 1 - v_w[t] * (1 - rr_hosp)     # remaining effect on admissions
    re_t    <- 1 - v_w[t] * (1 - rr_exc)      # remaining effect on HF excess mortality
    r_death <- r_exc * re_t + r_bg[t]
    a_P[, , t] <- make_P(p_SH = pr(r_SH * rh_t),
                         p_SD = pr(r_death),
                         p_HD = pr(r_death * hr_HospD),
                         p_HH = pr(r_SH * hr_readmit * rh_t))
  }
  a_P
}

run_trace <- function(a_P) {
  n   <- dim(a_P)[3]
  m_M <- matrix(NA, n + 1, n_states, dimnames = list(0:n, v_names_states))
  m_M[1, ] <- c(1, 0, 0)
  for (t in 1:n) m_M[t + 1, ] <- m_M[t, ] %*% a_P[, , t]
  m_M
}

# ---- 05 Calibration to the trials ----
# Year-1 cohort death rate (deaths per person-year), as reported in TIM-HF2
yr1_death_rate <- function(a_P12) {
  m   <- run_trace(a_P12)
  w12 <- c(1, rep(c(4, 2), 5), 4, 1) / 3
  m[13, "Dead"] / (sum(rowSums(m[, 1:2]) * w12) * cycle_length)
}

# HF excess rate so that usual care's total year-1 death rate equals TIM-HF2 (r_SD)
calibrate_r_exc <- function(r_SD, r_SH, hr_HospD, hr_readmit) {
  uniroot(function(x) yr1_death_rate(make_P_array(r_SH, x, hr_HospD, hr_readmit, n = 12)) - r_SD,
          interval = c(1e-6, 1), tol = 1e-12)$root
}

# Telemonitoring effect on HF excess so that the TOTAL year-1 death-rate ratio equals the Cochrane RR
calibrate_rr_exc <- function(rr_death_TM, rr_hosp_TM, r_exc, r_SH, hr_HospD, hr_readmit) {
  if (rr_death_TM == 1 && rr_hosp_TM == 1) return(1)   # no effect at all: exactly 1
  y_UC <- yr1_death_rate(make_P_array(r_SH, r_exc, hr_HospD, hr_readmit, n = 12))
  uniroot(function(x) yr1_death_rate(make_P_array(r_SH, r_exc, hr_HospD, hr_readmit,
                                                  rr_hosp_TM, x, n = 12)) / y_UC - rr_death_TM,
          interval = c(0.01, 3), tol = 1e-12)$root
}

r_exc  <- calibrate_r_exc(r_SD, r_SH, hr_HospD, hr_readmit)
rr_exc <- calibrate_rr_exc(rr_death_TM, rr_hosp_TM, r_exc, r_SH, hr_HospD, hr_readmit)

a_P_UC <- make_P_array(r_SH, r_exc, hr_HospD, hr_readmit)
a_P_TM <- make_P_array(r_SH, r_exc, hr_HospD, hr_readmit, rr_hosp_TM, rr_exc,
                       v_w = get_waning(n_cycles, waning))

for (a in list(a_P_UC, a_P_TM)) {
  stopifnot(all(a >= 0 & a <= 1), all(abs(apply(a, 3, rowSums) - 1) < 1e-12))
}

m_M_UC <- run_trace(a_P_UC)
m_M_TM <- run_trace(a_P_TM)

matplot(0:n_cycles / 12, m_M_UC, type = "l", lty = 1, lwd = 2,
        xlab = "Years since start", ylab = "Proportion of cohort",
        main = "Cohort trace: usual care (age-dependent mortality)")
legend("right", v_names_states, col = 1:3, lty = 1, lwd = 2)


# ---- 06 State rewards (Mokri et al. 2025, Dutch inputs, 2020 euros) ----
# Mokri et al. 2024 (Eur J Health Econ), Dutch inputs, 2020 euros
c_Stable <- 126      # EUR 378 per 3 months
c_Hosp   <- 5063     # EUR 4,937 per HF admission + EUR 126 routine care
c_TM     <- 139      # EUR 417.37 per 3 months (from Grustam et al. 2018)
u_Stable <- 0.697    # EQ-5D-3L, TEN-HMS
u_Hosp   <- 0.621    # 0.697 minus decrement 0.076 (Kansal et al. 2016)

v_c_UC <- c(Stable = c_Stable,        Hosp = c_Hosp,        Dead = 0)
v_c_TM <- c(Stable = c_Stable + c_TM, Hosp = c_Hosp + c_TM, Dead = 0)
v_u    <- c(Stable = u_Stable, Hosp = u_Hosp, Dead = 0) * cycle_length  # QALYs per month

# ---- 07 Discounting and within-cycle correction ----
v_time <- (0:n_cycles) * cycle_length              # years elapsed at each cycle
v_dwc  <- 1 / (1 + d_c)^v_time                     # cost discount weights
v_dwe  <- 1 / (1 + d_e)^v_time                     # QALY discount weights
v_wcc  <- c(1, rep(c(4, 2), n_cycles/2 - 1), 4, 1) / 3   # Simpson's 1/3 (n_cycles must be even)
stopifnot(length(v_wcc) == n_cycles + 1)

# ---- 08 Expected outcomes ----
total_cost <- function(m_M, v_c) sum((m_M %*% v_c) * v_dwc * v_wcc)
total_qaly <- function(m_M, v_u) sum((m_M %*% v_u) * v_dwe * v_wcc)

df_results <- data.frame(
  Strategy = v_names_str,
  Cost     = c(total_cost(m_M_UC, v_c_UC), total_cost(m_M_TM, v_c_TM)),
  QALY     = c(total_qaly(m_M_UC, v_u),    total_qaly(m_M_TM, v_u))
)

# ---- 09 Cost-effectiveness ----
inc_cost <- diff(df_results$Cost)
inc_qaly <- diff(df_results$QALY)
icer     <- inc_cost / inc_qaly
df_results
cat(sprintf("Incremental cost: EUR %.0f | Incremental QALYs: %.4f | ICER: EUR %.0f per QALY\n",
            inc_cost, inc_qaly, icer))

# ---- 10 Model as a function (for sensitivity analysis) ----
l_params <- list(
  r_SH = r_SH, r_SD = r_SD, hr_HospD = hr_HospD, hr_readmit = hr_readmit,
  rr_hosp_TM = rr_hosp_TM, rr_death_TM = rr_death_TM,
  c_Stable = c_Stable, c_Hosp = c_Hosp, c_TM = c_TM,
  u_Stable = u_Stable, u_Hosp = u_Hosp,
  d_c = d_c, d_e = d_e,
  waning = waning
)

run_hf_model <- function(p) {
  with(p, {
    r_exc  <- calibrate_r_exc(r_SD, r_SH, hr_HospD, hr_readmit)
    rr_exc <- calibrate_rr_exc(rr_death_TM, rr_hosp_TM, r_exc, r_SH, hr_HospD, hr_readmit)
    m_M_UC <- run_trace(make_P_array(r_SH, r_exc, hr_HospD, hr_readmit))
    m_M_TM <- run_trace(make_P_array(r_SH, r_exc, hr_HospD, hr_readmit, rr_hosp_TM, rr_exc,
                                     v_w = get_waning(n_cycles, waning)))
    v_c_UC <- c(c_Stable, c_Hosp, 0)
    v_c_TM <- v_c_UC + c(c_TM, c_TM, 0)
    v_u    <- c(u_Stable, u_Hosp, 0) * cycle_length
    v_time <- (0:n_cycles) * cycle_length
    v_dwc  <- 1 / (1 + d_c)^v_time
    v_dwe  <- 1 / (1 + d_e)^v_time
    v_wcc  <- c(1, rep(c(4, 2), n_cycles/2 - 1), 4, 1) / 3
    cost_UC <- sum((m_M_UC %*% v_c_UC) * v_dwc * v_wcc)
    cost_TM <- sum((m_M_TM %*% v_c_TM) * v_dwc * v_wcc)
    qaly_UC <- sum((m_M_UC %*% v_u) * v_dwe * v_wcc)
    qaly_TM <- sum((m_M_TM %*% v_u) * v_dwe * v_wcc)
    c(Cost_UC = cost_UC, QALY_UC = qaly_UC, Cost_TM = cost_TM, QALY_TM = qaly_TM,
      ICER = (cost_TM - cost_UC) / (qaly_TM - qaly_UC))
  })
}
