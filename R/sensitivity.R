# =====================================================================
# Sensitivity analyses for the HF telemonitoring Markov model
# =====================================================================
source("R/hf_markov.R")          # loads the model, l_params and run_hf_model()

# ---- 01 Input ranges for one-way sensitivity analysis ----
df_ranges <- data.frame(
  param = c("r_SH", "r_SD", "hr_HospD", "hr_readmit",
            "rr_hosp_TM", "rr_death_TM",
            "c_Stable", "c_Hosp", "c_TM", "u_Stable", "u_Hosp"),
  label = c("HF admission rate (usual care)", "Death rate, Stable (usual care)",
            "HR death, hospitalised month", "HR readmission",
            "RR HF hospitalisation, telemonitoring", "RR death, telemonitoring",
            "Cost per month, Stable", "Cost per month, Hosp", "Cost per month, telemonitoring",
            "Utility, Stable", "Utility, Hosp"),
  stringsAsFactors = FALSE
)
df_ranges$base <- unlist(l_params[df_ranges$param])

# Default: +/-20% (PLACEHOLDER ranges until Step 5 gives real ones)
df_ranges$low  <- df_ranges$base * 0.8
df_ranges$high <- df_ranges$base * 1.2

# Cochrane 95% CIs (Inglis et al. 2015, CD007228)
df_ranges[df_ranges$param == "rr_hosp_TM",  c("low", "high")] <- c(rr_hosp_TM_lo,  rr_hosp_TM_hi)
df_ranges[df_ranges$param == "rr_death_TM", c("low", "high")] <- c(rr_death_TM_lo, rr_death_TM_hi)

df_ranges[df_ranges$param == "r_SD", c("low", "high")] <- c(r_SD_lo, r_SD_hi)   # TIM-HF2 95% CI
df_ranges[df_ranges$param == "r_SH", c("low", "high")] <- c(r_SH_lo, r_SH_hi)   # derived range 0.3-0.7

df_ranges[df_ranges$param == "hr_HospD",   c("low", "high")] <- c(hr_HospD_lo, hr_HospD_hi)     # Solomon 2007 95% CI
df_ranges[df_ranges$param == "hr_readmit", c("low", "high")] <- c(hr_readmit_lo, hr_readmit_hi) # calibration range


# Check: every base value sits between its low and high
stopifnot(all(df_ranges$low < df_ranges$base & df_ranges$base < df_ranges$high))

df_ranges[, c("label", "base", "low", "high")]


# ---- 02 One-way sensitivity analysis ----
library(ggplot2)

base_icer <- unname(run_hf_model(l_params)["ICER"])

icer_at <- function(param, value) {
  unname(run_hf_model(modifyList(l_params, setNames(list(value), param)))["ICER"])
}

df_ranges$ICER_low  <- mapply(icer_at, df_ranges$param, df_ranges$low)
df_ranges$ICER_high <- mapply(icer_at, df_ranges$param, df_ranges$high)
df_ranges$width     <- abs(df_ranges$ICER_high - df_ranges$ICER_low)

# Sort: widest bar on top
df_owsa <- df_ranges[order(df_ranges$width), ]
df_owsa$label <- factor(df_owsa$label, levels = df_owsa$label)

# Table, largest effect first
df_owsa[order(-df_owsa$width), c("label", "ICER_low", "ICER_high", "width")]

# ---- 03 Tornado plot ----
df_plot <- rbind(
  data.frame(label = df_owsa$label, end = df_owsa$ICER_low,  value = "Input at low value"),
  data.frame(label = df_owsa$label, end = df_owsa$ICER_high, value = "Input at high value")
)

p_tornado <- ggplot(df_plot, aes(y = label)) +
  geom_segment(aes(x = base_icer, xend = end, yend = label, colour = value),
               linewidth = 6) +
  geom_vline(xintercept = base_icer, linetype = "dashed") +
  scale_x_continuous(labels = scales::comma) +
  labs(x = "ICER (EUR per QALY)", y = NULL, colour = NULL,
       title = "One-way sensitivity analysis",
       subtitle = sprintf("Base-case ICER: EUR %s per QALY (placeholder inputs)",
                          format(round(base_icer), big.mark = ","))) +
  theme_minimal(base_size = 12) +
  theme(legend.position = "bottom")

p_tornado
ggsave("output/tornado.png", p_tornado, width = 8, height = 5, dpi = 300)


# ---- 04 PSA: distributions and random draws ----
z <- qnorm(0.975)                                    # 1.96
df_ranges$dist <- c("gamma", "gamma",               # r_SH, r_SD
                    "lognormal", "lognormal",       # hr_HospD, hr_readmit
                    "lognormal", "lognormal",       # rr_hosp_TM, rr_death_TM
                    "gamma", "gamma", "gamma",      # c_Stable, c_Hosp, c_TM
                    "beta", "beta")                 # u_Stable, u_Hosp

draw_param <- function(n, dist, base, low, high) {
  se <- (high - low) / (2 * z)
  switch(dist,
         gamma     = rgamma(n, shape = (base / se)^2, scale = se^2 / base),
         lognormal = rlnorm(n, meanlog = log(base), sdlog = (log(high) - log(low)) / (2 * z)),
         beta      = { a <- base * (base * (1 - base) / se^2 - 1)
         rbeta(n, a, a * (1 - base) / base) })
}

set.seed(2026)                 # makes the PSA reproducible: same draws every run
n_sim <- 1000
df_psa_params <- as.data.frame(
  mapply(draw_param, n_sim, df_ranges$dist, df_ranges$base, df_ranges$low, df_ranges$high)
)
names(df_psa_params) <- df_ranges$param

# Check: the average of the draws should be close to the base value
round(rbind(base     = df_ranges$base,
            psa_mean = colMeans(df_psa_params)), 3)
dim(df_psa_params)


# ---- 05 Run the PSA ----
m_psa <- t(sapply(1:n_sim, function(i)
  run_hf_model(modifyList(l_params, as.list(df_psa_params[i, ])))))
df_psa_out <- as.data.frame(m_psa)
df_psa_out$inc_cost <- df_psa_out$Cost_TM - df_psa_out$Cost_UC
df_psa_out$inc_qaly <- df_psa_out$QALY_TM - df_psa_out$QALY_UC

# Summary
psa_icer <- mean(df_psa_out$inc_cost) / mean(df_psa_out$inc_qaly)
round(rbind(
  inc_cost = c(mean = mean(df_psa_out$inc_cost), quantile(df_psa_out$inc_cost, c(.025, .975))),
  inc_qaly = c(mean = mean(df_psa_out$inc_qaly), quantile(df_psa_out$inc_qaly, c(.025, .975)))
), 3)
cat(sprintf("PSA ICER (mean cost / mean QALY): EUR %.0f per QALY\n", psa_icer))

# Probability cost-effective at selected thresholds
v_thresholds <- c(10000, 20000, 50000, 80000)
sapply(v_thresholds, function(k)
  mean(k * df_psa_out$inc_qaly - df_psa_out$inc_cost > 0))

# ---- 06 Cost-effectiveness plane ----
p_ce_plane <- ggplot(df_psa_out, aes(x = inc_qaly, y = inc_cost)) +
  geom_point(alpha = 0.3, colour = "steelblue") +                     # 1,000 blue dots (keep)
  annotate("point", x = mean(df_psa_out$inc_qaly), y = mean(df_psa_out$inc_cost),
           colour = "red", size = 3) +                                # red mean dot (fixed)
  geom_abline(slope = 20000, intercept = 0, linetype = "dashed") +
  geom_hline(yintercept = 0) + geom_vline(xintercept = 0) +
  scale_y_continuous(labels = scales::comma) +
  labs(x = "Incremental QALYs", y = "Incremental cost (EUR)",
       title = "Cost-effectiveness plane: telemonitoring vs usual care",
       subtitle = "1,000 PSA simulations (placeholder inputs). Red = mean; dashed = EUR 20,000/QALY") +
  theme_minimal(base_size = 12)
p_ce_plane
ggsave("output/ce_plane.png", p_ce_plane, width = 8, height = 5, dpi = 300)

# ---- 07 Cost-effectiveness acceptability curve ----
v_wtp <- seq(0, 100000, by = 1000)
df_ceac <- data.frame(
  wtp    = v_wtp,
  p_ce   = sapply(v_wtp, function(k) mean(k * df_psa_out$inc_qaly - df_psa_out$inc_cost > 0))
)
p_ceac <- ggplot(df_ceac, aes(x = wtp, y = p_ce)) +
  geom_line(linewidth = 1.2, colour = "steelblue") +
  geom_vline(xintercept = c(20000, 50000, 80000), linetype = "dotted") +
  scale_x_continuous(labels = scales::comma) +
  scale_y_continuous(labels = scales::percent, limits = c(0, 1)) +
  labs(x = "Willingness to pay (EUR per QALY)",
       y = "Probability telemonitoring is cost-effective",
       title = "Cost-effectiveness acceptability curve",
       subtitle = "Dotted lines: Dutch reference values EUR 20k / 50k / 80k per QALY") +
  theme_minimal(base_size = 12)
p_ceac
ggsave("output/ceac.png", p_ceac, width = 8, height = 5, dpi = 300)


# ---- 08 Expected value of perfect information (EVPI) ----
v_wtp_evpi <- seq(0, 100000, by = 1000)
evpi_at <- function(k) {
  inb <- k * df_psa_out$inc_qaly - df_psa_out$inc_cost   # incremental net benefit per simulation
  mean(pmax(inb, 0)) - max(mean(inb), 0)
}
df_evpi <- data.frame(wtp = v_wtp_evpi, evpi = sapply(v_wtp_evpi, evpi_at))

round(c(EVPI_at_20k = evpi_at(20000), EVPI_at_50k = evpi_at(50000)), 1)  # EUR per patient

p_evpi <- ggplot(df_evpi, aes(x = wtp, y = evpi)) +
  geom_line(linewidth = 1.2, colour = "steelblue") +
  geom_vline(xintercept = c(20000, 50000, 80000), linetype = "dotted") +
  scale_x_continuous(labels = scales::comma) +
  labs(x = "Willingness to pay (EUR per QALY)", y = "EVPI per patient (EUR)",
       title = "Expected value of perfect information") +
  theme_minimal(base_size = 12)
p_evpi
ggsave("output/evpi.png", p_evpi, width = 8, height = 5, dpi = 300)
