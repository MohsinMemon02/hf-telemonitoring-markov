# =====================================================================
# Dutch background mortality, 2025 (CBS StatLine table 37360ned)
# =====================================================================
library(cbsodataR)

if (!file.exists("data/cbs_37360ned_raw.csv")) {
  cbs_raw <- cbs_add_label_columns(cbs_get_data("37360ned"))
  write.csv(cbs_raw, "data/cbs_37360ned_raw.csv", row.names = FALSE)
}
cbs_raw <- read.csv("data/cbs_37360ned_raw.csv")

v_period  <- "2025"
p_male    <- 537 / 773                              # TIM-HF2 usual care, Table 1 (69%)

lt <- subset(cbs_raw,
             Perioden_label == v_period &
               Geslacht_label %in% c("Mannen", "Vrouwen"))
lt$age <- as.numeric(sub(" jaar.*", "", lt$LeeftijdOp31December_label))

q_m <- with(subset(lt, Geslacht_label == "Mannen"),  Sterftekans_1[order(age)])
q_f <- with(subset(lt, Geslacht_label == "Vrouwen"), Sterftekans_1[order(age)])
v_age <- sort(unique(lt$age))

df_bg <- data.frame(
  age  = v_age,
  q_m  = q_m,
  q_f  = q_f,
  r_bg = p_male * -log(1 - q_m) + (1 - p_male) * -log(1 - q_f)   # combine as rates
)
write.csv(df_bg, "data/background_mortality_nl_2025.csv", row.names = FALSE)

# Checks
range(df_bg$age)
round(df_bg[df_bg$age %in% c(70, 75, 80, 85, 90, 95, 99), ], 4)
