# Cost-effectiveness of home telemonitoring for heart failure: a Markov cohort model in R

DOI https://doi.org/10.5281/zenodo.25535011

A lifetime Markov cohort model comparing **non-invasive home telemonitoring** with **usual care** for adults with heart failure (HF), adapted to the Netherlands. Built in R from the structure of the DARTH cohort-modelling tutorial, with deterministic, probabilistic and scenario analyses, an expected value of perfect information (EVPI) analysis, and automated validation tests.

> **Status:** independent portfolio project (December 2026). Not peer reviewed. All inputs come from published sources; derived and calibrated values are documented below.

**Author:** Muhammad Mohsin Memon

---

## Question

Is home telemonitoring cost-effective compared with usual care for adults with heart failure, from a Dutch healthcare perspective?

## Key results

| | Usual care | Telemonitoring | Incremental |
|---|---|---|---|
| Costs (2020 €, discounted) | 25,289 | 35,062 | **9,773** |
| QALYs (discounted) | 4.591 | 5.310 | **0.718** |
| Life expectancy from age 70 (undiscounted, years) | 7.21 | 8.41 | 1.20 |
| **ICER (deterministic)** | | | **€13,603 per QALY** |
| **ICER (probabilistic, 1,000 iterations)** | | | **€13,796 per QALY** |

- **Probability cost-effective:** 85% at €20,000/QALY, 98% at €50,000/QALY and 99% at €80,000/QALY (Dutch reference values depend on disease burden).
- **Main driver:** the size of the mortality effect. At the upper limit of its 95% CI (RR 0.94) the ICER rises to €29,334/QALY.
- **Main structural uncertainty:** how long the benefit lasts. If the effect wanes over three years while monitoring continues, the ICER rises to **€54,237/QALY**. Limiting the horizon to the 1-year trial period gives €112,013/QALY.

**Conclusion:** telemonitoring is probably cost-effective at Dutch reference values if its mortality benefit persists beyond the trial period and the service is delivered at moderate cost. The duration of effect, which no trial has measured, is the key evidence gap.

---

## Model

```mermaid
stateDiagram-v2
    direction LR
    Stable --> Hosp: HF admission
    Hosp --> Hosp: readmission
    Hosp --> Stable: discharged
    Stable --> Dead
    Hosp --> Dead
```

| Feature | Choice |
|---|---|
| Type | Markov cohort state-transition model (structure adapted from the DARTH introductory tutorial) |
| Health states | Stable HF; Hosp (a month with an HF admission); Dead |
| Cycle length | 1 month |
| Population | HF patients aged 70 (TIM-HF2 usual-care arm: NYHA II–III, HF admission within 12 months, 69% male) |
| Horizon | Lifetime (age 70 to 100; 360 cycles) |
| Perspective | Healthcare (see deviations from the Dutch reference case below) |
| Discounting | Costs 3%, effects 1.5% (Zorginstituut 2024 guideline, section 4.2) |
| Half-cycle correction | Simpson's 1/3 rule |
| Comparators | Usual care vs non-invasive home telemonitoring |

### How mortality is modelled

- **Background mortality rises with age**, using Dutch life tables (CBS StatLine table 37360ned, 2025, weighted 69% male / 31% female). Death probabilities are converted to rates before combining sexes.
- **HF excess mortality is constant.** Death rate in Stable at age *x* = HF excess + background rate at age *x*. Admission months multiply this rate by 6.18.
- **Calibration to the trials.** Two quantities are calibrated with `uniroot()` over the first 12 months:
  - the HF excess rate (0.0790/year), so that the usual-care cohort's **total** year-1 death rate equals the TIM-HF2 rate of 11.34 per 100 person-years;
  - the telemonitoring effect on HF excess mortality (RR 0.813), so that the **total** year-1 death-rate ratio equals the Cochrane all-cause RR of 0.80.

  This avoids counting deaths after admission twice, and avoids counting telemonitoring's mortality benefit twice (directly and through avoided admissions). Because the effect acts on HF excess mortality only, telemonitoring never reduces age-related background deaths.
- **Telemonitoring effects** on HF admissions (RR 0.71) and readmissions are applied to rates, not probabilities.

---

## Inputs

All costs are in 2020 euros. "Derived" and "calibrated" values are not taken directly from a single source; the method is stated.

| Parameter | Base case (range) | Distribution (PSA) | Source |
|---|---|---|---|
| Starting age | 70 | fixed | Koehler et al. 2018 (TIM-HF2), Table 1 |
| All-cause death rate, usual care (calibration target) | 0.1134/year (0.0921–0.1395) | gamma | Koehler et al. 2018 (TIM-HF2), Table 2: 11.34 per 100 person-years |
| HF admission rate, usual care | 0.5/year (0.3–0.7) | gamma | **Derived**, see note 1 |
| HR death in the admission month | 6.18 (4.81–7.93) | lognormal | Solomon et al. 2007, Table 3: first month after HF discharge |
| HR readmission in the month after an admission | 3.34 (2.82–3.90) | lognormal | **Calibrated** to 13% 30-day HF readmission (range 11.1–15.0%, all consecutive admissions; Salimian et al. 2024) |
| RR death, telemonitoring (calibration target) | 0.80 (0.68–0.94) | lognormal | Inglis et al. 2015 (Cochrane CD007228), non-invasive telemonitoring |
| RR HF hospitalisation, telemonitoring | 0.71 (0.60–0.83) | lognormal | Inglis et al. 2015 (Cochrane CD007228) |
| Cost per month, Stable | €126 (±20%) | gamma | Mokri et al. 2025: €378 per 3 months |
| Cost per month, Hosp | €5,063 (±20%) | gamma | Mokri et al. 2025: €4,937 per HF admission + €126 routine care |
| Cost per month, telemonitoring | €139 (±20%) | gamma | Mokri et al. 2025 (from Grustam et al.): €417.37 per 3 months |
| Utility, Stable | 0.697 (±20%) | beta | Mokri et al. 2025: EQ-5D-3L, TEN-HMS |
| Utility, Hosp | 0.621 (±20%) | beta | 0.697 minus decrement 0.076 (Mokri et al. 2025, from Kansal et al.) |
| Background mortality | age-specific | fixed | CBS StatLine 37360ned, 2025 |
| Discount rates | costs 3%, effects 1.5% | fixed | Zorginstituut Nederland 2024, section 4.2 |

Ranges of ±20% are used where a source gives no uncertainty, as allowed by the Dutch guideline (section 4.7.2.1). PSA distributions use the same ranges as the deterministic analysis, with SE = (upper − lower) / (2 × 1.96).

**Note 1: HF admission rate.** No source reports this rate directly for this population, so it was derived three ways:
1. TIM-HF2 usual-care unplanned HF hospitalisation costs (€3,219.81 per patient-year; Sydow et al. 2022, Table 2) ÷ German cost per admission (€4,635; Mokri et al. 2025) ≈ **0.69**;
2. Mokri et al. 2025 lifetime HF hospitalisation costs (€5,134) ÷ €4,937 per admission ÷ 3.43 life-years ≈ **0.30** (biased low, because costs and life-years are discounted at different rates);
3. 183 of 735 TIM-HF2 usual-care patients (24.9%) had an HF hospitalisation (Sydow et al. 2022) → first-admission rate ≈ **0.29** (a lower bound, excluding repeat admissions).

The base case uses the midpoint of methods 1 and 2; both are tested as bounds and as scenarios.

---

## Results

### One-way sensitivity analysis

![Tornado diagram](output/tornado.png)

| Parameter (low–high) | ICER at low | ICER at high |
|---|---|---|
| RR death, telemonitoring (0.68–0.94) | 10,605 | 29,334 |
| RR HF hospitalisation, telemonitoring (0.60–0.83) | 10,565 | 17,143 |
| Cost per month, telemonitoring (€111–167) | 10,355 | 16,851 |
| Utility, Stable (0.558–0.836) | 17,216 | 11,243 |
| HF admission rate (0.3–0.7) | 15,733 | 11,399 |

The remaining six parameters change the ICER by less than €2,000. The HR for death in the admission month has almost no effect (€87), because the calibration absorbs it: a higher HR means a lower calibrated excess rate in Stable.

### Probabilistic sensitivity analysis

| | Mean | 95% interval |
|---|---|---|
| Incremental cost | €9,730 | €5,037 to €14,156 |
| Incremental QALYs | 0.705 | 0.170 to 1.263 |
| ICER (mean cost / mean QALY) | €13,796 | |

| Threshold (€/QALY) | 10,000 | 20,000 | 50,000 | 80,000 |
|---|---|---|---|---|
| P(cost-effective) | 10% | 85% | 98% | 99% |

![Cost-effectiveness plane](output/ce_plane.png)

![Cost-effectiveness acceptability curve](output/ceac.png)

### Value of information

EVPI per patient: **€345 at €20,000/QALY** and **€97 at €50,000/QALY**. This covers only the parameter uncertainty in the PSA. It does not capture structural uncertainty, especially about the duration of the mortality benefit, which is explored in the scenarios.

![EVPI](output/evpi.png)

### Scenario analyses

| Scenario | Incremental cost (€) | Incremental QALYs | ICER (€/QALY) |
|---|---|---|---|
| Base case | 9,773 | 0.7184 | 13,603 |
| No discounting | 12,306 | 0.8395 | 14,659 |
| Time horizon 1 year (trial duration) | 894 | 0.0080 | 112,013 |
| Time horizon 15 years (halfway) | 8,733 | 0.5717 | 15,275 |
| HR death after admission 3.15 (Solomon et al., Table 2) | 9,792 | 0.7142 | 13,710 |
| Telemonitoring cost €114/month (Sydow et al. 2022) | 7,674 | 0.7184 | 10,682 |
| Telemonitoring cost €274/month (Mokri et al. high-cost scenario) | 21,104 | 0.7184 | 29,375 |
| HF admission rate 0.30 | 11,213 | 0.7127 | 15,733 |
| HF admission rate 0.69 | 8,330 | 0.7236 | 11,511 |
| Effect wanes over 3 years (100%, 70%, 30%, then 0%), monitoring continues | 10,232 | 0.1886 | 54,237 |

The healthcare-perspective scenario required by the guideline is identical to the base case, which already uses that perspective. Scenarios are deterministic.

---

## Validation

`R/validation.R` runs five automated tests that stop with an error if any fails:

1. **No effect, no cost:** both arms give identical costs and QALYs.
2. **No effect, with cost:** telemonitoring adds cost and no QALYs.
3. **Admission effect only:** telemonitoring saves money and gains a few QALYs.
4. **Survival below the general population** (Zorginstituut 2024, section 4.5): life expectancy from age 70 is 15.95 years in the general Dutch population (CBS 2025), 8.41 with telemonitoring and 7.21 with usual care. Telemonitored patients' survival stays below the general population in every cycle.
5. **Calibration hits its targets,** including at the bounds of the input ranges.

**Internal validation:** the usual-care year-1 death rate equals the TIM-HF2 input (11.34 per 100 person-years) by construction; 10.7% of the cohort dies in year 1.

**Code verification:** the base case, one-way analysis and scenarios were reproduced to the euro in an independent Python implementation.

**Cross-validation** against Mokri et al. 2025 (Dutch Markov model, same Cochrane RRs, TEN-HMS population):

| | This model | Mokri et al. (NL) |
|---|---|---|
| Discounted life-years, usual care | 6.62 | 3.43 |
| Discounted life-years gained | 1.02 (0.27 with waning) | 0.38 |
| ICER, healthcare perspective | €13,603 | €12,977 |

The difference in life-years reflects a sicker TEN-HMS population (admission within 6 weeks, LVEF below 40%) and Mokri et al.'s waning effect. With the same waning assumption, the life-years gained here (0.27) approach theirs. The similar ICERs arise from different combinations of costs and effects, so they should not be read as agreement.

No external validation against data not used as inputs was performed.

---

## Deviations from the Dutch reference case (Zorginstituut 2024)

| Requirement | This model |
|---|---|
| Societal perspective | Healthcare perspective; no productivity, informal-care or patient costs |
| Future medical costs in life-years gained, related and unrelated | Not included |
| EQ-5D-5L with Dutch tariff | EQ-5D-3L utilities from TEN-HMS (via Mokri et al.) |
| Base case from the probabilistic analysis | Both reported; the probabilistic ICER is close to the deterministic one |
| Scenario analyses based on the probabilistic analysis | Scenarios are deterministic |
| Population EVPI and EVPPI | Per-patient EVPI only |
| Systematic literature review for effectiveness | Effects taken from an existing Cochrane review |

---

## Limitations

- **Duration of effect.** The base case assumes the trial-period benefit persists for life. This is the main determinant of cost-effectiveness and is not supported by long-term data.
- **Constant HF excess mortality.** Excess risk is kept constant with age and time since diagnosis; only background mortality changes.
- **Hosp state lasts one month.** Elevated risk after an admission is limited to that month, whereas Solomon et al. show excess risk declining over about two years.
- **Relative risks applied as rate ratios,** a common simplification when events are not very frequent.
- **Mixed sources.** Baseline risks come from TIM-HF2 (Germany), effects from a Cochrane meta-analysis and costs and utilities from a Dutch model based on TEN-HMS. Populations and settings differ.
- **Two calibrated or derived inputs** (admission rate, readmission HR) rest on back-calculations rather than direct measurements.
- **Fixed sex mix** (69% male) at all ages, although cohorts become more female with age.
- **Utility decrement** for an admission is applied only in the admission month (permanent in Mokri et al.).
- **Telemonitoring cost.** Sydow et al. report two different annual intervention costs (€1,366.37 in Table 2 and €1,413.54 in the text); the scenarios cover a wider range.

---

## How to run

Requirements: R (4.3 or later) with `ggplot2` and `scales`. `cbsodataR` is needed only to re-download the CBS life tables.

1. Open `hf-telemonitoring-markov.Rproj` in RStudio.
2. Run the scripts in this order:

| Script | What it does |
|---|---|
| `R/background_mortality.R` | Optional: rebuilds `data/background_mortality_nl_2025.csv` from CBS (already included) |
| `R/hf_markov.R` | Base-case model and results |
| `R/validation.R` | Five validation tests |
| `R/sensitivity.R` | Tornado diagram, PSA, CE plane, CEAC, EVPI (takes a few minutes) |
| `R/scenarios.R` | Scenario analyses, saved to `output/scenarios.csv` |

The PSA uses a fixed seed (`set.seed(2026)`), so results are reproducible.

## Repository structure

```
hf-telemonitoring-markov/
├── R/
│   ├── hf_markov.R              model, calibration and base case
│   ├── validation.R             automated validation tests
│   ├── sensitivity.R            one-way, probabilistic and EVPI analyses
│   ├── scenarios.R              scenario analyses
│   └── background_mortality.R   CBS life-table processing
├── data/
│   └── background_mortality_nl_2025.csv
└── output/                      figures and scenario table
```

---


## Licence

Code is released under the [MIT licence](LICENSE.md). If you use or adapt this model, please cite:
Memon MM. Cost-effectiveness of home telemonitoring for heart failure: a Markov cohort model in R (v1.0.0). Zenodo; 2026. https://doi.org/10.5281/zenodo.25535011

## References

1. Alarid-Escudero F, Krijkamp EM, Enns EA, et al. An introductory tutorial on cohort state-transition models in R using a cost-effectiveness analysis example. *Med Decis Making* 2023;43(1):3–20.
2. Inglis SC, Clark RA, Dierckx R, Prieto-Merino D, Cleland JGF. Structured telephone support or non-invasive telemonitoring for patients with heart failure. *Cochrane Database Syst Rev* 2015;(10):CD007228.
3. Koehler F, Koehler K, Deckwart O, et al. Efficacy of telemedical interventional management in patients with heart failure (TIM-HF2): a randomised, controlled, parallel-group, unmasked trial. *Lancet* 2018;392:1047–57.
4. Sydow H, Prescher S, Koehler F, et al. Cost-effectiveness of noninvasive telemedical interventional management in patients with heart failure: health economic analysis of the TIM-HF2 trial. *Clin Res Cardiol* 2022;111:1231–44.
5. Mokri H, van Baal P, Rutten-van Mölken M. The impact of different perspectives on the cost-effectiveness of remote patient monitoring for patients with heart failure in different European countries. *Eur J Health Econ* 2025;26:71–85.
6. Solomon SD, Dobson J, Pocock S, et al. Influence of nonfatal hospitalization for heart failure on subsequent mortality in patients with chronic heart failure. *Circulation* 2007;116:1482–7.
7. Salimian S, Virani SA, Roston TM, et al. Impact of the method of calculating 30-day readmission rate after hospitalization for heart failure. Data from the VancOuver CoastAL Acute Heart Failure (VOCAL-AHF) registry. *Eur Heart J Qual Care Clin Outcomes* 2024;10:523–30.
8. Zorginstituut Nederland. Guideline for economic evaluations in healthcare (2024 version). Diemen: Zorginstituut Nederland; 2024.
9. Statistics Netherlands (CBS). Levensverwachting; geslacht, leeftijd (per jaar en periode van vijf jaren), table 37360ned. StatLine; accessed December 2026. Licence CC BY 4.0.

Grustam et al. (telemonitoring cost) and Kansal et al. (utility decrement) are cited as reported in Mokri et al. 2025.

## Acknowledgements

Model structure adapted from the DARTH workgroup's introductory cohort state-transition tutorial ([DARTH-git/cohort-modeling-tutorial-intro](https://github.com/DARTH-git/cohort-modeling-tutorial-intro)).

Model development was supported by an AI assistant (Claude, Anthropic), which helped with code drafting, literature retrieval and independent re-calculation of results. All code, inputs, sources and results were checked by the author, who takes full responsibility for the work.
