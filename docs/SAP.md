# Statistical analysis plan for a simulated trial

This is a practice example. CDISC-style structure, not checked with a CDISC validator. All records are synthetic. The primary question is how assignment to Active rather than Control affects recorded progression-free survival (PFS). Overall survival (OS) is descriptive. The target contrast is a common hazard ratio (HR) across randomization strata, regardless of treatment receipt or discontinuation. No multiplicity adjustment or confirmatory claim is planned.

## Design and input contract

Use seed 20270101 for the example. Randomize 400 participants, 100 per combination of ECOG performance status (0 or 1) and region (East or West). Within each combination, order by enrollment date, breaking ties by participant number. Randomly permute two Control and two Active assignments in each block of four. Enrollment is uniform over the calendar days of 2025. Age is uniform on integers 40 to 85; sex is sampled equally (F or M).

The latent daily PFS hazard is `log(2)/240 * 1.4^ECOG * 1.15^(REGION=West) * 0.70^(ARM=Active)`. Generate independent exponential times to progression and death with 60% and 40% of this rate, respectively. Both hazards have the same treatment multiplier, so the true within-stratum HR is 0.70 for both latent PFS and OS. OS is descriptive: in this example it had fewer events than PFS, and its 95% HR interval includes 0.70.

Generate independent withdrawal with daily rate `0.08/365`. Round each duration up to the next whole day. Follow through the earliest of death, withdrawal and 2027-03-31, in that tie order. Tumor assessments occur every 56 days from randomization until that end or the first recorded PD. Independently omit all scans for 3% of participants and make 8% of scheduled readings not evaluable (NE). Otherwise record PD at or after latent progression, or sample CR, PR or SD with probabilities 0.1, 0.3 and 0.6. Vital follow-up continues after PD. The assignment effect is simulated even in nonrecipients.

As a design check, 400 participants and a fixed calendar cutoff of 2026-12-31 yielded a mean of 296.2 PFS events and 85.8% power for the stratified log-rank test in the [repeated trials](../output/simulation.csv).

Each participant has a 4% chance of receiving no doses. Otherwise give the assigned treatment on randomization day and every 28 days through the earlier of recorded PD or end of follow-up, inclusive. For every treated participant, actual treatment equals assigned treatment. In both arms, generate two candidate adverse events per person, including nonrecipients. Sample onset offsets uniformly from 0 to 450 whole days after randomization, terms with equal probabilities and grades 1 to 4 with probabilities 0.45, 0.35, 0.15 and 0.05. Keep onsets through end of follow-up, not just through treatment stop. Keep the original draw order as AESEQ.

Read `data/sdtm/{DM,EX,DS,RS,AE}.csv`. All CSVs in this project have a UTF-8 header, comma separators, decimal points and blank missing fields. Dates are complete ISO `YYYY-MM-DD` calendar dates, not timestamps. Keep `USUBJID` as text and join all records by it. There are no missing source fields, partial dates, treatment switches or screen failures. Stop on invalid input; do not impute. Input columns in order:

| File | Columns and meaning |
|---|---|
| DM | USUBJID (unique), RANDDTC (randomization), ARM (Control or Active), AGE (completed years), SEX, ECOG, REGION |
| EX | USUBJID, EXSTDTC (one administered dose on that date), EXTRT (actual arm) |
| DS | USUBJID, DSSTDTC (status date), DSDECOD (CONTACT, WITHDRAWAL or DEATH). Ongoing participants have a contact on the cutoff date and a later record. |
| RS | USUBJID, RSDTC (assessment date), RSSTRESC (CR, PR, SD, PD or NE) |
| AE | USUBJID, AESEQ (integer sequence unique within person), AESTDTC (onset), AEDECOD (Fatigue, Nausea or Rash), AETOXGR (integer grade 1 to 4) |

## Derivations

Cutoff is **2026-12-31**, inclusive. Use only records from randomization through cutoff, by each domain's date above. Ignore later records, never move them to cutoff. Keep all randomized participants in the intention-to-treat (ITT) population by assigned arm. Safety includes only those with at least one EX dose in the window, by actual arm. For each AE in the window, treatment-emergent (TEAE) means onset on or after the first dose and at most 30 days after the last dose, including both boundaries. No imputation for nonrecipients or evaluation of worsening.

Write `data/adam/{ADSL,ADTTE,ADAE}.csv` using [the column dictionary](adam_spec.csv) in its listed order. ADSL has one row per participant. ADAE retains all eligible onsets, even outside the TEAE window. ADTTE has two rows per participant. Sort each dataset by USUBJID, then PFS before OS within ADTTE or ascending AESEQ within ADAE.

- PFS: take the earlier of first RS PD and first DS DEATH. If tied, use PD. Even a death without a prior scan counts. In the absence of an event, censor at the last CR, PR or SD strictly after randomization. If none, censor at randomization. NE neither counts as an assessment nor overrides an evaluable result. Same-day priority is PD, death, evaluable response, NE. A PD or death on randomization day counts. Treatment stop and withdrawal are not PFS events.
- OS: take first DS DEATH. Otherwise censor at the latest evidence of life: maximum of randomization, DS CONTACT or WITHDRAWAL, EX dose, RS assessment (including NE) and AE onset. For final disposition use DEATH if present, else WITHDRAWAL if present, else ONGOING.
- `CNSR=1` means censored; the event indicator is `1-CNSR`. Fit in inclusive days (`AVAL = ADT - STARTDT + 1`), including one day for same-day censoring. Divide by 30.4375 for display in months. See the dictionary for literal event and censor labels.

## Analysis and output contract

`output/results_r.csv` is the numerical reference for this single trial. Columns are `section,arm,statistic,value`. The first three identify a row uniquely. Row order does not matter. Write numbers before display rounding (up to 15 significant digits); leave nonestimable values blank. `arm` is Control or Active unless noted. Counts are people, proportions use the stated within-arm denominator and percentages are on the 0 to 100 scale.

| section | statistic and definition |
|---|---|
| DEMOG | ITT `n`, `age_mean`, `age_sd` (sample SD in years), `female`, `ecog1`, `west` (counts) |
| DISPOSITION | ITT `randomized`, `treated`, `untreated`, `death`, `withdrawal`, `ongoing` (counts; treatment and final status are separate partitions) |
| PFS, OS | ITT `n`, `events`, `censored`, `median`, `median_lcl`, `median_ucl` (last three in months); `risk_0`, `risk_4`, `risk_8`, `risk_12`, `risk_16`, `risk_20` count AVAL >= indicated month times 30.4375 |
| PFS, OS | For `arm=Active vs Control`: `log_hr`, `se` (model-based SE of log HR), `hr`, `hr_lcl`, `hr_ucl`, `logrank_chisq`, `logrank_p`, `ph_p` |
| TEAE | Safety `n`; `any`, `grade3plus` (any grade >=3), `fatigue`, `nausea`, `rash` (any grade of named term). Each is a unique-person count among TEAEs; also provide each count except n with suffix `_pct` for 100 times count divided by Safety n. A person can contribute to several terms. |

Use two-sided 95% intervals. Within each arm pool strata for Kaplan-Meier (KM) estimates. At each event day use the risk set just before events, with same-day censors still at risk. Multiply successive `1-d/n` factors. Use Greenwood `G = sum[d/(n*(n-d))]` and pointwise log-log bounds `exp(-exp(log(-log(S)) +/- z*sqrt(G)/abs(log(S))))`, plus for the lower bound, `z = qnorm(0.975)`. For the median and each confidence limit, take the **first** day the corresponding curve satisfies `y <= 0.5 + 1e-12`. The tolerance protects against rounding in successive products. Do not average across plateaus. Ignore undefined bounds at S=0 or 1. Report NR if no crossing.

Stratify both comparisons by the four joint ECOG and region levels. Use the ordinary log-rank test, not a Cox Wald p-value. Within each stratum and event day sum Active observed minus expected events (`dA - d*nA/n`) across days and strata, square the sum and divide by the sum of hypergeometric variances `d*(n-d)*nA*(n-nA)/(n^2*(n-1))` (zero if n=1). Use the upper tail of chi-square with 1 df. Fit a stratified Cox model with a separate baseline hazard per stratum, only one coefficient (Active=1, Control=0) and **Efron** ties, not the SAS PHREG default of Breslow. Exponentiate the coefficient and its Wald limits `beta +/- z*se`.

For `ph_p`, test a time-varying treatment effect by the 1 df score test for adding Active times `g(t)` to that model. Use pooled `g(t)=1-KM(t-)`, centered at its mean over events (one per failure), Efron ties, and the efficient information adjusting for the fitted treatment term. This is the KM transform in `survival::cox.zph`. In `output/ph.png`, points show scaled Schoenfeld residuals shifted by the fitted coefficient, the solid curve shows the smoothed treatment coefficient over time, dashed curves show plus or minus two standard errors, and the dotted line marks zero. Keep the planned model even if the effect varies and interpret it as a summary.

`output/tables.md` shows the demographic, disposition, endpoint and TEAE results. Show counts as integers, age and percentages to one decimal, months and HRs to two decimals, p-values to three decimals or `<0.001`, and NR for not reached. `output/km.png` shows both right-continuous KM curves per endpoint, starting at 1 at time zero, ending at each arm's last observation, with the listed risk counts. Both PNGs use 300 dpi. `output/sessionInfo.txt` records the R environment.

## Repeated trials and limitations

Starting with seed 20270102, draw 500 further trials sequentially from the same generator. Apply the same stratified Cox model and log-rank test to recorded PFS in each trial. Stop on a failed fit; do not select replicates. These trials are not recoverable from the single-trial CSVs. `output/simulation.csv` contains one unrounded summary row, in this column order:

| Column | Definition |
|---|---|
| `replicates`, `n_per_trial`, `latent_hr` | Number of trials R, participants per trial and true latent PFS HR |
| `mean_log_hr`, `bias_log_hr` | Mean fitted coefficient and that mean minus log of the latent HR |
| `coverage` | Fraction p of inclusive 95% Wald intervals containing the latent HR |
| `sd_log_hr` | Sample standard deviation of fitted coefficients across trials |
| `mcse_bias` | Monte Carlo standard error of bias, `sd_log_hr / sqrt(R)` |
| `mcse_coverage` | Monte Carlo standard error of coverage, `sqrt(p * (1 - p) / R)` |
| `mean_pfs_events` | Mean number of recorded PFS events per trial |
| `logrank_power` | Fraction of trials with a two-sided stratified log-rank p-value below 0.05 |

Recorded PD is delayed to a readable visit. Death can occur first. Missed scans can change both event recording and censoring. No rule censors events after two or more missed assessments. The observed HR need not equal the latent HR. This is a simple observation model, not an analysis of interval-censored progression. No new therapy, treatment switching or informative withdrawal mechanism is modeled.

## Planned independent comparison

A separate SAS implementation is planned from the source CSVs and these two specifications alone. Compare ADaM keys, fields and long result keys before comparing numeric values. Require exact agreement for text, dates, missingness and integer counts. Allow absolute differences up to 1e-8 for other descriptive values and 1e-6 for model and test statistics. Investigate discrepancies before changing definitions. Compare numerical inputs to displays, not formatting, image pixels, software versions or Monte Carlo draws.
