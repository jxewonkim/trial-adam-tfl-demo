# From simulated trial records to survival and safety tables

[![test](https://github.com/jxewonkim/trial-adam-tfl-demo/actions/workflows/test.yml/badge.svg?branch=main)](https://github.com/jxewonkim/trial-adam-tfl-demo/actions/workflows/test.yml)

The simulation set the hazard ratio (HR) for progression or death to 0.70. The trial estimate was 0.71 (95% CI 0.56 to 0.89).

| Outcome | Control | Active | Active vs Control, HR (95% CI) |
|---|---:|---:|---:|
| Progression-free survival, median months | 7.39 | 9.23 | 0.71 (0.56, 0.89) |
| Overall survival, median months | 14.49 | 20.14 | 0.77 (0.58, 1.03) |

Progression is recorded at the next readable scan. In both arms, the median for progression-free survival (PFS) fell on a scheduled visit, later than the median based on the simulated event times.

The simulation applied the same HR of 0.70 to death. Overall survival is descriptive. It had fewer events than PFS, and its confidence interval includes 0.70.

![Kaplan-Meier curves with numbers at risk by treatment arm](output/km.png)

- What it is: a practice example using simulated records only. CDISC-style structure, not checked with a CDISC validator.
- How it was made: Built with AI coding agents.
- Dependencies: R, `survival`, `ggplot2` and `testthat`.

## Which records count?

All 400 randomized participants enter the survival analyses. The [safety table](output/tables.md) excludes those who never received a dose: 5 in Control and 14 in Active. Everyone had the same chance of missing treatment, so this imbalance arose by chance. Both arms used the same adverse event generator. Differences in counts reflect random variation and time at risk, not a simulated toxicity effect.

PFS ends at the first recorded progression or death. Without an event, follow-up ends at the last evaluable scan or at randomization if there was none. The Cox models and log-rank tests use the randomization strata: ECOG performance status and region.

To keep the example small, [DM](data/sdtm/DM.csv) holds the randomization date, ECOG and region. [ADTTE](data/adam/ADTTE.csv) identifies endpoints with `PARAMCD` alone, without a separate `PARAM` label.

## How close was the estimate across trials?

In [500 further trials](output/simulation.csv), the estimated log HR bias (0.0047) was smaller than its Monte Carlo standard error (0.0051). We saw no clear evidence of bias. The 95% intervals covered the true HR in 95.8% of trials. This example counts events even after missed visits and does not model treatment switching.

## How to run

From the repository root, run:

```sh
Rscript run_all.R
Rscript tests/test_trial.R
```

The first command regenerates the data, [unrounded results](output/results_r.csv), tables, figures and simulation summary. See the [analysis plan](docs/SAP.md) and [variable definitions](docs/adam_spec.csv) for the exact rules.
