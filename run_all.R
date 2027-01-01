source("R/01_simulate.R")
source("R/02_adam.R")
source("R/03_tfl.R")

write_domains <- function(domains, folder) {
  dir.create(folder, recursive = TRUE, showWarnings = FALSE)
  for (name in names(domains)) {
    write.csv(domains[[name]], file.path(folder, paste0(name, ".csv")), row.names = FALSE, na = "")
  }
}

# 저장한 원천 CSV를 다시 읽는다. 분석에는 모의자료를 만들 때 쓴 잠재 진행일이 없다.
read_domain <- function(name) {
  x <- read.csv(file.path("data/sdtm", paste0(name, ".csv")), na.strings = "")
  dates <- endsWith(names(x), "DTC")
  x[dates] <- lapply(x[dates], as.Date)
  x
}

audit <- function(data) {
  dm <- data$DM
  stopifnot(!anyDuplicated(dm$USUBJID), all(dm$RANDDTC <= cutoff), all(dm$AGE %in% 40:85),
            all(dm$SEX %in% c("F", "M")), all(dm$ECOG %in% 0:1), all(dm$REGION %in% c("East", "West")),
            all(dm$ARM %in% arms), all(data$AE$AETOXGR %in% 1:4),
            all(data$AE$AEDECOD %in% c("Fatigue", "Nausea", "Rash")),
            !anyDuplicated(data$AE[c("USUBJID", "AESEQ")]),
            all(data$EX$EXTRT == dm$ARM[match(data$EX$USUBJID, dm$USUBJID)]),
            all(data$DS$DSDECOD %in% c("CONTACT", "DEATH", "WITHDRAWAL")),
            all(data$RS$RSSTRESC %in% c("CR", "PR", "SD", "PD", "NE")))
  final <- data$DS[data$DS$DSDECOD != "CONTACT", ]
  for (name in names(data)) {
    x <- data[[name]]
    day <- x[[which(endsWith(names(x), "DTC"))]]
    end <- final$DSSTDTC[match(x$USUBJID, final$USUBJID)]
    cat(sprintf("%s: %d x %d, %d after cutoff\n", name, nrow(x), ncol(x), sum(day > cutoff)))
    for (field in names(x)) {
      v <- x[[field]]
      span <- if (is.character(v)) paste(length(unique(v)), "levels") else paste(range(v), collapse = " to ")
      cat(sprintf("  %s: %s, %s, %d missing\n", field, class(v), span, sum(is.na(v))))
    }
    stopifnot(!anyNA(x), all(day >= dm$RANDDTC[match(x$USUBJID, dm$USUBJID)]),
              all(is.na(end) | day <= end))
  }
}

# 각 반복에서도 같은 방문, 검열, 배정군 비교 규칙을 사용한다. 실패한 적합을 빼지 않는다.
repeat_pfs <- function(reps) {
  estimates <- replicate(reps, {
    x <- derive_adam(simulate_trial(), cutoff)$ADTTE
    pfs <- x[x$PARAMCD == "PFS", ]
    fit <- fit_cox(pfs)
    beta <- unname(coef(fit))
    se <- sqrt(vcov(fit)[1, 1])
    stopifnot(is.finite(beta), is.finite(se), se > 0)
    c(n = nrow(pfs), beta = beta, covered = abs(beta - log(latent_hr)) <= qnorm(0.975) * se,
      events = sum(pfs$CNSR == 0), rejected = stratified_logrank(pfs)[["logrank_p"]] < 0.05)
  })
  # 시험 간 추정치의 변동과 반복 횟수가 유한해서 생기는 오차를 구분한다.
  avg <- mean(estimates["beta", ])
  empirical_sd <- sd(estimates["beta", ])
  coverage <- mean(estimates["covered", ])
  data.frame(replicates = reps, n_per_trial = unique(estimates["n", ]), latent_hr = latent_hr,
             mean_log_hr = avg, bias_log_hr = avg - log(latent_hr), coverage = coverage,
             sd_log_hr = empirical_sd, mcse_bias = empirical_sd / sqrt(reps),
             mcse_coverage = sqrt(coverage * (1 - coverage) / reps),
             mean_pfs_events = mean(estimates["events", ]), logrank_power = mean(estimates["rejected", ]))
}

options(warn = 2)
dir.create("output", showWarnings = FALSE)
set.seed(20270101)
source_data <- simulate_trial()
write_domains(source_data, "data/sdtm")
sdtm <- lapply(setNames(names(source_data), names(source_data)), read_domain)
audit(sdtm)
adam <- derive_adam(sdtm, cutoff)
write_domains(adam, "data/adam")
results <- trial_results(adam)
write.csv(results$numbers, "output/results_r.csv", row.names = FALSE, na = "")
write_tables(results$numbers)
write_plots(results)
set.seed(20270102)
simulation <- repeat_pfs(500)
write.csv(simulation, "output/simulation.csv", row.names = FALSE)
print(simulation)
# 실행 환경에서 개인 컴퓨터의 라이브러리 경로는 제외한다.
info <- sessionInfo()
info$BLAS <- info$LAPACK <- NULL
writeLines(capture.output(print(info)), "output/sessionInfo.txt")
