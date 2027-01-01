library(survival)
library(ggplot2)

arms <- c("Control", "Active")
days_per_month <- 30.4375
risk_months <- seq(0, 20, 4)

# 모형에는 배정군만 넣고, 무작위 배정에 쓴 네 층마다 기저 위험률을 따로 둔다.
fit_cox <- function(x) {
  x$active <- as.integer(x$TRT01P == "Active")
  coxph(Surv(AVAL, 1 - CNSR) ~ active + strata(ECOG, REGION),
        data = x, ties = "efron", x = TRUE)
}

# 단일 시험과 반복 시험에서 같은 층화 로그순위 검정을 쓴다.
stratified_logrank <- function(x) {
  lr <- survdiff(Surv(AVAL, 1 - CNSR) ~ TRT01P + strata(ECOG, REGION), data = x)
  c(logrank_chisq = lr$chisq, logrank_p = pchisq(lr$chisq, 1, lower.tail = FALSE))
}

compare_arms <- function(x, fit, ph) {
  beta <- unname(coef(fit))
  se <- sqrt(vcov(fit)[1, 1])
  delta <- qnorm(0.975) * se
  c(log_hr = beta, se = se, hr = exp(beta), hr_lcl = exp(beta - delta),
    hr_ucl = exp(beta + delta), stratified_logrank(x), ph_p = ph$table[1, "p"])
}

# 중앙값은 곡선이 0.5 이하가 되는 첫 시점이다. 신뢰한계도 같은 방식으로 읽는다.
km_summary <- function(x) {
  km <- survfit(Surv(AVAL, 1 - CNSR) ~ 1, data = x, conf.type = "log-log")
  # 누적 곱의 반올림 오차로 정확히 절반인 시점을 건너뛰지 않도록 한다.
  crossing <- function(y) km$time[which(y <= 0.5 + 1e-12)[1]] / days_per_month
  risk <- vapply(risk_months, function(m) sum(x$AVAL >= m * days_per_month), integer(1))
  names(risk) <- paste0("risk_", risk_months)
  stats <- c(n = nrow(x), events = sum(1 - x$CNSR), censored = sum(x$CNSR),
             median = crossing(km$surv), median_lcl = crossing(km$lower),
             median_ucl = crossing(km$upper), risk)
  curve <- data.frame(month = c(0, km$time / days_per_month), probability = c(1, km$surv))
  list(stats = stats, curve = curve, risk = data.frame(month = risk_months, count = unname(risk)))
}

# 같은 사람에게 같은 이상사례가 여러 번 나타나도 항목별로 한 번만 센다.
safety_summary <- function(safety, ae) {
  events <- ae[ae$TRTEMFL == "Y" & ae$USUBJID %in% safety$USUBJID, ]
  people <- function(rows) length(unique(events$USUBJID[rows]))
  counts <- c(any = length(unique(events$USUBJID)), grade3plus = people(events$AETOXGR >= 3),
              fatigue = people(events$AEDECOD == "Fatigue"), nausea = people(events$AEDECOD == "Nausea"),
              rash = people(events$AEDECOD == "Rash"))
  pct <- 100 * counts / nrow(safety)
  names(pct) <- paste0(names(counts), "_pct")
  c(n = nrow(safety), counts, pct)
}

trial_results <- function(adam) {
  rows <- curves <- risks <- ph <- list()
  add <- function(section, arm, values) {
    rows[[length(rows) + 1L]] <<- data.frame(section, arm, statistic = names(values),
                                             value = unname(values))
  }
  subjects <- adam$ADSL
  for (arm in arms) {
    x <- subjects[subjects$TRT01P == arm, ]
    add("DEMOG", arm, c(n = nrow(x), age_mean = mean(x$AGE), age_sd = sd(x$AGE),
                        female = sum(x$SEX == "F"), ecog1 = sum(x$ECOG == 1), west = sum(x$REGION == "West")))
    add("DISPOSITION", arm, c(randomized = nrow(x), treated = sum(x$SAFFL == "Y"),
                              untreated = sum(x$SAFFL == "N"), death = sum(x$EOSSTT == "DEATH"),
                              withdrawal = sum(x$EOSSTT == "WITHDRAWAL"), ongoing = sum(x$EOSSTT == "ONGOING")))
    safety <- subjects[subjects$SAFFL == "Y" & subjects$TRT01A == arm, ]
    add("TEAE", arm, safety_summary(safety, adam$ADAE))
  }
  for (endpoint in c("PFS", "OS")) {
    x <- adam$ADTTE[adam$ADTTE$PARAMCD == endpoint, ]
    fit <- fit_cox(x)
    ph[[endpoint]] <- cox.zph(fit, transform = "km")
    add(endpoint, "Active vs Control", compare_arms(x, fit, ph[[endpoint]]))
    for (arm in arms) {
      km <- km_summary(x[x$TRT01P == arm, ])
      add(endpoint, arm, km$stats)
      key <- paste(endpoint, arm)
      curves[[key]] <- data.frame(endpoint, arm, km$curve)
      risks[[key]] <- data.frame(endpoint, arm, km$risk)
    }
  }
  list(numbers = do.call(rbind, rows), curves = do.call(rbind, curves),
       risks = do.call(rbind, risks), ph = ph)
}

write_plots <- function(results) {
  # 선 종류를 달리하고 각 곡선과 같은 시간축에 위험집합 수를 놓는다.
  labels <- c(OS = "Overall survival", PFS = "Progression-free survival")
  plot <- ggplot(results$curves, aes(month, probability, linetype = arm, colour = arm)) +
    geom_step(linewidth = 0.85) +
    geom_text(data = results$risks, inherit.aes = FALSE, size = 3.6,
              aes(month, ifelse(arm == "Control", -0.26, -0.40), label = count)) +
    facet_wrap(~factor(endpoint, levels = c("PFS", "OS")), labeller = as_labeller(labels)) +
    scale_colour_manual(NULL, breaks = arms, values = c(Control = "#222222", Active = "#16638A")) +
    scale_linetype_manual(NULL, breaks = arms, values = c(Control = "solid", Active = "dashed")) +
    scale_y_continuous(NULL, breaks = c(-0.4, -0.26, -0.12, 0, 0.25, 0.5, 0.75, 1),
                       labels = c("Active", "Control", "At risk", "0%", "25%", "50%", "75%", "100%")) +
    scale_x_continuous("Months since randomization", breaks = seq(0, 24, 4), limits = c(0, 24)) +
    theme_classic(base_size = 12) +
    theme(legend.position = "top", strip.background = element_blank(),
          strip.text = element_text(face = "bold"), axis.text = element_text(colour = "black"))
  ggsave("output/km.png", plot, width = 10, height = 5, dpi = 300)

  png("output/ph.png", width = 10, height = 4, units = "in", res = 300)
  on.exit(dev.off())
  par(mfrow = c(1, 2), mar = c(4.5, 4.5, 2, 1))
  for (endpoint in names(results$ph)) {
    plot(results$ph[[endpoint]], main = endpoint, xlab = "Time (days, KM scale)",
         ylab = "Treatment coefficient over time, beta(t)")
    abline(h = 0, col = "grey45", lty = 3)
  }
}

write_tables <- function(numbers) {
  # CSV와 같은 값을 쓰되 표에서만 반올림한다. 추정되지 않은 중앙값은 NR로 남긴다.
  cells <- function(section, arm) {
    x <- numbers[numbers$section == section & numbers$arm == arm, ]
    setNames(x$value, x$statistic)
  }
  table_lines <- function(title, labels, get_values) {
    c(paste0("## ", title), "", "| Measure | Control | Active |", "|---|---:|---:|",
      sprintf("| %s | %s | %s |", labels, get_values("Control"), get_values("Active")), "")
  }
  demo <- table_lines("Demographics (ITT)", c("N", "Age in years, mean (SD)", "Female", "ECOG 1", "West"),
                      function(arm) {
                        d <- cells("DEMOG", arm)
                        c(d["n"], sprintf("%.1f (%.1f)", d["age_mean"], d["age_sd"]), d[c("female", "ecog1", "west")])
                      })
  flow <- table_lines("Disposition (ITT)", c("Randomized", "Treated", "Untreated", "Died", "Withdrew", "Ongoing"),
                      function(arm) {
                        d <- cells("DISPOSITION", arm)
                        d[c("randomized", "treated", "untreated", "death", "withdrawal", "ongoing")]
                      })
  terms <- c("any", "grade3plus", "fatigue", "nausea", "rash")
  safety <- table_lines("Treatment-emergent adverse events (Safety)",
                        c("N", "Any", "Grade 3 or higher", "Fatigue", "Nausea", "Rash"), function(arm) {
                          x <- cells("TEAE", arm)
                          c(x["n"], sprintf("%d (%.1f%%)", x[terms], x[paste0(terms, "_pct")]))
                        })
  pvalue <- function(p) if (p < 0.001) "<0.001" else sprintf("%.3f", p)
  interval <- function(x) {
    text <- ifelse(is.na(x), "NR", sprintf("%.2f", x))
    sprintf("%s (%s, %s)", text[1], text[2], text[3])
  }
  endpoint_lines <- function(endpoint) {
    tab <- table_lines(paste(endpoint, "(ITT)"), c("N", "Events", "Censored", "Median months (95% CI)"),
                       function(arm) {
                         x <- cells(endpoint, arm)
                         c(x[c("n", "events", "censored")], interval(x[c("median", "median_lcl", "median_ucl")]))
                       })
    x <- cells(endpoint, "Active vs Control")
    c(tab, sprintf("Active vs Control: stratified HR (95%% CI) %s. Stratified log-rank p: %s. PH test p: %s.",
                   interval(x[c("hr", "hr_lcl", "hr_ucl")]), pvalue(x["logrank_p"]), pvalue(x["ph_p"])), "")
  }
  writeLines(c("# Simulated trial", "", "Counts are participants. NR means not reached.", "", demo, flow,
               endpoint_lines("PFS"), endpoint_lines("OS"), safety), "output/tables.md")
}
