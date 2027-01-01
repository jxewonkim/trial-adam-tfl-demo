library(testthat)
source("R/02_adam.R")
source("R/03_tfl.R")

# 무작위 배정일을 0일로 두고 60일까지의 기록만 분석한다. 입력 순서는 날짜순이 아니다.
day <- as.Date("2025-01-01")
example <- list(
  DM = data.frame(USUBJID = LETTERS[1:8], RANDDTC = day, ARM = "Control", AGE = 65L,
                  SEX = "F", ECOG = 0L, REGION = "East"),
  EX = data.frame(USUBJID = c("A", "B", "A", "A"), EXSTDTC = day + c(10, 61, 1, 61),
                  EXTRT = "Control"),
  DS = data.frame(USUBJID = c("C", "D", "D", "E", "F", "H"),
                  DSSTDTC = day + c(45, 61, 40, 60, 40, 59),
                  DSDECOD = c("DEATH", "DEATH", "CONTACT", "DEATH", "DEATH", "WITHDRAWAL")),
  RS = data.frame(USUBJID = c("A", "A", "A", "A", "B", "B", "D", "D", "E", "E", "F", "H", "H", "H"),
                  RSDTC = day + c(42, 30, 30, 10, 0, 15, 61, 20, 60, 60, 20, 10, 20, 50),
                  RSSTRESC = c("NE", "PR", "NE", "CR", "SD", "NE", "PD", "SD", "PD", "SD", "PD", "NE", "NE", "PD")),
  AE = data.frame(USUBJID = c(rep("A", 5), "B"), AESEQ = c(1:5, 1),
                  AESTDTC = day + c(0, 1, 40, 41, 61, 50), AEDECOD = "Rash", AETOXGR = 3L)
)
adam <- derive_adam(example, day + 60)
pfs <- subset(adam$ADTTE, PARAMCD == "PFS")
os <- subset(adam$ADTTE, PARAMCD == "OS")

test_that("PFS uses the last evaluable scan, but NE can establish life for OS", {
  expect_equal(pfs$AVAL[1], 31)
  expect_equal(pfs$CNSR[1], 1)
  expect_equal(os$AVAL[1], 43)
  expect_equal(os$CNSR[1], 1)
})

test_that("baseline plus NE or no record at all gives day-one censoring", {
  expect_equal(pfs$AVAL[c(2, 7)], c(1, 1))
  expect_equal(pfs$CNSR[c(2, 7)], c(1, 1))
  expect_equal(os$AVAL[c(2, 7)], c(51, 1))
})

test_that("death counts even without scans, and PD survives two missed assessments", {
  expect_equal(pfs$AVAL[c(3, 8)], c(46, 51))
  expect_equal(pfs$CNSR[c(3, 8)], c(0, 0))
  expect_equal(os$AVAL[8], 60)
  expect_equal(os$CNSR[8], 1)
})

test_that("neither PD nor death after cutoff replaces a censor date", {
  expect_equal(pfs$AVAL[4], 21)
  expect_equal(os$AVAL[4], 41)
  expect_equal(c(pfs$CNSR[4], os$CNSR[4]), c(1, 1))
})

test_that("PD beats a same-day death at cutoff and an earlier PD beats later death", {
  expect_equal(pfs$EVNTDESC[5:6], c("PD", "PD"))
  expect_equal(pfs$AVAL[5:6], c(61, 21))
  expect_equal(os$AVAL[5:6], c(61, 41))
  expect_equal(os$CNSR[5:6], c(0, 0))
})

test_that("TEAE includes first dose and last dose plus 30, but not plus 31", {
  ae <- subset(adam$ADAE, USUBJID == "A")
  expect_equal(ae$AESEQ, 1:4)
  expect_equal(ae$TRTEMFL, c("N", "Y", "Y", "N"))
})

test_that("a post-cutoff dose does not qualify for Safety; repeat events count once", {
  expect_equal(adam$ADSL$USUBJID[adam$ADSL$SAFFL == "Y"], "A")
  expect_true(is.na(adam$ADSL$TRT01A[2]))
  expect_equal(adam$ADAE$TRTEMFL[adam$ADAE$USUBJID == "B"], "N")
  s <- safety_summary(subset(adam$ADSL, SAFFL == "Y"), adam$ADAE)
  expect_equal(unname(s[c("n", "any", "grade3plus", "rash", "rash_pct")]), c(1, 1, 1, 1, 100))
})

test_that("KM includes same-day censors at risk and uses the start of a 50% plateau", {
  km <- km_summary(data.frame(AVAL = c(10, 10, 10, 130), CNSR = c(0, 0, 1, 0)))
  expect_equal(km$curve$probability[2], 0.5)
  expect_equal(unname(km$stats["median"]), 10 / 30.4375)
  expect_equal(unname(km$stats["risk_4"]), 1)
})

test_that("KM keeps the first exact half after multiplying successive survival fractions", {
  # 24명 중 매일 한 명씩 사건이 발생하면 12일째 생존확률은 (23/24) * ... * (12/13) = 1/2이다.
  km <- km_summary(data.frame(AVAL = 1:24, CNSR = 0L))
  expect_equal(unname(km$stats["median"]), 12 / 30.4375)
})

test_that("the log-rank test combines event scores across joint ECOG and region strata", {
  # 네 층마다 시험군 1명, 대조군 2명 중 사건 1건이다. 시험군 사건은 첫 층과 넷째 층에서 나온다.
  x <- data.frame(AVAL = c(1, 5, 5, 5, 2, 5, 5, 3, 5, 4, 5, 5),
                  TRT01P = rep(c("Active", "Control", "Control"), 4),
                  ECOG = rep(0:1, each = 6), REGION = rep(c("East", "West"), each = 3, times = 2))
  x$CNSR <- as.integer(x$AVAL == 5)
  fit <- fit_cox(x)
  comparison <- compare_arms(x, fit, cox.zph(fit))
  # 관측값과 기대값의 차이는 2 - 4/3, 분산 합은 4 * (1/3) * (2/3)이다.
  expect_equal(unname(comparison["logrank_chisq"]), (2 - 4/3)^2 / (8/9))
})

test_that("the stratified Efron HR uses Control as reference", {
  # 첫 층의 동시 사건 두 건은 부분우도 h/((h+2)*(h/2+1.5))를 준다. 둘째 층은 한 군뿐이다.
  x <- data.frame(AVAL = c(1, 1, 2, 3, 3), CNSR = c(0, 0, 1, 1, 1),
                  TRT01P = c("Active", "Control", "Control", "Active", "Active"),
                  ECOG = c(0, 0, 0, 1, 1), REGION = "East")
  expect_equal(unname(exp(coef(fit_cox(x)))), sqrt(6), tolerance = 1e-6)
})
