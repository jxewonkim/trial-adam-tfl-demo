cutoff <- as.Date("2026-12-31")
latent_hr <- 0.70

simulate_trial <- function() {
  # 각 층에 100명을 등록일 순으로 놓고 네 명마다 두 명씩 무작위 배정한다.
  n <- 400L
  id <- sprintf("S%03d", seq_len(n))
  ecog <- rep(0:1, each = 200)
  region <- rep(c("East", "West"), each = 100, times = 2)
  start <- as.Date("2025-01-01") + sample(0:364, n, replace = TRUE)
  enrollment <- order(ecog, region, start, id)
  arm <- character(n)
  arm[enrollment] <- replicate(n / 4, sample(c("Control", "Control", "Active", "Active")))
  dm <- data.frame(USUBJID = id, RANDDTC = start, ARM = arm,
                   AGE = sample(40:85, n, TRUE), SEX = sample(c("F", "M"), n, TRUE),
                   ECOG = ecog, REGION = region)

  # 서로 독립인 진행과 사망 중 먼저 일어나는 사건의 위험률은 두 위험률의 합이다.
  rate <- log(2) / 240 * 1.4^ecog * 1.15^(region == "West") * latent_hr^(arm == "Active")
  progression <- start + ceiling(rexp(n, 0.6 * rate))
  death <- start + ceiling(rexp(n, 0.4 * rate))
  withdrawal <- start + ceiling(rexp(n, 0.08 / 365))
  end <- pmin(death, withdrawal, as.Date("2027-03-31"))
  status <- ifelse(end == death, "DEATH", ifelse(end == withdrawal, "WITHDRAWAL", "CONTACT"))
  ongoing <- end > cutoff
  ds <- data.frame(USUBJID = c(id[ongoing], id),
                   DSSTDTC = c(rep(cutoff, sum(ongoing)), end),
                   DSDECOD = c(rep("CONTACT", sum(ongoing)), status))

  # 판독 불가라면 다음 방문에서야 진행을 확인할 수 있다. 첫 PD 뒤에는 검사를 멈춘다.
  scans <- as.integer(end - start) %/% 56L
  scans[runif(n) < 0.03] <- 0L
  i <- rep(seq_len(n), scans)
  visit <- start[i] + 56 * sequence(scans)
  response <- sample(c("CR", "PR", "SD"), length(i), TRUE, c(0.1, 0.3, 0.6))
  response[visit >= progression[i]] <- "PD"
  response[runif(length(i)) < 0.08] <- "NE"
  pd <- response == "PD"
  first_pd <- visit[pd][match(seq_len(n), i[pd])]
  stop_day <- pmin(end, first_pd, na.rm = TRUE)
  keep <- visit <= stop_day[i]
  rs <- data.frame(USUBJID = id[i[keep]], RSDTC = visit[keep], RSSTRESC = response[keep])

  # 4%는 미투여로 두고 나머지는 28일마다 투여한다. 이상사례는 투여와 별도로 만든다.
  doses <- as.integer(stop_day - start) %/% 28L + 1L
  doses[runif(n) < 0.04] <- 0L
  i <- rep(seq_len(n), doses)
  ex <- data.frame(USUBJID = id[i], EXSTDTC = start[i] + 28 * (sequence(doses) - 1),
                   EXTRT = arm[i])
  i <- rep(seq_len(n), each = 2)
  onset <- start[i] + sample(0:450, length(i), TRUE)
  ae <- data.frame(USUBJID = id[i], AESEQ = rep(1:2, n), AESTDTC = onset,
                   AEDECOD = sample(c("Fatigue", "Nausea", "Rash"), length(i), TRUE),
                   AETOXGR = sample(1:4, length(i), TRUE, c(0.45, 0.35, 0.15, 0.05)))
  list(DM = dm, EX = ex, DS = ds, RS = rs, AE = ae[onset <= end[i], ])
}
