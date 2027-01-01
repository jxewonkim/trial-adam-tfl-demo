derive_adam <- function(sdtm, cutoff) {
  dm <- sdtm$DM
  dm <- dm[order(dm$USUBJID), ]
  id <- dm$USUBJID
  start <- dm$RANDDTC

  # 기록별 날짜로 먼저 자른다. 마감 뒤에 확인된 사망을 마감일 사망으로 옮기지 않는다.
  eligible <- function(x, day) {
    x[day >= start[match(x$USUBJID, id)] & day <= cutoff, ]
  }
  ex <- eligible(sdtm$EX, sdtm$EX$EXSTDTC)
  ds <- eligible(sdtm$DS, sdtm$DS$DSSTDTC)
  rs <- eligible(sdtm$RS, sdtm$RS$RSDTC)
  ae <- eligible(sdtm$AE, sdtm$AE$AESTDTC)
  ae <- ae[order(ae$USUBJID, ae$AESEQ), ]

  # 날짜순으로 정렬한 뒤 각 대상자와 처음 일치하는 행을 찾는다. 기록이 없으면 NA다.
  index <- function(x, day, last = FALSE) {
    rows <- order(day, decreasing = last)
    rows[match(id, x$USUBJID[rows])]
  }
  first <- index(ex, ex$EXSTDTC)
  dose_start <- ex$EXSTDTC[first]
  dose_end <- ex$EXSTDTC[index(ex, ex$EXSTDTC, last = TRUE)]
  died <- ds[ds$DSDECOD == "DEATH", ]
  death <- died$DSSTDTC[index(died, died$DSSTDTC)]
  alive <- ds[ds$DSDECOD != "DEATH", ]
  last_alive <- pmax(start, dose_end, alive$DSSTDTC[index(alive, alive$DSSTDTC, TRUE)],
                     rs$RSDTC[index(rs, rs$RSDTC, TRUE)], ae$AESTDTC[index(ae, ae$AESTDTC, TRUE)],
                     na.rm = TRUE)
  withdrawn <- id %in% ds$USUBJID[ds$DSDECOD == "WITHDRAWAL"]
  adsl <- data.frame(USUBJID = id, RANDDT = start, TRT01P = dm$ARM, TRT01A = ex$EXTRT[first],
                     AGE = dm$AGE, SEX = dm$SEX, ECOG = dm$ECOG, REGION = dm$REGION,
                     ITTFL = "Y", SAFFL = ifelse(is.na(first), "N", "Y"),
                     TRTSDT = dose_start, TRTEDT = dose_end, DTHDT = death, LSTALVDT = last_alive,
                     EOSSTT = ifelse(!is.na(death), "DEATH", ifelse(withdrawn, "WITHDRAWAL", "ONGOING")))

  # PD와 사망은 평가 누락에 관계없이 사건이다. 두 사건이 같은 날이면 PD로 표시한다.
  pd <- rs[rs$RSSTRESC == "PD", ]
  progression <- pd$RSDTC[index(pd, pd$RSDTC)]
  evaluable <- rs[rs$RSSTRESC %in% c("CR", "PR", "SD") &
                    rs$RSDTC > start[match(rs$USUBJID, id)], ]
  scan <- evaluable$RSDTC[index(evaluable, evaluable$RSDTC, TRUE)]
  event <- pmin(progression, death, na.rm = TRUE)
  reason <- ifelse(is.na(scan), "RANDOMIZATION", "LAST EVALUABLE ASSESSMENT")
  reason[!is.na(death)] <- "DEATH"
  reason[!is.na(progression) & progression == event] <- "PD"

  endpoint <- function(code, event_day, censor_day, description) {
    censored <- is.na(event_day)
    day <- event_day
    day[censored] <- censor_day[censored]
    data.frame(USUBJID = id, PARAMCD = code, TRT01P = dm$ARM, ECOG = dm$ECOG,
               REGION = dm$REGION, STARTDT = start, ADT = day,
               AVAL = as.integer(day - start) + 1L, CNSR = as.integer(censored),
               EVNTDESC = description)
  }
  pfs <- endpoint("PFS", event, pmax(start, scan, na.rm = TRUE), reason)
  os <- endpoint("OS", death, last_alive, ifelse(is.na(death), "LAST KNOWN ALIVE", "DEATH"))
  adtte <- rbind(pfs, os)
  adtte <- adtte[order(adtte$USUBJID, adtte$PARAMCD == "OS"), ]

  # 이상사례 자체는 남기고 투여 여부와 발생일로 집계 대상을 구분한다.
  i <- match(ae$USUBJID, id)
  teae <- adsl$SAFFL[i] == "Y" & ae$AESTDTC >= dose_start[i] & ae$AESTDTC <= dose_end[i] + 30
  adae <- data.frame(USUBJID = ae$USUBJID, AESEQ = ae$AESEQ, TRT01A = adsl$TRT01A[i],
                     SAFFL = adsl$SAFFL[i], ASTDT = ae$AESTDTC, AEDECOD = ae$AEDECOD,
                     AETOXGR = ae$AETOXGR, TRTEMFL = ifelse(teae, "Y", "N"))
  list(ADSL = adsl, ADTTE = adtte, ADAE = adae)
}
