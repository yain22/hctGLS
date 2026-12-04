# From the repository root: Rscript replication/clinical/tests/registry-endpoint.R
source("replication/clinical/cohort/cohort_registry_adapter.R")

visits <- data.frame(
    PtID = c("lower", "upper", "tie", "outside", "baseline"),
    Visit = "Index", ExamDtMnC = c(3.008, 1.002, .001, 2.008, 4.001),
    age = 30, diabDur = 12, Pt_Gender = "Female",
    Pt_InsulinDeliveryMethod = "Insulin pump", TotalDailyInsPerKg = .7,
    CGMUsed = "No"
)
lab <- function(id, month, value, assay="Lab")
    data.frame(PtID=id, HbA1cImputeDtMnC=month, HbA1c=value, Method=assay)
labs <- rbind(
    # The final baseline is exactly three months before its index.
    lab(visits$PtID, c(3.008, 1.002, .001, 2.008, 1.001), 7.5),
    lab("lower", 8.008, 7.1), lab("upper", 8.002, 7.2),
    # Earlier date beats later date. Within the earlier date DCA beats
    # Afinion, and distinct DCA values are averaged after deduplication.
    lab("tie", 6.101, 9.0), lab("tie", 5.901, 7.4, "Afinion"),
    lab("tie", 5.901, c(7.0, 7.2, 7.2), "DCA"),
    lab("outside", c(7.007,9.009), c(8.2,8.5)),
    lab("baseline", 10.001, 7.0)
)
check <- function(labs) {
    out <- cgm_read_registry_tables(visits, labs, followup_window=c(5,7),
                                    target_month=6)$cohort
    d <- out[match(visits$PtID, out$id), ]
    stopifnot(identical(d$id, visits$PtID),
              isTRUE(all.equal(d$hba1c6, c(7.1,7.2,7.1,NA,7))),
              d$followup_month[3] == 5.901, d$assay6[3] == "DCA",
              d$followup_lab_count[3] == 2L,
              d$baseline_month[5] == 1.001)
}
check(labs)
check(labs[rev(seq_len(nrow(labs))), ])

# A baseline value exactly at 10% fails the primary screen and passes an uncapped screen.
high <- labs
high$HbA1c[high$PtID == "lower" & high$HbA1cImputeDtMnC == visits$ExamDtMnC[1L]] <- 10
screen <- function(limit) cgm_read_registry_tables(visits, high, followup_window=c(5,7),
                                                   target_month=6, hba1c_upper=limit)$cohort
stopifnot(!"lower" %in% screen(10)$id, "lower" %in% screen(Inf)$id)
