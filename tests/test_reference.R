source("R/02_cohort.R")
z <- data.frame(participant_id=c("B","A","A","A","B"),collection_id=letters[1:5],
  interval_days=c(20,3,7,9,7),week_num=c(1,5,0,1,6),
  receipt_date=as.Date("2021-01-01")+c(1,36,0,7,36))
s <- order_reference(z)
stopifnot(identical(s$collection_id,c("c","d","b","a","e")),
          identical(s$linked_gap_days,c(NA_integer_,7L,29L,NA_integer_,35L)))
z$interval_days <- 777L
t <- order_reference(z[5:1,])
stopifnot(identical(t$collection_id,s$collection_id),identical(t$linked_gap_days,s$linked_gap_days))
for(f in c("receipt_date","week_num")) {
  b <- z
  b[[f]][4] <- b[[f]][3]
  stopifnot(inherits(try(order_reference(b),silent=TRUE),"try-error"))
}
cat("Reference dates, week consistency, boundaries and linkage-order checks passed.\n")
