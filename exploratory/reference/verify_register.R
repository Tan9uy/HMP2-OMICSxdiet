# Compare historical anchors with their own source tables before testing R estimates.
h <- "reference/history"
f <- function(t) read.csv(file.path(h,t),colClasses="character",check.names=FALSE,na.strings=NULL)
z <- f("step10_reference_values.csv")
tables <- setNames(lapply(unique(z$table),f),unique(z$table))
keys <- function(x) {
 if(!nzchar(x))return(list())
 s <- strsplit(strsplit(x,"; ",fixed=TRUE)[[1]]," = ",fixed=TRUE)
 stopifnot(all(lengths(s)==2))
 setNames(lapply(s,"[[",2),vapply(s,"[[","",1))
}
select <- function(x,k) {
 i <- rep(TRUE,nrow(x))
 for(f in names(k)) {
    stopifnot(f%in%names(x))
    i <- i & x[[f]]==k[[f]]
 }
 x[i,,drop=FALSE]
}
observe <- function(i) {
 u <- z[i,]; t <- u$table; x <- tables[[t]]; k <- keys(u$row); a <- u$quantity
 if(t=="step1_cohort_flow.csv"){a<-k$group; k$group<-NULL}
 if(t=="step3_group_tests.csv") x <- x[x$coefficients=="common to the three groups"&x$age_class_and_sex_removed=="True",]
 if(t=="step4_hierarchical_spreads.csv")x<-x[x$prior=="half-normal, scale 1",]
 if(!all(names(k) %in% names(x)))return("unknown row key")
 if(!a%in%names(x))return("unknown quantity")
 y <- select(x,k)
 if(nrow(y)!=1L)return(paste("key matched",nrow(y)))
 if(!isTRUE(abs(as.numeric(y[[a]])-as.numeric(u$value))<1e-10))return("value mismatch")
 "ok"
}
o <- vapply(1:nrow(z),observe,"")
stopifnot(nrow(z)==1469L,all(o=="ok"),length(tables)==39L)
index <- read.csv("historical_inventory.csv")
private <- grepl("withheld",index$status)
ref <- index$reference[nzchar(index$reference)]
b <- read.csv("reference/bundles.csv")
stopifnot(nrow(index)==244L,!anyDuplicated(index$original),length(ref)==166L,
          all(!nzchar(index$reference[private])),all(file.exists(ref)),all(file.exists(index$resume)),
          all(file.exists(index$R_result[nzchar(index$R_result)])),
          nrow(b)==191L,all(b$same_as_direct),all(b$found),length(unique(b$source))==15L)
cat("Historical source check passed for 1,469 registered values across 39 tables.\n")
