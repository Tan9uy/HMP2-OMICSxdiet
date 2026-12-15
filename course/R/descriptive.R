# Independent aggregate checks inspired by the descriptive work proposed in PR 2.
# The percentage denominator is the sum of all 187 genera on the given valid day.
descriptive <- function(s,metadata) {
  mask <- s$valid_day
  q <- s$p[mask,,drop=FALSE]
  stopifnot(all(is.finite(q)),all(abs(rowSums(q)-1)<1e-10))
  detected <- colSums(q>0)
  panel <- colnames(q)%in%s$panel
  a <- data.frame(genus=sub("^.*[|]g__","",colnames(q)),detected_days=detected,valid_days=sum(mask),
    prevalence_pct=100*detected/sum(mask),mean_abundance_pct=100*colMeans(q),panel=panel,row.names=NULL)
  a <- a[order(-a$mean_abundance_pct),]
  screen <- "1) In the past 2 weeks, have you received any of the following medications"
  m <- read_study_metadata(metadata,c("External ID",screen,"Antibiotics"),"metagenomics")
  m <- m[match(s$ids,m[["External ID"]]),]
  stopifnot(!anyDuplicated(m[["External ID"]]),identical(m[["External ID"]],s$ids))
  wg <- match(s$diet$whole_grains,food_answers)
  ok <- mask & m[[screen]]%in%c("Yes","No") & m$Antibiotics%in%c("Yes","No") & !is.na(wg)
  y <- s$p[ok,,drop=FALSE]
  entropy <- -rowSums(y*log(pmax(y,.Machine$double.xmin)))
  strata <- data.frame(intake=ifelse(wg[ok]>=4,"Y","O"),antibiotics=m$Antibiotics[ok])
  ii <- split(seq_along(entropy),strata,drop=TRUE)
  h <- do.call(rbind,lapply(ii,function(j) {
    u <- entropy[j]
    data.frame(strata[j[1],],days=length(j),participants=length(unique(s$all_people[ok][j])),
               mean_shannon=mean(u),sd_shannon=sd(u),median_shannon=median(u),
               iqr_low=unname(quantile(u,.25)),iqr_high=unname(quantile(u,.75)))
  }))
  e <- s$intervals
  f <- function(t,n) {
    arm <- paste0(ifelse(t$start_y,"Y","O"),ifelse(t$end_y,"Y","O"))
    do.call(rbind,lapply(c("OO","OY","YO","YY"),function(g)
      data.frame(cohort=n,transition=g,intervals=sum(arm==g),
                 participants=length(unique(t$participant_id[arm==g])))))
  }
  tr <- rbind(f(e,"eligible"),f(e[e$primary,],"primary"))
  r <- list(genus_qc=a,shannon_qc=h,transition_qc=tr)
  check_description(r)
  r
}
check_description <- function(tables) {
  a <- tables$genus_qc
  h <- tables$shannon_qc
  x <- tables$transition_qc
  stopifnot(nrow(a)==187L,all(a$valid_days==722),sum(a$panel)==22L,
    all(a$panel==(a$detected_days>=361)),all(a$prevalence_pct>=0 & a$prevalence_pct<=100),
    all(a$mean_abundance_pct>=0 & a$mean_abundance_pct<=100),
    abs(sum(a$mean_abundance_pct)-100)<1e-8,
    abs(a$mean_abundance_pct[match("Bacteroides",a$genus)]-53.19334)<1e-5,
    nrow(h)==4L,sum(h$days)==682L,all(h$participants<=h$days),
    nrow(x)==8L,identical(as.integer(x$intervals),c(277L,70L,81L,69L,181L,57L,55L,58L)),
    identical(as.integer(x$participants),c(46L,35L,34L,26L,29L,29L,21L,21L)))
  invisible(TRUE)
}
plot_description <- function(a,out) {
  png(file.path(out,"genus_qc.png"),width=1650,height=960,res=150,type="cairo",bg="white")
  on.exit(dev.off())
  layout(matrix(1:2,1),widths=c(1.02,1.08))
  par(family="sans",col.axis="#465973",col.lab="#25384A",fg="#73869B",las=1,
      mar=c(4.4,4.7,3.8,1),mgp=c(2.6,.6,0),tcl=-.25)
  use <- a$mean_abundance_pct>0
  with(a[use,],plot(prevalence_pct,mean_abundance_pct,log="y",type="n",xlim=c(0,100),
    xlab="Days with detection (%)",ylab="",bty="l",cex.axis=.75,cex.lab=.89))
  abline(v=50,lty=2,col="#788C9F")
  points(a$prevalence_pct[use],a$mean_abundance_pct[use],pch=19,cex=.8,
         col=ifelse(a$panel[use],"#087F78","#A1B4CC"))
  mtext("Mean abundance (%)",side=2,line=3.25,las=0,cex=.85)
  mtext("Detection across 722 days",3,line=1.6,adj=0,font=2,cex=1.02,col="#142C44")
  mtext("Only nonzero means appear on the log scale",3,line=.5,adj=0,cex=.71,col="#465973")
  z <- a[a$panel,]
  z <- z[order(z$mean_abundance_pct),]
  par(mar=c(4.4,9.5,3.8,1.3))
  i <- seq_len(nrow(z))
  plot(z$mean_abundance_pct,i,type="n",axes=FALSE,xlim=c(0,62),ylim=c(.3,length(i)+.7),
       ylab="",xlab="Mean abundance (%)",cex.lab=.89)
  abline(v=c(0,20,40,60),col="#E1E9EF")
  segments(0,i,z$mean_abundance_pct,i,col="#5CB2A7",lwd=2)
  points(z$mean_abundance_pct,i,pch=19,col="#087F78",cex=.72)
  text(z$mean_abundance_pct+1.6,i,sprintf("%.2f",z$mean_abundance_pct),adj=0,cex=.59,col="#25384A")
  axis(1,at=c(0,20,40,60),cex.axis=.75)
  axis(2,at=i,labels=z$genus,tick=FALSE,cex.axis=.63)
  mtext("The 22 common genera",3,line=1.6,adj=0,font=2,cex=1.02,col="#142C44")
  mtext("Detected on at least half the days",3,line=.5,adj=0,cex=.71,col="#465973")
}
