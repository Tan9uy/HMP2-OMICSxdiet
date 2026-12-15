# Between-group statistics use people as the independent units.
group_scores <- function(M,L) {
  G <- ncol(M)/2
  a <- 1:G; b <- G+a
  ok <- is.finite(M)
  both <- ok[,1] & ok[,G+1]
  M[!ok] <- 0
  arm <- function(A) {
    n <- A%*%ok; mu <- (A%*%M)/n
    var <- ((A%*%(M^2))-n*mu^2)/(n*(n-1))
    u <- M[,a]; v <- M[,b]
    x <- mu[,a,drop=FALSE]; y <- mu[,b,drop=FALSE]
    D <- sweep(A,2,both,"*")
    c0 <- D%*%(u*v)-x*(D%*%v)-y*(D%*%u)+rowSums(D)*x*y
    z <- n[,1]*(n[,1]-1)*n[,G+1]*(n[,G+1]-1)
    list(est=cbind(mu,x-y),var=cbind(var,var[,a,drop=FALSE]+var[,b,drop=FALSE]-2*c0/sqrt(z)))
  }
  g1 <- arm(L); g2 <- arm(1-L)
  dif <- g1$est-g2$est
  se <- sqrt(pmax(g1$var+g2$var,0))
  list(d=dif,se=se,t=dif/se)
}
group_tests <- function(d,mods,B=5000L) {
  labels <- c("CD","UC","non-IBD")
  pairs <- list(c(1L,3L),c(1L,2L),c(2L,3L),c(1L,2L,3L),c(2L,1L,3L),c(3L,1L,2L))
  table <- detail <- list()
  for (L in 0:3) for (sep in (if(L==0) FALSE else c(FALSE,TRUE))) {
    fit <- mods[[paste0("All",L)]]$fit
    pos <- positions(d,fit)
    M <- fit$C
    if(sep) for(g in groups) {
      f <- mods[[paste0(g,L)]]$fit
      M[match(f$ids,fit$ids),] <- f$C
    }
    for (adjust in c(TRUE,FALSE)) {
      A <- if(adjust) adjust_response(M,pos,TRUE) else M
      ref <- L==2 && !sep && adjust
      for (tst in seq_len(if(ref) 6 else 3)) {
        pair <- pairs[[tst]]
        key <- paste(labels[pair[1]],"against",paste(labels[pair[-1]],collapse=" and "))
        if(length(pair)==3) key <- paste(key,"together")
        j <- pos$group %in% groups[pair]
        lab <- 1*(pos$group[j]==groups[pair[1]])
        set.seed(20261207)
        Ls <- matrix(lab,1)
        if(ref) Ls <- rbind(Ls,t(replicate(B,sample(lab))))
        z <- group_scores(A[j,],Ls)
        for(what in c("44 shifts","22 starting-minus-stopping differences")) {
          k <- if(what=="44 shifts") 1:44 else 45:66
          S <- z$t[,k,drop=FALSE]
          v <- rowSums(S*S)
          null <- v[-1]; null <- null[is.finite(null)]
          if(ref) {
            t0 <- abs(S[1,]); comp <- abs(S[-1,,drop=FALSE])
            mx <- apply(comp,1,max)
            detail[[length(detail)+1]] <- data.frame(pair=key,test=what,
               direction=if(length(k)==44) rep(c("starting","stopping"),each=22) else "difference",
               genus=rep(d$panel,length.out=length(k)),difference=z$d[1,k],standard_error=z$se[1,k],
               statistic=S[1,],p_maxT=vapply(t0,function(a)(1+sum(mx>=a,na.rm=TRUE))/(1+sum(is.finite(mx))),numeric(1)),
               row.names=NULL)
          }
          table[[length(table)+1L]] <- data.frame(pair=key,level=L,
            coefficients=if(!L) "none" else if(sep) "of each group" else "common to the three groups",
            age_class_and_sex_removed=if(adjust) "True" else "False",test=what,
            observed_sum_of_squares=v[1],reference_draws=length(null),
            exchange_tail=if(ref) (1+sum(null>=v[1]))/(1+length(null)) else NA_real_)
        }
      }
    }
  }
  list(group_tests=bind(table),group_coordinates=bind(detail))
}
cochange <- function(d,q) {
  q <- q[q$L0,]
  m <- d$m
  da <- m$diarr[q$a]; db <- m$diarr[q$b]
  X <- cbind(activity_start=m$active[q$a],activity_change=m$active[q$b]-m$active[q$a],
    diarrhoea_onset_pct=100*(da==0 & db==1),diarrhoea_resolution_pct=100*(da==1 & db==0),
    antibiotics_onset_minus_end_pct=100*q$abx,immunosuppressive_treatment_onset_minus_end_pct=100*q$imm,
    procedure_onset_minus_end_pct=100*q$proc,hospital_stay_onset_minus_end_pct=100*q$hosp,
    different_batch_pct=100*(m$batch[q$a]!=m$batch[q$b]),depth_log2_ratio=m$depth[q$b]-m$depth[q$a],
    elapsed_weeks=q$weeks,other_items_switched=q$switches,other_items_net=q$net)
  X[is.na(m$active[q$b]),1] <- NA_real_
  X[is.na(da)|is.na(db),3:4] <- NA
  X[rowSums(is.na(d$F[q$a,])|is.na(d$F[q$b,]))>2,12:13] <- NA
  out <- list()
  for(g in sets) for(s in c(FALSE,TRUE)) for(k in seq_len(ncol(X))) {
    if(k<=2 & g %in% c("All","nonIBD")) next
    i <- which((g=="All"|q$group==g) & q$st==s & is.finite(X[,k]))
    raw <- i
    people <- unique(q$id[g=="All"|q$group==g])
    i <- i[both_states(q$id[i],q$sw[i])]
    if(!length(i)) next
    z <- tapply(X[i,k],list(q$id[i],q$sw[i]),mean)
    w <- counts(length(people),5000L,seeds[g])[,match(rownames(z),people),drop=FALSE]
    boot <- c(w%*%(z[,2]-z[,1]))/rowSums(w)
    ci <- quantile(boot,c(.025,.975),names=FALSE,na.rm=TRUE)
    out[[length(out)+1L]] <- data.frame(set=g,direction=if(s)"stopping" else "starting",measure=colnames(X)[k],
       contributors=nrow(z),switched_mean=mean(X[raw[q$sw[raw]],k]),stable_mean=mean(X[raw[!q$sw[raw]],k]),
       difference=mean(z[,2]-z[,1]),ci_low=ci[1],ci_high=ci[2])
  }
  bind(out)
}
