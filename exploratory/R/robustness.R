# Refit the technical correction and both nuisance regressions on each
# cluster bootstrap draw. Paired comparisons receive equal stratum weight.
rank_intervals <- function(d,fit,g,B=2000L,simultaneous=FALSE) {
  q <- fit$q; id <- match(q$id,fit$ids)
  n <- length(fit$ids)
  pool <- unique(d$m$id[d$ok])
  others <- which(!pool %in% fit$ids)
  w <- counts(n,B,seeds[g]+30000L)
  wc <- matrix(0,B,length(pool))
  wc[,match(fit$ids,pool)] <- w
  wc[,others] <- counts(length(others),B,seeds[g]+31000L)
  K <- ncol(d$U); G <- ncol(d$Y)
  blocks <- split(which(d$ok),factor(d$m$id[d$ok],levels=pool))
  stats <- vapply(blocks,function(i) {
    u <- center(d$U[i,,drop=FALSE])
    c(crossprod(u,cbind(u,center(d$Y[i,,drop=FALSE]))))
  },numeric(K*(K+G)))
  by_draw <- wc%*%t(stats)
  X <- cbind(q$sw,as.matrix(q[,zfields(q,2)]))
  change <- d$Y[q$b,]-d$Y[q$a,]
  tech <- d$U[q$b,]-d$U[q$a,]
  arms <- lapply(c(FALSE,TRUE),function(s) {
    i <- which(q$st==s)
    h <- pair_index(q[i,]); a <- h[,1]; b <- h[,2]
    k <- id[i]
    list(k=k,x=within_mat(X[i,],k),d=within_mat(change[i,],k),t=within_mat(tech[i,],k),
         D=change[i[a],]-change[i[b],],T=tech[i[a],]-tech[i[b],],
         Z=X[i[a],-1]-X[i[b],-1],who=k[a],den=person_weights(k[a]),w=person_weights(k))
  })
  draws <- t(vapply(seq_len(B),function(b) {
    A <- matrix(by_draw[b,],K)
    theta <- sym_inv(A[,seq_len(K)])%*%A[,K+seq_len(G)]
    total <- mass <- 0
    for(j in 1:2) {
      f <- arms[[j]]
      wi <- w[b,f$k]*f$w
      beta <- sym_inv(crossprod(f$x,wi*f$x))%*%crossprod(f$x,wi*(f$d-f$t%*%theta))
      D <- f$D-f$T%*%theta-f$Z%*%beta[-1,]
      ww <- w[b,f$who]*f$den
      total <- total+colSums(ww*sign(D))*(if(j==1) .5 else -.5)
      mass <- mass+sum(ww)
    }
    .5+total/mass
  },numeric(G)))
  ci <- apply(draws,2,quantile,c(.025,.975))
  if(simultaneous) {
    a <- fit$summary$auc_reversible
    width <- unname(quantile(apply(abs(sweep(draws,2,a)),1,max),.95))
    return(data.frame(set=g,genus=d$panel,auc=a,low=ci[1,],high=ci[2,],
      sim_low=pmax(0,a-width),sim_high=pmin(1,a+width),refits=B,row.names=NULL))
  }
  data.frame(set=g,genus=d$panel,auc_reversible=fit$summary$auc_reversible,low=ci[1,],high=ci[2,],
             refits=B,row.names=NULL)
}
# Retain the source taxonomy labels. This check is compositional.
species_check <- function(d,path) {
  tax <- read.delim(path,quote="",check.names=FALSE,comment.char="")
  rows <- grepl("[|]g__Blautia[|]s__[^|]+$",tax[[1]])
  species <- t(as.matrix(tax[rows,paste0(d$m$assay,"_profile")]))
  colnames(species) <- sub("^.*[|]s__","",tax[[1]][rows])
  ps <- species/rowSums(d$X)
  named <- startsWith(colnames(ps),"Blautia_")
  stopifnot(sum(named)==8)
  comp <- cbind(d$P[,d$sel[match("Blautia",d$panel)]],rowSums(ps[,named]),
      ps[,"Ruminococcus_gnavus"],ps[,"Ruminococcus_torques"],
      rowSums(ps)-ps[,"Ruminococcus_gnavus"],ps[,"Blautia_wexlerae"],ps[,"Blautia_obeum"])
  colnames(comp) <- c("Blautia genus (as in the primary analysis)","Blautia-named species together (8)",
       "Ruminococcus gnavus","Ruminococcus torques","genus without R. gnavus","Blautia wexlerae","Blautia obeum")
  one <- function(offset=1e-6,cut=4L,no_abx=FALSE) {
    z <- d; z$panel <- colnames(comp)
    z$Y <- log2(comp+offset)-rowMeans(log2(d$P[,d$sel]+offset))
    v <- intervals(d,threshold=cut,antibiotic_free=no_abx)
    q <- v[v$L0 & v$group=="CD",]
    f <- fit_contrasts(z,q,0L)
    C <- f$C; W <- counts(nrow(C),5000L,seeds["CD"])
    ok <- is.finite(C); C[!ok] <- 0
    reps <- (W%*%C)/(W%*%ok)
    est <- colMeans(f$C,na.rm=TRUE)
    data.frame(component=rep(colnames(comp),2),direction=rep(c("toward","away"),each=ncol(comp)),
               estimate=est,se=apply(reps,2,sd),ci_low=apply(reps,2,quantile,.025),
               ci_high=apply(reps,2,quantile,.975),people=colSums(ok),people_positive=colSums(C>0),
               row.names=NULL)
  }
  out <- one(); off <- one(1e-4); win <- one(cut=3L); ab <- one(no_abx=TRUE)
  out$offset_1e4 <- off$estimate; out$offset_1e4_low <- off$ci_low; out$offset_1e4_high <- off$ci_high
  out$window_3d <- win$estimate; out$no_antibiotics <- ab$estimate
  out$no_abx_low <- ab$ci_low; out$no_abx_high <- ab$ci_high
  out
}
overview <- function(f) {
  x <- f$tab; y <- f$diff; C <- f$fit$C
  data.frame(set=x$set[1],level=x$level[1],pairs=nrow(f$fit$q),participants=nrow(C),
    starting_participants=sum(is.finite(C[,1])),stopping_participants=sum(is.finite(C[,ncol(C)])),
    both_directions=sum(complete.cases(C)),band_critical=(x$band_high[1]-x$estimate[1])/x$boot_se[1],
    pointwise_excluding_zero=sum(x$ci_low>0|x$ci_high<0),band_excluding_zero=sum(x$band_low>0|x$band_high<0),
    largest_shift=x$estimate[which.max(abs(x$estimate))],median_abs_shift=median(abs(x$estimate)),
    median_boot_se=median(x$boot_se),difference_band_critical=(y$band_high[1]-y$estimate[1])/y$boot_se[1],
    difference_pointwise_excluding_zero=sum(y$ci_low>0|y$ci_high<0),
    difference_band_excluding_zero=sum(y$band_low>0|y$band_high<0),
    largest_difference=y$estimate[which.max(abs(y$estimate))],
    correlation_starting_with_stopping=cor(f$fit$summary$starting,f$fit$summary$stopping))
}
more_checks <- function(d,mods,cores,profile_file) {
  a <- parallel::mclapply(sets,function(g)rank_intervals(d,mods[[paste0(g,2)]]$fit,g),
                          mc.cores=cores,mc.set.seed=FALSE)
  stopifnot(!any(vapply(a,inherits,logical(1),"try-error")))
  list(rank_intervals=bind(a),blautia_species=species_check(d,profile_file),
       shift_summary=bind(lapply(mods,overview)))
}
