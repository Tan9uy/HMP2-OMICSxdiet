# Stool intensities are in a distinct assay with its own calendar.
met_cov <- function(m,g) {
  eligible <- function(x) {
    keep <- is.finite(x)
    z <- table(m$id[keep],factor(x[keep],0:1))
    sum(pmin(z[,1],z[,2]))>=10
  }
  use <- c("abx","diarr")
  c(use[vapply(m[,use],eligible,logical(1))],
    if(g=="All") c("CD","UC") else if(g!="nonIBD") "active")
}
both_states <- function(id,s) {
  !is.na(s) & id %in% intersect(id[s %in% TRUE],id[s %in% FALSE])
}
mean_shift <- function(Y,x,id) {
  stopifnot(all(both_states(id,x)))
  a <- rowsum(Y[x,,drop=FALSE],id[x])/as.vector(table(id[x]))
  b <- rowsum(Y[!x,,drop=FALSE],id[!x])/as.vector(table(id[!x]))
  a-b
}
acid_contrast <- function(ac,j,g,restrict=FALSE,B=5000L) {
  m <- ac$m
  x <- ac$F[,j]>=4
  sel <- which(m$group==g & (!restrict | (m$abx %in% 0)))
  i <- sel[both_states(m$id[sel],x[sel])]
  Y <- ac$Y
  delta <- mean_shift(Y[i,],x[i],m$id[i])
  n <- nrow(delta)
  raw <- colMeans(delta)
  loo <- (matrix(colSums(delta),n,ncol(delta),byrow=TRUE)-delta)/(n-1)
  ci <- apply(counts(n,B,seeds[g])%*%delta/n,2,quantile,c(.025,.975))
  cov <- met_cov(m[i,],g)
  sel <- i[complete.cases(m[i,cov,drop=FALSE])]
  i2 <- sel[both_states(m$id[sel],x[sel])]
  z <- as.matrix(m[i2,cov,drop=FALSE])
  X <- cbind(x[i2]*1,z)
  fit <- wls(X,Y[i2,],m$id[i2])
  adjusted <- Y[i2,]-z%*%fit[-1,,drop=FALSE]
  effect <- mean_shift(adjusted,x[i2],m$id[i2])
  data.frame(group=g,acid=colnames(Y),item=items[j],participants=n,visits_y=sum(x[i]),visits_o=sum(!x[i]),
      log2_ratio=raw,ci_low=ci[1,],ci_high=ci[2,],positive_participants=colSums(delta>0),
      median=apply(delta,2,median),loo_min=apply(loo,2,min),loo_max=apply(loo,2,max),
      loo_sign_changes=colSums(sweep(sign(loo),2,sign(raw),"!=")),covariates=paste(cov,collapse=" + "),
      complete_participants=nrow(effect),complete_visits_y=sum(x[i2]),complete_visits_o=sum(!x[i2]),
      unadjusted_same_visits=colMeans(mean_shift(Y[i2,],x[i2],m$id[i2])),adjusted=colMeans(effect),row.names=NULL)
}
metabolomics <- function(ac) {
  m <- ac$m; F <- ac$F>=4; Y <- ac$Y
  for(g in groups[1:2]) m[[g]] <- ifelse(m$group==g,m$active,0)
  v <- bind(lapply(groups,function(g) {
    i <- which(m$group==g)
    days <- as.numeric(diff(m$day[i]))
    days <- days[head(m$id[i],-1)==tail(m$id[i],-1)]
    data.frame(group=g,kept_rows=length(i),participants=n_id(m$id[i]),
        positive_all_six_acids=sum(complete.cases(Y[i,])),whole_grain_answered=sum(!is.na(F[i,wg])),
        all_items_answered=sum(complete.cases(F[i,])),all_items_participants=n_id(m$id[i][complete.cases(F[i,])]),
        median_days_between_visits=median(days),consecutive_visits_7_to_28_days=sum(days>=7&days<=28))
  }))
  supp <- bind(lapply(seq_along(items),function(j) {
    ok <- both_states(m$id,F[,j])
    data.frame(item=items[j],group=groups,participants=sapply(groups,function(g)n_id(m$id[ok & m$group==g])),row.names=NULL)
  }))
  comparisons <- list()
  for(j in seq_along(items)) {
    n <- supp$participants[supp$item==items[j]]
    keep <- if(min(n)>=10) groups else if(n[1]>=15) "CD" else character()
    for(g in keep) comparisons[[length(comparisons)+1L]] <- acid_contrast(ac,j,g)
  }
  joint <- number <- list()
  for(g in sets) {
    ix <- which((m$group==g|g=="All") & complete.cases(F))
    z <- met_cov(m[ix,],g)
    for (mode in c("unadjusted","adjusted")) {
      fields <- if(mode=="adjusted") z else character()
      i <- if(length(fields)) ix[complete.cases(m[ix,fields,drop=FALSE])] else ix
      Z <- as.matrix(m[i,fields,drop=FALSE])
      if(!length(fields)) Z <- matrix(numeric(),length(i),0)
      A <- F[i,]*1
      use <- which(colSums(A)>=10 & colSums(1-A)>=10)
      X <- cbind(A[,use],Z)
      out <- wls(X,Y[i,],m$id[i])[seq_along(use),,drop=FALSE]
      tag <- paste(g,mode)
      joint[[tag]] <- data.frame(set=g,version=mode,acid=rep(colnames(Y),each=length(use)),
         item=rep(items[use],ncol(Y)),participants=n_id(m$id[i]),visits=length(i),
         log2_ratio=as.vector(out),row.names=NULL)
      if (g!="All") {
        K <- rowSums(A)
        beta <- wls(cbind(K/3,Z),Y[i,],m$id[i])[1,]
        number[[tag]] <- data.frame(group=g,version=mode,acid=colnames(Y),participants=n_id(m$id[i]),
                        visits=length(i),median_items=median(K),slope_per_3_items=beta,row.names=NULL)
      }
    }
  }
  a <- bind(comparisons)
  stopifnot(nrow(a)==246L)
  list(acid_visits=v,acid_support=supp,acid_single=a,acid_whole_grain=a[a$item=="whole grain",],
       acid_antibiotic_free=bind(lapply(groups,function(g) acid_contrast(ac,wg,g,TRUE))),
       acid_joint=bind(joint),acid_food_count=bind(number))
}
