# Reanalyse selected families, keeping all observations from a person together.
# Bounds for ranking use fixed nuisance estimates. The full L2 refits in
# rank_intervals.csv remain the primary robustness check for that family.
rank_bands <- function(d,v,ff) {
  one <- function(f,g,item,level,version) {
    W <- counts(length(f$ids),1999L,18023L+level)
    W <- W[,f$rank_id,drop=FALSE]
    est <- colMeans(f$ranks)
    stopifnot(max(abs(est-f$summary$auc_reversible))<1e-10)
    Z <- W%*%f$ranks/rowSums(W)
    b <- t(apply(Z,2,quantile,c(.025,.975)))
    m <- unname(quantile(apply(abs(sweep(Z,2,est)),1,max),.95))
    data.frame(set=g,item=item,level=level,version=version,genus=d$panel,
      auc=est,low=b[,1],high=b[,2],sim_low=pmax(0,est-m),sim_high=pmin(1,est+m),
      people=length(f$ids),row.names=NULL)
  }
  z <- list()
  for(L in 0:3) for(g in sets) {
    q <- subset_set(v[v[[paste0("L",L)]],],g)
    z[[length(z)+1L]] <- one(fit_contrasts(d,q,L),g,"whole grain",L,"levels")
  }
  X <- (d$F[v$b,]>=4)-(d$F[v$a,]>=4)
  X[is.na(X)] <- 0
  Z <- cbind(weeks=v$weeks,switches=v$switches,X[,-wg])
  for(g in sets) {
    k <- v$L2 & (g=="All"|v$group==g)
    z[[length(z)+1L]] <- one(fit_contrasts(d,v[k,],Z=Z[k,]),g,"whole grain",2L,"fixed")
  }
  for(m in ff$models) z[[length(z)+1L]] <- one(m$fit,m$set,m$item,2L,"screen")
  bind(z)
}

# Descriptive null for 21 jointly fitted food coefficients. Within-person
# centring removes each individual's intercept. Sign changes apply jointly
# to that person's full residual trajectory across outcomes. No claim of
# sign symmetry for HMP2. These are calibration diagnostics only.
joint_null <- function(d,v,B=1999L) {
  a <- lapply(groups,function(g) {
    u <- joint_diet(d,v,g)
    id <- u$q$id
    X <- within_mat(u$X,id)
    Y <- within_mat(u$Y,id)
    weeks <- X[,ncol(X),drop=FALSE]
    w <- person_weights(id)
    resid <- Y-weeks%*%solve(crossprod(weeks,w*weeks),crossprod(weeks,w*Y))
    A <- solve(crossprod(X,w*X),t(w*X))
    beta <- A%*%Y
    stopifnot(max(abs(as.numeric(beta)-u$beta$estimate))<1e-7)
    who <- split(seq_along(id),id)
    H <- t(vapply(who,function(i)as.vector(A[,i,drop=FALSE]%*%resid[i,,drop=FALSE]),numeric(length(beta))))
    se <- matrix(sqrt(colSums(H^2)),ncol(X))
    set.seed(62220L+match(g,groups))
    S <- matrix(sample(c(-1,1),B*length(who),TRUE),B)
    draw <- array(S%*%H,c(B,nrow(beta),ncol(beta)))
    valid <- seq_len(nrow(beta)-1L)
    r <- draw[,valid,,drop=FALSE]
    stopifnot(all(is.finite(r)),all(se[valid,]>0))
    z <- sweep(r,2:3,se[valid,,drop=FALSE],"/")
    list(items=colnames(X)[valid],coef=beta[valid,,drop=FALSE],draw=r,
      calibration=data.frame(group=g,people=n_id(id),draws=B,
          mean_null_flag_rate=mean(abs(z)>1.96),
          data_flag_rate=mean(abs(beta[valid,]/se[valid,])>1.96)))
  })
  bands <- bind(lapply(items,function(j) {
    h <- Filter(function(t)j%in%t$items,a)
    est <- do.call(rbind,lapply(h,function(t)t$coef[match(j,t$items),]))
    draws <- Reduce("+",lapply(h,function(t)t$draw[,match(j,t$items),]))/length(h)
    data.frame(food=j,groups=length(h),pooled_rms=sqrt(mean(colMeans(est)^2)),
               reference_95=unname(quantile(sqrt(rowMeans(draws^2)),.95)),draws=B)
  }))
  list(food_null=bands,food_calibration=bind(lapply(a,"[[","calibration")))
}

# Additional numerical comparison. Training subjects determine the batch
# correction, estimable variables and slopes. Centre new trajectories
# within the held person for the descriptive change task, never as a forecast.
joint_holdout <- function(d,v) {
  q <- v[v$complete & v$technical,]
  id <- q$id
  fold <- folds_of(d,id)
  X <- cbind((d$F[q$b,]>=4)-(d$F[q$a,]>=4),weeks=q$weeks)
  C <- within_mat(X,id)
  out <- matrix(NA_real_,nrow(q),3L,dimnames=list(NULL,c("time","group","pooled")))
  for(h in 1:4) {
    tr <- fold!=h
    stopifnot(!length(intersect(id[tr],id[!tr])))
    theta <- fit_batch(d,d$ok & d$m$id %in% id[tr])
    Y <- d$Y-d$U%*%theta
    target <- within_mat(Y[q$b,]-Y[q$a,],id)
    for(g in groups) {
      test <- which(!tr&q$group==g)
      for(m in colnames(out)) {
        fit <- which(tr&(m=="pooled"|q$group==g))
        ok <- colSums(abs(X[fit,,drop=FALSE]))>=10
        if(m=="time") ok[] <- FALSE
        ok[ncol(X)] <- TRUE
        beta <- wls(X[fit,ok,drop=FALSE],target[fit,],id[fit])
        out[test,m] <- rowMeans((target[test,]-C[test,ok,drop=FALSE]%*%beta)^2)
      }
    }
  }
  stopifnot(all(is.finite(out)))
  bind(lapply(groups,function(g) {
    use <- q$group==g
    score <- by_id(out[use,,drop=FALSE],id[use])
    W <- counts(nrow(score),1999L,2284L+match(g,groups))
    Z <- W%*%score
    bind(lapply(c("group","pooled"),function(m) {
      y <- 1-Z[,m]/Z[,"time"]
      data.frame(group=g,model=m,people=nrow(score),
       skill=1-mean(score[,m])/mean(score[,"time"]),
       low=unname(quantile(y,.025)),high=unname(quantile(y,.975)))
    }))
  }))
}

# Group/age/site spread under participant label reassignments. These
# unadjusted diagnostics make no conditional or causal inference.
position_null <- function(d,fit,B=1999L) {
  pos <- positions(d,fit)
  site <- d$m$site_name[match(fit$ids,d$m$id)]
  labels <- list(group=pos$group,"age class"=pos$age_sex[,1],sex=pos$age_sex[,2],centre=site)
  x <- pos$microbiome
  set.seed(74152)
  bind(lapply(names(labels),function(tag) {
    l <- labels[[tag]]
    stat <- function(i) 1-sum(within_mat(x,i)^2)/sum(center(x)^2)
    a <- stat(l)
    null <- replicate(B,stat(sample(l)))
    data.frame(label=tag,observed=a,reference_95=unname(quantile(null,.95)),tail=(1+sum(null>=a-1e-12))/(B+1))
  }))
}

# Same draws and adjustments as rank_intervals. Use the maximum absolute
# deviation across 22 genera, separately within each set at L2.
rank_refits <- function(d,v,core_dir) {
  x <- bind(lapply(sets,function(g){
    fit <- fit_contrasts(d,subset_set(v[v$L2,],g),2L)
    rank_intervals(d,fit,g,simultaneous=TRUE)
  }))
  y <- read.csv(file.path(core_dir,"rank_intervals.csv"))
  stopifnot(identical(x$set,y$set),identical(x$genus,y$genus),
     all(abs(x$auc-y$auc_reversible)<1e-10),all(abs(x$low-y$low)<1e-9),
     all(abs(x$high-y$high)<1e-9))
  x
}
