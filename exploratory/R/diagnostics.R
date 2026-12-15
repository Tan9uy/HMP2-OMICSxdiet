# Reconstruct ancillary tables from the full step-10 register.
technical_shares <- function(d) {
  k <- d$ok; id <- d$m$id[k]
  u <- within_mat(d$U[k,],id)
  y <- within_mat(d$Y[k,],id)
  rss <- function(x) colSums(lm.fit(x,y)$residuals^2)
  full <- rss(u); total <- colSums(y^2)
  batch <- (rss(u[,ncol(u),drop=FALSE])-full)/total
  depth <- (rss(u[,-ncol(u),drop=FALSE])-full)/total
  list(technical=data.frame(kits=sum(k),participants=n_id(id),batches=ncol(u),
      batch_share_median=median(batch),depth_share_median=median(depth)),
    technical_by_genus=data.frame(genus=d$panel,batch_share_of_within_participant_variation=batch,
      depth_share_of_within_participant_variation=depth,depth_log2_change_per_doubling=d$theta[nrow(d$theta),],
      row.names=NULL))
}
diet_check <- function(d,v,g) {
  m <- joint_diet(d,v,g)
  ids <- m$q$id; i <- match(ids,unique(ids))
  X <- within_mat(m$X,ids); p <- ncol(X); n <- max(i)
  A <- t(vapply(split(seq_along(i),factor(i,levels=1:n)),function(ix)
                c(crossprod(X[ix,,drop=FALSE])/length(ix)),numeric(p*p)))
  q <- matrix(colSums(A),p,p)[-p,-p]
  R <- cov2cor(q)
  reps <- counts(n,5000L,seeds[g])%*%A
  failed <- sum(vapply(seq_len(nrow(reps)),function(j) {
    val <- eigen(matrix(reps[j,],p,p),only.values=TRUE,symmetric=TRUE)$values
    min(abs(val))<=p*.Machine$double.eps*max(abs(val))
  },logical(1)))
  data.frame(set=g,pairs=length(ids),participants=n,items=p-1,failed_draws=failed,draws=5000L,
    max_abs_correlation=max(abs(R[upper.tri(R)])),max_inflation=max(diag(solve(R))))
}
position_checks <- function(d,mods) {
  model <- mods$All2$fit
  pos <- positions(d,model)
  x <- pos$microbiome
  site <- d$m$site_name[match(model$ids,d$m$id)]
  labels <- list(group=pos$group,"age class"=pos$age_sex[,1],sex=pos$age_sex[,2],centre=site)
  shares <- bind(lapply(names(labels),function(tag) {
    id <- labels[[tag]]
    data.frame(label=tag,levels=n_id(id),share_of_spread=1-sum(within_mat(x,id)^2)/sum(center(x)^2))
  }))
  C <- model$C
  by_group <- do.call(rbind,lapply(groups,function(g) {
    f <- mods[[paste0(g,2)]]$fit
    rownames(f$C) <- f$ids
    f$C
  }))
  by_group <- by_group[match(model$ids,rownames(by_group)),]
  stopifnot(identical(dim(by_group),dim(C)),all(is.na(by_group)==is.na(C)))
  a <- adjust_response(C,pos)
  labs <- c("reference","no removal of group, age class and sex","random signs","shuffles inside groups",
            "normal scores of ranks","three neighbours","ten neighbours","coefficients of each group")
  lens <- 5*2^((0:12)/3); rho <- (0:99)/100
  dist0 <- as.matrix(dist(x)); d5 <- median(apply(dist0,1,function(z) sort(z)[6]))
  gp <- score <- list()
  for(i in seq_along(labs)) {
    y <- if(i==2L) C else if(i==8L) adjust_response(by_group,pos) else a
    k <- c(5,5,5,5,5,3,10,5)[i]; ll <- matrix(0,13,100)
    z <- numeric()
    for(start in c(0,22)) {
      ok <- is.finite(y[,start+1])
      Y <- y[ok,start+seq_len(22)]
      if(i==5L) Y <- apply(Y,2,function(v) qnorm((rank(v)-.5)/length(v)))
      dist <- dist0[ok,ok]
      Z <- center(Y)
      z <- c(z,colSums(Z*(neighbours(dist,k)%*%Z))/colSums(Z^2))
      if(i%in%c(1,2,5,8)) ll <- ll + gp_loglik(Y,dist,lens,rho)
    }
    score[[i]] <- data.frame(variant=labs[i],neighbours=k,moran_mean=mean(z))
    if(i%in%c(1,2,5,8)) gp[[labs[i]]] <- data.frame(variant=labs[i],gp_table(ll,lens,rho,d5))
  }
  list(position_spread=shares,moran_checks=bind(score),gp_checks=bind(gp))
}

# The same participant resamples are used for all six acids in each fit.
# Recompute the nuisance coefficients for each resample using the sufficient statistics.
resampled_acids <- function(X,Y,id,seed,paired=FALSE) {
  k <- match(id,unique(id)); n <- max(k); p <- ncol(X); m <- ncol(Y)
  x <- within_mat(X,id); y <- within_mat(Y,id)
  G <- t(vapply(split(seq_along(k),factor(k,levels=1:n)),function(ix)
    c(crossprod(x[ix,,drop=FALSE],cbind(x,y)[ix,,drop=FALSE]))/length(ix),numeric(p*(p+m))))
  W <- counts(n,5000L,seed)
  sums <- W%*%G
  if(paired) {
    D <- mean_shift(cbind(Y,X[,-1,drop=FALSE]),X[,1]>0,id)
    stopifnot(identical(rownames(D),as.character(unique(id))))
    avg <- W%*%D/n
  }
  reps <- vapply(seq_len(nrow(sums)),function(i) {
    z <- matrix(sums[i,],p)
    a <- z[,seq_len(p),drop=FALSE]
    ev <- eigen(a,only.values=TRUE,symmetric=TRUE)$values
    if(min(ev)<=1e-10*max(ev)) return(rep(NA_real_,m))
    beta <- solve(a,z[,p+seq_len(m),drop=FALSE])
    if(!paired) return(beta[1,])
    avg[i,seq_len(m)]-drop(avg[i,m+seq_len(p-1)]%*%beta[-1,,drop=FALSE])
  },numeric(m))
  ci <- t(apply(reps,1,quantile,c(.025,.975),na.rm=TRUE))
  data.frame(low=ci[,1],high=ci[,2],failed_draws=rowSums(is.na(reps)),row.names=NULL)
}
acid_checks <- function(ac) {
  m <- ac$m; F <- ac$F>=4; Y <- ac$Y; whole <- F[,wg]
  stools <- num(m[["Number of liquid or very soft stools in the past 24 hours:"]])
  m$stools <- ifelse(is.finite(stools)&stools>=0&stools==floor(stools)&stools!=999,stools,NA)
  cols <- c(activity="active",diarrhoea="diarr",antibiotics="abx",immunosuppressive_treatment="imm",
            liquid_stools="stools",week="week")
  count <- adjusted <- balance <- list()
  for(g in groups) {
    for(cov in names(cols)){
      if((cov=="activity" && g=="nonIBD") || (cov=="liquid_stools" && g!="CD")) next
      x <- m[[cols[cov]]]
      a <- which(m$group==g & is.finite(x))
      a <- a[both_states(m$id[a],whole[a])]
      y <- whole[a]
      delta <- mean_shift(matrix(x[a]),y,m$id[a])
      ci <- quantile(counts(nrow(delta),5000L,seeds[g])%*%delta/nrow(delta),c(.025,.975))
      balance[[paste(g,cov)]] <- data.frame(group=g,covariate=cov,participants=nrow(delta),
        visits_y=sum(y),visits_o=sum(!y),mean_at_visits_y=mean(x[a][y]),mean_at_visits_o=mean(x[a][!y]),
        difference=mean(delta),ci_low=ci[[1]],ci_high=ci[[2]])
    }
    a <- which(m$group==g)
    a <- a[both_states(m$id[a],whole[a])]
    cov <- met_cov(m[a,],g)
    a <- a[complete.cases(m[a,cov,drop=FALSE])]
    a <- a[both_states(m$id[a],whole[a])]
    X <- cbind(whole[a]*1,as.matrix(m[a,cov,drop=FALSE]))
    v <- resampled_acids(X,Y[a,],m$id[a],seeds[g],TRUE)
    adjusted[[g]] <- data.frame(group=g,acid=colnames(Y),adjusted_low=v$low,adjusted_high=v$high,failed_draws=v$failed_draws)
    b <- which(m$group==g & complete.cases(F))
    cov <- met_cov(m[b,],g)
    for(mode in c("unadjusted","adjusted")) {
      a <- if(mode=="adjusted") b[complete.cases(m[b,cov,drop=FALSE])] else b
      X <- matrix(rowSums(F[a,])/3,ncol=1)
      if(mode=="adjusted") X <- cbind(X,as.matrix(m[a,cov,drop=FALSE]))
      v <- resampled_acids(X,Y[a,],m$id[a],seeds[g])
      count[[paste(g,mode)]] <- data.frame(group=g,acid=colnames(Y),version=mode,ci_low=v$low,ci_high=v$high,failed_draws=v$failed_draws)
    }
  }
  list(acid_balance=bind(balance),acid_adjusted_ci=bind(adjusted),acid_count_ci=bind(count))
}
merge_acid_checks <- function(a,b) {
  attach_table <- function(x,y,keys) {
    key <- function(t) do.call(paste,c(t[keys],sep="\034"))
    j <- match(key(x),key(y))
    stopifnot(!anyNA(j),!anyDuplicated(key(y)),length(j)==nrow(y))
    cbind(x,y[j,setdiff(names(y),keys),drop=FALSE])
  }
  a$acid_whole_grain <- attach_table(a$acid_whole_grain,b$acid_adjusted_ci,c("group","acid"))
  a$acid_food_count <- attach_table(a$acid_food_count,b$acid_count_ci,c("group","acid","version"))
  a$acid_balance <- b$acid_balance
  a
}
