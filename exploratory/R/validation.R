# Alternative variance estimators and participant holdouts for the response model.
plug_in <- function(C,genus) {
  G <- length(genus)
  S <- array(0,c(6,6,G))
  y <- matrix(0,6,G)
  for(g in 1:3) {
    M <- C[[g]]
    n <- colSums(is.finite(M))
    stopifnot(all(n>3))
    mu <- colMeans(M,na.rm=TRUE)
    z <- sweep(M,2,mu)
    z[!is.finite(z)] <- 0
    z <- sweep(z,2,sqrt(n*(n-3)),"/")
    h <- 2*g-c(1L,0L)
    for(j in seq_len(G)) {
      i <- j+c(0L,G)
      y[h,j] <- mu[i]
      S[h,h,j] <- crossprod(z[,i])
    }
  }
  list(y=y,S=S,genus=genus)
}
hierarchy <- function(mods) {
  for_level <- function(L) mods[paste0(groups,L)]
  ref <- for_level(2)
  x <- bayes_models(ref)
  z <- x$hierarchical_scales
  z$fit <- ifelse(z$prior_scale=="1","reference","other prior")
  z$level <- 2
  variants <- list(z)
  for(L in c(2L,0L,1L,3L)) {
    fits <- for_level(L)
    for(method in c("resampling","formula")) {
      if(method=="formula" && !L %in% c(2,0)) next
      inp <- if(method=="formula") plug_in(lapply(fits,function(f)f$fit$C),fits[[1]]$fit$summary$genus) else model_inputs(fits)
      tab <- spread_fit(inp,m=14L)$table[1:4,]
      tab$fit <- if(method=="formula") "formula covariance" else if(L==2) "coarse grid" else "other level"
      tab$level <- L
      variants[[length(variants)+1L]] <- tab
    }
  }
  z <- bind(variants)
  z$prior <- ifelse(z$prior_scale=="uniform","uniform",paste0("half-normal, scale ",z$prior_scale))
  x$hierarchical_scales <- z
  x
}
holdout_contrasts <- function(d,q,tr) {
  y <- train_changes(d,q,2,which(q$id %in% tr))$delta
  ids <- unique(q$id)
  C <- do.call(cbind,lapply(c(FALSE,TRUE),function(s) {
    ok <- q$st==s
    a <- mean_shift(y[ok,,drop=FALSE],q$sw[ok],q$id[ok])
    a[match(ids,rownames(a)),,drop=FALSE]
  }))
  list(train=C[ids %in% tr,,drop=FALSE],test=C[!ids %in% tr,,drop=FALSE])
}
response_validation <- function(d,mods,B=40L) {
  # Internal stress test with new R splits and a plug-in covariance. A
  # smaller grid is used for validation. No holdout informs an adjustment.
  set.seed(20261247)
  fs <- lapply(groups,function(g) mods[[paste0(g,2)]]$fit)
  results <- lapply(seq_len(B),function(b) {
    dd <- lapply(fs,function(f) {
      repeat {
        take <- sample.int(length(f$ids),round(.7*length(f$ids)))
        if(all(colSums(is.finite(f$C[take,]))>=5) && all(colSums(is.finite(f$C[-take,]))>=2)) break
      }
      holdout_contrasts(d,f$q,f$ids[take])
    })
    inp <- plug_in(lapply(dd,"[[","train"),d$panel)
    grid <- spread_fit(inp,m=9L)
    # Integrate the conditional posterior means over 80 shared grid draws.
    B0 <- 80L
    draw <- arrayInd(sample.int(length(grid$p),B0,TRUE,as.numeric(grid$p)),dim(grid$p))
    scale <- matrix(grid$v[draw],B0,4)
    H <- diag(3)[rep(1:3,each=2),]
    s <- rep(c(1,-1),3)
    Z <- cbind(1,s,H,s*H)
    pred <- inp$y*0
    for(i in seq_len(B0)) {
      prior <- tcrossprod(sweep(Z,2,scale[i,c(1,2,3,3,3,4,4,4)],"*"))
      for(j in seq_along(d$panel)) {
        pred[,j] <- pred[,j]+prior%*%solve(prior+inp$S[,,j],inp$y[,j])/B0
      }
    }
    error <- function(p) {
      losses <- unlist(lapply(1:3,function(g) {
        gg <- 2*g-c(1,0)
        diff <- sweep(dd[[g]]$test,2,c(t(p[gg,])))
        rowMeans(diff^2,na.rm=TRUE)
      }))
      mean(losses)
    }
    null <- error(inp$y*0)
    c(zero=null,training_means=error(inp$y),hierarchical=error(pred))
  })
  a <- do.call(rbind,results)
  skill <- 1-a/a[,1]
  data.frame(model=colnames(a),splits=B,mean_mse=colMeans(a),mean_skill=colMeans(skill),
             split_q025=apply(skill,2,quantile,.025),split_q975=apply(skill,2,quantile,.975),
             fraction_positive=colMeans(skill>0),row.names=NULL)
}
