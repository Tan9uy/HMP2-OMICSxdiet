# Estimate the later composition. Features that require the later visit are
# included only in the updated model. Every split is made by participant.
split_ids <- function(people, seed) {
  ids <- sort(unique(people))
  set.seed(seed)
  setNames(sample(rep(1:4, length.out = length(ids))), ids)
}

ridge_data <- function(study) {
  e <- study$intervals
  p <- study$p
  id <- e$participant_id
  who <- sort(unique(id))
  k <- match(id, who)
  a <- sqrt(p[e$earlier_id, , drop = FALSE])
  b <- sqrt(p[e$later_id, , drop = FALSE])
  x <- with(e, cbind(weeks = gap_days/7, starting = start_y,
                     toward = !start_y & end_y, away = start_y & !end_y))
  stopifnot(all(is.finite(a)), all(is.finite(b)), all(is.finite(x)))
  list(a=a, b=b, y=b-a, x=x, who=who, k=k, weight=1/tabulate(k)[k],
       source=study$all_people, frozen=e$outer_fold)
}

scale_terms <- function(m, tr, te, w) {
  mu <- as.numeric(crossprod(w, m[tr, , drop=FALSE]))
  varying <- vapply(seq_len(ncol(m)), function(j) any(m[tr,j] != m[tr[1L],j]), logical(1))
  centred <- sweep(m, 2, mu, "-")
  centred[, !varying] <- 0
  sd <- sqrt(colSums(w * centred[tr, , drop=FALSE]^2))
  sd[!varying] <- 1
  z <- sweep(centred, 2, sd, "/")
  list(train=z[tr, , drop=FALSE], test=z[te, , drop=FALSE])
}

# Each equation has one genus-specific predictor and a few common predictors.
# Block elimination gives exactly the weighted ridge normal equations, without
# fitting 187 separate lm objects. The intercept (the weighted mean) is unpenalised.
loss_grid <- function(d, tr, te, cols, grid) {
  stopifnot(!length(intersect(d$k[tr],d$k[te])))
  w <- d$weight[tr] / sum(d$weight[tr])
  own <- scale_terms(d$a, tr, te, w)
  shared <- scale_terms(d$x[,cols,drop=FALSE], tr, te, w)
  mu <- as.numeric(crossprod(w, d$y[tr, ]))
  y <- sweep(d$y[tr, ], 2, mu, "-")
  zz <- crossprod(shared$train, w*shared$train)
  za <- crossprod(shared$train, w*own$train)
  zy <- crossprod(shared$train, w*y)
  aa <- colSums(w*own$train^2)
  ay <- colSums(w*own$train*y)
  vapply(grid, function(lambda) {
    inv <- solve(zz + diag(lambda, length(cols)))
    b <- (ay-colSums(za*(inv %*% zy))) / (aa+lambda-colSums(za*(inv %*% za)))
    shared_b <- inv %*% (zy-sweep(za, 2, b, "*"))
    delta <- sweep(shared$test %*% shared_b + sweep(own$test,2,b,"*"),2,mu,"+")
    h <- pmax(d$a[te, ]+delta, 0)
    size <- sqrt(rowSums(h^2))
    empty <- size == 0
    if (any(empty)) {
      h[empty,] <- d$a[te[empty], , drop=FALSE]
      size[empty] <- 1
    }
    h <- h / size
    stopifnot(max(abs(rowSums(h^2)-1)) < 1e-10)
    0.5*rowSums((h-d$b[te, ])^2)
  }, numeric(length(te)))
}

nested <- function(d, seed, grid=c(1,.1,.01,.001), earlier_check=FALSE) {
  pf <- unname(split_ids(d$source, seed)[d$who])
  f <- pf[d$k]
  stopifnot(!anyNA(f), all(1:4 %in% unique(f)), all(diff(grid)<0))
  if (seed == 20261121) stopifnot(all(d$frozen == f))
  losses <- cbind(carry=0.5*rowSums(d$y^2), baseline=NA_real_, update=NA_real_)
  penalties <- matrix(NA_real_, 4, 2)
  inner <- list()
  for (h in 1:4) {
    for (j in 1:2) {
      cols <- seq_len(if (earlier_check) j else 2*j)
      inner_sum <- numeric(length(grid))
      for (v in setdiff(1:4,h)) {
        valid <- which(f==v)
        train <- which(f!=h & f!=v)
        val_loss <- loss_grid(d,train,valid,cols,grid)
        inner_sum <- inner_sum + colSums(d$weight[valid] * val_loss)
      }
      score <- inner_sum/sum(pf!=h)
      # Descending grid makes which.min break exact ties in favour of shrinkage.
      best <- grid[which.min(score)]
      penalties[h,j] <- best
      inner[[length(inner)+1L]] <- data.frame(fold=h, lambda=grid,
        model=colnames(losses)[j+1L], inner_loss=score)
      losses[f==h,j+1L] <- loss_grid(d,which(f!=h),which(f==h),cols,best)
    }
  }
  person <- rowsum(losses*d$weight, d$k, reorder=TRUE)
  gain <- cbind(baseline=person[,1]-person[,2], update=person[,2]-person[,3])
  stopifnot(nrow(person)==length(pf), all(is.finite(person)))
  folds <- data.frame(fold=1:4, people=tabulate(pf), intervals=tabulate(f),
                      gain=as.numeric(tapply(gain[,2],pf,mean)),
                      lambda_baseline=penalties[,1], lambda_update=penalties[,2])
  list(loss=colMeans(person), fold=pf, gain=gain, folds=folds, tuning=do.call(rbind,inner))
}

# Paired cluster bootstrap, conditional on the original fits. Keep the four
# fold sizes fixed. Divide the limits by the observed comparator for percentages.
gain_table <- function(fit) {
  set.seed(20261129)
  reps <- matrix(0, 5000L, 2L)
  for (h in 1:4) {
    u <- which(fit$fold==h)
    n <- length(u)
    ii <- u[sample.int(n,n*5000L,replace=TRUE)]
    for (j in 1:2) reps[,j] <- reps[,j] + colSums(matrix(fit$gain[ii,j],nrow=n))
  }
  limits <- apply(reps/length(fit$fold),2,quantile,c(.025,.975),names=FALSE)
  mean_gain <- colMeans(fit$gain)
  denom <- fit$loss[1:2]
  data.frame(model=c("baseline","update"), comparator=c("carry","baseline"),
    loss=unname(fit$loss[2:3]), comparator_loss=unname(denom),
    gain=mean_gain, ci_low=limits[1,], ci_high=limits[2,],
    pct=100*mean_gain/denom, pct_low=100*limits[1,]/denom, pct_high=100*limits[2,]/denom,
    improved=colSums(fit$gain>0), row.names=NULL)
}

predict_study <- function(study) {
  d <- ridge_data(study)
  original <- nested(d, 20261121L)
  wide <- nested(d, 20261121L, c(10,3,1,.1,.01,.001))
  # Separate post hoc check. Stage 1 contains the earlier profile and time only.
  # Stage 2 adds the earlier answer. Neither model includes the later answer.
  early_fit <- nested(d, 20261121L, earlier_check=TRUE)
  early <- gain_table(early_fit)
  early$model <- c("profile_time","baseline")
  early$comparator <- c("carry","profile_time")
  stopifnot(abs(early$loss[2] - original$loss[2]) < 1e-12)
  splits <- do.call(rbind, lapply(20261121:20261145, function(seed) {
    fit <- if (seed==20261121) original else nested(d,seed)
    data.frame(seed=seed, carry=fit$loss[[1]], baseline=fit$loss[[2]], update=fit$loss[[3]],
      baseline_pct=100*mean(fit$gain[,1])/fit$loss[[1]],
      update_pct=100*mean(fit$gain[,2])/fit$loss[[2]])
  }))
  list(benchmark=gain_table(original), earlier_check=early, folds=original$folds, tuning=original$tuning,
       expanded=gain_table(wide), expanded_folds=wide$folds, splits=splits)
}
