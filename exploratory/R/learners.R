# R implementations of exploratory learners. They use a common set of
# participant folds. They are alternatives to the earlier tree ensembles.
folds_of <- function(d,id) {
  parts <- lapply(groups,function(g) split_ids(d$m$id[d$m$group==g],20261121L))
  f <- do.call(c,parts)
  stopifnot(!anyDuplicated(names(f)),all(id %in% names(f)))
  unname(f[id])
}
person_weights <- function(id) {
  k <- match(id,unique(id)); 1/tabulate(k)[k]
}
by_id <- function(M,id) rowsum(M,id)/as.numeric(table(id))

# The squared distance of node means is proportional to the quantity
# below. For a binary/one-hot response, n * left_total - left_n * total
# is an integer. Form it before division so equal splits remain equal.
# For continuous responses sum observations by column in the same order.
split_gain <- function(L,ys,left,n) {
  den <- left*(n-left)
  if(ncol(ys)==1L) {
    y <- ys[,1]
    d <- n*colSums(L*y)-left*sum(y)
    return((d/n)^2/den)
  }
  z <- numeric(ncol(L))
  for(k in seq_len(ncol(ys))) {
    y <- ys[,k]
    d <- n*colSums(L*y)-left*sum(y)
    z <- z+(d/n)^2
  }
  z/den
}
# Preserve the order of the randomly proposed features for numerical ties.
# The same training threshold applies to both training and held-out rows.
split_choice <- function(gain) {
  best <- max(gain)
  if(best<=1e-18)return(NA_integer_)
  which(gain >= best*(1-1e-12))[1L]
}

# Randomised regression tree. Squared-error splits are scored on a random
# subset of responses in high dimensions. Each leaf predicts all responses.
tree_predict <- function(X,Y,idx,to,depth,mtry,minleaf=5L) {
  y <- Y[idx,,drop=FALSE]
  n <- length(idx)
  leaf <- function() matrix(colMeans(y),length(to),ncol(y),byrow=TRUE)
  if (depth==0L || n<2L*minleaf || !length(to)) return(leaf())
  cols <- sample.int(ncol(X),min(mtry,ncol(X)))
  x <- X[idx,cols,drop=FALSE]
  # Candidate cut points are observed values, sampled in the training node.
  s <- x[cbind(sample.int(n,length(cols),replace=TRUE),seq_along(cols))]
  # Treat roundoff around the sampled predictor cut as equality.
  s <- s+1e-10*pmax(1,abs(s))
  L <- x <= rep(s, each=n)
  left <- colSums(L)
  good <- which(left>=minleaf & n-left>=minleaf)
  if(!length(good)) return(leaf())
  ys <- if(ncol(y)>8L) y[,sample.int(ncol(y),8L),drop=FALSE] else y
  gain <- split_gain(L[,good,drop=FALSE],ys,left[good],n)
  select <- split_choice(gain)
  if(is.na(select)) return(leaf())
  u <- good[select]
  tr <- L[,u]; te <- X[to,cols[u]]<=s[u]
  ans <- matrix(0,length(to),ncol(y))
  if(any(te)) ans[te,] <- tree_predict(X,Y,idx[tr],to[te],depth-1L,mtry,minleaf)
  if(any(!te)) ans[!te,] <- tree_predict(X,Y,idx[!tr],to[!te],depth-1L,mtry,minleaf)
  ans
}
ensemble <- function(X,Y,id,tr,te,seed,method,ntrees=48L) {
  stopifnot(!length(intersect(id[tr],id[te])),all(is.finite(X)),all(is.finite(Y[tr,,drop=FALSE])))
  set.seed(seed)
  people <- split(tr,id[tr])
  m <- length(people)
  p <- max(2L,ceiling(sqrt(ncol(X))))
  if(method=="forest") {
    ans <- matrix(0,length(te),ncol(Y))
    for (i in seq_len(ntrees)) {
      rows <- unlist(people[sample.int(m,m,replace=TRUE)],use.names=FALSE)
      ans <- ans+tree_predict(X,Y,rows,te,5L,p)
    }
    return(ans/ntrees)
  }
  stopifnot(method=="boosting")
  pred <- matrix(colMeans(Y[tr,,drop=FALSE]),nrow(Y),ncol(Y),byrow=TRUE)
  rows_all <- c(tr,te)
  for(i in seq_len(ntrees)) {
    rows <- unlist(people[sample.int(m,ceiling(.8*m))],use.names=FALSE)
    residual <- Y[tr,,drop=FALSE]-pred[tr,,drop=FALSE]
    target <- matrix(0,nrow(Y),ncol(Y)); target[tr,] <- residual
    pred[rows_all,] <- pred[rows_all,]+.08*tree_predict(X,target,rows,rows_all,2L,2L*p)
  }
  pred[te,,drop=FALSE]
}
estimate_ridge <- function(X,Y,tr,te,w,lambda=.1) {
  w <- w[tr]/sum(w[tr])
  x <- scale_terms(X,tr,te,w)
  mu <- as.numeric(crossprod(w,Y[tr,,drop=FALSE]))
  y <- sweep(Y[tr,,drop=FALSE],2,mu)
  b <- solve(crossprod(x$train,w*x$train)+diag(lambda,ncol(X)),crossprod(x$train,w*y))
  sweep(x$test%*%b,2,mu,"+")
}
project_loss <- function(start,change,end) {
  x <- pmax(start+change,0)
  zero <- rowSums(x^2)==0
  if(any(zero)) x[zero,] <- start[zero,]
  x <- x/sqrt(rowSums(x^2))
  .5*rowSums((x-end)^2)
}
forward <- function(d,v,g,full,trees=TRUE,tree_seed=20261210L) {
  q <- subset_set(if(full) v[v$complete,] else v,g)
  id <- q$id; f <- folds_of(d,id); m <- d$m
  a <- sqrt(d$P[q$a,]); b <- sqrt(d$P[q$b,])
  fam <- if(full) "all foods" else "whole grain"
  extra <- if(full) {
    A <- d$F[q$a,]>=4; B <- d$F[q$b,]>=4
    cbind(!A & B,A & !B)
  } else cbind(!q$st & q$sw,q$st & q$sw)
  x0 <- cbind(q$weeks,as.numeric(q$st))
  cov <- cbind(m$batch[q$a]!=m$batch[q$b],m$depth[q$b]-m$depth[q$a],m$age[q$a],m$female[q$a])
  if(g=="All") cov <- cbind(cov,q$group=="UC",q$group=="nonIBD")
  X <- function(train,update,protocol) {
    x <- x0
    if(!protocol) {
      z <- cov
      z[is.na(z[,3]),3] <- median(z[train,3],na.rm=TRUE)
      x <- cbind(x,z)
    }
    if(update) x <- cbind(x,extra)
    stopifnot(all(is.finite(x)))
    x
  }
  k <- match(id,unique(id))
  fd <- list(a=a,b=b,y=b-a,k=k,weight=person_weights(id))
  grid <- c(1,.1,.01,.001)
  output <- tuning <- list()
  methods <- c("ridge, protocol inputs","ridge",if(trees)c("forest","boosting"))
  for(learner in methods) {
    protocol <- learner=="ridge, protocol inputs"
    pred <- cbind(persistence=.5*rowSums(fd$y^2),baseline=NA_real_,update=NA_real_)
    for(h in 1:4) for(j in 1:2) {
      tr <- which(f!=h); te <- which(f==h)
      if(startsWith(learner,"ridge")) {
        score <- numeric(length(grid))
        for(inner in setdiff(1:4,h)) {
          train <- which(f!=h & f!=inner); test <- which(f==inner)
          fd$x <- X(train,j==2,protocol)
          losses <- loss_grid(fd,train,test,seq_len(ncol(fd$x)),grid)
          score <- score+colSums(fd$weight[test]*losses)
        }
        best <- grid[which.min(score)]
        fd$x <- X(tr,j==2,protocol)
        pred[te,j+1] <- loss_grid(fd,tr,te,seq_len(ncol(fd$x)),best)
        tuning[[length(tuning)+1L]] <- data.frame(set=g,scope=fam,learner=learner,
                 model=c("baseline","update")[j],fold=h,lambda=best)
      } else {
        x <- cbind(a,X(tr,j==2,FALSE))
        y <- ensemble(x,fd$y,id,tr,te,tree_seed+h,learner)
        pred[te,j+1] <- project_loss(a[te,],y,b[te,])
      }
    }
    stopifnot(!anyNA(pred))
    pp <- by_id(pred,id)
    gain <- pp[,2]-pp[,3]
    pf <- f[match(rownames(pp),id)]
    set.seed(20261129)
    draws <- numeric(5000L)
    for(h in 1:4) {
      ix <- which(pf==h); n <- length(ix)
      draws <- draws+colSums(matrix(gain[ix[sample.int(n,n*5000L,TRUE)]],n))
    }
    ci <- quantile(draws/nrow(pp),c(.025,.975),names=FALSE)
    output[[learner]] <- data.frame(scope=fam,set=g,learner=learner,participants=nrow(pp),intervals=nrow(q),
      loss_persistence=mean(pp[,1]),loss_baseline=mean(pp[,2]),loss_update=mean(pp[,3]),
      gain=mean(gain),gain_low=ci[1],gain_high=ci[2],participants_gain_positive=sum(gain>0),
      relative_gain=mean(gain)/mean(pp[,2]))
  }
  list(table=bind(output),tuning=bind(tuning))
}
forward_runs <- function(d,v,cores) {
  jobs <- expand.grid(set=sets,all=c(FALSE,TRUE),stringsAsFactors=FALSE)
  a <- parallel::mclapply(1:nrow(jobs),function(i)forward(d,v,jobs$set[i],jobs$all[i]),mc.cores=cores,mc.set.seed=FALSE)
  stopifnot(!any(vapply(a,inherits,logical(1),"try-error")))
  list(forward_gains=bind(lapply(a,"[[","table")),forward_tuning=bind(lapply(a,"[[","tuning")))
}
