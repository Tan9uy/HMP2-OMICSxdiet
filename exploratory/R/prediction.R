# A separate prediction experiment. Keep every person's intervals in one
# outer fold. The optional path-conditional analysis is in R/path_test.R.
train_changes <- function(d,q,L,tr) {
  ids <- unique(q$id[tr])
  z <- as.matrix(q[,zfields(q[tr,],L),drop=FALSE])
  X <- d$Y
  if(L>0) {
    theta <- fit_batch(d,d$ok & d$m$id %in% ids)
    X <- X-d$U%*%theta
  }
  y <- X[q$b,]-X[q$a,]
  if(ncol(z)) for(s in c(FALSE,TRUE)) {
    v <- q$st==s; j <- intersect(which(v),tr)
    beta <- wls(cbind(q$sw[j],z[j,,drop=FALSE]),y[j,],q$id[j])
    y[v,] <- y[v,]-z[v,,drop=FALSE]%*%beta[-1,,drop=FALSE]
  }
  list(delta=y,profile=X)
}
within_auc <- function(y,p) {
  a <- sum(y); b <- length(y)-a
  stopifnot(a>0,b>0)
  (sum(rank(p,ties.method="average")[y])-a*(a+1)/2)/(a*b)
}
reverse_model <- function(d,q,g,item,L=2L,trees=TRUE) {
  id <- q$id; f <- folds_of(d,id)
  Y <- matrix(as.numeric(q$sw),ncol=1)
  rules <- c("ridge",if(trees)c("forest","boosting"))
  prob <- matrix(NA_real_,nrow(q),length(rules),dimnames=list(NULL,rules))
  for(h in 1:4) {
    tr <- which(f!=h)
    X <- train_changes(d,q,L,tr)$delta
    if(g=="All") X <- cbind(X,q$group=="UC",q$group=="nonIBD")
    for(s in c(FALSE,TRUE)) {
      a <- which(f!=h & q$st==s); b <- which(f==h & q$st==s)
      if(!length(b)) next
      stopifnot(!length(intersect(id[a],id[b])))
      prob[b,1] <- estimate_ridge(X,Y,a,b,person_weights(id))
      if(trees)for(method in c("forest","boosting"))
        prob[b,method] <- ensemble(X,Y,id,a,b,20261217+h,method)
    }
  }
  stopifnot(all(is.finite(prob)))
  strata <- split(seq_along(id),paste(id,q$st))
  s <- vapply(strata,function(i) q$st[i[1]],logical(1))
  bind(lapply(colnames(prob),function(method) {
    score <- vapply(strata,function(i) within_auc(q$sw[i],prob[i,method]),numeric(1))
    bind(lapply(c("after starting","after stopping","both"),function(k) {
      take <- switch(k,"after starting"=!s,"after stopping"=s,"both"=rep(TRUE,length(s)))
      data.frame(item=item,set=g,level=L,learner=method,direction=k,participant_directions=sum(take),auc=mean(score[take]))
    }))
  }))
}
reverse_runs <- function(d,v,ff,cores) {
  jobs <- lapply(ff$models,function(m) list(item=m$item,g=m$set,q=m$fit$q,L=2L))
  for(L in 0:1) for(g in sets) jobs[[length(jobs)+1L]] <-
    list(item="whole grain",g=g,q=subset_set(v[v[[paste0("L",L)]],],g),L=L)
  runs <- parallel::mclapply(jobs,function(a) reverse_model(d,a$q,a$g,a$item,a$L),
        mc.cores=cores,mc.set.seed=FALSE)
  stopifnot(!any(vapply(runs,inherits,logical(1),"try-error")))
  bind(runs)
}
softmax <- function(x) {
  p <- exp(x-apply(x,1,max))
  p/rowSums(p)
}
diagnosis_features <- function(d,fit,train) {
  q <- fit$q; ids <- fit$ids
  terms <- train_changes(d,q,2,which(q$id %in% ids[train]))
  r <- seq_along(ids)
  prof <- t(vapply(ids,function(i) {
    k <- unique(c(q$a[q$id==i],q$b[q$id==i]))
    colMeans(terms$profile[k,,drop=FALSE])
  },numeric(ncol(d$Y))))
  response <- do.call(cbind,lapply(c(FALSE,TRUE),function(s) {
    sel <- q$st==s
    a <- mean_shift(terms$delta[sel,,drop=FALSE],q$sw[sel],q$id[sel])
    a[match(ids,rownames(a)),,drop=FALSE]
  }))
  pattern <- 1*is.finite(response[,c(1,ncol(response))])
  list(availability=pattern,profile=prof,response=response,combined=cbind(prof,response))
}
class_inputs <- function(X,tr) {
  mu <- colMeans(X[tr,,drop=FALSE],na.rm=TRUE)
  mu[!is.finite(mu)] <- 0
  z <- sweep(X,2,mu)
  z[!is.finite(z)] <- 0
  s <- sqrt(colMeans(z[tr,,drop=FALSE]^2))
  s[s<1e-10] <- 1
  sweep(z,2,s,"/")
}
classify <- function(X,Y,id,tr,te,model,seed) {
  x <- class_inputs(X,tr)
  A <- x[tr,,drop=FALSE]; b <- x[te,,drop=FALSE]; y <- Y[tr,,drop=FALSE]
  if(model=="forest") {
    Z <- ensemble(x,Y,id,tr,te,seed,"forest")
    return((Z+1e-6)/(1+3e-6))
  }
  if(model=="ridge") return(softmax(estimate_ridge(x,Y,tr,te,rep(1,nrow(x)))))
  # Equal priors. For unit observation variance, a N(0,1/4) group-mean
  # prior gives posterior mean sum/(n+4), predictive variance 1+1/(n+4).
  if(model=="shrinkage") {
    scores <- vapply(1:3,function(k) {
      z <- A[y[,k]==1,,drop=FALSE]
      n <- nrow(z); mu <- colSums(z)/(n+4)
      var <- 1+1/(n+4)
      -.5*(rowSums(sweep(b,2,mu)^2)/var+ncol(A)*log(var))
    },numeric(nrow(b)))
    return(softmax(scores))
  }
  if(model=="kernel") {
    D <- as.matrix(dist(rbind(A,b)))
    i <- seq_len(nrow(A)); j <- nrow(A)+seq_len(nrow(b))
    h <- median(D[i,i][upper.tri(D[i,i])])
    if(h<=0) h <- 1
    K <- exp(-D/h)
    return(softmax(K[j,i,drop=FALSE]%*%solve(K[i,i]+diag(.5,nrow(A)),y)))
  }
  stop("Unknown classifier")
}
class_trial <- function(d,model) {
  f <- model$fit; ids <- f$ids
  g <- d$m$group[match(ids,d$m$id)]
  Y <- diag(3)[match(g,groups),]
  set.seed(20261222)
  fold <- integer(length(ids))
  for(k in groups) fold[g==k] <- sample(rep(1:4,length.out=sum(g==k)))
  store <- list()
  for(h in 1:4) {
    tr <- which(fold!=h); te <- which(fold==h)
    A <- diagnosis_features(d,f,tr)
    # Predictor ranking uses only the training subset. A fixed shortlist
    # discovered using all participants would bias the trial.
    Z <- class_inputs(A$response,tr)
    means <- crossprod(Y[tr,],Z[tr,])/colSums(Y[tr,])
    importance <- colSums(means^2)
    A$top5 <- Z[,order(importance,decreasing=TRUE)[1:5]]
    for(feature in names(A)) for(rule in c("ridge","forest","shrinkage","kernel")) {
      tag <- paste(feature,rule,sep="_")
      if(is.null(store[[tag]])) store[[tag]] <- matrix(NA_real_,length(ids),3)
      store[[tag]][te,] <- classify(A[[feature]],Y,ids,tr,te,rule,20261210+h)
    }
  }
  bind(lapply(names(store),function(k) {
    p <- store[[k]]
    stopifnot(all(is.finite(p)),max(abs(rowSums(p)-1))<1e-8)
    yhat <- max.col(p,ties.method="first")
    acc <- yhat==match(g,groups)
    per <- sapply(groups,function(group) mean(acc[g==group]))
    tag <- strsplit(k,"_",fixed=TRUE)[[1]]
    data.frame(item=model$item,features=tag[1],learner=tag[2],participants=length(g),
      accuracy=mean(acc),balanced_accuracy=mean(per),recall_CD=per[1],recall_UC=per[2],
      recall_nonIBD=per[3],log_score=mean(log(p[Y==1])),brier=mean(rowSums((p-Y)^2)),row.names=NULL)
  }))
}
diagnosis_runs <- function(d,ff,cores) {
  M <- Filter(function(m) m$set=="All",ff$models)
  a <- parallel::mclapply(M,function(m)class_trial(d,m),mc.cores=cores,mc.set.seed=FALSE)
  stopifnot(!any(vapply(a,inherits,logical(1),"try-error")))
  bind(a)
}
