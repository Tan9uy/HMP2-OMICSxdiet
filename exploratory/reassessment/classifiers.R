# Internal, non-clinical benchmarks. People, not visits, are classified.
# All prevalence screens below are estimated on training people only.
profile_bench <- function(d,meta) {
  ok <- d$m$usable & d$m$batch!="" & is.finite(d$m$depth)
  who <- d$m$id[ok]; ids <- sort(unique(who))
  P <- d$P[ok,,drop=FALSE]
  U <- d$U[ok,,drop=FALSE]
  i <- match(who,ids)
  m <- d$m[match(ids,d$m$id),]
  site_ok <- nzchar(trimws(meta$site_name))
  site <- meta$site_name[site_ok][match(ids,meta$id[site_ok])]
  stopifnot(!anyNA(site),!anyNA(m$group),length(unique(site))==5L)
  Y <- outer(m$group,groups,"==")*1
  demo <- cbind(ifelse(is.na(m$young),0,m$young),is.na(m$young),
                ifelse(is.na(m$female),0,m$female),is.na(m$female))*1
  codes <- outer(site,sort(unique(site)),"==")*1
  set.seed(8942L)
  fold <- integer(length(ids))
  for(k in groups) fold[m$group==k] <- sample(rep(1:4,length.out=sum(m$group==k)))
  pred <- list()
  for(h in 1:4) {
    tr <- which(fold!=h); te <- which(fold==h)
    j <- i %in% tr
    stopifnot(!length(intersect(who[j],who[!j])))
    for(panel in c("common","broad","unadjusted")) {
      eligible <- if(panel=="common") j&m$group[i]=="CD" else j
      sel <- colMeans(P[eligible,,drop=FALSE]>0)>=if(panel=="common") .50 else .10
      stopifnot(sum(sel)>=10L)
      V <- clr(P[,sel,drop=FALSE])
      u <- within_mat(U[j,,drop=FALSE],who[j])
      theta <- sym_inv(crossprod(u))%*%crossprod(u,within_mat(V[j,,drop=FALSE],who[j]))
      M <- rowsum(V-U%*%theta,i)/tabulate(i)
      if(panel!="unadjusted") {
        z <- cbind(1,demo)
        M <- M-z%*%sym_inv(crossprod(z[tr,]))%*%crossprod(z[tr,],M[tr,])
      }
      X <- class_inputs(M,tr)
      means <- crossprod(Y[tr,],X[tr,])/colSums(Y[tr,])
      ranking <- order(colSums(means^2),decreasing=TRUE)
      jobs <- c("ridge","forest","forest5","centroid5","centroid10","kernel","shrinkage","shrinkage5")
      if(panel=="broad") jobs <- c(jobs,"site_age")
      for(method in jobs) {
        cap <- if(endsWith(method,"5")) 5L else if(endsWith(method,"10")) 10L else ncol(X)
        W <- X[,ranking[seq_len(cap)],drop=FALSE]
        model <- sub("[0-9]+$","",method)
        if(method=="site_age") { W <- cbind(codes,demo[,1:2]);model <- "ridge" }
        p <- if(model=="centroid") {
          mu <- crossprod(Y[tr,],W[tr,])/colSums(Y[tr,])
          softmax(vapply(1:3,function(g)-rowSums(sweep(W[te,],2,mu[g,])^2),numeric(length(te))))
        } else classify(W,Y,ids,tr,te,model,55814L+h)
        tag <- paste(panel,method,sep="/")
        if(is.null(pred[[tag]])) pred[[tag]] <- matrix(NA_real_,length(ids),3)
        pred[[tag]][te,] <- p
      }
    }
  }
  bind(lapply(names(pred),function(tag) {
    p <- pred[[tag]]
    stopifnot(all(is.finite(p)),max(abs(rowSums(p)-1))<1e-8)
    guess <- max.col(p,ties.method="first")
    acc <- guess==match(m$group,groups)
    auc <- function(g,b) {
      k <- which(Y[,g]+Y[,b]>0)
      within_auc(Y[k,g]==1,p[k,g]/pmax(1e-30,p[k,g]+p[k,b]))
    }
    data.frame(panel=sub("/.*","",tag),rule=sub(".*/","",tag),participants=length(ids),
      accuracy=mean(acc),balanced_accuracy=mean(tapply(acc,m$group,mean)),
      auc_CD_against_UC=auc(1,2),auc_CD_against_nonIBD=auc(1,3),
      auc_UC_against_nonIBD=auc(2,3))
  }))
}

# Each ranking below is relearnt within training. The published 22-column
# response target is fixed for this descriptive within-cohort comparison.
feature_bench <- function(d,ff) {
  fit <- Filter(function(m)m$set=="All"&&m$item=="whole grain",ff$models)[[1]]$fit
  ids <- fit$ids
  y <- d$m$group[match(ids,d$m$id)]
  Y <- outer(y,groups,"==")*1
  pred <- list()
  set.seed(20261222)
  f <- integer(length(ids))
  for(g in groups) f[y==g] <- sample(rep(1:4,length.out=sum(y==g)))
  for(h in 1:4) {
    a <- which(f!=h); b <- which(f==h)
    M <- diagnosis_features(d,fit,a)
    for(feature in c("profile","response","combined")) {
      x <- class_inputs(M[[feature]],a)
      u <- crossprod(Y[a,],x[a,])/colSums(Y[a,])
      r <- order(colSums(u^2),decreasing=TRUE)
      for(k in c(2,5,10,ncol(x))) {
        tag <- paste(feature,k)
        if(is.null(pred[[tag]])) pred[[tag]] <- matrix(NA_real_,length(ids),3)
        pred[[tag]][b,] <- classify(x[,r[seq_len(k)],drop=FALSE],Y,ids,a,b,"ridge",8924L+h)
      }
    }
  }
  bind(lapply(names(pred),function(tag) {
    p <- pred[[tag]]
    stopifnot(all(is.finite(p)))
    a <- max.col(p,ties.method="first")==match(y,groups)
    data.frame(features=sub(" .*","",tag),coordinates=as.integer(sub(".* ","",tag)),
      people=length(y),accuracy=mean(a),balanced_accuracy=mean(tapply(a,y,mean)))
  }))
}
# Use the locked participant partitions for both sides. Change only the
# random tree seeds. Preserve the initial R implementation as replicate one.
tree_repeats <- function(d,v,core_dir) {
  x <- read.csv(file.path(core_dir,"forward_gains.csv"))
  first <- subset(x,scope=="whole grain"&learner%in%c("forest","boosting"))
  stats <- function(seed) {
    z <- bind(lapply(sets,function(g)forward(d,v,g,FALSE,tree_seed=seed)$table))
    z[z$learner%in%c("forest","boosting"),]
  }
  b <- stats(17654L)
  c0 <- stats(91572L)
  key <- function(y)paste(y$set,y$learner)
  stopifnot(identical(key(first),key(b)),identical(key(b),key(c0)))
  t <- data.frame(set=first$set,learner=first$learner,first=first$relative_gain,
             second=b$relative_gain,third=c0$relative_gain)
  t$mean_gain <- rowMeans(t[3:5])
  t
}
