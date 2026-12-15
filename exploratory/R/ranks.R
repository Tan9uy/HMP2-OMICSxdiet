# Conditional label exchange is exploratory. Shared kits and calendar order
# may break exchangeability. Keep it separate from group prediction.
shuffle_arm <- function(d,q,L,B,seed) {
  set.seed(seed)
  strata <- split(seq_len(nrow(q)),q$id)
  k <- match(q$id,unique(q$id)); w <- 1/tabulate(k)[k]
  N <- length(strata); G <- ncol(d$Y)
  X <- if(L>0) d$clean else d$Y
  y <- X[q$b,]-X[q$a,]
  z <- as.matrix(q[,zfields(q,L),drop=FALSE])
  prs <- do.call(rbind,lapply(strata,function(i) {
    u <- t(combn(i,2L))
    n1 <- sum(q$sw[i])
    cbind(u,w=1/(n1*(length(i)-n1)))
  }))
  a <- prs[,1]; b <- prs[,2]
  dy <- y[a,]-y[b,]
  dz <- z[a,,drop=FALSE]-z[b,,drop=FALSE]
  yc <- within_mat(y,q$id)
  if(ncol(z)) {
    zc <- within_mat(z,q$id)
    H <- sym_inv(crossprod(zc,w*zc))%*%t(w*zc)
    gamma0 <- H%*%yc
    resid <- yc-zc%*%gamma0
    base <- dy-dz%*%gamma0
  }
  totals <- matrix(0,B+1L,G)
  for(start in seq(1L,B+1L,by=125L)) {
    ix <- start:min(B+1L,start+124L)
    labels <- matrix(as.numeric(q$sw),nrow(q),length(ix))
    for(i in strata) {
      key <- matrix(runif(length(i)*length(ix)),length(i))
      pick <- order(rep(seq_along(ix),each=length(i)),key)
      labels[i,] <- q$sw[i[((pick-1L)%%length(i))+1L]]
    }
    if(start==1L) labels[,1] <- q$sw
    weights <- (labels[a,,drop=FALSE]-labels[b,,drop=FALSE])*prs[,3]
    if(ncol(z)) {
      # Partial regression refits the label-dependent nuisance slopes
      # for every shuffle without solving B large systems.
      lab <- within_mat(labels,q$id)
      gamma_s <- H%*%lab
      rem <- lab-zc%*%gamma_s
      beta <- crossprod(rem,w*resid)/colSums(w*rem^2)
      corr <- dz%*%gamma_s
      for(j in seq_len(G)) {
        score <- base[,j]+sweep(corr,2,beta[,j],"*")
        totals[ix,j] <- colSums(weights*sign(score))*.5
      }
    } else totals[ix,] <- .5*crossprod(weights,sign(dy))
  }
  list(values=totals,arms=N)
}
rank_diagnostic <- function(d,fit,g,B=5000L) {
  q <- fit$q
  A <- shuffle_arm(d,q[!q$st,],2L,B,seeds[g]+20000L)
  B0 <- shuffle_arm(d,q[q$st,],2L,B,seeds[g]+21000L)
  r <- (A$values-B0$values)/(A$arms+B0$arms)
  stopifnot(max(abs(r[1,]+.5-fit$summary$auc_reversible))<1e-10)
  obs <- abs(r[1,]); null <- abs(r[-1,])
  mx <- apply(null,1,max)
  data.frame(set=g,genus=d$panel,auc_reversible=fit$summary$auc_reversible,
     exchange_tail=(1+colSums(sweep(null,2,obs-1e-9,">=")))/(B+1),
     exchange_max22=vapply(obs,function(a)(1+sum(mx>=a-1e-9))/(B+1),numeric(1)),
     exchange_global=(1+sum(rowSums(null^2)>=sum(obs^2)-1e-9))/(B+1),draws=B,row.names=NULL)
}
