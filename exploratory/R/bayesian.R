# Three diagnoses x two directions per genus. Two independent shared terms
# and two sets of diagnosis deviations have separate half-normal scales.
spread_names <- c("tau_alpha","tau_beta","omega_alpha","omega_beta")
model_inputs <- function(fits) {
  G <- nrow(fits[[1]]$fit$summary)
  y <- matrix(0,6,G)
  S <- array(0,c(6,6,G))
  for(g in seq_along(groups)) {
    f <- fits[[g]]
    idx <- 2*g-c(1,0)
    n <- f$tab$contributors[c(1,G+1)]
    sc <- sqrt(n/(n-3))
    for(j in seq_len(G)) {
      jj <- c(j,j+G)
      y[idx,j] <- f$tab$estimate[jj]
      S[idx,idx,j] <- cov(f$boot[,jj])*tcrossprod(sc)
    }
  }
  list(y=y,S=S,genus=fits[[1]]$fit$summary$genus)
}
spread_loglik <- function(y,S,v) {
  # Rotate each 2x2 covariance into half-sum and half-difference axes.
  # Integrate the group deviations, then apply a two-column determinant
  # lemma for the common terms. The Jacobian is constant on the grid.
  m <- length(v)
  ta <- rep(v^2,m); tb <- rep(v^2,each=m)
  oa <- rep(v^2,m); ob <- rep(v^2,each=m)
  ll <- matrix(0,m*m,m*m)
  for(j in seq_len(ncol(y))) {
    a <- b <- c0 <- f <- h <- q <- ld <- numeric(m*m)
    for (g in seq_len(3)) {
      i <- 2*g-1L; k <- i+1L
      X <- (y[i,j]+y[k,j])/2; Y <- (y[i,j]-y[k,j])/2
      A <- (S[i,i,j]+S[k,k,j]+2*S[i,k,j])/4+oa
      B <- (S[i,i,j]+S[k,k,j]-2*S[i,k,j])/4+ob
      C <- (S[i,i,j]-S[k,k,j])/4
      det <- A*B-C*C
      stopifnot(min(det)>0)
      a <- a+B/det; b <- b+A/det; c0 <- c0-C/det
      f <- f+(B*X-C*Y)/det; h <- h+(A*Y-C*X)/det
      q <- q+(B*X^2+A*Y^2-2*C*X*Y)/det; ld <- ld+log(det)
    }
    D <- 1+outer(ta,a)+outer(tb,b)+outer(ta*tb,a*b-c0^2)
    reduction <- outer(ta,f^2)+outer(tb,h^2)+outer(ta*tb,b*f^2+a*h^2-2*c0*f*h)
    ll <- ll-.5*sweep(log(D)-reduction/D,2,ld+q,"+")
  }
  array(ll,rep(m,4))
}
normalise <- function(logw) { a <- exp(logw-max(logw)); a/sum(a) }
spread_fit <- function(inp,m=32L,upper=1.2) {
  v <- upper*seq(0,1,length.out=m)^2
  edges <- c(0,(v[-1]+head(v,-1))/2,upper)
  ll <- spread_loglik(inp$y,inp$S,v)
  result <- list()
  for (sigma in c(1,.5,Inf)) {
    lp <- log(diff(edges))-v^2/(2*sigma^2)
    p <- ll
    for(i in 1:4) p <- sweep(p,i,lp,"+")
    p <- normalise(p)
    if(sigma==1) base <- p
    result[[as.character(sigma)]] <- bind(lapply(1:4,function(i) {
      pm <- apply(p,i,sum)
      cdf <- c(0,cumsum(pm))
      k <- !duplicated(cdf)
      z <- approx(cdf[k],edges[k],xout=c(.025,.5,.975,.95))$y
      prob <- 1-approx(edges,cdf,xout=c(.2,.5))$y
      data.frame(prior_scale=if(is.finite(sigma)) as.character(sigma) else "uniform",spread=spread_names[i],median=z[2],low=z[1],high=z[3],
                 bound95=z[4],prob_above_0p2=prob[1],prob_above_0p5=prob[2],mass_at_grid_edge=pm[m])
    }))
  }
  list(table=bind(result),p=base,v=v)
}
posterior_effects <- function(inp,grid,B=4000L) {
  # Conditional Gaussian simulation. A shared sampled grid cell is used
  # across genera on a given draw. No Markov chain is required.
  set.seed(20261241)
  cells <- arrayInd(sample.int(length(grid$p),B,replace=TRUE,prob=as.numeric(grid$p)),dim(grid$p))
  scale <- matrix(grid$v[cells],B,4)[,c(1,2,3,3,3,4,4,4)]
  group <- diag(3)[rep(1:3,each=2),]
  s <- rep(c(1,-1),3)
  Z <- cbind(1,s,group,group*s)
  M <- rbind(cbind(1,c(1,-1),matrix(0,2,6)),Z)
  out <- lapply(seq_along(inp$genus),function(j) {
    y <- inp$y[,j]; S <- inp$S[,,j]
    simulated <- matrix(rnorm(8*B),B)*scale
    eps <- matrix(rnorm(6*B),B)%*%chol(S)
    residual <- matrix(y,B,6,byrow=TRUE)-simulated%*%t(Z)-eps
    draws <- t(vapply(seq_len(B),function(b) {
      A <- t(Z)*scale[b,]^2
      simulated[b,]+as.numeric(A%*%solve(S+Z%*%A,residual[b,]))
    },numeric(8)))
    D <- draws%*%t(M)
    q <- apply(D,2,quantile,c(.025,.5,.975))
    data.frame(genus=inp$genus[j],group=rep(c("shared by the groups",groups),each=2),
               direction=rep(c("starting","stopping"),4),observed=c(NA,NA,y),
               standard_error_used=c(NA,NA,sqrt(diag(S))),posterior_median=q[2,],
               low=q[1,],high=q[3,],prob_positive=colMeans(D>0),row.names=NULL)
  })
  bind(out)
}
bayes_models <- function(fits) {
  inp <- model_inputs(fits)
  grid <- spread_fit(inp)
  list(hierarchical_scales=grid$table,hierarchical_shifts=posterior_effects(inp,grid))
}
