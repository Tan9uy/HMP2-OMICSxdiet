# Distances are profile similarities. They have no geographic interpretation.
positions <- function(d,fit) {
  q <- fit$q
  kits <- lapply(fit$ids,function(id) unique(c(q$a[q$id==id],q$b[q$id==id])))
  means <- function(x) t(vapply(kits,function(i) colMeans(x[i,,drop=FALSE],na.rm=TRUE),numeric(ncol(x))))
  info <- d$m[match(fit$ids,d$m$id),]
  F <- center(means(d$F))
  F <- sweep(F,2,sqrt(colMeans(F^2)),"/")
  stopifnot(all(is.finite(F)))
  # Historical coding uses indicators for recorded under-18 and recorded female.
  info$young <- info$young %in% TRUE
  info$female <- info$female %in% TRUE
  list(microbiome=means(d$clean),diet=F,group=info$group,age_sex=cbind(young=info$young,female=info$female))
}
adjust_response <- function(x,pos,keep_group=FALSE) {
  H <- diag(3)[match(pos$group,groups),,drop=FALSE]
  H <- H[,colSums(H)>0,drop=FALSE]
  Z <- pos$age_sex
  out <- x
  for(j in seq_len(ncol(x))) {
    i <- is.finite(x[,j])
    design <- cbind(H[i,,drop=FALSE],Z[i,,drop=FALSE])
    fit <- lm.fit(design,x[i,j])
    if(keep_group) {
      b <- tail(fit$coefficients,2)
      b[is.na(b)] <- 0
      out[i,j] <- x[i,j]-center(Z[i,,drop=FALSE])%*%b
    } else out[i,j] <- fit$residuals
  }
  out
}
neighbours <- function(dist,k) {
  diag(dist) <- Inf
  W <- matrix(0,nrow(dist),ncol(dist))
  for(i in seq_len(nrow(W))) W[i,order(dist[i,])[seq_len(k)]] <- 1
  W <- pmax(W,t(W))
  W/rowSums(W)
}
moran_block <- function(Y,dist,k,B) {
  W <- neighbours(dist,k)
  z <- center(Y)
  z <- sweep(z,2,sqrt(colSums(z*z)),"/")
  score <- colSums(z*(W%*%z))
  # Permute participants as units. The Gram matrix evaluates the same
  # mean over genera without multiplying 22 columns on every shuffle.
  A <- tcrossprod(z)/ncol(z)
  ij <- which(W!=0,arr.ind=TRUE)
  w <- W[ij]; a <- ij[,1]; b <- ij[,2]
  n <- nrow(A)
  null <- vapply(seq_len(B),function(u) {
    p <- sample.int(n)
    sum(w*A[p[a]+(p[b]-1L)*n])
  },numeric(1))
  list(score=score,null=null)
}
gp_loglik <- function(Y,dist,lens,rho) {
  n <- nrow(Y)
  t(vapply(lens,function(l) {
    e <- eigen(exp(-dist/l),symmetric=TRUE)
    d <- 1+outer(pmax(0,e$values)-1,rho)
    v <- colSums(e$vectors); u <- crossprod(e$vectors,Y)
    c0 <- colSums(v^2/d)
    a <- crossprod(u^2,1/d)
    b <- crossprod(u*v,1/d)
    q <- a-sweep(b^2,2,c0,"/")
    stopifnot(min(q)>0)
    -.5*(colSums(log(d))+log(c0))*ncol(Y)-.5*(n-1)*colSums(log(q))
  },numeric(length(rho))))
}
gp_table <- function(ll,lens,rho,d5) {
  weights <- normalise(ll)
  p <- colSums(weights)
  quant <- function(x,p,probs=c(.025,.5,.975,.95)) {
    i <- order(x)
    vapply(probs,function(a) x[i][which(cumsum(p[i])>=a)[1]],numeric(1))
  }
  r <- quant(rho,p)
  cr <- quant(c(outer(exp(-d5/lens),rho)),c(weights))
  data.frame(rho_median=r[2],rho_low=r[1],rho_high=r[3],rho_bound_95=r[4],
      probability_rho_above_0_1=sum(p[rho>.1]),neighbour_correlation_median=cr[2],
      neighbour_correlation_low=cr[1],neighbour_correlation_high=cr[3],
      length_median=quant(lens,rowSums(weights),.5),
      likelihood_ratio_rho_0=exp(ll[1,1]-max(ll))/mean(exp(ll-max(ll))))
}
explore_space <- function(d,model,space,seed,diet_ratio,B=5000L) {
  set.seed(seed)
  f <- model$fit; pos <- positions(d,f)
  y <- adjust_response(f$C,pos)
  dist0 <- as.matrix(dist(pos[[space]]))
  ratio <- if(space=="diet") diet_ratio else 1
  lens <- 5*2^((0:12)/3)*ratio; rho <- (0:99)/100
  d5 <- median(apply(dist0,1,function(x) sort(x)[6]))
  ll <- matrix(0,length(lens),length(rho))
  G <- length(d$panel)
  stat <- list()
  for(i in 0:1) {
    j <- seq_len(G)+i*G
    keep <- is.finite(y[,j[1]])
    Y <- y[keep,j]; D <- dist0[keep,keep]
    ll <- ll+gp_loglik(Y,D,lens,rho)
    stat[[i+1]] <- moran_block(Y,D,5L,B)
  }
  observed <- mean(c(stat[[1]]$score,stat[[2]]$score))
  ref <- (stat[[1]]$null+stat[[2]]$null)/2
  tab <- data.frame(space=space,set=model$set,item=model$item,participants=length(f$ids),
         starting=sum(is.finite(y[,1])),stopping=sum(is.finite(y[,G+1])),moran_mean=observed,
         reference_mean=mean(ref),reference_95=unname(quantile(ref,.95)),
         p=(1+sum(ref>=observed))/(B+1),gp_table(ll,lens,rho,d5))
  tab$length_median_reference_units <- tab$length_median/ratio
  list(tab=tab,ll=ll,by_genus=data.frame(direction=rep(c("after starting","after stopping"),each=G),
       genus=rep(d$panel,2),moran=c(stat[[1]]$score,stat[[2]]$score),row.names=NULL))
}
two_spaces <- function(pos,B=5000L) {
  set.seed(20261266)
  bind(lapply(c("all participants","within groups","adjusted"),function(tag) {
    f <- function(x) as.matrix(dist(if(tag=="adjusted") adjust_response(x,pos) else x))
    a <- f(pos$microbiome); b <- f(pos$diet)
    keep <- upper.tri(a)
    if(tag=="within groups") keep <- keep & outer(pos$group,pos$group,"==")
    r <- cor(a[keep],b[keep])
    null <- replicate(B,{
      p <- if(tag=="within groups") unlist(tapply(seq_len(nrow(b)),factor(pos$group,levels=groups),sample)) else sample.int(nrow(b))
      cor(a[keep],b[p,p][keep])
    })
    data.frame(analysis=tag,pairs=sum(keep),correlation=r,reference_95=unname(quantile(null,.95)),
               p=(1+sum(null>=r))/(B+1))
  }))
}
space_models <- function(d,ff,cores=1L) {
  M <- Filter(function(x) x$set %in% c("CD","All"),ff$models)
  ref <- which(vapply(M,function(x) x$item=="whole grain" && x$set=="All",logical(1)))
  base_pos <- positions(d,M[[ref]]$fit)
  diet_ratio <- median(dist(base_pos$diet))/median(dist(base_pos$microbiome))
  runs <- parallel::mclapply(seq_len(2*length(M)),function(i) {
    k <- (i-1)%%length(M)+1
    space <- if(i<=length(M)) "microbiome" else "diet"
    explore_space(d,M[[k]],space,20261265L+i-1L,diet_ratio)
  },mc.cores=cores,mc.set.seed=FALSE)
  stopifnot(!any(vapply(runs,inherits,logical(1),"try-error")))
  gp <- runs[[ref]]
  pooled_summary <- bind(lapply(c("microbiome","diet"),function(space) {
    ll <- Reduce("+",lapply(Filter(function(x) x$tab$space==space && x$tab$set=="All",runs),"[[","ll"))
    p <- colSums(normalise(ll))
    q <- function(t) ((which(cumsum(p)>=t)[1])-1)/100
    data.frame(space=space,rho_median=q(.5),rho_low=q(.025),rho_high=q(.975),rho_bound_95=q(.95),
     probability_rho_above_0_1=sum(p[12:100]),likelihood_ratio_rho_0=p[1]*100)
  }))
  pooled <- bind(lapply(c("microbiome","diet"),function(space) {
    ll <- Reduce("+",lapply(Filter(function(x) x$tab$space==space && x$tab$set=="All",runs),"[[","ll"))
    p <- colSums(normalise(ll))
    data.frame(space=space,rho=(0:99)/100,posterior_mass=p)
  }))
  list(spatial_foods=bind(lapply(runs,"[[","tab")),moran_genera=gp$by_genus,
       gp_rho=data.frame(rho=(0:99)/100,posterior_mass=colSums(normalise(gp$ll))),
       gp_six_foods=pooled,gp_six_summary=pooled_summary,space_comparison=two_spaces(positions(d,M[[ref]]$fit)))
}
