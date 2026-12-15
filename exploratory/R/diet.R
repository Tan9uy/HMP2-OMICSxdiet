# Diet-wide analyses. People receive equal total weight in each regression.
long_beta <- function(beta) data.frame(term=rep(rownames(beta),ncol(beta)),
                       genus=rep(colnames(beta),each=nrow(beta)),estimate=as.vector(beta))
joint_diet <- function(d,q,g,mode="main") {
  q <- subset_set(q[q$complete & q$technical,],g)
  if (mode %in% c("clinical","same")) q <- q[complete.cases(q[,c(events,"CD","UC")]),]
  A <- (d$F[q$a,]>=4)*1; B <- (d$F[q$b,]>=4)*1
  X <- B-A
  y <- d$clean[q$b,]-d$clean[q$a,]
  su <- data.frame(set=g,item=items,switches=colSums(X!=0),starts=colSums(X==1),stops=colSums(X== -1),
    participants_switching=apply(X,2,function(z)n_id(q$id[z!=0])),included=colSums(X!=0)>=10,row.names=NULL)
  ok <- su$included
  x <- X[,ok,drop=FALSE]
  if(mode=="split") {
    both <- ok & su$starts>=10 & su$stops>=10
    x <- cbind(X[,ok & !both,drop=FALSE],X[,both]==1,X[,both]== -1,A[,ok])
    colnames(x) <- c(items[ok & !both],paste0(items[both],", start"),paste0(items[both],", stop"),
                     paste0(items[ok],", yesterday at A"))
  }
  x <- cbind(x,weeks=q$weeks)
  if(mode=="clinical") {
    use <- c(events[colSums(q[,events]!=0)>=10],intersect(c("CD","UC"),q$group))
    x <- cbind(x,as.matrix(q[,use,drop=FALSE]))
  }
  stopifnot(qr(within_mat(x,q$id))$rank==ncol(x))
  beta <- wls(x,y,q$id)
  rownames(beta) <- colnames(x)
  list(support=su,beta=data.frame(set=g,model=mode,long_beta(beta)),
       q=q,X=x,Y=y)
}
turnover_check <- function(d,v,g,mode,B=5000L) {
  q <- subset_set(v[v$complete,],g)
  if(mode>2) q <- q[q$abx_free,]
  X <- cbind(k3=q$K/3,weeks=q$weeks)
  if(mode%%2==0) X <- cbind(X,diff_batch=d$m$batch[q$a]!=d$m$batch[q$b],
                              abs_depth=abs(d$m$depth[q$b]-d$m$depth[q$a]))
  y <- .5*rowSums(abs(d$P[q$b,]-d$P[q$a,]))
  p <- ncol(X); id <- match(q$id,unique(q$id)); n <- max(id)
  M <- within_mat(cbind(X,y),id)
  H <- vapply(split(seq_along(id),id),function(i) {
    as.numeric(crossprod(M[i,seq_len(p),drop=FALSE],M[i,,drop=FALSE])/length(i))
  },numeric(p*(p+1)))
  W <- rbind(rep(1,n),counts(n,B,seeds[g]),1-diag(n))
  A <- W%*%t(H)
  stats <- vapply(seq_len(nrow(A)),function(i) {
    a <- matrix(A[i,],p)
    solve(a[,seq_len(p)],a[,p+1],tol=1e-14)[1]
  },numeric(1))
  sim <- stats[1+seq_len(B)]
  loo <- tail(stats,n)
  data.frame(set=g,analysis=c("protocol","batch and depth added","protocol, antibiotic restriction",
          "batch and depth added, antibiotic restriction")[mode],intervals=nrow(q),participants=n,
          slope_k3=stats[1],ci_low=unname(quantile(sim,.025)),ci_high=unname(quantile(sim,.975)),
          boot_se=sd(sim),loo_min=min(loo),loo_max=max(loo),loo_sign_changes=sum(sign(loo)!=sign(stats[1])),
          median_turnover=median(y),median_K=median(q$K))
}
diet_models <- function(d,v) {
  J <- lapply(sets,function(g)joint_diet(d,v,g))
  extra <- unlist(lapply(c("same","clinical","split"),function(method)
       lapply(sets,function(g)joint_diet(d,v,g,method)$beta)),recursive=FALSE)
  T <- bind(lapply(sets,function(g)bind(lapply(1:4,function(i)turnover_check(d,v,g,i)))))
  Z <- (d$F[v$b,]>=4)-(d$F[v$a,]>=4)
  Z[is.na(Z)] <- 0
  z <- cbind(weeks=v$weeks,switches=v$switches,Z[,-wg])
  fixed <- bind(lapply(sets,function(g) {
    k <- v$L2 & (g=="All"|v$group==g)
    data.frame(set=g,fit_contrasts(d,v[k,],Z=z[k,])$summary)
  }))
  list(turnover=T,food_support=bind(lapply(J,"[[","support")),joint_foods=bind(lapply(J,"[[","beta")),
       joint_variants=bind(extra),other_foods_fixed=fixed)
}
sensitivity <- function(d,v) {
  alt <- function(panel,offset=1e-6) {
    z <- d; z$sel <- panel
    z$panel <- sub("^.*[|]g__","",colnames(z$X)[panel])
    z$Y <- clr(z$P[,panel],offset); colnames(z$Y) <- z$panel
    z$m$positive <- rowSums(z$X[,panel])>0
    z$ok <- z$m$positive & z$m$usable & nzchar(trimws(z$m[["PDO Number"]]))
    z$theta <- fit_batch(z)
    z$clean <- z$Y-z$U%*%z$theta
    z
  }
  k <- which(colMeans(d$X[d$m$usable,]>0)>=.5)
  k <- k[order(sub("^.*[|]g__","",colnames(d$X)[k]))]
  pooled <- alt(k); offset <- alt(d$sel,1e-4)
  cases <- list("offset_1e-4"=list(offset,v,0:1),three_day_window=list(d,intervals(d,threshold=3),0:1),
                antibiotics_negative=list(d,intervals(d,antibiotic_free=TRUE),0:1),
                pairs_with_food_answers=list(d,v,1:2,2),pairs_with_clinical_answers=list(d,v,2:3,3),
                panel_24_genera=list(pooled,intervals(pooled),0:1),under_18=list(d,v,0:1),
                `18_and_over`=list(d,v,0:1))
  out <- list()
  for (name in names(cases)) {
    case <- cases[[name]]; dat <- case[[1]]; frame <- case[[2]]
    age <- name %in% c("under_18","18_and_over")
    for(g in (if(age) "All" else sets)) for(L in case[[3]]) {
      entry <- if(length(case)==4) case[[4]] else L
      q <- subset_set(frame[frame[[paste0("L",entry)]],],g)
      f <- fit_contrasts(dat,q,L)
      keep <- if(age) dat$m$young[match(f$ids,dat$m$id)]==(name=="under_18") else rep(TRUE,length(f$ids))
      C <- f$C[keep,,drop=FALSE]
      out[[length(out)+1]] <- data.frame(set=g,analysis=name,level=L,direction=rep(c("starting","stopping"),
        each=length(dat$panel)),genus=rep(dat$panel,2),contributors=colSums(is.finite(C)),estimate=colMeans(C,na.rm=TRUE),
        row.names=NULL)
    }
  }
  bind(out)
}
