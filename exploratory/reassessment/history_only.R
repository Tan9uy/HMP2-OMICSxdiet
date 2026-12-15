# Diagnostic reconstruction only. These choices must not replace the training-only analysis.
legacy_forward <- function(g,full) {
  # The old imputation used every eligible interval before the complete-food filter.
  obj <- d
  ages <- d$m$age[subset_set(v,g)$a]
  obj$m$age[is.na(obj$m$age)] <- median(ages,na.rm=TRUE)
  y <- forward(obj,v,g,full,trees=FALSE)$table
  y[y$learner=="ridge",]
}
legacy_reverse <- function(g) {
  # The old reverse ridge reused the outer adjustment for inner tuning.
  # Other participants outside this task supplied the old batch adjustment.
  # Recompute observed scores only. Do not reuse this for a permutation test.
  q <- subset_set(v[v$L2,],g)
  y <- matrix(as.numeric(q$sw),ncol=1)
  id <- q$id
  fold <- folds_of(d,id)
  score <- rep(NA_real_,nrow(q))
  w <- person_weights(paste(id,q$st))
  grid <- c(1,.1,.01,.001)
  for(h in 1:4){
    held <- unique(id[fold==h])
    tmp <- d
    tmp$ok <- d$ok & !d$m$id %in% held
    prof <- d$Y - d$U %*% fit_batch(tmp)
    X <- prof[q$b,]-prof[q$a,]
    z <- as.matrix(q[,zfields(q,2)])
    for(st in c(FALSE,TRUE)) {
      i <- which(q$st==st); tr <- i[fold[i]!=h]; te <- i[fold[i]==h]
      b <- wls(cbind(y[tr],z[tr,]),X[tr,],id[tr])
      X[i,] <- X[i,]-z[i,,drop=FALSE]%*%b[-1,,drop=FALSE]
    }
    if(g=="All") X <- cbind(X,q$group=="UC",q$group=="nonIBD")
    for(st in c(FALSE,TRUE)) {
      tr <- which(fold!=h & q$st==st); te <- which(fold==h & q$st==st)
      if(!length(te)) next
      stopifnot(!length(intersect(id[tr],id[te])))
      err <- vapply(grid,function(lam){
        sum(vapply(setdiff(1:4,h),function(k) {
          a <- tr[fold[tr]!=k]; b <- tr[fold[tr]==k]
          if(!length(b))return(0)
          sum(w[b]*(estimate_ridge(X,y,a,b,w,lam)-y[b])^2)
        },0.0))
      },0.0)
      score[te] <- estimate_ridge(X,y,tr,te,w,grid[which.min(err)])
    }
  }
  stopifnot(!anyNA(score))
  parts <- split(seq_along(id),paste(id,q$st))
  s <- vapply(parts,function(i) q$st[i[1]],FALSE)
  auc <- vapply(parts,function(i)within_auc(q$sw[i],score[i]),0.0)
  data.frame(set=g,level=2,learner="ridge",direction=c("after starting","after stopping","both"),
             auc=c(mean(auc[!s]),mean(auc[s]),mean(auc)))
}
forward_old <- bind(lapply(sets,function(g) rbind(legacy_forward(g,FALSE),legacy_forward(g,TRUE))))
reverse_old <- bind(lapply(sets,legacy_reverse))
# Food coefficients under the original whole-participant bootstrap.
edges <- function(x) c(x[1],(x[-1]+x[-length(x)])/2,tail(x,1))
cell_quantile <- function(x,w,p) {
  cum <- c(0,cumsum(w/sum(w)))
  vapply(p,function(s) {
    j <- which(cum>=s)[1]
    a <- edges(x)
    a[j-1]+(s-cum[j-1])*(a[j]-a[j-1])/(cum[j]-cum[j-1])
  },0.0)
}
pool <- unique(d$m$id[d$ok])
k <- ncol(d$U); G <- ncol(d$Y)
kit_stats <- t(vapply(split(which(d$ok),factor(d$m$id[d$ok],levels=pool)),function(i) {
  x <- center(d$U[i,,drop=FALSE])
  as.vector(crossprod(x,cbind(x,center(d$Y[i,,drop=FALSE]))))
},numeric(k*(k+G))))
food_variance <- function(g) {
  m <- joint_diet(d,v,g)
  q <- m$q
  ids <- unique(q$id); n <- length(ids); p <- ncol(m$X)
  V <- cbind(m$X,d$Y[q$b,]-d$Y[q$a,],d$U[q$b,]-d$U[q$a,])
  A <- t(vapply(split(seq_len(nrow(q)),factor(q$id,levels=ids)),function(i) {
    z <- center(V[i,,drop=FALSE])
    as.vector(crossprod(z[,1:p,drop=FALSE],z)/length(i))
  },numeric(p*ncol(V))))
  one <- function(a,b) {
    lab <- matrix(b,k)
    theta <- sym_inv(lab[,1:k])%*%lab[,k+1:G]
    T <- matrix(a,p)
    L <- T[,1:p]
    ev <- eigen(L,symmetric=TRUE,only.values=TRUE)$values
    if(min(ev)<=max(ev)*p*.Machine$double.eps) return(rep(NA_real_,p*G))
    as.vector(solve(L,T[,p+1:G]-T[,p+G+1:k]%*%theta))
  }
  est <- matrix(one(colSums(A),colSums(kit_stats)),p,G)
  stopifnot(max(abs(as.numeric(est)-m$beta$estimate))<1e-8)
  W <- counts(n,5000L,seeds[g])
  wc <- matrix(0,5000L,length(pool))
  wc[,match(ids,pool)] <- W
  other <- which(!pool %in% ids)
  wc[,other] <- counts(length(other),5000L,seeds[g]+1000L)
  S <- W%*%A; B <- wc%*%kit_stats
  draw <- vapply(1:5000,function(i)one(S[i,],B[i,]),numeric(p*G))
  valid <- is.finite(draw[1,])
  stopifnot(sum(!valid)==c(CD=0L,UC=12L,nonIBD=1L)[g])
  se <- matrix(apply(draw[,valid,drop=FALSE],1,sd),p,G)
  take <- 1:(p-1)
  list(items=colnames(m$X)[take],estimate=est[take,],variance=se[take,]^2*n/(n-3),
       calibration=mean(abs(est[take,]/se[take,])>1.96))
}
food_sets <- parallel::mclapply(groups,food_variance,mc.cores=min(3L,workers),mc.set.seed=FALSE)
stopifnot(!any(vapply(food_sets,inherits,FALSE,"try-error")))
legacy_cal <- data.frame(group=groups,share_beyond_1_96_data=vapply(food_sets,"[[",0.0,"calibration"))
pool_food <- function(item) {
  m <- Filter(function(t)item%in%t$items,food_sets)
  get <- function(name) vapply(m,function(t)t[[name]][match(item,t$items),],numeric(G))
  Y <- get("estimate"); V <- get("variance")
  x <- 1.2*(0:31/31)^2
  prior <- log(diff(edges(x)))-.5*x^2
  L <- vapply(x^2,function(b) {
    D <- V+b
    A <- rowSums(1/D); H <- rowSums(Y/D)
    cst <- sum(log(D)+Y^2/D)
    vapply(x^2,function(a)-.5*(cst+sum(log1p(a*A)-a*H^2/(1+a*A))),0.0)
  },numeric(32))+outer(prior,prior,"+")
  cell_quantile(x,rowSums(exp(L-max(L))),.5)
}
legacy_tau <- data.frame(food=items,tau_median=vapply(items,pool_food,0.0))
# Posterior summaries of the historical full-sample group models, not clinical predictions.
profiles_all <- function(d,meta) {
  take <- d$ok
  who <- d$m$id[take]
  ids <- unique(who)
  P <- d$P[take,,drop=FALSE]
  Y <- clr(P[,colMeans(P>0)>=.1])
  U <- d$U[take,,drop=FALSE]
  u <- within_mat(U,who)
  Z <- Y-U%*%sym_inv(crossprod(u),eps=1e-15)%*%crossprod(u,within_mat(Y,who))
  i <- match(who,ids)
  counts <- tabulate(i)
  profile <- rowsum(Z,i)/counts
  m <- d$m[match(ids,d$m$id),]
  site_ok <- nzchar(trimws(meta$site_name))
  site <- meta$site_name[site_ok][match(ids,meta$id[site_ok])]
  # The source identified only confirmed ages below 18 as under-age.
  W <- cbind(as.numeric(m$young%in%TRUE),as.numeric(m$female))
  G <- outer(m$group,groups,"==")*1
  coef <- qr.solve(cbind(G,W),profile)
  corrected <- profile - center(W)%*%coef[4:5,]
  stopifnot(ncol(profile)==60,all(rowSums(G)==1),!anyNA(site),length(unique(site))==5L)
  list(X=scale(profile),FX=cbind(1,W),Y=G,site=site,counts=counts,location=scale(corrected))
}
prior <- function(x,s) {
  w <- diff(c(0,(x[-1]+x[-length(x)])/2,1.5*tail(x,1)-.5*x[length(x)-1]))*exp(-.5*(x/s)^2)
  w/sum(w)
}
norm <- function(logw) { a <- exp(logw-max(logw)); a/sum(a) }
summarise_parameter <- function(name,x,p,model="hierarchical",cont=FALSE){
  prob <- c(.5,.025,.975)
  q <- if(cont)cell_quantile(x,p,prob) else x[vapply(prob,function(a)which(cumsum(p)>=a)[1],1L)]
  data.frame(model,quantity=name,median=q[1],low_95=q[2],high_95=q[3])
}
single_summary <- function(name,y,model="hierarchical") {
  data.frame(model,quantity=name,median=y,low_95=NA_real_,high_95=NA_real_)
}
diagnostic_hier <- function(z) {
  x <- z$X; f <- z$FX
  n <- nrow(x); p <- ncol(x); q <- ncol(f)
  tg <- 1.5*(0:11/11)^2; tc <- 1.5*(0:7/7)^2
  la <- c(0,.25,.5,1,2,4,8); nu <- c(2,5,10,20,40,80,160,320)
  u0 <- nu+p+1; un <- u0+n-q
  lg <- function(v) vapply(v,function(a)sum(lgamma((a-0:(p-1))/2)),0.0)
  adj <- u0*p/2*log(nu)+lg(un)-lg(u0)
  grid <- expand.grid(tg=tg,tc=tc,la=la)
  same <- tcrossprod(z$Y); site <- outer(z$site,z$site,"==")*1
  log_likelihood <- function(i){
    R <- grid$tg[i]^2*same+grid$tc[i]^2*site
    diag(R) <- diag(R)+1+grid$la[i]/z$counts
    ch <- chol(R)
    w <- backsolve(ch,cbind(f,x),transpose=TRUE)
    a <- w[,1:q]; b <- w[,q+1:p]
    e <- qr.resid(qr(a),b)
    ev <- pmax(0,eigen(crossprod(e),symmetric=TRUE,only.values=TRUE)$values)
    vol <- sum(log(diag(ch)))+sum(log(diag(chol(crossprod(a)))))
    -p*vol+adj-un/2*colSums(log(outer(ev,nu,"+")))
  }
  ll <- t(vapply(seq_len(nrow(grid)),log_likelihood,numeric(length(nu))))
  post <- function(scale) {
    pg <- prior(tg,scale); pc <- prior(tc,scale)
    a <- array(norm(ll+log(as.vector(outer(pg,pc)))[rep(seq_len(length(pg)*length(pc)),length(la))]),
               dim=c(length(pg),length(pc),length(la),length(nu)))
    mg <- lapply(1:4,function(i)apply(a,i,sum))
    bf <- function(p,q) log(sum(p[-1])/p[1])-log(sum(q[-1])/q[1])
    list(m=mg,group=bf(mg[[1]],pg),site=bf(mg[[2]],pc))
  }
  u <- post(1); h <- post(.5)
  b1 <- "log Bayes factor, groups differ"
  base <- "spread of the groups"
  alt <- "hierarchical, prior scale 0.5"
  rbind(summarise_parameter(base,tg,u$m[[1]],cont=TRUE),
    summarise_parameter("spread of the centres",tc,u$m[[2]],cont=TRUE),
    summarise_parameter("kit noise relative to the spread between participants",la,u$m[[3]]),
    summarise_parameter("weight of the covariance prior",nu,u$m[[4]]),
    single_summary(b1,u$group),single_summary("log Bayes factor, centres differ",u$site),
    single_summary(base,cell_quantile(tg,h$m[[1]],.5),alt),single_summary(b1,h$group,alt))
}
# Three-class Laplace fit in the adjusted microbiome space.
laplace <- function(K,Y,a) {
  n <- nrow(K)
  terms <- function(a) {
    f <- K%*%a
    t <- apply(f,1,max)
    u <- exp(f-t)
    list(obj=sum((Y-.5*a)*f)-sum(t+log(rowSums(u))),P=u/rowSums(u),f=f)
  }
  now <- terms(a)
  for(i in 1:201) {
    P <- now$P; f <- now$f
    M <- lapply(1:3,function(j) chol(K+diag(1/P[,j])))
    E <- lapply(M,chol2inv)
    ch <- chol(Reduce("+",E))
    if(i>1 && done) break
    b <- P*(f-rowSums(P*f))+Y-P; kb <- K%*%b
    h <- vapply(1:3,function(j)as.numeric(E[[j]]%*%kb[,j]),numeric(n))
    w <- backsolve(ch,backsolve(ch,rowSums(h),transpose=TRUE))
    direction <- b-h+vapply(E,function(e)as.numeric(e%*%w),numeric(n))-a
    step <- 1
    repeat {
      y <- a+step*direction
      nextfit <- terms(y)
      if(nextfit$obj>=now$obj-1e-12 || step<1e-4)break
      step <- step/2
    }
    done <- abs(nextfit$obj-now$obj)<1e-9
    a <- y; now <- nextfit
  }
  stopifnot(done)
  penalty <- sum(vapply(M,function(m)sum(log(diag(m))),0.0))+.5*sum(log(P))+sum(log(diag(ch)))
  list(a=a,ll=now$obj-penalty)
}
diagnostic_spatial <- function(z) {
  D <- as.matrix(dist(z$location))
  D <- D/median(D[upper.tri(D)])
  amp <- c(.25,.5,.75,1,1.5,2,3,4)
  ell <- 2^((-4:6)/2)
  L <- t(vapply(amp,function(s) {
    a <- matrix(0,nrow(D),3)
    vapply(ell,function(lengthscale) {
      m <- laplace(s^2*exp(-D/lengthscale)+diag(1e-8,nrow(D)),z$Y,a)
      a <<- m$a
      m$ll
    },0.0)
  },numeric(length(ell))))
  w <- norm(L+log(prior(amp,2)))
  rbind(summarise_parameter("amplitude of the latent functions",amp,rowSums(w),"spatial"),
     summarise_parameter("range, in median distances between participants",ell,colSums(w),"spatial"))
}
profiles <- profiles_all(d,meta)
diagnostic <- rbind(diagnostic_hier(profiles),diagnostic_spatial(profiles))
# Do not use any archived outcome until model fitting is complete.
build_review <- function(){
  source("reference/verify_register.R",local=TRUE)
  x <- register_check(core_dir)
  copy <- read.csv("reference/register_audit.csv",colClasses=c(rep("character",11),"numeric"))
  stopifnot(identical(x$status,copy$status),sum(x$status=="matched")==949L,
     sum(x$protocol_reproduced=="True" & x$status=="matched")==37L)
  added <- list(step4_diagnosis_bayesian_all_participants=diagnostic,
                step6_forward_gains=subset(forward_old,scope=="whole grain"),step6_reverse_auc=reverse_old,
                step7_food_spreads=legacy_tau,step7_calibration=legacy_cal,
                step8_forward_gains=subset(forward_old,scope=="all foods"))
  idx <- which(x$status!="matched" & x$generator%in%c("R","none"))
  stopifnot(length(idx)==90L)
  x$row_id <- seq_len(nrow(x))
  x$review <- ifelse(x$status=="matched","already reproduced",
                    ifelse(x$generator=="learner","different implementation","different simulation or split"))
  x$review[x$table=="step6_reverse_auc.csv" & x$quantity=="p"] <- "legacy permutation invalid for inference"
  x$review_value <- x$R_value
  for(i in idx){
    src <- sub("[.]csv$","",x$table[i])
    y <- added[[src]]
    key <- strsplit(strsplit(x$row[i],"; ",fixed=TRUE)[[1]]," = ",fixed=TRUE)
    for(pair in key) {
      stopifnot(length(pair)==2L,pair[1]%in%names(y))
      y <- y[as.character(y[[pair[1]]])==pair[2],,drop=FALSE]
    }
    stopifnot(nrow(y)==1L,x$quantity[i]%in%names(y))
    got <- y[[x$quantity[i]]]
    expected <- as.numeric(x$value[i])
    stopifnot(is.finite(got),abs(got-expected)<=if(expected==round(expected))0 else 1e-8)
    x$review_value[i] <- got
    x$review[i] <- if(x$step[i]%in%c(6,8)) "reproduced for history only" else "reproduced in separate R review"
  }
  x$abs_error <- abs(as.numeric(x$value)-x$review_value)
  stopifnot(sum(is.finite(x$review_value))==1039L,
    sum(is.na(x$review_value)&x$generator=="numpy")==362L,
    sum(is.na(x$review_value)&x$generator=="learner")==68L,
    sum(x$review=="legacy permutation invalid for inference")==36L)
  cat("Register: 949 published plus",length(idx),"separate historical R matches. Max additional error",
      format(max(x$abs_error[idx]),scientific=TRUE),"\n")
  x[x$status!="matched",c("row_id","step","table","row","quantity","value","generator","status","review",
     "review_value","abs_error")]
}
