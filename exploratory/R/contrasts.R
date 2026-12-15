# The two directions have their own coefficients. Equal total weight is
# given to each observed participant-direction, regardless of pair count.
zfields <- function(q,L) {
  z <- c("weeks","switches","net")[seq_len(c(0L,1L,3L,3L)[1+L])]
  if(L==3L) z <- c(z,events[colSums(q[,events]!=0)>=10],intersect(c("CD","UC"),q$group))
  z
}
wls <- function(X,Y,id) {
  k <- match(id,unique(id))
  w <- 1/tabulate(k)[k]
  x <- within_mat(as.matrix(X),id)
  y <- within_mat(as.matrix(Y),id)
  sym_inv(crossprod(x,w*x))%*%crossprod(x,w*y)
}
pair_index <- function(q) {
  l <- split(seq_len(nrow(q)),paste(q$id,q$st))
  pairs <- lapply(l,function(i){
    a <- i[q$sw[i]]; b <- i[!q$sw[i]]
    stopifnot(length(a)>0L,length(b)>0L)
    cbind(a=rep(a,each=length(b)),b=rep(b,length(a)),arm=as.integer(q$st[i[1]]))
  })
  do.call(rbind,pairs)
}
fit_contrasts <- function(d,q,L=2L,Z=NULL) {
  if(is.null(Z)) Z <- as.matrix(q[,zfields(q,L),drop=FALSE])
  X <- if(L>0) d$clean else d$Y
  Delta <- X[q$b,]-X[q$a,]
  if(ncol(Z)) for(s in c(FALSE,TRUE)) {
    k <- q$st==s
    beta <- wls(cbind(as.numeric(q$sw[k]),Z[k,,drop=FALSE]),Delta[k,],q$id[k])
    Delta[k,] <- Delta[k,]-Z[k,,drop=FALSE]%*%beta[-1,,drop=FALSE]
  }
  ids <- unique(q$id)
  k <- match(q$id,ids)
  mat <- function(s) {
    keep <- q$st==s
    mean_group <- function(switch) {
      take <- keep & q$sw==switch
      r <- rowsum(Delta[take,,drop=FALSE],k[take])
      r[match(seq_along(ids),as.integer(rownames(r))),,drop=FALSE]/tabulate(k[take],length(ids))
    }
    mean_group(TRUE)-mean_group(FALSE)
  }
  C <- cbind(mat(FALSE),mat(TRUE))
  P <- pair_index(q)
  pair <- Delta[P[,1],]-Delta[P[,2],]
  eq <- (pair>0)+.5*(pair==0)
  code <- k[P[,1]]+length(ids)*P[,3]
  ranks <- rowsum(eq,code)/as.numeric(table(code))
  away <- as.numeric(rownames(ranks))>length(ids)
  R <- ranks
  R[away,] <- 1-R[away,]
  G <- length(d$panel)
  summary <- data.frame(genus=d$panel,starting=colMeans(C[,seq_len(G)],na.rm=TRUE),
    stopping=colMeans(C[,G+seq_len(G)],na.rm=TRUE),auc_reversible=colMeans(R),
    auc_after_starting=colMeans(ranks[!away,,drop=FALSE]),auc_after_stopping=colMeans(ranks[away,,drop=FALSE]),row.names=NULL)
  list(C=C,ids=ids,q=q,summary=summary,ranks=R,arms=away,rank_id=(as.numeric(rownames(R))-1)%%length(ids)+1)
}
counts <- function(n,B,seed) {
  set.seed(seed)
  z <- matrix(sample.int(n,B*n,replace=TRUE),n,B)
  t(vapply(seq_len(B),function(i) tabulate(z[,i],nbins=n),integer(n)))
}
# Collapse cross-products once per participant. The correction, covariate
# coefficients and mean contrasts are refitted for every bootstrap draw.
resample_contrasts <- function(d,q,L,g,B=5000L) {
  ids <- unique(q$id)
  id <- match(q$id,ids)
  n <- length(ids); G <- ncol(d$Y); K <- ncol(d$U)
  Z <- as.matrix(q[,zfields(q,L),drop=FALSE]); h <- ncol(Z)+1L
  W <- counts(n,B,seeds[g])
  if(L>0) {
    pool <- unique(d$m$id[d$ok])
    rem <- which(!pool %in% ids)
    wc <- matrix(0,B,length(pool))
    wc[,match(ids,pool)] <- W
    wc[,rem] <- counts(length(rem),B,seeds[g]+1000)
    blocks <- split(which(d$ok),factor(d$m$id[d$ok],levels=pool))
    ss <- vapply(blocks,function(i) {
      u <- center(d$U[i,,drop=FALSE])
      as.vector(crossprod(u,cbind(u,center(d$Y[i,,drop=FALSE]))))
    },numeric(K*(K+G)))
    agg <- wc %*% t(ss)
    theta <- lapply(seq_len(B),function(b) {
      A <- matrix(agg[b,],K)
      sym_inv(A[,seq_len(K)]) %*% A[,K+seq_len(G)]
    })
  }
  X <- cbind(as.numeric(q$sw),Z)
  O <- cbind(d$Y[q$b,]-d$Y[q$a,],d$U[q$b,]-d$U[q$a,])
  part <- function(s) {
    ii <- split(which(q$st==s),factor(id[q$st==s],levels=seq_len(n)))
    ok <- lengths(ii)>0
    z <- vapply(ii,function(i) {
      if(!length(i)) return(numeric((h+1L)*(h+G+K)))
      a <- center(X[i,,drop=FALSE]); y <- center(O[i,,drop=FALSE])
      w <- ifelse(q$sw[i],1/sum(q$sw[i]),-1/sum(!q$sw[i]))
      as.vector(rbind(crossprod(w,cbind(a,y)),crossprod(a,cbind(a,y))/length(i)))
    },numeric((h+1L)*(h+G+K)))
    a <- W %*% t(z)
    total <- rowSums(W[,ok,drop=FALSE])
    stopifnot(all(total>0))
    j <- seq_len(h); k <- h+seq_len(G); t <- h+G+seq_len(K)
    t(vapply(seq_len(B),function(b) {
      A <- matrix(a[b,],h+1L)
      Y <- A[,k]
      if(L>0) Y <- Y-A[,t]%*%theta[[b]]
      mu <- Y[1,]
      if(h>1L) {
        coef <- sym_inv(A[-1,j,drop=FALSE])%*%Y[-1,]
        mu <- mu-A[1,j[-1],drop=FALSE]%*%coef[-1,,drop=FALSE]
      }
      as.numeric(mu/total[b])
    },numeric(G)))
  }
  cbind(part(FALSE),part(TRUE))
}
bands <- function(est,boot) {
  se <- apply(boot,2,sd)
  T <- abs(sweep(sweep(boot,2,est),2,se,"/"))
  crit <- unname(quantile(apply(T,1,max),.95))
  data.frame(estimate=est,boot_se=se,ci_low=apply(boot,2,quantile,.025),
    ci_high=apply(boot,2,quantile,.975),band_low=est-crit*se,band_high=est+crit*se,row.names=NULL)
}
one_fit <- function(d,v,g,L,B=5000L) {
  q <- subset_set(v[v[[paste0("L",L)]],],g)
  fit <- fit_contrasts(d,q,L)
  boot <- resample_contrasts(d,q,L,g,B)
  i <- seq_along(d$panel); j <- length(i)+i
  st <- fit$summary
  b <- bands(c(st$starting,st$stopping),boot)
  tab <- data.frame(set=g,level=L,direction=rep(c("starting","stopping"),each=length(i)),
                    genus=rep(d$panel,2),contributors=colSums(is.finite(fit$C)),b,row.names=NULL)
  diff <- data.frame(set=g,level=L,genus=d$panel,bands(st$starting-st$stopping,boot[,i]-boot[,j]))
  count <- data.frame(set=g,level=L,support(q))
  ranks <- data.frame(set=g,level=L,st)
  # This is an influence diagnostic for ranks with fixed adjustment.
  rank_stab <- t(vapply(i,function(j) {
    r <- fit$ranks[,j]
    loo <- (sum(r)-as.numeric(rowsum(r,fit$rank_id)))/(length(r)-as.numeric(table(fit$rank_id)))
    c(min(loo),max(loo))
  },numeric(2)))
  ranks$leave_one_out_min <- rank_stab[,1]; ranks$leave_one_out_max <- rank_stab[,2]
  list(tab=tab,diff=diff,count=count,ranks=ranks,fit=fit,boot=boot)
}
food_fits <- function(d) {
  all <- list(); n <- 0L; support_list <- list()
  for (j in seq_along(items)) {
    v <- intervals(d,j)
    q <- v[v$L2,]
    sup <- bind(lapply(groups,function(g) data.frame(item=items[j],group=g,support(subset_set(q,g)))))
    sup$least_participants_per_direction <- pmin(sup$starting_participants,sup$stopping_participants)
    support_list[[j]] <- sup
    include <- if(min(sup$least_participants_per_direction)>=10) sets else if(sup$least_participants_per_direction[1]>=15) "CD" else character()
    for (g in include) {
      f <- fit_contrasts(d,subset_set(q,g))
      n <- n+1L
      all[[n]] <- list(item=items[j],set=g,fit=f,table=data.frame(set=g,item=items[j],
        pairs=nrow(f$q),participants=length(f$ids),can_start=sum(is.finite(f$C[,1])),
        can_stop=sum(is.finite(f$C[,ncol(f$C)])),f$summary))
    }
  }
  stopifnot(n==30L)
  list(support=bind(support_list),table=bind(lapply(all,"[[","table")),models=all)
}
