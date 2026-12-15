# A conditional reference for the 36 whole-grain L2 classifiers.
# Unit = an entire uninterrupted chain of eligible visits BEFORE switch support.
# Under a homogeneous first-order binary chain within each such run, paths
# of the same start and transition counts are equiprobable. The conditional
# null assumes no further association with profiles or time-varying inputs.
# Food co-changes, timing or higher-order persistence can violate this null.
path_blocks <- function(q) {
  stopifnot(nrow(q)>0L, !anyNA(q[,c("id","a","b","st","sw")]),
            !anyDuplicated(q$a), !anyDuplicated(q$b),all(q$a<q$b))
  jump <- c(TRUE,tail(q$id,-1)!=head(q$id,-1) | tail(q$a,-1)!=head(q$b,-1))
  ids <- split(seq_len(nrow(q)),cumsum(jump))
  stopifnot(!anyDuplicated(unlist(lapply(ids,function(i)c(q$a[i[1]],q$b[i])))))
  lapply(ids,function(i) {
    y <- c(q$st[i[1]],xor(q$st[i],q$sw[i]))
    stopifnot(all(head(y,-1)==q$st[i]))
    r <- rle(y)
    # For each state, split its visits uniformly into positive run lengths.
    # This preserves both endpoints, the number of stays and each switch count.
    blocks <- lapply(c(FALSE,TRUE),function(s) {
      at <- which(r$values==s)
      n <- sum(r$lengths[at]); k <- length(at)
      if(k<2L || n==k) return(NULL)
      list(at=at,n=n,k=k,log_paths=lchoose(n-1L,k-1L))
    })
    free <- Filter(Negate(is.null),blocks)
    list(i=i,r=r,free=free,log_paths=sum(vapply(free,"[[",0.0,"log_paths")))
  })
}
draw_path <- function(block) {
  r <- block$r
  for(b in block$free) {
    cuts <- sort.int(sample.int(b$n-1L,b$k-1L),method="radix")
    r$lengths[b$at] <- diff(c(0L,cuts,b$n))
  }
  inverse.rle(r)
}
redraw <- function(q,blocks) {
  for(b in blocks) {
    y <- draw_path(b)
    q$st[b$i] <- head(y,-1)
    q$sw[b$i] <- head(y,-1)!=tail(y,-1)
  }
  q
}
path_population <- function(d,v) {
  # L2 = two usable panels and batches with >=18 of the 20 OTHER items.
  D <- d$F[v$b,-wg,drop=FALSE] - d$F[v$a,-wg,drop=FALSE]
  keep <- v$panel & v$technical & rowSums(is.na(D))<=2
  stopifnot(identical(as.logical(support_mask(v$id,v$st,v$sw,keep)),as.logical(v$L2)))
  q <- v[keep,c("id","group","a","b","st","sw","weeks","switches","net")]
  # No target-dependent covariates (K, Y or masks) travel with these records.
  q <- q[q$id %in% v$id[v$L2],]
  stopifnot(all(d$m$day[q$a]<d$m$day[q$b]),all(d$m$id[q$a]==q$id),
            all(d$m$id[q$b]==q$id),all(d$m$week[q$b]>d$m$week[q$a]))
  q
}
with_support <- function(q) q[support_mask(q$id,q$st,q$sw,rep(TRUE,nrow(q))),]
path_stat <- function(d,q) {
  z <- with_support(q)
  bind(lapply(sets,function(g) reverse_model(d,subset_set(z,g),g,"whole grain",2L)))
}
path_information <- function(q,blocks) {
  bind(lapply(sets,function(g) {
    I <- vapply(blocks,function(b)g=="All"||q$group[b$i[1]]==g,FALSE)
    l <- vapply(blocks[I],"[[",0.0,"log_paths")
    pid <- vapply(blocks[I],function(b)q$id[b$i[1]],"")
    data.frame(set=g,people=n_id(pid),variable_people=n_id(pid[l>0]),
       chains=length(pid),variable_chains=sum(l>0),log10_paths=sum(l)/log(10))
  }))
}
# A restart can reuse local aggregate AUC matrices. There are no sample IDs,
# per-person predictions or fitted objects in these checkpoints. Never load
# serialised R objects from the cache. Validate shape, run key and SHA-256.
path_batch <- function(ids,size,compute,cache=NULL,version=NULL) {
  count <- size*length(ids)
  check <- function(x) length(x)==count && all(is.finite(x)) && all(x>=0 & x<=1)
  if(!is.null(cache)) {
    stopifnot(dir.exists(cache),is.character(version),length(version)==1L)
    bin <- file.path(cache,sprintf("draws-%04d-%04d.bin",min(ids),max(ids)))
    sig <- function(body) digest::digest(list(version,as.integer(ids),size,body),algo="sha256")
    stopifnot(!isTRUE(nzchar(Sys.readlink(bin),keepNA=TRUE)))
    if(file.exists(bin) && file.size(bin)==64+8*count) {
      bytes <- readBin(bin,"raw",n=64+8*count)
      body <- bytes[-(1:64)]
      if(identical(bytes[1:64],charToRaw(sig(body)))) {
        values <- readBin(body,"double",n=count,size=8L,endian="little")
        if(check(values)) {
          message("Verified local AUC checkpoint ",min(ids),"-",max(ids))
          return(matrix(values,size))
        }
      }
    }
  }
  m <- compute(ids)
  stopifnot(is.matrix(m),nrow(m)==size,ncol(m)==length(ids),check(m))
  if(!is.null(cache)) {
    body <- writeBin(as.double(m),raw(),size=8L,endian="little")
    temp <- tempfile(tmpdir=cache)
    writeBin(c(charToRaw(sig(body)),body),temp)
    stopifnot(file.rename(temp,bin))
  }
  m
}

test_paths <- function(d,v,cores,B=999L,checkpoint=NULL,cache_key=NULL) {
  q <- path_population(d,v)
  all <- path_blocks(q)
  info <- path_information(q,all)
  free <- Filter(function(b)b$log_paths>0,all)
  score <- path_stat(d,q)
  stopifnot(nrow(score)==36L,all(info$variable_people>0),
            identical(with_support(q)$a,v$a[v$L2]))
  # A single randomised dataset feeds all groups and learners per replicate.
  # Generate label streams separately from the fixed learner seeds.
  one <- function(i) {
    set.seed(271828L+i)
    sim <- path_stat(d,redraw(q,free))
    stopifnot(identical(sim[1:6],score[1:6]),all(is.finite(sim$auc)))
    sim$auc
  }
  ids <- seq_len(B)
  compute <- function(batch) {
    draws <- parallel::mclapply(batch,one,mc.cores=min(cores,length(batch)),mc.set.seed=FALSE)
    stopifnot(!any(vapply(draws,inherits,FALSE,"try-error")))
    do.call(cbind,draws)
  }
  sims <- matrix(NA_real_,nrow(score),B)
  for(chunk in split(ids,ceiling(ids/40))) {
    sims[,chunk] <- path_batch(chunk,nrow(score),compute,checkpoint,cache_key)
    message("Conditional paths: ",max(chunk),"/",B," complete")
  }
  score$draws <- B
  score$null_mean <- rowMeans(sims)
  score$null_sd <- apply(sims,1,sd)
  score$at_least_observed <- rowSums(sims>=score$auc-1e-12)
  score$p_path <- (1+score$at_least_observed)/(B+1)
  score$p_holm_36 <- p.adjust(score$p_path,"holm")
  score$mc_se <- sqrt(score$p_path*(1-score$p_path)/B)
  stopifnot(all(score$null_sd>0))
  list(reverse_paths=score,path_support=info)
}

# A post hoc Monte Carlo precision check after the common 999-draw run.
# Fixed before this independent stream began. Include all three UC ridge
# directions. Never combine these draws with the original 36 tails.
uc_precision <- function(d,v,cores) {
  B <- 9999L
  q <- subset_set(path_population(d,v),"UC")
  free <- Filter(function(b)b$log_paths>0,path_blocks(q))
  fit <- function(z,trees=FALSE)reverse_model(d,with_support(z),"UC","whole grain",2L,trees)
  observed <- fit(q)
  full <- subset(fit(q,TRUE),learner=="ridge")
  stopifnot(identical(observed,full),nrow(observed)==3L)
  draw <- function(i) {
    set.seed(811000L+i)
    z <- redraw(q,free)
    x <- fit(z)
    if(i<=5L) stopifnot(identical(x,subset(fit(z,TRUE),learner=="ridge")))
    stopifnot(identical(x[1:6],observed[1:6]),all(is.finite(x$auc)))
    x$auc
  }
  y <- vector("list",B)
  for(chunk in split(seq_len(B),ceiling(seq_len(B)/1000))) {
    y[chunk] <- parallel::mclapply(chunk,draw,mc.cores=cores,mc.set.seed=FALSE)
    stopifnot(!any(vapply(y[chunk],inherits,FALSE,"try-error")))
    message("UC ridge precision check ",max(chunk),"/",B)
  }
  n <- rowSums(do.call(cbind,y)>=observed$auc-1e-12)
  limits <- t(vapply(n,function(k)as.numeric(binom.test(k,B)$conf.int),numeric(2)))
  data.frame(observed,draws=B,at_least_observed=n,raw_mc=(1+n)/(B+1),
     mc_low_95=limits[,1],mc_high_95=limits[,2],row.names=NULL)
}
