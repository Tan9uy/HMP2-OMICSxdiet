# Cross-check all 21 food calendars against the unsorted source metadata.
# Reconstruct the next distinct date independently. A duplicated date or
# unusable sample breaks a pair. It must not be skipped to find a later kit.
check_calendar <- function(metadata,d) {
  m <- metadata[metadata$data_type=="metagenomics" & metadata$diagnosis%in%groups,]
  day <- as.Date(m$date_of_receipt,format="%Y-%m-%d")
  week <- as.numeric(m$week_num)
  keys <- match(m$assay,d$m$assay)
  stopifnot(!anyNA(c(day,week)),!anyDuplicated(m$assay),
    !anyNA(keys),nrow(m)==nrow(d$m),all(d$m$id[keys]==m$id),
    all(format(day,"%Y-%m-%d")==m$date_of_receipt))
  pos <- rowSums(d$X[keys,,drop=FALSE])>0
  next_day <- lapply(split(seq_len(nrow(m)),m$id),function(i) {
    calendar <- sort(unique(day[i]))
    if(length(calendar)<2L)return(NULL)
    loc <- match(day[i],calendar)
    k <- i[match(seq_along(calendar),loc)]
    k[tabulate(loc,nbins=length(k))!=1L] <- NA_integer_
    a <- head(k,-1)
    b <- tail(k,-1)
    gap <- as.numeric(day[b]-day[a])
    take <- which(pos[a]&pos[b]&week[b]>week[a]&gap>=7L&gap<=28L)
    data.frame(a=a[take],b=b[take],days=gap[take])
  })
  links <- do.call(rbind,next_day)
  pair <- function(a,b)paste(a,b,sep="/")
  expected <- function(q)pair(keys[q$a],keys[q$b])
  actual <- function(q)pair(q$a,q$b)
  stopifnot(!anyDuplicated(expected(links)),!anyDuplicated(actual(d)),
    setequal(expected(links),actual(d)),all(d$gap==links$days[match(actual(d),expected(links))]))
  recall <- diet(m)
  result <- bind(lapply(seq_along(items),function(j) {
    v <- intervals(d,j)
    required <- links[!is.na(recall[links$a,j]) & !is.na(recall[links$b,j]),]
    i <- match(actual(v),expected(required))
    stopifnot(!anyNA(i),!anyDuplicated(i),length(i)==nrow(required),
      all(v$weeks*7==required$days[i]),all(v$id==m$id[required$a[i]]),
      all(v$id==m$id[required$b[i]]),all(v$st==(recall[required$a[i],j]>=4L)),
      all(xor(v$st,v$sw)==(recall[required$b[i],j]>=4L)))
    for(k in paste0("L",0:3)) {
      q <- v[v[[k]],]
      stopifnot(all(tapply(q$sw,paste(q$id,q$st),function(x)any(x)&&any(!x))))
    }
    data.frame(item=items[j],intervals=nrow(v),people=n_id(v$id),CD=sum(v$group=="CD"),
      L0=sum(v$L0),CD_L0=sum(v$L0&v$group=="CD"),L2=sum(v$L2))
  }))
  stopifnot(result$CD[wg]==497L,result$CD_L0[wg]==351L,result$L2[wg]==766L)
  result
}

# Fix the eligible strata and the panel. Changing switches in held people
# must not alter any technical or nuisance estimate in the training data.
check_adjustment <- function(d,v) {
  q <- v[v$L2,]
  f <- folds_of(d,q$id)
  for(h in 1:4){
    train <- which(f!=h)
    held <- which(f==h)
    z <- q
    z$sw[held] <- !z$sw[held]
    a <- train_changes(d,q,2L,train)
    b <- train_changes(d,z,2L,train)
    stopifnot(identical(a,b),!length(intersect(q$id[held],q$id[train])))
    alt <- d
    who <- which(d$ok & d$m$id %in% q$id[held])
    alt$Y[who,1] <- alt$Y[who,1]+seq_along(who)
    test <- train_changes(alt,q,2L,train)
    stopifnot(identical(a$delta[train,],test$delta[train,]),
      !identical(a$delta[held,],test$delta[held,]))
  }
  invisible(TRUE)
}
