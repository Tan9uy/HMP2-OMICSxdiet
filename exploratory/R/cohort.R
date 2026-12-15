# Common data definitions. All identifiers stay in memory.
groups <- c("CD","UC","nonIBD")
sets <- c(groups,"All")
items <- c("sugared drinks","diet drinks","fruit juice","water","alcohol","yogurt","dairy",
           "probiotic","fruits","vegetables","beans","whole grain","starch","eggs","processed meat",
           "red meat","white meat","shellfish","fish","sweets","tea or coffee")
wg <- match("whole grain",items)
seeds <- setNames(c(20261129,20261130,20261131,20261133),sets)
acid_id <- c(butyrate="HILn_QI36",propionate="HILn_QI28433","valerate/isovalerate"="HILn_QI22769",
             caproate="HILn_QI37",lactate="HILn_QI77",succinate="HILn_QI114")
bind <- function(x) {v <- do.call(rbind,unname(x)); rownames(v) <- NULL; v}
n_id <- function(x) length(unique(x))
twins <- function(x) duplicated(x) | duplicated(x,fromLast=TRUE)
center <- function(x) sweep(x,2,colMeans(x))
num <- function(x) suppressWarnings(as.numeric(x))
verify_raw <- function(raw) {
  h <- read.csv("data/sources.csv")
  paths <- file.path(raw,h$file)
  if (!all(file.exists(paths))) stop("Missing inputs. Read data/sources.csv.")
  for (j in seq_along(paths))
    if (digest::digest(file=paths[j],algo="sha256") != h$sha256[j]) stop("Wrong input version for ",h$file[j])
  paths
}
read_meta <- function(path) {
  m <- read.csv(path,check.names=FALSE,colClasses="character",na.strings=NULL,
                fileEncoding="UTF-8-BOM",comment.char="")
  m$id <- m[["Participant ID"]]
  m$assay <- m[["External ID"]]
  first <- function(k) {
    keep <- nzchar(trimws(m[[k]]))
    m[[k]][keep][match(m$id,m$id[keep])]
  }
  m$age <- num(first("consent_age"))
  m$young <- m$age<18
  m$female <- first("sex")=="Female"
  m
}
diet <- function(m) {
  fields <- read.csv("data/diet_items.csv")$source_field
  stopifnot(length(fields)==21L,all(fields %in% names(m)))
  V <- vapply(fields,function(f) {
    stopifnot(all(m[[f]] %in% c("",food_answers)))
    match(m[[f]],food_answers)
  },integer(nrow(m)))
  colnames(V) <- items
  V
}
visits <- function(meta,type) {
  m <- meta[meta$data_type==type & meta$diagnosis %in% groups,]
  m$day <- as.Date(m$date_of_receipt)
  m <- m[order(match(m$diagnosis,groups),m$id,m$day,m$assay),]
  m$week <- num(m$week_num)
  m$group <- m$diagnosis
  binary <- function(q,k=q) {
    M <- as.matrix(m[,k,drop=FALSE])
    ok <- m[[q]] %in% c("Yes","No") & rowSums(M=="Yes"|M=="No")==ncol(M)
    ifelse(ok,as.numeric(rowSums(M=="Yes")>0),NA_real_)
  }
  med <- "1) In the past 2 weeks, have you received any of the following medications"
  m$abx <- binary(med,"Antibiotics")
  m$imm <- binary(med,c("Immunosuppressants (e.g. oral corticosteroids)","Chemotherapy"))
  m$proc <- binary("2) In the past 2 weeks, have you undergone a colonoscopy or other procedure")
  m$hosp <- binary("5) In the past 2 weeks, have you been hospitalized?")
  m$diarr <- binary("4) In the past 2 weeks, have you had diarrhea?")
  score <- function(name,completed) {
    x <- num(m[[name]])
    ifelse(m[[completed]]=="Yes" & is.finite(x) & x>=0 & x==floor(x),x,NA_real_)
  }
  m$active <- ifelse(m$group=="CD",score("hbi","Was HBI completed?"),
                   ifelse(m$group=="UC",score("sccai","Was SCCAI completed?"),NA_real_))
  m
}
load_acids <- function(meta,paths) {
  m <- visits(meta,"metabolomics")
  m <- m[m$assay!="" & m$site_sub_coll!="" & !twins(m$assay) & !twins(paste(m$id,m$site_sub_coll)),]
  raw <- read_metabolomics(paths[3],m$assay,c(41390L,41448L,41472L,41391L,41428L,41460L))
  stopifnot(all(colnames(raw$intensity)==unname(acid_id)),nrow(m)==546L,all(raw$intensity>0))
  logY <- log2(raw$intensity)
  colnames(logY) <- names(acid_id)
  list(m=m,Y=logY,F=diet(m))
}
clr <- function(P,offset=1e-6) {
  z <- log2(P+offset)
  z-rowMeans(z)
}
events <- c("abx","imm","proc","hosp","diarr")
within_mat <- function(x,id) {
  k <- match(id,unique(id))
  x - (rowsum(x,k,reorder=FALSE)/tabulate(k))[k,,drop=FALSE]
}
sym_inv <- function(A,eps=1e-12) {
  e <- eigen(A,symmetric=TRUE)
  k <- which(e$values > max(e$values)*eps)
  v <- e$vectors[,k,drop=FALSE]
  tcrossprod(sweep(v,2,sqrt(e$values[k]),"/"))
}
fit_batch <- function(d,train=d$ok) {
  u <- within_mat(d$U[train,,drop=FALSE],d$m$id[train])
  y <- within_mat(d$Y[train,,drop=FALSE],d$m$id[train])
  sym_inv(crossprod(u)) %*% crossprod(u,y)
}
load_profiles <- function(meta,paths) {
  m <- visits(meta,"metagenomics")
  stopifnot(!anyDuplicated(m$assay),!anyNA(m$day),!anyNA(m$week))
  X <- read_genus(paths[2],m$assay)
  key <- paste(m$id,m$day)
  m$usable <- !twins(key) & rowSums(X)>0
  cd <- m$usable & m$group=="CD"
  short <- sub("^.*[|]g__","",colnames(X))
  sel <- which(colMeans(X[cd,]>0)>=.5)
  sel <- sel[order(short[sel])]
  panel <- short[sel]
  stopifnot(length(sel)==22L,!anyDuplicated(panel))
  P <- X/rowSums(X)
  Y <- clr(P[,sel])
  colnames(Y) <- panel
  m$positive <- rowSums(X[,sel,drop=FALSE])>0
  m$batch <- trimws(m[["PDO Number"]])
  m$depth <- log2(num(m$reads_filtered))
  ok <- m$usable & m$positive & m$batch!=""
  bx <- m$batch
  bx[!ok] <- sort(unique(bx[ok]))[1]
  U <- cbind(model.matrix(~factor(bx))[, -1,drop=FALSE],m$depth)
  stopifnot(nrow(U)==nrow(m),all(is.finite(U[ok,])),sum(ok)==1536L)
  # Fix adjacency before excluding unusable endpoints. A bad day must break a pair.
  k <- which(!duplicated(key))
  a <- head(k,-1); b <- tail(k,-1)
  gap <- as.numeric(m$day[b]-m$day[a])
  good <- m$id[a]==m$id[b] & m$usable[a] & m$usable[b] & m$week[b]>m$week[a] & gap>=7 & gap<=28
  d <- list(m=m,X=X,P=P,sel=sel,panel=panel,Y=Y,U=U,ok=ok,F=diet(m),
            a=a[good],b=b[good],gap=gap[good])
  d$theta <- fit_batch(d)
  d$clean <- d$Y-d$U%*%d$theta
  d
}
support_mask <- function(id,st,sw,keep) {
  key <- paste(id,st)
  keep & key %in% intersect(key[keep & sw],key[keep & !sw])
}
intervals <- function(d,j=wg,threshold=4,antibiotic_free=FALSE) {
  m <- d$m
  ok <- !is.na(d$F[d$a,j]) & !is.na(d$F[d$b,j])
  a <- d$a[ok]; b <- d$b[ok]
  A <- d$F[a,]>=4; B <- d$F[b,]>=4
  delta <- B-A
  st <- d$F[a,j]>=threshold; sw <- st!=(d$F[b,j]>=threshold)
  other <- delta[,-j]
  v <- data.frame(id=m$id[a],group=m$group[a],a=a,b=b,st=st,sw=sw,weeks=d$gap[ok]/7,
                  switches=rowSums(abs(other),na.rm=TRUE),net=rowSums(other,na.rm=TRUE),
                  complete=complete.cases(delta),K=rowSums(abs(delta)),panel=m$positive[a]&m$positive[b],
                  technical=d$ok[a]&d$ok[b],abx_free=m$abx[a] %in% 0 & m$abx[b] %in% 0)
  for (nm in events) v[[nm]] <- m[[nm]][b]-m[[nm]][a]
  for (g in groups[1:2]) v[[g]] <- ifelse(v$group==g,m$active[b]-m$active[a],0)
  base <- v$panel & (!antibiotic_free|v$abx_free)
  tech <- base & v$technical
  foods <- tech & rowSums(is.na(other))<=2
  clinical <- foods & complete.cases(v[,c(events,"CD","UC")])
  for (i in 0:3) v[[paste0("L",i)]] <- support_mask(v$id,st,sw,list(base,tech,foods,clinical)[[i+1]])
  v
}
subset_set <- function(q,g) if(g=="All") q else q[q$group==g,,drop=FALSE]
support <- function(q) {
  arm <- function(st) {
    z <- q[q$st==st,]
    c(n_id(z$id),sum(z$sw),sum(!z$sw))
  }
  x <- c(nrow(q),n_id(q$id),arm(FALSE),arm(TRUE))
  names(x) <- c("intervals","participants","starting_participants","starting_switched","starting_stable",
                "stopping_participants","stopping_switched","stopping_stable")
  as.data.frame(as.list(x))
}
