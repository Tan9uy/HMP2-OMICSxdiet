# Rscript --vanilla tests/test_tree_splits.R from the archive branch root.
source("exploratory/R/learners.R")
# Check complementary cuts, ties between distinct partitions and zero gain.
L <- cbind(c(TRUE,TRUE,FALSE,FALSE,TRUE,FALSE,FALSE),
           c(FALSE,FALSE,TRUE,TRUE,FALSE,TRUE,TRUE),
           c(TRUE,FALSE,TRUE,FALSE,FALSE,TRUE,FALSE))
n <- nrow(L)
left <- colSums(L)
single <- matrix(c(1,1,1,0,0,0,0))
for(Y in list(single,diag(3)[c(1,3,2,2,1,3,2),],cbind(cos(1:n),sin(1:n)))) {
  direct <- apply(L,2,function(z){
    a <- colMeans(Y[z,,drop=FALSE])
    b <- colMeans(Y[!z,,drop=FALSE])
    sum((a-b)^2)*sum(z)*sum(!z)/n^2
  })
  g <- split_gain(L,Y,left,n)
  stopifnot(max(abs(g-direct))<1e-14)
  if(identical(Y,single))stopifnot(g[1]==g[2],g[1]==g[3],split_choice(g)==1L)
}
stopifnot(is.na(split_choice(split_gain(L,matrix(1,n,1),left,n))),
          split_choice(c(1,1+2e-13))==1L,split_choice(c(1,1+2e-11))==2L)
# Labels from held-out people must not affect fits or predictions.
X <- cbind(rep(0:1,each=12),seq_len(24)%%3,sin(1:24))
Y <- matrix(as.integer(X[,1]==1))
tr <- c(1:10,13:22)
te <- setdiff(1:24,tr)
Z <- Y
Z[te,] <- NA
for (m in c("forest","boosting")){
  fit <- function(y)ensemble(X,y,1:24,tr,te,17L,m,12L)
  p <- fit(Y)
  stopifnot(identical(p,fit(Z)),all(is.finite(p)),mean(p[1:2])<mean(p[3:4]))
}
# The same near-threshold convention must route training and test rows.
X <- matrix(c(rep(0,10),rep(1,10),0,1e-11,1e-7))
Y <- matrix(c(rep(0,10),rep(1,10),NA,NA,NA))
seed <- which(vapply(1:100,function(k){
  set.seed(k)
  sample.int(1L,1L)
  sample.int(20L,1L,replace=TRUE)<=10L
},TRUE))[1L]
set.seed(seed)
stopifnot(identical(as.numeric(tree_predict(X,Y,1:20,21:23,1L,1L)),c(0,0,1)))
cat("Tree gains, ties, threshold routing and held-out label checks passed.\n")

# Two noncomplementary partitions with one event among five left cases
# and three among six right cases. The former centred cross-product chose
# different winners with Netlib BLAS and OpenBLAS on this exact example.
bits <- function(s)as.integer(strsplit(s,"",fixed=TRUE)[[1]])
y <- matrix(bits("00011101000"))
cuts <- cbind(bits("10000110110"),bits("10100011001"))>0
scores <- split_gain(cuts,y,colSums(cuts),length(y))
stopifnot(all(colSums(cuts*as.vector(y))==1L),all(colSums(cuts)==5L),
          scores[1]==scores[2],abs(scores[1]-81/(121*30))<1e-16,
          split_choice(scores)==1L)
cat("The 11-case split regression example passed.\n")
