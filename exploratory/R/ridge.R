# Estimate the later composition. Features that require the later visit are
# included only in the updated model. Every split is made by participant.
split_ids <- function(people, seed) {
  ids <- sort(unique(people))
  set.seed(seed)
  setNames(sample(rep(1:4, length.out = length(ids))), ids)
}

scale_terms <- function(m, tr, te, w) {
  mu <- as.numeric(crossprod(w, m[tr, , drop=FALSE]))
  varying <- vapply(seq_len(ncol(m)), function(j) any(m[tr,j] != m[tr[1L],j]), logical(1))
  centred <- sweep(m, 2, mu, "-")
  centred[, !varying] <- 0
  sd <- sqrt(colSums(w * centred[tr, , drop=FALSE]^2))
  sd[!varying] <- 1
  z <- sweep(centred, 2, sd, "/")
  list(train=z[tr, , drop=FALSE], test=z[te, , drop=FALSE])
}

# Each equation has one genus-specific predictor and a few common predictors.
# Block elimination gives exactly the weighted ridge normal equations, without
# fitting 187 separate lm objects. The intercept (the weighted mean) is unpenalised.
loss_grid <- function(d, tr, te, cols, grid) {
  stopifnot(!length(intersect(d$k[tr],d$k[te])))
  w <- d$weight[tr] / sum(d$weight[tr])
  own <- scale_terms(d$a, tr, te, w)
  shared <- scale_terms(d$x[,cols,drop=FALSE], tr, te, w)
  mu <- as.numeric(crossprod(w, d$y[tr, ]))
  y <- sweep(d$y[tr, ], 2, mu, "-")
  zz <- crossprod(shared$train, w*shared$train)
  za <- crossprod(shared$train, w*own$train)
  zy <- crossprod(shared$train, w*y)
  aa <- colSums(w*own$train^2)
  ay <- colSums(w*own$train*y)
  vapply(grid, function(lambda) {
    inv <- solve(zz + diag(lambda, length(cols)))
    b <- (ay-colSums(za*(inv %*% zy))) / (aa+lambda-colSums(za*(inv %*% za)))
    shared_b <- inv %*% (zy-sweep(za, 2, b, "*"))
    delta <- sweep(shared$test %*% shared_b + sweep(own$test,2,b,"*"),2,mu,"+")
    h <- pmax(d$a[te, ]+delta, 0)
    size <- sqrt(rowSums(h^2))
    empty <- size == 0
    if (any(empty)) {
      h[empty,] <- d$a[te[empty], , drop=FALSE]
      size[empty] <- 1
    }
    h <- h / size
    stopifnot(max(abs(rowSums(h^2)-1)) < 1e-10)
    0.5*rowSums((h-d$b[te, ])^2)
  }, numeric(length(te)))
}

