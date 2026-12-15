# Compare by scientific keys, never by file order. No reference value
# is read while fitting a model or generating an estimate.
audit_reference <- function(out,directory="reference/targets") {
  catalog <- read.csv(file.path(directory,"fields.csv"),colClasses="character")
  bind(lapply(seq_len(nrow(catalog)),function(i) {
    entry <- catalog[i,]
    ref <- read.csv(file.path(directory,paste0(entry$source,".csv.gz")),colClasses="character")
    got <- read.csv(file.path(out,paste0(entry$output,".csv")),colClasses="character")
    if (entry$output=="gp_rho") { ref$rho <- as.numeric(ref$rho); got$rho <- as.numeric(got$rho) }
    by <- strsplit(entry$key," ",fixed=TRUE)[[1]]
    cols <- strsplit(entry$fields," ",fixed=TRUE)[[1]]
    labels <- function(t) do.call(paste,c(t[by],sep="\034"))
    if(anyDuplicated(labels(got)) || anyDuplicated(labels(ref))) stop("Duplicate keys in ",entry$output)
    k <- match(labels(ref),labels(got))
    if(anyNA(k)) stop("Missing target rows for ",entry$source," in ",entry$output)
    bind(lapply(cols,function(name) {
      x <- as.numeric(ref[[name]]); y <- as.numeric(got[[name]][k])
      stopifnot(length(y)==length(x),length(x)>0L,all(is.finite(x)),all(is.finite(y)))
      delta <- abs(x-y)
      tol <- if(all(x==round(x))) 0 else 1e-8
      data.frame(source=entry$source,output=entry$output,field=name,values=length(x),
                 max_abs_error=max(delta),tolerance=tol,passed=all(delta<=tol))
    }))
  }))
}
verify_results <- function(out) {
  x <- audit_reference(out)
  if(!all(x$passed)) {
    print(x[!x$passed,])
    stop("Reproduction targets failed.")
  }
  write.csv(x,file.path(out,"reproduction_checks.csv"),row.names=FALSE)
  x
}
