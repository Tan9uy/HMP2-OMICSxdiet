# From the archive root. Exhaustively check short binary paths against
# the combinatorial size and endpoint/count invariants of the sampler.
source("exploratory/R/cohort.R")
source("exploratory/R/path_test.R")
make_pairs <- function(y) data.frame(id="A",a=seq_len(length(y)-1L),b=2:length(y),
                                     st=head(y,-1),sw=diff(y)!=0)
tag <- function(q) paste(c(as.integer(q$st[1]),tabulate(1L+2L*q$st+q$sw,4L)),collapse="/")
set.seed(12L)
for(n in 2:8) {
  paths <- lapply(0:(2^n-1),function(i)make_pairs(as.logical(intToBits(i)[1:n])))
  keys <- vapply(paths,tag,"")
  freq <- table(keys)
  for(i in seq_along(paths)) {
    blocks <- path_blocks(paths[[i]])
    z <- redraw(paths[[i]],blocks)
    stopifnot(length(blocks)==1L,round(exp(blocks[[1]]$log_paths))==freq[keys[i]],
              tag(z)==keys[i],all(tail(z$st,-1)==head(xor(z$sw,z$st),-1)))
  }
}
q <- make_pairs(c(FALSE,FALSE,TRUE,FALSE,TRUE,FALSE,FALSE,TRUE))
o <- q[-4,]
stopifnot(length(path_blocks(o))==2L)
q$st[3] <- !q$st[3]
stopifnot(inherits(try(path_blocks(q),silent=TRUE),"try-error"))
cat("Checked path counts and invariants on all 508 binary sequences of lengths 2 to 8.\n")

# A complete checkpoint is reusable only for the same run and draw IDs.
where <- tempfile()
stopifnot(dir.create(where))
i <- 1:4
first <- function(k)matrix((1:(3*length(k)))/20,3)
m <- path_batch(i,3L,first,where,"first-run")
stopifnot(identical(m,path_batch(i,3L,function(k)stop("Recomputed"),where,"first-run")))
changed <- function(k)matrix(0.75,3,length(k))
stopifnot(identical(changed(i),path_batch(i,3L,changed,where,"next-run")))
f <- list.files(where,full.names=TRUE)
stopifnot(length(f)==1L)
b <- readBin(f,"raw",n=file.size(f))
b[77] <- as.raw(bitwXor(as.integer(b[77]),1L))
writeBin(b,f)
stopifnot(identical(m,path_batch(i,3L,first,where,"next-run")))
writeBin(b[1:12],f)
stopifnot(identical(changed(i),path_batch(i,3L,changed,where,"next-run")))
unlink(where,recursive=TRUE)
cat("AUC checkpoints passed reuse, different run, corruption and truncation checks.\n")
