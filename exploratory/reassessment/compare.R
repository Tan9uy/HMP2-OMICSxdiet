# Compare calculated aggregates to a separate, fixed set of release results.
# Never use this function to set fitted values or to identify model inputs.
compare_tables <- function(origin,replay,files) {
  count <- 0L
  for(f in files) {
    read <- function(folder)read.csv(file.path(folder,f),stringsAsFactors=FALSE)
    a <- read(origin)
    b <- read(replay)
    if(!identical(names(a),names(b)) || nrow(a)!=nrow(b))
      stop("Different layout after rebuild in ",f)
    for(col in names(a)) {
      left <- a[[col]]
      right <- b[[col]]
      numeric_pair <- is.numeric(left) && is.numeric(right)
      if(numeric_pair) {
        same <- (is.na(left) & is.na(right)) |
          (is.finite(left) & is.finite(right) & abs(left-right)<=1e-8*pmax(1,abs(left)))
      } else {
        same <- if(identical(typeof(left),typeof(right)))
          (is.na(left) & is.na(right)) | (!is.na(left) & !is.na(right) & left==right) else rep(FALSE,nrow(a))
      }
      ix <- which(!same | is.na(same))
      if(!length(ix)) next
      count <- count+length(ix)
      cat("DIFF",f,col,"count",length(ix),"\n")
      for(i in head(ix,3L)){
        # Only known aggregate indices and numbers can reach the console.
        cat("  row",i)
        if(f=="decisions.csv")cat(" register",a$row_id[i],a$target[i],a$field[i])
        if(numeric_pair)cat(" expected",sprintf("%.15g",left[i])," rebuilt",sprintf("%.15g",right[i]))
        cat("\n")
      }
    }
  }
  if(count>0L)stop("Rebuild differs in ",count," fields. Review the DIFF lines before publishing.",call.=FALSE)
  length(files)
}
tree_core_files <- c("reverse_scores.csv","diagnosis_trials.csv","forward_gains.csv")
tree_extra_files <- c("panel_scores.csv","profile_bench.csv","tree_repeats.csv")
