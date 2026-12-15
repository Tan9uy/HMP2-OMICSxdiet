# The local table is reusable, with one row per person and recall state.
butyrate_states <- function(m) {
  v <- m$visits
  stopifnot(!anyDuplicated(v$sample_id),all(is.finite(v$log2_intensity)))
  x <- with(v,tapply(log2_intensity,list(participant_id,yesterday),mean))
  n <- with(v,table(participant_id,yesterday))
  stopifnot(all(is.finite(x)),all(n>0L),identical(rownames(x),rownames(n)))
  detail <- data.frame(participant_id=rep(rownames(x),2L),
                       state=rep(c("O","Y"),each=nrow(x)),visits=as.integer(n),
                       mean_log2_intensity=as.numeric(x))
  public <- data.frame(state=c("O","Y"),participants=nrow(x),visits=as.integer(colSums(n)),
                       mean_person_log2=as.numeric(colMeans(x)),sd_person_log2=as.numeric(apply(x,2,sd)))
  list(detail=detail,public=public)
}
check_states <- function(z,b) {
  stopifnot(identical(z$state,c("O","Y")),all(z$participants==b$participants),
      all(z$visits==c(b$visits_o,b$visits_y)),all(z$sd_person_log2>=0),
      abs(diff(z$mean_person_log2)-b$log2_difference)<1e-10)
}
