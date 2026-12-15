# A separate outer-fold sensitivity. Select the genera using only source CD
# participants assigned outside h. Keep both support and exclusions fold-local.
# The resulting populations can differ. This is a new descriptive AUC.
fold_panel <- function(d,h) {
  f <- folds_of(d,d$m$id)
  k <- d$m$group=="CD"&d$m$usable&f!=h
  sel <- which(colMeans(d$X[k,,drop=FALSE]>0)>=.5)
  stopifnot(length(sel)>0L,!length(intersect(d$m$id[k],d$m$id[f==h])))
  names <- sub("^.*[|]g__","",colnames(d$X)[sel])
  ord <- order(names)
  sel <- sel[ord]
  d$Y <- clr(d$P[,sel,drop=FALSE])
  d$panel <- colnames(d$Y) <- names[ord]
  d$m$positive <- rowSums(d$X[,sel,drop=FALSE])>0
  d$ok <- d$m$usable & d$m$positive & d$m$batch!=""
  list(data=d,n_people=n_id(d$m$id[k]),n_genera=length(sel),days=sum(k))
}
panel_scores <- function(d) {
  z <- lapply(1:4,function(h)fold_panel(d,h))
  sizes <- bind(lapply(1:4,function(h){
    p <- z[[h]]
    q <- intervals(p$data)
    i <- q$L2 & folds_of(d,q$id)==h
    data.frame(fold=h,training_cd=p$n_people,training_days=p$days,
        genera=p$n_genera,held_people=n_id(q$id[i]),held_intervals=sum(i))
  }))
  a <- lapply(sets,function(g){
    score <- bind(lapply(1:4,function(h){
      w <- z[[h]]$data
      v <- intervals(w)
      q <- subset_set(v[v$L2,],g)
      f <- folds_of(w,q$id)
      train <- which(f!=h)
      X <- train_changes(w,q,2L,train)$delta
      if(g=="All") X <- cbind(X,q$group=="UC",q$group=="nonIBD")
      Y <- matrix(as.numeric(q$sw),ncol=1)
      pred <- matrix(NA_real_,nrow(q),3L,dimnames=list(NULL,c("ridge","forest","boosting")))
      for(s in c(FALSE,TRUE)) {
        tr <- which(f!=h&q$st==s)
        te <- which(f==h&q$st==s)
        if(!length(te)) next
        stopifnot(!length(intersect(q$id[tr],q$id[te])))
        pred[te,1] <- estimate_ridge(X,Y,tr,te,person_weights(q$id))
        for(method in c("forest","boosting"))
          pred[te,method] <- ensemble(X,Y,q$id,tr,te,20261217+h,method)
      }
      ii <- which(f==h)
      stopifnot(all(is.finite(pred[ii,])))
      bind(lapply(split(ii,paste(q$id[ii],q$st[ii])),function(i)
        data.frame(start=q$st[i[1]],learner=colnames(pred),auc=unname(apply(pred[i,,drop=FALSE],2,function(p) within_auc(q$sw[i],p))))))
    }))
    bind(lapply(c("ridge","forest","boosting"),function(method)
      bind(lapply(c("after starting","after stopping","both"),function(k) {
        keep <- score$learner==method & switch(k,"after starting"=!score$start,
             "after stopping"=score$start,"both"=rep(TRUE,nrow(score)))
        data.frame(set=g,learner=method,direction=k,participant_directions=sum(keep),auc=mean(score$auc[keep]))
      }))))
  })
  list(panel_folds=sizes,panel_scores=bind(a))
}
