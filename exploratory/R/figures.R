# Rebuild the figures in R using the just-computed summaries.
plots <- function(M,out) {
  ink <- "#172E42"; teal <- "#00766F"; wine <- "#A34130"; grey <- "#536C80"; pale <- "#CBD7DF"
  start <- function(file,w,h) {
    png(file.path(out,paste0(file,".png")),width=w,height=h,units="in",res=176,
        type="cairo",bg="white",pointsize=11)
    par(col=ink,col.axis=grey,col.lab=ink,col.main=ink,fg=pale,las=1,bty="n",tcl=0,
        xaxs="i",yaxs="i",mgp=c(2.2,.52,0),family="sans")
  }
  dots <- function(x,lo,hi,nm,heading,xlab,ref=0,lim=NULL,digits=2,shade=teal) {
    n <- length(x); y <- n:1
    if(is.null(lim)) lim <- range(lo,hi,ref)
    pad <- diff(lim)*.05
    plot(NA,xlim=lim+c(-pad,pad),ylim=c(.3,n+.7),axes=FALSE,xlab=xlab,ylab="")
    ticks <- pretty(lim,n=5)
    ticks <- ticks[ticks>=lim[1]-pad & ticks<=lim[2]+pad]
    abline(v=ticks,col="#E8EEF1"); abline(v=ref,col=grey,lty=2,lwd=1.2)
    axis(1,at=ticks); axis(2,at=y,labels=nm,cex.axis=.85,col.axis=ink)
    segments(lo,y,hi,y,col=shade,lwd=2)
    points(x,y,pch=21,bg=shade,col="white",lwd=.8,cex=1.25)
    text(lim[2]+2*pad,y,formatC(x,digits=digits,format="f"),xpd=NA,adj=0,cex=.83,col=ink)
    mtext(heading,side=3,line=.8,adj=0,font=2,cex=.99,col=ink)
  }
  start("lead_checks",10,4.35)
  par(mfrow=c(1,2),mar=c(4.5,5.4,4.2,3.8),oma=c(.7,.2,0,0))
  r <- subset(M$rank_contrasts,level==2 & genus=="Blautia")
  dots(r$auc_reversible,r$leave_one_out_min,r$leave_one_out_max,c("CD","UC","Non-IBD","Pooled"),
       "Blautia within-person rank AUC","Range after omitting one participant",.5,c(.38,.72),3)
  a <- subset(M$whole_grain,level==2 & genus=="Collinsella" & direction=="stopping")
  dots(a$estimate,a$band_low,a$band_high,c("CD","UC","Non-IBD","Pooled"),
       "Collinsella after a switch away","Log2 contrast with simultaneous 95% band",shade=wine)
  mtext("Level 2  /  The left panel is an influence check. The right panel covers 44 shifts per set.",
        side=1,outer=TRUE,line=-.5,cex=.82,col=grey)
  dev.off()
  start("model_checks",10,4.45)
  par(mfrow=c(1,2),mar=c(4.4,6.6,3.8,3.4),oma=c(0,.1,0,0))
  h <- subset(M$hierarchical_scales,fit=="reference")
  dots(h$median,h$low,h$high,c("Shared A","Shared B","Group A","Group B"),
       "Hierarchical model","Spread in log2 units with 95% interval")
  p <- M$gp_rho
  plot(p$rho,p$posterior_mass,type="h",col=teal,lwd=2.2,xlim=c(-.012,1),ylim=c(0,.2),
       xlab="Spatial share of variance",ylab="Posterior mass")
  mtext("Microbiome Gaussian process",side=3,line=.8,adj=0,font=2,cex=.99,col=ink)
  z <- subset(M$spatial_foods,item=="whole grain" & set=="All" & space=="microbiome")
  text(.47,.149,paste("Median",format(z$rho_median,digits=2)),col=ink)
  text(.47,.125,sprintf("95%% interval  %.2f to %.2f",z$rho_low,z$rho_high),col=grey)
  dev.off()
  start("foods_cd",10.7,7.3)
  par(mar=c(11.9,9.5,5.1,1.9))
  z <- subset(M$food_contrasts,set=="CD")
  x <- unique(z$genus); y <- rev(unique(z$item))
  A <- matrix(0,length(x),length(y))
  A[cbind(match(z$genus,x),match(z$item,y))] <- z$auc_reversible
  pal <- colorRampPalette(c("#9E3727","#F5D6B2","#F8F9F7","#A2D8CA","#006357"))(101)
  image(seq_along(x),seq_along(y),A,zlim=c(.28,.72),col=pal,axes=FALSE,xlab="",ylab="")
  axis(1,at=seq_along(x),labels=x,las=2,cex.axis=.79,col.axis=ink)
  axis(2,at=seq_along(y),labels=y,cex.axis=.85,col.axis=ink)
  abline(h=seq_along(y)+.5,v=seq_along(x)+.5,col="white",lwd=.95)
  mtext("Crohn’s disease   /   Within-person rank AUC by food and genus",3,line=2.7,adj=0,font=2,cex=1.2,col=ink)
  legend("top",inset=c(0,-.116),legend=c("0.30","0.40","0.50","0.60","0.70"),
      fill=pal[c(5,28,51,74,97)],text.col=ink,border=NA,horiz=TRUE,xpd=NA,bty="n",cex=.85)
  dev.off()
  start("acid_contrasts",11,4.6)
  par(mfrow=c(1,3),mar=c(4.6,4.5,3.75,3.1),oma=c(.35,.25,0,.7))
  for(g in groups) {
    z <- subset(M$acid_whole_grain,group==g)
    dots(z$log2_ratio,z$ci_low,z$ci_high,c("Butyrate","Propionate","C5 pair","Caproate","Lactate","Succinate"),
         paste0(if(g=="nonIBD")"Non-IBD" else g,"   /   n = ",z$participants[1]),"Log2 intensity contrast",
         lim=c(-1.25,1.25),shade=if(g=="UC") wine else teal)
  }
  mtext("Whole grain yesterday versus other visits   /   Participant bootstrap 95% intervals   /   C5 pair = valerate and isovalerate",
    1,line=-.65,outer=TRUE,cex=.78,col=grey)
  dev.off()
  start("prediction",10,4.4)
  par(mfrow=c(1,2),mar=c(4.7,5.25,3.6,4.5),oma=c(.7,.15,0,0))
  for (tag in c("whole grain","all foods")) {
    z <- subset(M$forward_gains,learner=="ridge, protocol inputs" & scope==tag)
    dots(z$gain*1000,z$gain_low*1000,z$gain_high*1000,c("CD","UC","Non-IBD","Pooled"),
       if(tag=="whole grain") "Whole-grain switch" else "Switches for all 21 foods",
       "Reduction in loss × 1,000",digits=2,shade=if(tag=="whole grain")teal else wine)
  }
  mtext("Nested participant folds   /   Positive values favour adding switches. Axis scales differ.",
         side=1,outer=TRUE,line=-.5,cex=.82,col=grey)
  dev.off()
}
