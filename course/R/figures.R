# Report figures generated only from validated aggregate tables.
course_plots <- function(t, out) {
  ink <- "#203953"
  teal <- "#06766B"
  pale <- "#B6CDDE"
  rust <- "#BA5224"
  start_png <- function(name,h) {
    png(file.path(out,paste0(name,".png")),width=8,height=h,units="in",
        res=320,pointsize=11,type="cairo",bg="white")
    par(family="sans",col=ink,col.axis=ink,col.lab=ink,col.main=ink,las=1,
        xaxs="i",yaxs="i",bty="n",mgp=c(1.7,.45,0),tcl=0)
  }
  start_png("flow",2.3)
  par(mar=c(.25,10,0,.4))
  d <- t$transitions
  y <- 4:1
  plot.new()
  plot.window(xlim=c(0,310),ylim=c(.5,5.23))
  legend(140,5.17,xjust=.5,yjust=1,fill=c(pale,teal),border=NA,bty="n",horiz=TRUE,cex=.96,
         legend=c(sprintf("All eligible intervals (%d)",sum(d$eligible)),
                  sprintf("Matched intervals (%d)",sum(d$matched))))
  rect(0,y+.021,d$eligible,y+.36,col=pale,border=NA)
  rect(0,y-.36,d$matched,y-.021,col=teal,border=NA)
  text(d$eligible+4,y+.19,d$eligible,adj=0,font=2,cex=.95)
  text(d$matched+4,y-.19,d$matched,adj=0,font=2,cex=.95)
  axis(2,y,labels=c("Other to other","Other to yesterday","Yesterday to other",
                    "Yesterday to yesterday"),tick=FALSE,cex.axis=.97)
  dev.off()

  start_png("forest",5.35)
  layout(matrix(1:2,1), widths=c(1.81,1))
  for (j in 1:2) {
    par(mar=c(3.1,if (j==1) 13.15 else .75,2.1,.55),las=1)
    d <- subset(t$primary,direction==c("toward","away")[j])
    y <- rev(seq_len(nrow(d)))
    stopifnot(min(d$band_low)>-5.3, max(d$band_high)<9.1)
    plot.new()
    plot.window(xlim=c(-5.3,9.1),ylim=c(.5,nrow(d)+.5))
    mtext(c("Towards yesterday (29 people)","Away from yesterday (21 people)")[j],
          side=3,line=.65,cex=.95,font=2)
    alt <- y[y%%2==0]
    rect(-5.3,alt-.5,9.1,alt+.5,border=NA,col="#F0F5F8")
    if (j==1) axis(2,y,labels=sub("_unclassified"," (unclassified)",d$genus),
                   tick=FALSE,cex.axis=.94,font=3,gap.axis=0)
    axis(1,seq(-4,8,2),tick=FALSE,gap.axis=0,cex.axis=.95)
    abline(v=0,col="#536778",lwd=1.3)
    segments(d$band_low,y,d$band_high,y,lwd=4.4,col="#A6BBCC",lend=1)
    segments(d$ci_low,y,d$ci_high,y,lwd=1.8,col="#1C567D",lend=1)
    points(d$estimate,y,pch=16,cex=.68,col=ink)
  }
  mtext(expression("Mean contrast in log"[2]*" ratios"),side=1,outer=TRUE,
        line=-1.05,at=.65,cex=1.04)
  dev.off()

  # Displace nearby points vertically only. Horizontal positions are unmodified.
  spread <- function(x) {
    dy <- numeric(length(x))
    placed <- integer()
    candidates <- c(0,as.vector(rbind(-(1:14),1:14))*.073)
    for (i in order(x)) {
      ok <- vapply(candidates,function(z)
        all(abs(x[placed]-x[i])>.085 | abs(dy[placed]-z)>.07),logical(1))
      dy[i] <- candidates[which(ok)[1]]
      placed <- c(placed,i)
    }
    stopifnot(all(is.finite(dy)), max(abs(dy))<.5)
    dy
  }
  start_png("gains",2.6)
  par(mar=c(3,10,.63,1))
  plot.new()
  plot.window(xlim=c(-.64,5.13),ylim=c(-.54,1.48))
  ticks <- c(-.5,0:5)
  abline(v=ticks,col="#D8E3EA",lwd=1)
  abline(v=0,col=ink,lwd=1.2)
  axis(1,ticks,tick=FALSE,gap.axis=0)
  mtext("Relative reduction in held-out loss (%)",side=1,line=1.8,cex=1.04)
  text(-.79,c(1,0),labels=c("Baseline ridge vs\ncarry-forward",
                           "Updated ridge vs\nbaseline ridge"),adj=c(1,.5),xpd=NA,cex=1.02)
  for (j in 1:2) {
    x <- if (j==1) t$splits$baseline_pct else t$splits$update_pct
    y <- 2-j+spread(x)
    col <- if (j==1) teal else rust
    points(x,y,pch=21,bg=adjustcolor(col,.79),col="white",cex=.77,lwd=.55)
    points(x[1],y[1],pch=23,bg=col,col=ink,cex=1.23,lwd=1.25)
  }
  dev.off()
  invisible(NULL)
}
