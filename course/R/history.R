# Secondary time-ordered comparisons, outside the primary protocol.
# Use the course cohort directly. Each eligible interval is unique by endpoint.
history_inputs <- function(s) {
  e <- s$intervals
  a <- match(e$earlier_id,s$ids)
  b <- match(e$later_id,s$ids)
  F <- match(s$diet$whole_grains,food_answers)
  stopifnot(!anyNA(c(a,b)), !anyDuplicated(a), !anyDuplicated(b),
    all(s$all_people[a]==e$participant_id),all(s$all_people[b]==e$participant_id),
    all(e$start_y==(F[a]>=4)), all(e$end_y==(F[b]>=4)),
    all(s$receipt[b]>s$receipt[a]),all(as.integer(s$receipt[b]-s$receipt[a])==e$gap_days),
    all(s$week[b]>s$week[a]),all(e$gap_days>=7L&e$gap_days<=28L))
  v <- data.frame(id=e$participant_id,a=a,b=b,weeks=e$gap_days/7,
                  st=e$start_y,sw=e$start_y!=e$end_y)
  ix <- match(a,b)
  i <- which(!is.na(ix))
  j <- ix[i]
  # Check the sample join using a separate participant + receipt-date join.
  stopifnot(identical(ix,match(paste(v$id,s$receipt[a]),paste(v$id,s$receipt[b]))),
    length(i)==353L,length(unique(v$id[i]))==49L,all(e$outer_fold[i]==e$outer_fold[j]),
    all(s$receipt[a[j]] < s$receipt[a[i]]),all(v$id[i]==v$id[j]))
  list(v=v,d=list(P=s$p,F=matrix(F,ncol=1),m=list(id=s$all_people,day=s$receipt)))
}
person_weights <- function(id) {
  k <- match(id,unique(id))
  1/tabulate(k)[k]
}
by_id <- function(M,id) rowsum(M,id)/as.numeric(table(id))
history_analysis <- function(s,control,workers=1L) {
  stopifnot(workers>=1L,workers<=32L)
  h <- history_inputs(s)
  d <- h$d
  v <- h$v
  wg <- 1L
  bind <- function(rows) {y <- do.call(rbind,unname(rows));rownames(y)<-NULL;y}
  # Exploratory CD comparisons. The two questions were set before running these additions.
  compare_cd <- function(seed) {
    q <- v
    id <- q$id
    alloc <- split_ids(d$m$id,seed)
    f <- unname(alloc[id])
    stopifnot(!anyNA(f),!anyDuplicated(q$a),!anyDuplicated(q$b),all(q$weeks>=1 & q$weeks<=4))
    A <- sqrt(d$P[q$a,]); B <- sqrt(d$P[q$b,])
    fd <- list(a=A,b=B,y=B-A,k=match(id,unique(id)),weight=person_weights(id))
    fit <- function(x,fd_obj=fd,fold=f) {
      fd <- fd_obj
      f <- fold
      grid <- c(1,.1,.01,.001)
      fd$x <- x
      loss <- rep(NA_real_,length(f))
      stopifnot(length(f)==nrow(fd$a),nrow(x)==length(f))
      for (h in 1:4){
        tr <- which(f!=h); te <- which(f==h)
        err <- numeric(length(grid))
        for (j in setdiff(1:4,h)) {
          rows <- which(f!=h & f!=j); val <- which(f==j)
          err <- err+colSums(fd$weight[val]*loss_grid(fd,rows,val,seq_len(ncol(x)),grid))
        }
        loss[te] <- loss_grid(fd,tr,te,seq_len(ncol(x)),grid[which.min(err)])
      }
      stopifnot(all(is.finite(loss)))
      loss
    }
    dummy <- function(k) outer(d$F[k,wg],2:5,"==")*1
    binary <- cbind(q$weeks,q$st)
    detailed <- cbind(q$weeks,dummy(q$a))
    loss <- cbind(carry=.5*rowSums((B-A)^2),base=fit(binary),
                  update=fit(cbind(binary,!q$st & q$sw,q$st & q$sw)),
                  five_early=fit(detailed),five=fit(cbind(detailed,dummy(q$b))))
    prev <- match(q$a,q$b)
    ii <- which(!is.na(prev))
    j <- prev[ii]
    stopifnot(all(id[j]==id[ii]),all(q$b[j]==q$a[ii]),all(f[j]==f[ii]),
       all(d$m$day[q$a[j]]<d$m$day[q$a[ii]]),all(d$m$day[q$a[ii]]<d$m$day[q$b[ii]]))
    hist <- A[j,,drop=FALSE]+A[ii,,drop=FALSE]
    hist <- hist/sqrt(rowSums(hist^2))
    trip <- cbind(loss[ii,c("carry","base","update")],history=.5*rowSums((hist-B[ii,])^2))
    # Additional robustness after looking at the primary comparisons.
    # Every fitted model below now learns only from these same triplets.
    matched <- function() {
      id <- q$id[ii]
      f <- unname(alloc[id])
      obj <- function(anchor)list(a=anchor,b=B[ii,],y=B[ii,]-anchor,k=match(id,unique(id)),weight=person_weights(id))
      fd <- obj(A[ii,])
      one <- fit(binary[ii,],fd,f)
      fd <- obj(hist)
      two <- fit(binary[ii,],fd,f)
      with_update <- fit(cbind(binary,!q$st & q$sw,q$st & q$sw)[ii,],fd,f)
      cbind(one_ridge=one,two_ridge=two,two_update=with_update)
    }
    trip <- cbind(trip,matched())
    contrast <- function(df,rows,new,old,primary=FALSE) {
      z <- by_id(df,id[rows])
      fp <- f[rows[match(rownames(z),id[rows])]]
      delta <- z[,old]-z[,new]
      denom <- mean(z[,old])
      loo <- (sum(delta)-delta)/(sum(z[,old])-z[,old])
      limits <- c(NA_real_,NA_real_)
      if(primary && seed==20261121L) {
        set.seed(20261129L)
        sim <- numeric(5000L)
        for(h in 1:4) {
          ix <- which(fp==h); n <- length(ix)
          stopifnot(n>=2L)
          sim <- sim+colSums(matrix(delta[ix[sample.int(n,n*5000L,TRUE)]],n))
        }
        limits <- unname(quantile(sim/length(delta)/denom,c(.0125,.9875)))
      }
      data.frame(seed,scope=if(length(rows)==nrow(q))"all" else "triplets",model=new,comparator=old,
        priority=if(primary)"planned exploratory" else "context",intervals=length(rows),participants=length(delta),
        mean_loss=mean(z[,new]),reference_loss=denom,relative_pct=100*mean(delta)/denom,
        lower_97.5_pct=100*limits[1],upper_97.5_pct=100*limits[2],
        people_improved=sum(delta>0),drop_one_low_pct=100*min(loo),drop_one_high_pct=100*max(loo))
    }
    all <- seq_len(nrow(q))
    rbind(contrast(loss,all,"five","update",TRUE),contrast(trip,ii,"history","base",TRUE),
          contrast(loss,all,"five","five_early"),contrast(loss,all,"update","base"),
          contrast(loss,all,"base","carry"),contrast(trip,ii,"base","carry"),
          contrast(trip,ii,"history","one_ridge"),contrast(trip,ii,"two_ridge","one_ridge"),
          contrast(trip,ii,"two_update","two_ridge"),
          contrast(trip,ii,"history","carry"),contrast(trip,ii,"update","base"))
  }
  jobs <- parallel::mclapply(20261121:20261145,compare_cd,mc.cores=workers,mc.set.seed=FALSE)
  for(job in jobs)if(inherits(job,"try-error"))stop(job)
  pilot <- bind(jobs)
  stopifnot(nrow(pilot)==275L,!anyDuplicated(pilot[c("seed","scope","model","comparator")]))
  # Stress test after seeing the pilot. Resample all 52 participants within the original
  # folds. The entire trajectory of every sampled participant keeps one fold throughout.
  # Bootstrap multiplicity multiplies the weight of the whole cluster during fit and score.
  refit_history <- function(B,workers) {
    q <- v
    id <- q$id; people <- sort(unique(id))
    f0 <- unname(split_ids(d$m$id,20261121L)[people])
    k <- match(id,people); f <- f0[k]
    A <- sqrt(d$P[q$a,]); Y <- sqrt(d$P[q$b,])
    fd0 <- list(a=A,b=Y,y=Y-A,x=cbind(q$weeks,q$st),k=k,weight=person_weights(id))
    prev <- match(q$a,q$b)
    ii <- which(!is.na(prev))
    Z <- A[ii,]+A[prev[ii],]
    hist <- .5*rowSums((Z/sqrt(rowSums(Z^2))-Y[ii,])^2)
    persons <- match(sort(unique(id[ii])),people)
    parts <- match(k[ii],persons)
    by_person <- function(l)as.numeric(rowsum(l,parts))/tabulate(parts)
    L <- by_person(hist)
    stopifnot(length(people)==52L,length(persons)==49L,length(ii)==353L,
              all(q$id[ii]==q$id[prev[ii]]))
    grid <- c(1,.1,.01,.001)
    one <- function(cnt) {
      fd <- fd0
      fd$weight <- fd0$weight*cnt[k]
      pred <- numeric(length(k))
      top <- integer(4)
      for(h in 1:4) {
        tr <- which(f!=h & cnt[k]>0); te <- which(f==h)
        err <- numeric(4)
        for(j in setdiff(1:4,h)) {
          rows <- tr[f[tr]!=j]; val <- which(f==j)
          err <- err+colSums(fd$weight[val]*loss_grid(fd,rows,val,1:2,grid))
        }
        top[h] <- which.min(err)
        pred[te] <- loss_grid(fd,tr,te,1:2,grid[top[h]])
      }
      base <- by_person(pred[ii]); w <- cnt[persons]
      stopifnot(sum(w)>0)
      c(gain=100*sum(w*(base-L))/sum(w*base),loss=weighted.mean(base,w),
        history=weighted.mean(L,w),fits_penalty_one=sum(top==1L))
    }
    centre <- one(rep(1L,length(people)))
    stopifnot(abs(centre[1]-6.0344148925382)<1e-8)
    W <- matrix(0L,B,length(people))
    set.seed(20261215)
    for(h in 1:4){
      n <- sum(f0==h)
      draws <- matrix(sample.int(n,B*n,TRUE),n)
      W[,f0==h] <- t(vapply(1:B,function(i)tabulate(draws[,i],nbins=n),integer(n)))
    }
    boot_res <- parallel::mclapply(seq_len(B),function(i)one(W[i,]),mc.cores=workers,mc.set.seed=FALSE)
    stopifnot(!any(vapply(boot_res,inherits,FALSE,"try-error")))
    sims <- do.call(rbind,boot_res)
    stopifnot(all(is.finite(sims)))
    ci <- unname(quantile(sims[,"gain"],c(.0125,.025,.5,.975,.9875)))
    data.frame(draws=B,participants=length(persons),gain_pct=unname(centre[1]),
      low_97.5=ci[1],low_95=ci[2],median=ci[3],high_95=ci[4],high_97.5=ci[5],
      proportion_penalty_one=mean(sims[,"fits_penalty_one"])/4)
  }
  a <- subset(pilot,scope=="all" & model=="update")
  u <- subset(pilot,scope=="all" & model=="base")
  err <- max(abs(c(control$baseline-a$reference_loss,control$update-a$mean_loss,
                control$carry-u$reference_loss,control$baseline_pct-u$relative_pct,control$update_pct-a$relative_pct)))
  stopifnot(all(a$seed==control$seed),all(u$seed==control$seed),err<1e-8)
  summary_df <- bind(lapply(split(pilot,interaction(pilot$scope,pilot$model,pilot$comparator,drop=TRUE)),function(tbl) {
    stopifnot(nrow(tbl)==25L,tbl$seed[1]==20261121L)
    cbind(tbl[1,],positive_splits=sum(tbl$relative_pct>0),splits_min=min(tbl$relative_pct),
          splits_max=max(tbl$relative_pct))
  }))
  message("Refitting the baseline on 2,000 within-fold participant draws")
  refit <- refit_history(2000L,workers)
  list(prediction_summary=summary_df,prediction_splits=pilot,refit_check=refit)
}
history_plot <- function(pilot,file) {
  png(file,width=2240,height=1152,res=180,bg="white",type="cairo",pointsize=12)
  on.exit(dev.off())
  par(mar=rep(0,4),xaxs="i",yaxs="i",family="sans")
  plot.new()
  plot.window(xlim=c(-10.2,15.1),ylim=c(0,10))
  ink <- "#172E45"; mid <- "#425C70"; green <- "#006D69"; blue <- "#305E9D"; pale <- "#D8E2E9"
  label <- function(x,y,txt,size=1,cl=ink,bold=FALSE,h=0)text(x,y,txt,adj=c(h,.5),cex=size,col=cl,font=1+bold)
  label(-9.45,9.43,"HMP2    /    CROHN’S DISEASE                                         EXPLORATORY ANALYSIS",.82,green,TRUE)
  label(-9.45,8.67,"Does a second earlier stool sample help?",1.76,ink,TRUE)
  label(-9.45,7.99,"Relative reduction in squared Hellinger loss. Positive values favour the new estimate.",1.02,mid)
  label(-9.45,7.02,"Comparison",.90,ink,TRUE)
  label(-2.2,7.02,"Gain on held-out participants (%)",.90,ink,TRUE)
  label(13.13,7.02,"Positive splits",.90,ink,TRUE,.5)
  segments(-9.45,6.65,14.4,6.65,col=pale,lwd=1.5)
  for(x in seq(-2,12,2)){
    segments(x,2.38,x,6.46,col=if(x==0)mid else pale,lwd=if(x==0)1.9 else 1)
    label(x,2.07,x,.85,mid,FALSE,.5)
  }
  for(i in 1:2){
    y <- c(5.55,3.54)[i]; cl <- c(green,blue)[i]
    z <- pilot[pilot$model==c("history","five")[i] & pilot$priority=="planned exploratory",]
    r <- z[1,]; stopifnot(r$seed==20261121,nrow(z)==25)
    label(-9.45,y+.42,c("Two prior profiles","Five recall categories")[i],1.02,cl,TRUE)
    label(-9.45,y,c("vs baseline ridge","vs binary updated ridge")[i],.90,ink)
    label(-9.45,y-.44,c("353 triplets, 49 people","497 intervals, 52 people")[i],.83,mid)
    a <- r$lower_97.5_pct; b <- r$upper_97.5_pct; h <- r$relative_pct
    segments(a,y,b,y,col=cl,lwd=3.0)
    segments(c(a,b),y-.11,c(a,b),y+.11,col=cl,lwd=1.8)
    points(h,y,pch=21,cex=1.45,col="white",bg=cl,lwd=1.2)
    rect(h-1.11,y+.30,h+1.11,y+.73,border=NA,col="white")
    rect(h-1.28,y-.65,h+1.28,y-.28,border=NA,col="white")
    label(h,y+.52,sprintf("%+.2f%%",h),1.08,cl,TRUE,.5)
    label(h,y-.48,sprintf("%.2f to %.2f",a,b),.85,ink,FALSE,.5)
    label(13.13,y,sprintf("%d/25",sum(z$relative_pct>0)),1.18,cl,TRUE,.5)
  }
  segments(-9.45,1.63,14.4,1.63,col=pale,lwd=1.5)
  label(-9.45,1.2,"Bars show 97.5% participant bootstrap intervals for the original split, with the fitted predictions held fixed.",.88,mid)
  label(-9.45,.76,"All 25 splits reuse the same participants. Each row has its own sample and comparator.",.88,mid)
  label(-9.45,.32,"The two-profile estimate averages the square-root profiles, then rescales the result to unit length.",.88,mid)
}
check_history <- function(t) {
  z <- t$prediction_summary
  p <- t$prediction_splits
  r <- t$refit_check
  b <- subset(z,model=="history"&comparator=="base")
  a <- subset(z,model=="five"&comparator=="update")
  stopifnot(nrow(p)==275L,nrow(z)==11L,nrow(b)==1L,nrow(a)==1L,nrow(r)==1L,
    !anyDuplicated(p[c("seed","scope","model","comparator")]),
    all(table(p$seed)==11L),all(is.finite(p$relative_pct)),
    all(abs(p$relative_pct-100*(1-p$mean_loss/p$reference_loss))<1e-8),
    b$people_improved==35L,b$intervals==353L,b$participants==49L,
    b$positive_splits==25L,abs(b$relative_pct-6.0344148925)<1e-7,
    abs(b$lower_97.5_pct-.2864872)<1e-6,abs(b$upper_97.5_pct-11.45861665)<1e-6,
    a$intervals==497L,a$participants==52L,abs(a$relative_pct+.16916477)<1e-6,
    r$draws==2000L,abs(r$gain_pct-b$relative_pct)<1e-7,
    abs(r$low_97.5-.94284085)<1e-5,abs(r$high_97.5-16.1961258)<1e-5)
  for(i in seq_len(nrow(z))) {
    q <- p[p$scope==z$scope[i]&p$model==z$model[i]&p$comparator==z$comparator[i],]
    stopifnot(identical(sort(q$seed),20261121:20261145),
      isTRUE(all.equal(q[1,],z[i,names(q)],check.attributes=FALSE)),
      sum(q$relative_pct>0)==z$positive_splits[i])
  }
  invisible(TRUE)
}
