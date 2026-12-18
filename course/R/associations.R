# All analyses retain people as the resampling unit. Each application restarts
# the published bootstrap stream and orders contributors by participant ID.
boot_counts <- function(n) {
  set.seed(20261129)
  t(replicate(5000L, tabulate(sample.int(n, n, replace=TRUE), nbins=n)))
}
limits <- function(x) as.numeric(quantile(x,c(.025,.975),type=7))
q95 <- function(x) as.numeric(quantile(x,.95,type=7))

# Missing entries are unsupported directions, never zero responses.
average_supported <- function(C, W) {
  ok <- is.finite(C)
  C[!ok] <- 0
  denom <- W %*% (ok*1)
  stopifnot(all(denom>0))
  (W %*% C) / denom
}

contrast <- function(x, scenario) {
  e <- x$intervals
  flag <- switch(scenario, primary=e$primary, offset=e$primary,
                 window=e$three_day, antibiotics=e$antibiotic_negative)
  q <- e[flag, ]
  start <- if (scenario=="window") q$start_three_day else q$start_y
  end <- if (scenario=="window") q$end_three_day else q$end_y
  eps <- if (scenario=="offset") 1e-4 else 1e-6
  panel <- x$p[,x$panel]
  genus <- sub("^.*[|]g__","",colnames(panel))
  g <- ncol(panel)
  lp <- log2(panel+eps)
  clr <- lp-rowMeans(lp)
  delta <- clr[q$later_id, ]-clr[q$earlier_id, ]
  stopifnot(all(is.finite(delta)))
  ids <- sort(unique(q$participant_id))
  C <- matrix(NA_real_,nrow=length(ids),ncol=2*g)
  sparse_arm <- 0
  for (i in seq_along(ids)) for (s in c(FALSE,TRUE)) {
    pick <- q$participant_id==ids[i] & start==s
    if (!any(pick)) next
    switched <- pick & start!=end
    stable <- pick & start==end
    stopifnot(any(switched), any(stable))
    sparse_arm <- sparse_arm + (min(sum(switched),sum(stable))==1L)
    C[i,seq_len(g)+g*s] <- colMeans(delta[switched,,drop=FALSE])-
                           colMeans(delta[stable,,drop=FALSE])
  }
  out <- data.frame(direction=rep(c("toward","away"),each=g), genus=rep(genus,2),
                    contributors=colSums(!is.na(C)),estimate=colMeans(C,na.rm=TRUE))
  out$ratio <- 2^out$estimate
  b <- average_supported(C,boot_counts(nrow(C)))
  out$boot_se <- apply(b,2,sd)
  ci <- apply(b,2,limits)
  out$ci_low <- ci[1,]
  out$ci_high <- ci[2,]
  if (scenario %in% c("primary","offset")) {
    z <- sweep(sweep(b,2,out$estimate,"-"),2,out$boot_se,"/")
    critical <- q95(apply(abs(z),1,max))
    out$band_low <- out$estimate-critical*out$boot_se
    out$band_high <- out$estimate+critical*out$boot_se
  }
  diagnostics <- NULL
  if (scenario=="primary") {
    set.seed(20261122)
    bb <- matrix(rexp(20000L*nrow(C)), nrow=20000L, byrow=TRUE)
    out$abs_q95 <- apply(abs(average_supported(C,bb)),2,q95)
    out$F <- 2^out$abs_q95
    ib <- match("Blautia",genus)
    ie <- match("Escherichia",genus)
    both <- na.omit(C[,c(ib,ib+g)])
    z <- panel[q$earlier_id,ie]==0 | panel[q$later_id,ie]==0
    diagnostics <- data.frame(
      primary_kits=length(union(q$earlier_id,q$later_id)),
      shared_kits=length(intersect(q$earlier_id,q$later_id)),
      median_gap=median(q$gap_days), sparse_arms=sparse_arm, # replace e by q -> reports the median time gap of the primary intervals actually analyzed
      contributors_both=nrow(both), matched_signs=sum(both[,1]>0 & both[,2]<0),
      reversed_signs=sum(both[,1]<0 & both[,2]>0), same_signs=sum(both[,1]*both[,2]>0),
      escherichia_zero_away=sum(z & start), escherichia_all_away=sum(start),
      critical=critical, pointwise=sum(out$ci_low>0 | out$ci_high<0),
      simultaneous=sum(out$band_low>0 | out$band_high<0),
      F_min=min(out$F), F_median=median(out$F), F_max=max(out$F))
  }
  list(table=out, diagnostics=diagnostics, cluster=C)
}

study_contrasts <- function(x) {
  main <- contrast(x,"primary")
  out <- list(primary=main$table, diagnostics=main$diagnostics,
              bayes_monte_carlo=bayes_check(main$cluster,main$table))
  for (s in c("offset","window","antibiotics")) {
    out[[s]] <- contrast(x,s)$table
    out$diagnostics[[paste0(s,"_changes")]] <-
      sum(sign(out$primary$estimate)!=sign(out[[s]]$estimate))
  }
  out
}

# Person intercepts by demeaning. Within a person each interval has weight 1/n_i.
turnover <- function(study,restricted=FALSE) {
  e <- subset(study$intervals,whole_recall & (!restricted | both_antibiotic_negative))
  yesterday <- vapply(study$diet,function(z) z %in% tail(food_answers,2),
                       logical(length(study$ids)))
  rownames(yesterday) <- study$ids
  K <- rowSums(yesterday[e$later_id,]!=yesterday[e$earlier_id,])
  D <- .5*rowSums(abs(study$p[e$later_id,]-study$p[e$earlier_id,]))
  person <- match(e$participant_id, sort(unique(e$participant_id)))
  weight <- 1/tabulate(person)[person]
  centre <- function(v) v-ave(v,person,FUN=mean)
  k <- centre(K/3)
  gap <- centre(e$gap_days/7)
  y <- centre(D)
  cross <- rowsum(cbind(k*k,gap*gap,k*gap,k*y,gap*y)*weight,person)
  solve_slope <- function(v) {
    den <- v[,1]*v[,2]-v[,3]^2
    stopifnot(all(den>0))
    (v[,2]*v[,4]-v[,3]*v[,5])/den
  }
  b <- solve_slope(boot_counts(nrow(cross)) %*% cross)
  ci <- limits(b)
  M <- colSums(cross)
  varying <- rowsum(abs(k),person)[,1]>1e-12
  data.frame(analysis=if(restricted) 'antibiotics_negative_both' else 'all_21_items',
    intervals=nrow(e),participants=nrow(cross),varying_participants=sum(varying),
    varying_intervals=sum(varying[person]),slope_k3=solve_slope(t(M)),
    slope_gap_weeks=(M[1]*M[5]-M[3]*M[4])/(M[1]*M[2]-M[3]^2),
    identified=TRUE,ci_low=ci[1],ci_high=ci[2],failed_draws=sum(!is.finite(b)),
    draws=length(b),median_turnover=median(D),median_K=median(K))
}

# The stool metabolomics visits form a separate paired comparison.
butyrate <- function(mbx) {
  v <- mbx$visits
  stopifnot(all(is.finite(v$log2_intensity)))
  state <- with(v,tapply(log2_intensity,list(participant_id,yesterday),mean))
  diff <- state[,"TRUE"]-state[,"FALSE"]
  stopifnot(all(is.finite(diff)))
  ci <- limits(drop(boot_counts(length(diff)) %*% diff)/length(diff))
  data.frame(participants=length(diff),visits_y=sum(v$yesterday),visits_o=sum(!v$yesterday),
             log2_difference=mean(diff),fold_ratio=2^mean(diff),
             ci_low=ci[1],ci_high=ci[2],fold_ci_low=2^ci[1],fold_ci_high=2^ci[2])
}
