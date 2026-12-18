# Clinical and dietary context for the original CD primary intervals.
# Join by assay, not by scheduled week. Never export visits or individual contrasts.
context_tables <- function(s,metadata) {
  key <- c("External ID","visit_num","hbi","Was HBI completed?",
           "Number of liquid or very soft stools in the past 24 hours:",
           "1) In the past 2 weeks, have you received any of the following medications",
           "Antibiotics","Chemotherapy","Immunosuppressants (e.g. oral corticosteroids)",
           "2) In the past 2 weeks, have you undergone a colonoscopy or other procedure",
           "5) In the past 2 weeks, have you been hospitalized?",
           "4) In the past 2 weeks, have you had diarrhea?")
  m <- read_study_metadata(metadata,key,"metagenomics")[key]
  stopifnot(!anyDuplicated(m[[1]]),setequal(s$ids,m[[1]]))
  m <- m[match(s$ids,m[[1]]),]
  visit <- m[[2]]
  hbi <- suppressWarnings(as.numeric(m[[3]]))
  valid <- is.finite(hbi) & hbi>=0 & hbi==floor(hbi) & m[[4]]=="Yes"
  invalid <- !valid & m[[4]]=="Yes" & nzchar(m[[3]])
  hbi[!valid] <- NA
  stool <- suppressWarnings(as.numeric(m[[5]]))
  status <- rep("invalid",nrow(m))
  status[is.finite(stool)&stool>=0&stool==floor(stool)] <- "usable"
  status[stool %in% 999] <- "sentinel_999"
  status[!nzchar(trimws(m[[5]]))] <- "blank"
  recode <- function(x) ifelse(x %in% c("Yes","No"),tolower(x),"unknown")
  antibiotic <- ifelse(m[[6]] %in% c("Yes","No"),recode(m[[7]]),"unknown")
  flag <- m[[6]]=="Yes" & m[[7]]=="No" & m[[8]]=="No" & m[[9]]=="No"
  procedure <- recode(m[[10]]); hospital <- recode(m[[11]]); diarr <- recode(m[[12]])
  diet <- vapply(s$diet,function(z) match(z,food_answers),integer(length(s$ids)))
  grain <- diet[,"whole_grains"]
  diet <- diet[,colnames(diet)!="whole_grains",drop=FALSE]
  rename <- c(sweetened_drinks="sugar_drinks",cultured_foods="yogurt",fruit="fruits",
              unsweetened_tea_coffee="tea_coffee_plain")
  j <- match(names(rename),colnames(diet))
  stopifnot(!anyNA(j),ncol(diet)==20L)
  colnames(diet)[j] <- rename
  e <- subset(s$intervals,primary)
  ia <- match(e$earlier_id,s$ids); ib <- match(e$later_id,s$ids)
  stopifnot(!anyNA(c(ia,ib)),all(e$start_y==(grain[ia]>=4)),all(e$end_y==(grain[ib]>=4)))
  arm <- paste0(ifelse(e$start_y,"Y","O"),ifelse(e$end_y,"Y","O"))
  records <- list()
  put <- function(group,name,x) {
    records[[length(records)+1L]] <<- data.frame(arm=group,measure=name,statistic=names(x),value=as.numeric(x))
  }
  spread <- function(x) setNames(c(length(x),quantile(x,c(0,.25,.5,.75,1),type=7)),
                                  c("n","min","q25","median","q75","max"))
  freq <- function(x,lev=c("yes","no","unknown")) setNames(tabulate(match(x,lev),length(lev)),lev)
  pairs <- function(x,a,b) freq(paste(x[a],x[b],sep="_"),c("no_no","no_yes","yes_no","yes_yes"))
  for (g in c("OO","OY","YO","YY","O_start","Y_start")) {
    idx <- if(nchar(g)==2L) arm==g else substr(arm,1,1)==substr(g,1,1)
    a <- ia[idx]; b <- ib[idx]; gap <- e$gap_days[idx]
    dz <- pairs(diarr,a,b); n <- sum(dz)
    d <- c(complete=n,at_A_yes=sum(dz[3:4]),onset_possible=sum(dz[1:2]),onset_no_yes=dz[[2]])
    if(nchar(g)>2L) {
      put(g,"diarrhoea_A_to_B",d)
      next
    }
    put(g,"intervals",c(n=length(a)))
    put(g,"participants",c(n=length(unique(e$participant_id[idx]))))
    put(g,"gap_days",spread(gap))
    put(g,"gap_vs_14_day_recall",c(shorter=sum(gap<14),exactly_14=sum(gap==14),longer=sum(gap>14)))
    put(g,"start_recall",setNames(tabulate(grain[a],5),c("none_7d","4_7d","2_3d","yesterday_1_2","yesterday_3plus")))
    put(g,"antibiotic_A",freq(antibiotic[a]))
    put(g,"antibiotic_B",freq(antibiotic[b]))
    ab <- pairs(antibiotic,a,b)
    put(g,"antibiotic_A_to_B",c(answered_both=sum(ab),ab))
    put(g,"medication_parent_yes_children_no",c(A=sum(flag[a]),B=sum(flag[b]),either=sum(flag[a]|flag[b])))
    put(g,"diarrhoea_B",freq(diarr[b]))
    put(g,"procedure_B",freq(procedure[b]))
    put(g,"hospital_B",freq(hospital[b]))
    onset_pct <- if (n > 0) 100 * dz[[2]] / n else NA_real_
    resolution_pct <- if (n > 0) 100 * dz[[3]] / n else NA_real_
    put(g,"diarrhoea_A_to_B",c(complete=n,missing=length(a)-n,no_no=dz[[1]],onset_no_yes=dz[[2]],
        resolution_yes_no=dz[[3]],yes_yes=dz[[4]],d[2:3],onset_pct=onset_pct,resolution_pct=resolution_pct))
    h <- valid[a]&valid[b]; known <- nzchar(visit[a])&nzchar(visit[b])
    same <- visit[a]==visit[b]
    put(g,"hbi_pairs",c(complete=sum(h),A_unusable=sum(!valid[a]),B_unusable=sum(!valid[b]),
        A_invalid=sum(invalid[a]),B_invalid=sum(invalid[b]),same_visit_number=sum(h&known&same),
        distinct_visit_number=sum(h&known&!same),visit_number_unknown=sum(h&!known)))
    put(g,"hbi_A",spread(hbi[a[h]])); put(g,"hbi_B",spread(hbi[b[h]]))
    put(g,"hbi_change",spread(hbi[b[h]]-hbi[a[h]]))
    put(g,"liquid_stools_B_status",freq(status[b],c("usable","blank","sentinel_999","invalid")))
    put(g,"liquid_stools_B",spread(stool[b[status[b]=="usable"]]))
    x <- diet[a,]>=4; y <- diet[b,]>=4
    for(j in seq_len(ncol(x))) {
      ok <- !is.na(x[,j]) & !is.na(y[,j])
      put(g,paste0("item_",colnames(x)[j]),c(valid_pairs=sum(ok),missing=sum(!ok),
          o_to_y=sum(ok&!x[,j]&y[,j]),y_to_o=sum(ok&x[,j]&!y[,j])))
    }
    put(g,"other20_switches",spread(na.omit(rowSums(x!=y))))
  }
  both <- valid[ia]&valid[ib]
  present <- diarr[ia]!="unknown" & diarr[ib]!="unknown"
  variables <- list(hbi_start=ifelse(both,hbi[ia],NA),hbi_change=hbi[ib]-hbi[ia],
    diarrhoea_onset_pct=ifelse(present,100*(diarr[ia]=="no"&diarr[ib]=="yes"),NA),
    diarrhoea_resolution_pct=ifelse(present,100*(diarr[ia]=="yes"&diarr[ib]=="no"),NA))
  people <- sort(unique(e$participant_id))
  W <- boot_counts(length(people))
  sw <- e$start_y!=e$end_y
  compare <- function(name,start) {
    x <- variables[[name]]; ok <- e$start_y==start & is.finite(x)
    means <- function(change) {
      use <- ok & sw==change
      tapply(x[use],factor(e$participant_id[use],levels=people),mean)
    }
    u <- means(TRUE); v <- means(FALSE); valid <- is.finite(u-v)
    keep <- ok & e$participant_id %in% people[valid]
    denom <- rowSums(W[,valid,drop=FALSE])
    b <- ifelse(denom > 0, drop(W[,valid,drop=FALSE]%*%(u-v)[valid])/denom, NA_real_)
    valid_draws <- b[denom > 0 & is.finite(b)]
    ci <- if (length(valid_draws)) limits(valid_draws) else c(NA_real_, NA_real_)
    data.frame(measure=name,direction=if(start) "away" else "toward",contributors=sum(valid),
      switched_intervals=sum(keep&sw),stable_intervals=sum(keep&!sw),
      excluded_missing=sum(e$start_y==start & !is.finite(x)),
      mean_switched=mean(u[valid]),mean_stable=mean(v[valid]),difference=mean((u-v)[valid]),
      ci_low=ci[1],ci_high=ci[2],empty_draws=sum(denom==0))
  }
  comparisons <- lapply(names(variables),function(n) rbind(compare(n,FALSE),compare(n,TRUE)))
  list(cochange_descriptives=do.call(rbind,records),cochange_contrasts=do.call(rbind,comparisons))
}
