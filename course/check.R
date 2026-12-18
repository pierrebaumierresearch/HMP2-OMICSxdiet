# From the project root. Only base R and the aggregate tables are used.
args <- if(exists("course_args",inherits=FALSE)) course_args else commandArgs(trailingOnly=TRUE)
out <- if(length(args))args[1] else "course/results"
core_checks <- function(out) {
  key <- function(name,t) {
    switch(name,flow=t$stage,panel=t$genus,transitions=t$pair,
      primary=,offset=,window=,antibiotics=paste(t$direction,t$genus,sep="/"),
      folds=,expanded_folds=t$fold,splits=t$seed,tuning=paste(t$fold,t$model,t$lambda,sep="/"),
      benchmark=,earlier_check=,expanded=t$model,
      diagnostics=,butyrate=,turnover="all",stop("Unknown CD output"))
  }
  ref <- read.csv("course/reference/expected.csv",colClasses=c("character","character","character","numeric"))
  stopifnot(nrow(ref)==1644L, !anyDuplicated(ref[1:3]))
  for(name in unique(ref$table)) {
    target <- ref[ref$table==name,]
    tab <- read.csv(file.path(out,paste0(name,".csv")))
    labels <- as.character(key(name,tab))
    stopifnot(!anyDuplicated(labels),setequal(labels,target$key))
    for(col in unique(target$column)) {
      z <- target[target$column==col,]
      y <- tab[[col]][match(z$key,labels)]
      tol <- pmax(1e-10, 1e-10 * abs(z$expected))
      stopifnot(length(y)==nrow(z),all(is.finite(y)),all(abs(y-z$expected)<=tol))
    }
  }
  nrow(ref)
}
n <- core_checks(out)
source("course/R/supplement.R")
extra <- setNames(lapply(names(extra_keys),function(tag)
  read.csv(file.path(out,paste0(tag,".csv")),na.strings=c("","NA"))),names(extra_keys))
m <- extra_checks(extra)
stopifnot(isTRUE(all.equal(read.csv("results/tables/cohort_flow.csv"),
                           read.csv(file.path(out, "flow.csv")),
                           check.attributes = FALSE)))
cat(n,"core CD values and",m,"additional numeric checks in five tables matched.\n")
source("course/R/descriptive.R")
qc <- c("genus_qc","shannon_qc","transition_qc")
check_description(setNames(lapply(qc,function(f)read.csv(file.path(out,paste0(f,".csv")))),qc))
cat("Genus proportions sum to 100%. Shannon and transition denominator checks passed.\n")
source("course/R/history.R")
source("course/R/paired.R")
get_table <- function(x) read.csv(file.path(out,paste0(x,".csv")))
keys <- c("prediction_summary","prediction_splits","refit_check")
check_history(setNames(lapply(keys,get_table),keys))
check_states(get_table("butyrate_states"),get_table("butyrate"))
cat("Checked 25 history partitions, bootstrap summaries and aggregate butyrate states.\n")
