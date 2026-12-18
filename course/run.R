# From the project root, run Rscript --vanilla course/run.R path/to/raw new_output_folder
options(stringsAsFactors=FALSE, warn=1, digits=15)
args <- if (exists("course_args",inherits=FALSE)) course_args else commandArgs(trailingOnly=TRUE)
if (length(args) != 2L) stop("Usage: Rscript --vanilla course/run.R RAW_DIRECTORY NEW_OUTPUT_DIRECTORY")
raw <- normalizePath(args[1],mustWork=TRUE)
out <- args[2]
if (file.exists(out)) stop("Choose a new output directory to avoid overwriting previous results.")
if (!all(vapply(c("jsonlite","digest"),requireNamespace,logical(1),quietly=TRUE))) {
  stop("The R packages jsonlite and digest are required. No installation was attempted.")
}
if (!nzchar(Sys.setlocale("LC_COLLATE","C.UTF-8"))) stop("Use a Linux locale with C.UTF-8.")
RNGkind("Mersenne-Twister","Inversion","Rejection")
for (file in c("02_cohort", "03_metabolomics", "04_longitudinal", "05_butyrate"))
  source(file.path("R",paste0(file,".R")), local=TRUE)
source("course/R/associations.R",local=TRUE)
source("course/R/supplement.R",local=TRUE)
source("course/R/context.R",local=TRUE)
source("course/R/descriptive.R",local=TRUE)
source("course/R/prediction.R",local=TRUE)
source("course/R/history.R",local=TRUE)
source("course/R/paired.R",local=TRUE)
source("course/R/figures.R",local=TRUE)
sha <- function(x) digest::digest(x,algo="sha256",serialize=FALSE)
inputs <- read.csv("data/sources.csv")
paths <- file.path(raw, inputs$file)
stopifnot(nrow(inputs)==3L, all(file.exists(paths)), !anyDuplicated(inputs$file))
for (i in seq_along(paths)) {
  actual <- digest::digest(file=paths[i],algo="sha256")
  if (actual!=inputs$sha256[i]) stop("Input checksum mismatch for ", inputs$file[i])
}
message("Input checksums verified. Rebuilding the study from three source files.")
s <- build_mgx_cohorts(paths[1],paths[2],analysis=TRUE)
e <- s$intervals
stopifnot(ncol(s$abundance)==187L, length(s$panel)==22L, nrow(e)==497L,
          all(e$gap_days>=7 & e$gap_days<=28), length(unique(e$participant_id))==52L)
if (!is.matrix(s$abundance) || length(dim(s$abundance)) != 2L) {
    str(s$abundance)
    stop("s$abundance is not a 2D matrix; check build_mgx_cohorts() output.")
  }
row_totals <- rowSums(s$abundance)
stopifnot(all(is.finite(row_totals)), all(row_totals >= 0))
s$p <- matrix(0, nrow = nrow(s$abundance), ncol = ncol(s$abundance), dimnames = dimnames(s$abundance))
pos <- row_totals > 0
s$p[pos, ] <- s$abundance[pos, , drop = FALSE] / row_totals[pos]
folds <- split_ids(s$all_people,20261121)
fold_sha <- sha(paste0(names(folds),"\t",folds,"\n",collapse=""))
stopifnot(fold_sha=="6f90a17784c1e79196d55d81998f272e689f48ac3d257c66df32c57cfa8e8a93")
panel <- data.frame(genus=sub("^.*[|]g__","",s$panel),
                    detected_days=unname(s$detected[s$panel]))
pair <- with(e, paste0(ifelse(start_y,"Y","O"),ifelse(end_y,"Y","O")))
levels <- c("OO","OY","YO","YY")
trans <- data.frame(pair=levels,eligible=as.integer(table(factor(pair,levels))),
                    matched=as.integer(table(factor(pair[e$primary],levels))))
message("Reconstructing 44 contrasts and the three sensitivity analyses.")
assoc <- study_contrasts(s)
extra <- c(context_tables(s,paths[1]),list(bayes_monte_carlo=assoc$bayes_monte_carlo,
            extension1_turnover=rbind(turnover(s),turnover(s,TRUE)),sensitivity_agreement=agreement(assoc)))
assoc$bayes_monte_carlo <- NULL
n_extra <- extra_checks(extra)
message("Fitting nested ridge models, including additional participant splits.")
pred <- predict_study(s)
message("Reading the sparse metabolomics file and checking the butyrate annotation.")
m <- build_butyrate_cohort(paths[1],paths[3],analysis=TRUE)
tables <- c(list(flow=rbind(s$flow,m$flow),panel=panel,transitions=trans),assoc,pred,
            list(butyrate=butyrate(m),turnover=extra$extension1_turnover[1,c("intervals","participants","slope_k3","ci_low","ci_high")]))
keys <- function(name,t) {
  switch(name, flow=t$stage, panel=t$genus, transitions=t$pair,
    primary=,offset=,window=,antibiotics=paste(t$direction,t$genus,sep="/"),
    folds=,expanded_folds=t$fold, splits=t$seed, tuning=paste(t$fold,t$model,t$lambda,sep="/"),
    benchmark=,earlier_check=,expanded=t$model,
    diagnostics=,butyrate=,turnover="all", stop("Unexpected output"))
}
ref <- read.csv("course/reference/expected.csv", colClasses=c(rep("character",3),"numeric"))
stopifnot(nrow(ref)==1644, !anyDuplicated(ref[1:3]), setequal(names(tables),ref$table))
observed <- rep(NA_real_,nrow(ref))
for (name in names(tables)) {
  tab <- tables[[name]]
  labels <- as.character(keys(name,tab))
  take <- which(ref$table==name)
  stopifnot(!anyDuplicated(labels), length(labels)==nrow(tab),
            setequal(labels,ref$key[take]),all(ref$column[take] %in% names(tab)))
  for (field in unique(ref$column[take])) {
    ii <- take[ref$column[take]==field]
    observed[ii] <- tab[[field]][match(ref$key[ii],labels)]
  }
}
error <- abs(observed-ref$expected)
tol <- ifelse(ref$expected==round(ref$expected),0,1e-10)
bad <- which(!is.finite(error) | error>tol)
if (length(bad)) {
  print(head(data.frame(ref[bad,],observed=observed[bad],error=error[bad]),10))
  stop("Aggregate checks failed. No results were written.")
}
stopifnot(!any(vapply(tables,function(d)
        any(grepl("(^|_)(id|date|person_id|participant_id)$",names(d))),logical(1))))
message("Rebuilding the exploratory history and recall comparisons")
workers <- suppressWarnings(as.integer(Sys.getenv("HMP2_WORKERS", "1")))
if (length(workers) != 1L || is.na(workers) || workers < 1L) {
  stop("HMP2_WORKERS must be a positive integer.")
}
history <- history_analysis(s, pred$splits, workers)
check_history(history)
state <- butyrate_states(m)$public
check_states(state,tables$butyrate)
dir.create(out, recursive = TRUE, showWarnings = FALSE)
if (!dir.exists(out)) stop("Could not create new output directory.")
tables <- c(tables,extra,descriptive(s,paths[1]),history,list(butyrate_states=state))
stopifnot(!anyDuplicated(names(tables)))
for (name in names(tables)) write.csv(tables[[name]],file.path(out,paste0(name,".csv")),
                                     row.names=FALSE, na="")
course_plots(tables,out)
plot_description(tables$genus_qc,out)
history_plot(history$prediction_splits,file.path(out,"additional_prediction.png"))
report <- c(paste(length(error),"aggregate checks passed."),
            paste(n_extra,"extra numerical checks passed in five protocol tables."),
            paste("Largest absolute difference in original check set", format(max(error),scientific=TRUE)),
            paste("All three source hashes and fold hash verified.",fold_sha),
            R.version.string,paste("digest",packageVersion("digest")),
            paste("jsonlite",packageVersion("jsonlite")),
            paste("Collation",Sys.getlocale("LC_COLLATE")))
writeLines(report,file.path(out,"validation.txt"))
cat(paste(report,collapse="\n"),"\n")
print(tables$benchmark, digits=6, row.names=FALSE)
