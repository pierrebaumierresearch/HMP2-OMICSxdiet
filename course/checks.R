# Quick synthetic checks. This file reads no patient data and creates no files.
for (file in c("02_cohort", "03_metabolomics", "04_longitudinal", "05_butyrate"))
  source(file.path("R",paste0(file,".R")), local=FALSE)
source("course/R/associations.R")
source("course/R/prediction.R")
RNGkind("Mersenne-Twister","Inversion","Rejection")
test_days <- function(days,ok=rep(TRUE,length(days)),week=seq_along(days)) {
  adjacent_kit_rows(rep("synthetic",length(days)),as.Date("2024-01-01")+days,week,ok)
}
stopifnot(nrow(test_days(c(0,7,35)))==2, nrow(test_days(c(0,6,35)))==0,
          nrow(test_days(c(0,7,7,14)))==0,nrow(test_days(c(0,7,14),c(TRUE,FALSE,TRUE)))==0,
          nrow(test_days(c(0,7),week=c(1,1)))==0)
ok <- same_start_support(c("a","a","b","b"),c(FALSE,FALSE,FALSE,TRUE),
                         c(FALSE,TRUE,FALSE,FALSE),rep(TRUE,4))
stopifnot(identical(ok,c(TRUE,TRUE,FALSE,FALSE)))
mixed <- matrix(c(1,2,NA,NA,4,7),nrow=3)
stopifnot(isTRUE(all.equal(as.numeric(average_supported(mixed,matrix(c(2,1,1),1))),
                           c(4/3,5.5))))
set.seed(420)
# Compare the block solve against separate ridge fits with an explicit intercept.
H <- function(x) sqrt(x/rowSums(x))
d <- list(a=H(matrix(rexp(90),30,3)),b=H(matrix(rexp(90),30,3)),
          x=cbind(runif(30),rbinom(30,1,.5),1))
d$k <- rep(1:10,c(2,5,4,2,3,3,2,3,4,2))
d$weight <- 1/tabulate(d$k)[d$k]
d$y <- d$b-d$a
tr <- which(d$k<=7)
te <- which(d$k>7)
g <- .1
score <- loss_grid(d,tr,te,1:3,g)[,1]
w <- d$weight[tr]/sum(d$weight[tr])
raw <- sapply(1:3,function(j) {
  full <- cbind(d$a[,j],d$x[,1:2])
  train <- full[tr,]
  means <- colSums(w*train)
  st <- sqrt(colSums(w*sweep(train,2,means,"-")^2))
  design <- cbind(1,sweep(sweep(full,2,means,"-"),2,st,"/"))
  x <- design[tr,]
  coef <- solve(crossprod(x,w*x)+diag(c(0,g,g,g)),crossprod(x,w*d$y[tr,j]))
  drop(design[te,] %*% coef)+d$a[te,j]
})
positive <- pmax(raw,0)
expected <- .5*rowSums((positive/sqrt(rowSums(positive^2))-d$b[te,])^2)
stopifnot(max(abs(score-expected))<1e-12)
# Changing held-out responses in the training target cannot affect the fit.
d$y[te,] <- 1000
stopifnot(identical(score,loss_grid(d,tr,te,1:3,g)[,1]),
          inherits(try(loss_grid(d,c(tr,te[1]),te,1:3,g),silent=TRUE),"try-error"))
cat("Synthetic eligibility, cluster weighting, ridge and fold separation checks passed.\n")
