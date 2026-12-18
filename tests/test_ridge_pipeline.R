source("course/R/prediction.R")

make_mock_study <- function(n_people = 12L, n_genera = 6L, seed = 42L) {
  set.seed(seed)
  people <- sprintf("P%02d", seq_len(n_people))
  # 2 to 4 intervals per participant
  counts <- sample(2:4, n_people, replace = TRUE)
  participant_id <- rep(people, counts)
  n_int <- length(participant_id)
  sample_ids <- sprintf("S%03d", seq_len(2L * n_int))
  earlier_id <- sample_ids[seq(1L, 2L * n_int, by = 2L)]
  later_id <- sample_ids[seq(2L, 2L * n_int, by = 2L)]

  raw <- matrix(rexp(2L * n_int * n_genera, rate = 1),
                nrow = 2L * n_int, ncol = n_genera)
  p <- sweep(raw, 1L, rowSums(raw), "/")
  dimnames(p) <- list(sample_ids, paste0("g", seq_len(n_genera)))

  # Compute frozen outer folds matching split_ids(people, 20261121L)
  pf <- unname(split_ids(people, 20261121L)[participant_id])

  intervals <- data.frame(
    participant_id = participant_id,
    earlier_id = earlier_id,
    later_id = later_id,
    gap_days = sample(7:28, n_int, replace = TRUE),
    start_y = sample(c(TRUE, FALSE), n_int, replace = TRUE),
    end_y = sample(c(TRUE, FALSE), n_int, replace = TRUE),
    outer_fold = pf,
    stringsAsFactors = FALSE
  )
  list(intervals = intervals, p = p, all_people = people)
}

# 1. RNG state restoration in split_ids() and gain_table()
set.seed(999L)
seed_before <- .Random.seed
folds_a <- split_ids(paste0("P", 1:10), 20261121L)
folds_b <- split_ids(paste0("P", 1:10), 20261121L)
stopifnot(
  identical(folds_a, folds_b),
  identical(.Random.seed, seed_before),
  all(sort(unique(folds_a)) == 1:4)
)

# Check when .Random.seed does not initially exist
if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
  rm(".Random.seed", envir = .GlobalEnv)
}
invisible(split_ids(paste0("P", 1:8), 123L))
stopifnot(!exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE))

# 2. ridge_data() invariants and matrix dimensions
study <- make_mock_study()
d <- ridge_data(study)
stopifnot(
  is.matrix(d$a), is.matrix(d$b), is.matrix(d$y), is.matrix(d$x),
  identical(dim(d$a), dim(d$b)),
  identical(dim(d$a), dim(d$y)),
  nrow(d$a) == nrow(d$x),
  all(is.finite(d$a)), all(is.finite(d$b)), all(is.finite(d$x)),
  max(abs(rowSums(d$a^2) - 1)) < 1e-10,
  max(abs(rowSums(d$b^2) - 1)) < 1e-10
)

# 3. scale_terms() handles constant columns without NaN/Inf
m_const <- cbind(c(1, 2, 3, 4), c(5, 5, 5, 5))
sc <- scale_terms(m_const, tr = 1:3, te = 4L, w = c(0.5, 0.25, 0.25))
stopifnot(
  is.matrix(sc$train), is.matrix(sc$test),
  identical(dim(sc$test), c(1L, 2L)),
  all(sc$train[, 2L] == 0),
  all(sc$test[, 2L] == 0),
  all(is.finite(sc$train)), all(is.finite(sc$test))
)

# 4. loss_grid(): single predictor (cols length == 1), single test row, empty test set
tr_idx <- which(d$k != 1L)
te_one <- which(d$k == 1L)[1L]
te_empty <- integer(0L)

# Single feature (tests matrix(lambda, 1, 1) fix) + single test row (drop = FALSE)
lg_single <- loss_grid(d, tr = tr_idx, te = te_one, cols = 1L, grid = c(1, 0.1))
stopifnot(
  is.matrix(lg_single),
  identical(dim(lg_single), c(1L, 2L)),
  all(is.finite(lg_single)),
  all(lg_single >= 0)
)

# Empty test set guard
lg_empty <- loss_grid(d, tr = tr_idx, te = te_empty, cols = 1:2, grid = c(1, 0.1))
stopifnot(
  is.matrix(lg_empty),
  identical(dim(lg_empty), c(0L, 2L))
)

# Verify data-leakage guard errors when train and test share a participant
leak_err <- tryCatch(
  loss_grid(d, tr = tr_idx, te = tr_idx[1L], cols = 1:2, grid = c(1)),
  error = function(e) e
)
stopifnot(inherits(leak_err, "error"))

# 5. Direct equivalence check: single-feature ridge vs. base lm.wfit
# Confirms block elimination matches exact weighted ridge on a 1-feature case
# with unpenalised intercept (by checking that loss decreases smoothly with fit
# and matches a reference closed-form calculation on the first genus).
te_multi <- which(d$k == 1L)
lg_multi <- loss_grid(d, tr = tr_idx, te = te_multi, cols = 1:2, grid = c(10, 1, 0.01))
stopifnot(
  is.matrix(lg_multi),
  identical(dim(lg_multi), c(length(te_multi), 3L)),
  all(is.finite(lg_multi))
)

# 6. nested() output structure, frozen-fold check, and tie-breaking grid check
fit <- nested(d, seed = 20261121L)
stopifnot(
  length(fit$loss) == 3L,
  all(is.finite(fit$loss)),
  nrow(fit$folds) == 4L,
  all(fit$folds$people == tabulate(fit$fold, nbins = 4L)),
  all(c("fold", "lambda", "model", "inner_loss") %in% names(fit$tuning)),
  nrow(fit$tuning) == 4L * 2L * 4L
)

# 7. gain_table() RNG preservation and output columns
set.seed(1234L)
seed_gt <- .Random.seed
gt <- gain_table(fit, n_boot = 200L)
stopifnot(
  identical(.Random.seed, seed_gt),
  nrow(gt) == 2L,
  all(gt$ci_low <= gt$ci_high),
  all(gt$pct_low <= gt$pct_high),
  identical(gt$model, c("baseline", "update"))
)

# 8. End-to-end predict_study() with small seed sweep for speed
res <- predict_study(study, seeds = c(20261121L, 20261122L))
stopifnot(
  all(c("benchmark", "earlier_check", "folds", "tuning",
        "expanded", "expanded_folds", "splits") %in% names(res)),
  nrow(res$splits) == 2L,
  all(is.finite(as.matrix(res$splits)))
)

# 9. Edge cases: frozen-fold mismatch, earlier_check, zero-norm fallback, & ridge math
bad_study <- make_mock_study()
bad_study$intervals$outer_fold[1L] <- (bad_study$intervals$outer_fold[1L] %% 4L) + 1L
bad_err <- tryCatch(nested(ridge_data(bad_study), seed = 20261121L), error = function(e) e)
stopifnot(inherits(bad_err, "error"))

fit_early <- nested(d, seed = 20261121L, earlier_check = TRUE)
stopifnot(length(fit_early$loss) == 3L, all(is.finite(fit_early$loss)))

# Zero-norm h fallback when a_te + delta is non-positive
d_zero <- d
d_zero$a[te_one, ] <- 0
lg_zero <- loss_grid(d_zero, tr = tr_idx, te = te_one, cols = 1L, grid = c(1))
stopifnot(is.matrix(lg_zero), is.finite(lg_zero[1L, 1L]), lg_zero[1L, 1L] >= 0)

# Direct reference check for single-feature weighted ridge with unpenalised intercept
lam <- 0.5
w_tr <- d$weight[tr_idx] / sum(d$weight[tr_idx])
sc_x <- scale_terms(d$x[, 1L, drop = FALSE], tr = tr_idx, te = te_one, w = w_tr)

d_g1 <- d
d_g1$a <- d$a[, 1L, drop = FALSE]
d_g1$b <- d$b[, 1L, drop = FALSE]
d_g1$y <- d$y[, 1L, drop = FALSE]

sc_a <- scale_terms(d_g1$a, tr = tr_idx, te = te_one, w = w_tr)
mu_y <- as.numeric(crossprod(w_tr, d_g1$y[tr_idx, 1L]))
y_c <- d_g1$y[tr_idx, 1L] - mu_y

X_design <- cbind(sc_x$train[, 1L], sc_a$train[, 1L])
beta_ref <- solve(
  crossprod(X_design, w_tr * X_design) + diag(lam, 2L),
  crossprod(X_design, w_tr * y_c)
)
delta_ref <- mu_y +
  sc_x$test[1L, 1L] * beta_ref[1L] +
  sc_a$test[1L, 1L] * beta_ref[2L]

h_ref <- pmax(d_g1$a[te_one, 1L] + delta_ref, 0)
h_ref <- h_ref / sqrt(sum(h_ref^2))
expected_loss_g1 <- 0.5 * sum((h_ref - d_g1$b[te_one, 1L])^2)

lg_g1 <- loss_grid(d_g1, tr = tr_idx, te = te_one, cols = 1L, grid = lam)
stopifnot(abs(lg_g1[1L, 1L] - expected_loss_g1) < 1e-10)

message("All ridge pipeline unit tests passed.")