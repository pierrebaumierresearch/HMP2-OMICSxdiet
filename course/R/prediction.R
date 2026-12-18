# Estimate the later composition. Features that require the later visit are
# included only in the updated model. Every split is made by participant.
restore_seed <- function(old_seed) {
  if (is.null(old_seed)) {
    if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
      rm(".Random.seed", envir = .GlobalEnv)
    }
  } else {
    assign(".Random.seed", old_seed, envir = .GlobalEnv)
  }
}

split_ids <- function(people, seed) {
  ids <- sort(unique(people))
  old_seed <- get0(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  on.exit(restore_seed(old_seed), add = TRUE)
  set.seed(seed)
  setNames(sample(rep(seq_len(4L), length.out = length(ids))), ids)
}

ridge_data <- function(study) {
  e <- study$intervals
  p <- study$p
  id <- e$participant_id
  who <- sort(unique(id))
  k <- match(id, who)
  a <- sqrt(p[e$earlier_id, , drop = FALSE])
  b <- sqrt(p[e$later_id, , drop = FALSE])
  x <- with(e, cbind(
    weeks = gap_days / 7,
    starting = start_y,
    toward = !start_y & end_y,
    away = start_y & !end_y
  ))
  stopifnot(
    is.matrix(a), is.matrix(b), is.matrix(x),
    identical(dim(a), dim(b)),
    nrow(a) == nrow(x),
    all(is.finite(a)), all(is.finite(b)), all(is.finite(x))
  )
  list(
    a = a, b = b, y = b - a, x = x,
    who = who, k = k, weight = 1 / tabulate(k)[k],
    source = study$all_people, frozen = e$outer_fold
  )
}

scale_terms <- function(m, tr, te, w) {
  mu <- as.numeric(crossprod(w, m[tr, , drop = FALSE]))
  varying <- vapply(
    seq_len(ncol(m)),
    function(j) any(m[tr, j] != m[tr[1L], j]),
    logical(1L)
  )
  centred <- sweep(m, 2L, mu, "-")
  if (any(!varying)) centred[, !varying] <- 0
  sd <- sqrt(colSums(w * centred[tr, , drop = FALSE]^2))
  sd[!varying] <- 1
  z <- sweep(centred, 2L, sd, "/")
  list(train = z[tr, , drop = FALSE], test = z[te, , drop = FALSE])
}

# Each equation has one genus-specific predictor and a few common predictors.
# Block elimination gives exactly the weighted ridge normal equations, without
# fitting 187 separate lm objects. The intercept (the weighted mean) is unpenalised.
loss_grid <- function(d, tr, te, cols, grid) {
  stopifnot(!length(intersect(d$k[tr], d$k[te])))
  n_te <- length(te)
  if (n_te == 0L) return(matrix(numeric(0L), nrow = 0L, ncol = length(grid)))

  w <- d$weight[tr] / sum(d$weight[tr])
  own <- scale_terms(d$a, tr, te, w)
  shared <- scale_terms(d$x[, cols, drop = FALSE], tr, te, w)
  y_tr <- d$y[tr, , drop = FALSE]
  mu <- as.numeric(crossprod(w, y_tr))
  y <- sweep(y_tr, 2L, mu, "-")

  zz <- crossprod(shared$train, w * shared$train)
  za <- crossprod(shared$train, w * own$train)
  zy <- crossprod(shared$train, w * y)
  aa <- colSums(w * own$train^2)
  ay <- colSums(w * own$train * y)

  a_te <- d$a[te, , drop = FALSE]
  b_te <- d$b[te, , drop = FALSE]

  out <- vapply(grid, function(lambda) {
    p_dim <- length(cols)
    pen <- if (p_dim == 1L) matrix(lambda, 1L, 1L) else diag(lambda, p_dim)
    sol <- solve(zz + pen, cbind(zy, za))
    sol_zy <- sol[, seq_len(ncol(zy)), drop = FALSE]
    sol_za <- sol[, ncol(zy) + seq_len(ncol(za)), drop = FALSE]

    denom <- aa + lambda - colSums(za * sol_za)
    b <- (ay - colSums(za * sol_zy)) / denom
    shared_b <- solve(zz + pen, zy - sweep(za, 2L, b, "*"))

    delta <- sweep(
      shared$test %*% shared_b + sweep(own$test, 2L, b, "*"),
      2L, mu, "+"
    )
    h <- pmax(a_te + delta, 0)
    size <- sqrt(rowSums(h^2))
    empty <- size == 0
    if (any(empty)) {
      h[empty, ] <- a_te[empty, , drop = FALSE]
      size[empty] <- 1
    }
    h <- sweep(h, 1L, size, "/")
    stopifnot(max(abs(rowSums(h^2) - 1)) < 1e-10)
    0.5 * rowSums((h - b_te)^2)
  }, numeric(n_te))

  matrix(out, nrow = n_te, ncol = length(grid))
}

nested <- function(d, seed, grid = c(1, 0.1, 0.01, 0.001), earlier_check = FALSE) {
  pf <- unname(split_ids(d$source, seed)[d$who])
  f <- pf[d$k]
  stopifnot(
    !anyNA(pf), !anyNA(f),
    all(seq_len(4L) %in% unique(pf)),
    all(diff(grid) < 0)
  )
  if (seed == 20261121L) stopifnot(all(d$frozen == f))

  losses <- cbind(
    carry = 0.5 * rowSums(d$y^2),
    baseline = NA_real_,
    update = NA_real_
  )
  penalties <- matrix(NA_real_, nrow = 4L, ncol = 2L)
  inner <- vector("list", 8L)
  idx_inner <- 0L

  for (h in seq_len(4L)) {
    for (j in seq_len(2L)) {
      cols <- seq_len(if (earlier_check) j else 2L * j)
      inner_sum <- numeric(length(grid))
      for (v in setdiff(seq_len(4L), h)) {
        valid <- which(f == v)
        train <- which(f != h & f != v)
        val_loss <- loss_grid(d, train, valid, cols, grid)
        inner_sum <- inner_sum + colSums(d$weight[valid] * val_loss)
      }
      score <- inner_sum / sum(pf != h)
      # Descending grid makes which.min break exact ties in favour of shrinkage.
      best <- grid[which.min(score)]
      penalties[h, j] <- best
      idx_inner <- idx_inner + 1L
      inner[[idx_inner]] <- data.frame(
        fold = h,
        lambda = grid,
        model = colnames(losses)[j + 1L],
        inner_loss = score
      )
      losses[f == h, j + 1L] <- loss_grid(d, which(f != h), which(f == h), cols, best)
    }
  }

  person <- rowsum(losses * d$weight, d$k, reorder = TRUE)
  gain <- cbind(
    baseline = person[, 1L] - person[, 2L],
    update = person[, 2L] - person[, 3L]
  )
  stopifnot(nrow(person) == length(pf), all(is.finite(person)))

  folds <- data.frame(
    fold = seq_len(4L),
    people = tabulate(pf, nbins = 4L),
    intervals = tabulate(f, nbins = 4L),
    gain = as.numeric(tapply(gain[, 2L], pf, mean)),
    lambda_baseline = penalties[, 1L],
    lambda_update = penalties[, 2L]
  )
  list(
    loss = colMeans(person),
    fold = pf,
    gain = gain,
    folds = folds,
    tuning = do.call(rbind, inner)
  )
}

# Paired cluster bootstrap, conditional on the original fits. Keep the four
# fold sizes fixed. Divide the limits by the observed comparator for percentages.
gain_table <- function(fit, n_boot = 5000L) {
  old_seed <- get0(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  on.exit(restore_seed(old_seed), add = TRUE)
  set.seed(20261129L)

  reps <- matrix(0, nrow = n_boot, ncol = 2L)
  for (h in seq_len(4L)) {
    u <- which(fit$fold == h)
    n <- length(u)
    if (n > 0L) {
      ii <- u[sample.int(n, n * n_boot, replace = TRUE)]
      for (j in seq_len(2L)) {
        reps[, j] <- reps[, j] + colSums(matrix(fit$gain[ii, j], nrow = n))
      }
    }
  }
  limits <- apply(reps / length(fit$fold), 2L, quantile, c(0.025, 0.975), names = FALSE)
  mean_gain <- colMeans(fit$gain)
  denom <- fit$loss[1:2]
  data.frame(
    model = c("baseline", "update"),
    comparator = c("carry", "baseline"),
    loss = unname(fit$loss[2:3]),
    comparator_loss = unname(denom),
    gain = mean_gain,
    ci_low = limits[1L, ],
    ci_high = limits[2L, ],
    pct = 100 * mean_gain / denom,
    pct_low = 100 * limits[1L, ] / denom,
    pct_high = 100 * limits[2L, ] / denom,
    improved = colSums(fit$gain > 0),
    row.names = NULL
  )
}

predict_study <- function(study, seeds = 20261121L:20261145L) {
  d <- ridge_data(study)
  original <- nested(d, 20261121L)
  wide <- nested(d, 20261121L, c(10, 3, 1, 0.1, 0.01, 0.001))
  # Separate post hoc check. Stage 1 contains the earlier profile and time only.
  # Stage 2 adds the earlier answer. Neither model includes the later answer.
  early_fit <- nested(d, 20261121L, earlier_check = TRUE)
  early <- gain_table(early_fit)
  early$model <- c("profile_time", "baseline")
  early$comparator <- c("carry", "profile_time")
  stopifnot(abs(early$loss[2L] - original$loss[2L]) < 1e-12)

  splits <- do.call(rbind, lapply(seeds, function(seed) {
    fit <- if (seed == 20261121L) original else nested(d, seed)
    data.frame(
      seed = seed,
      carry = fit$loss[[1L]],
      baseline = fit$loss[[2L]],
      update = fit$loss[[3L]],
      baseline_pct = 100 * mean(fit$gain[, 1L]) / fit$loss[[1L]],
      update_pct = 100 * mean(fit$gain[, 2L]) / fit$loss[[2L]]
    )
  }))

  list(
    benchmark = gain_table(original),
    earlier_check = early,
    folds = original$folds,
    tuning = original$tuning,
    expanded = gain_table(wide),
    expanded_folds = wide$folds,
    splits = splits
  )
}