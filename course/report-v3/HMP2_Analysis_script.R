#!/usr/bin/env Rscript
# Whole-grain recall and the gut microbiome in HMP2
# MCXA0046 | AI in Health-Environment | Companion to HMP2_Report_v3.Rmd
#
# Start here ----
# Tested with R 4.5.0, digest 0.6.37, jsonlite 1.9.1, glmnet 4.1-8,
# ranger 0.17.0 and rpart 4.1.24. This file installs nothing.
# Supply the original files together in a folder or a ZIP. Keep both .gz files
# compressed. The section "Input files" below lists their names and sources.
#
# In R, replace the two example paths with your input and a new output folder.
#   source("HMP2_Analysis_script.R", encoding = "UTF-8")
#   results <- run_hmp2("data/raw", "HMP2_results")
#   View(results)
#
# In a Linux terminal with four workers
#   OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 Rscript --vanilla HMP2_Analysis_script.R data/raw HMP2_results 4
# Windows and RStudio run serially. Refitting the trees is the longest step.
#
# Read the four questions first. All supporting functions are in this file.
# Start with findings.csv, then follow the table and figure numbers in the paper.
# estimates/ contains the underlying group results. session.txt records versions.
#
# Y = whole grains reported yesterday. O = any other valid answer.
# Compare O to Y with O to O, and Y to O with Y to Y, within the same person.
# A switch describes a change in recall. It does not establish a dietary effect.
# CD = Crohn's disease, UC = ulcerative colitis, nonIBD = people without IBD.
#
# Adapted from pierrebaumierresearch/HMP2-OMICSxdiet at 64271fa. The package
# trees use different split rules. Their scores and tests are recomputed here.

run_hmp2 <- local({

  # Study workflow ----
  analyse <- function(paths, out, workers) {
    metadata <- read_meta(paths[1])
    profiles <- load_profiles(metadata, paths)
    pairs <- intervals(profiles)
    crohn <- cd_cohort(profiles, pairs)
    results <- describe_cohort(profiles, pairs, crohn)  # Table 1 and Figure 1

    # Q1. Do microbial changes differ when the whole-grain answer changes?
    # Compare each person with themselves. Keep the primary CD analysis
    # separate from the adjusted comparisons across diagnoses (Figure 2).
    message("Q1  Matching intervals and estimating within-person differences")
    results <- c(results, study_contrasts(crohn))
    fits <- list()
    for (level in 0:3) for (group in sets) {
      fits[[paste0(group, level)]] <- one_fit(profiles, pairs, group, level, 5000L)
    }
    results$all_shifts <- bind(lapply(fits, "[[", "tab"))
    results$all_support <- bind(lapply(fits, "[[", "count"))
    stopifnot(nrow(results$all_shifts) == 704L,
              max(abs(results$primary$estimate - fits$CD0$tab$estimate)) < 1e-9)
    adjusted <- fits[paste0(sets, 2)]  # L2 controls for technical and dietary changes.
    results$rank_refits <- bind(lapply(sets, function(group)
      rank_intervals(profiles, adjusted[[paste0(group, 2)]]$fit, group, 2000L)))

    # Q2. Can we predict the later profile or detect a change in recall?
    # Table 2 compares carrying the earlier profile forward with two ridge models.
    # Run the longer reverse test last so the tables and plots are available early.
    message("Q2  Predicting the later profile for participants held out of training")
    results <- c(results, predict_study(crohn, workers))

    # Q3. Do the groups share a response? Do similar people respond alike?
    # Pool estimates across diagnoses (Figure 3), check performance in new
    # participants and study similarity in diet and microbiome space (Table 3).
    message("Q3  Estimating shared responses and checking predictions in 40 splits")
    hierarchy <- model_inputs(adjusted[paste0(groups, 2)])
    results$hierarchical_shifts <- posterior_effects(hierarchy, spread_fit(hierarchy))
    results$hierarchical_holdout <- response_validation(profiles, adjusted, B = 40L)
    results$spatial_foods <- spatial_models(profiles, adjusted)

    # Q4. Could other foods, symptoms or treatment explain the patterns?
    # Figure 4 distinguishes a change in sample from a change in adjustment.
    # The stool metabolites have a separate visit schedule.
    message("Q4  Checking other foods, clinical adjustment and stool metabolites")
    results$complete_case_check <- clinical_bridge(profiles, fits)
    results$food_contrasts <- food_fits(profiles)
    results$other_foods_fixed <- adjust_individual(profiles, pairs)
    results$diet_turnover <- bind(lapply(sets, function(g) turnover_check(profiles, pairs, g)))
    results <- c(results, metabolomics(load_acids(metadata, paths)))
    stopifnot(nrow(results$acid_whole_grain) == 18L, sum(results$acid_visits$kept_rows) == 546L,
              nrow(results$rank_refits) == 88L, nrow(results$hierarchical_shifts) == 176L)
    write_tables(results, file.path(out, "estimates"))
    write_tables(report_tables(results), file.path(out, "tables"))
    course_plots(results, file.path(out, "figures"))
    model_plots(results, file.path(out, "figures"))
    fold_hash <- crohn$fold_hash
    rm(fits, adjusted, metadata, crohn, hierarchy)
    invisible(gc())

    # Q2, reverse direction. Is a person's switch easier to identify than
    # expected under simulated histories with the same transition counts?
    message("Q2  Testing 36 scores on 999 shared histories with ", workers, " worker(s)")
    tests <- test_paths(profiles, pairs, workers, B = 999L)
    message("Q2  Checking the UC ridge result on 9,999 additional histories")
    tests$uc_precision <- uc_precision(profiles, pairs, workers)
    stopifnot(nrow(tests$reverse_paths) == 36L, all(tests$reverse_paths$draws == 999L),
              all(tests$uc_precision$draws == 9999L))
    write_tables(tests, file.path(out, "estimates"))
    findings <- report_findings(c(results, tests))
    write.csv(findings, file.path(out, "findings.csv"), row.names = FALSE)
    list(findings = findings, fold_hash = fold_hash)
  }

  # Input files and questionnaire coding ----
  # HMP2, Lloyd-Price et al., Nature 2019, doi:10.1038/s41586-019-1237-9
  #   https://g-227ca.190ebd.75bc.data.globus.org/ibdmdb/metadata/hmp2_metadata_2018-08-20.csv
  #   https://g-227ca.190ebd.75bc.data.globus.org/ibdmdb/products/HMP2/MGX/2018-05-04/taxonomic_profiles_3.tsv.gz
  #   https://g-227ca.190ebd.75bc.data.globus.org/ibdmdb/products/HMP2/MBX/HMP2_metabolomics_w_metadata.biom.gz

  inputs <- data.frame(
    file = c("hmp2_metadata_2018-08-20.csv",
           "taxonomic_profiles_3.tsv.gz",
           "HMP2_metabolomics_w_metadata.biom.gz"),
    sha256 = c("656b7bd97660ddb875548805e30bede31f2d1208293f7170d2d5755e33862ec9",
             "d790ff15e46d61ca0cadc55d9f918de4e3415d7f97c992ac37610aaee02117ed",
             "ae0eebf266ba8ec552fe148d3700c8ac9a635d5f36cade979da3f0c1cc05e0d8"),
    stringsAsFactors = FALSE
  )

  # Verify inputs before fitting. Only these three files are ever read from the archive.
  input_paths <- function(raw, stage) {
    raw <- normalizePath(path.expand(raw), mustWork = TRUE)
    if (dir.exists(raw)) {
      paths <- file.path(raw, inputs$file)
      missing <- inputs$file[!file.exists(paths)]
      if (length(missing))
        stop("Missing input files in ", raw, "\n", paste(missing, collapse = "\n"), call. = FALSE)
    } else {
      info <- utils::unzip(raw, list = TRUE)
      z <- vapply(inputs$file, function(name) {
        rows <- which(basename(info$Name) == name & !startsWith(info$Name, "__MACOSX/"))
        if (length(rows) != 1L) stop("Expected exactly one copy of ", name, " in the ZIP.")
        rows
      }, integer(1))
      stopifnot(all(info$Length[z] == c(9074342, 539337, 145459585)))
      stopifnot(dir.create(stage, mode = "0700"))
      utils::unzip(raw, files = info$Name[z], exdir = stage, junkpaths = TRUE, overwrite = FALSE)
      paths <- file.path(stage, inputs$file)
    }
    hashes <- vapply(paths, function(path) digest::digest(file = path, algo = "sha256"), "")
    if (any(hashes != inputs$sha256))
      stop("Input version mismatch for ", paste(inputs$file[hashes != inputs$sha256], collapse = ", "))
    paths
  }

  # Exact metadata headers, including the truncated text in the source.
  # Each label names one column of the recency matrix, in questionnaire order.
  food_fields <- c(
    "sugared drinks" = "Soft drinks, tea or coffee with sugar (corn syrup, maple syrup, cane sugar, etc)",
    "diet drinks" = "Diet soft drinks, tea or coffee with sugar (Stevia, Equal, Splenda etc)",
    "fruit juice" = "Fruit juice (orange, apple, cranberry, prune etc.)",
    "water" = "Water",
    "alcohol" = "Alcohol (beer, brandy, spirits, hard liquor, wine, aperitif, etc.)",
    "yogurt" = "Yogurt or other foods containing active bacterial cultures (kefir, sauerkraut)",
    "dairy" = "Dairy (milk, cream, ice cream, cheese, cream cheese)",
    "probiotic" = "Probiotic",
    "fruits" = "Fruits (no juice) (Apples, raisins, bananas, oranges, strawberries, blueberries",
    "vegetables" = "Vegetables (salad, tomatoes, onions, greens, carrots, peppers, green beans, etc)",
    "beans" = "Beans (tofu, soy, soy burgers, lentils, Mexican beans, lima beans etc)",
    "whole grain" = "Whole grains (wheat, oats, brown rice, rye, quinoa, wheat bread, wheat pasta)",
    "starch" = "Starch (white rice, bread, pizza, potatoes, yams, cereals, pancakes, etc.)",
    "eggs" = "Eggs",
    "processed meat" = "Processed meat (other red or white meat such as lunch meat, ham, salami, bologna",
    "red meat" = "Red meat (beef, hamburger, pork, lamb)",
    "white meat" = "White meat (chicken, turkey, etc.)",
    "shellfish" = "Shellfish (shrimp, lobster, scallops, etc.)",
    "fish" = "Fish (fish nuggets, breaded fish, fish cakes, salmon, tuna, etc.)",
    "sweets" = "Sweets (pies, jam, chocolate, cake, cookies, etc.)",
    "tea or coffee" = "Tea or coffee no sugar and no sugar replacement"
  )
  items <- names(food_fields)
  wg <- match("whole grain", items)

  food_answers <- c(
    "No, I did not consume these products in the last 7 days",
    "Within the past 4 to 7 days", "Within the past 2 to 3 days",
    "Yesterday, 1 to 2 times", "Yesterday, 3 or more times"
  )

  read_genus <- function(path, ids) {
    source <- read.delim(path, check.names = FALSE, quote = "", comment.char = "")
    stopifnot(!anyDuplicated(colnames(source)))
    genus <- grepl("(^|\\|)g__[^|]+$", source[[1L]])
    names <- source[[1L]][genus]
    columns <- match(paste0(ids, "_profile"), colnames(source))
    stopifnot(length(names) == 187L, !anyDuplicated(names), !anyNA(columns))
    matrix <- t(as.matrix(source[genus, columns, drop = FALSE]))
    storage.mode(matrix) <- "double"
    dimnames(matrix) <- list(ids, names)
    stopifnot(all(is.finite(matrix)), all(matrix >= 0))
    matrix
  }

  # Link the profiles and form consecutive visit pairs ----

  # d contains ordered assays. Each row of v is one eligible interval with
  # endpoints a and b. st is its starting state and sw indicates a switch.
  # The fields L0 to L3 require within-person support after each restriction.

  groups <- c("CD", "UC", "nonIBD")
  sets <- c(groups, "All")
  seeds <- setNames(c(20261129, 20261130, 20261131, 20261133), sets)
  acid_id <- c(butyrate = "HILn_QI36", propionate = "HILn_QI28433", "valerate/isovalerate" = "HILn_QI22769",
               caproate = "HILn_QI37", lactate = "HILn_QI77", succinate = "HILn_QI114")
  bind <- function(x) {
    v <- do.call(rbind, unname(x))
    rownames(v) <- NULL
    v
  }

  n_id <- function(x) length(unique(x))
  twins <- function(x) duplicated(x) | duplicated(x, fromLast = TRUE)
  center <- function(x) sweep(x, 2, colMeans(x))
  num <- function(x) suppressWarnings(as.numeric(x))
  med_screen <- "1) In the past 2 weeks, have you received any of the following medications"

  read_meta <- function(path) {
    m <- read.csv(path, check.names = FALSE, colClasses = "character", na.strings = NULL,
                  fileEncoding = "UTF-8-BOM", comment.char = "")
    required <- c("Participant ID", "External ID", "diagnosis", "data_type", "week_num",
                  "date_of_receipt", "Antibiotics", med_screen, food_fields)
    if (!all(required %in% names(m)) || anyDuplicated(names(m)[names(m) %in% required]))
      stop("Missing or duplicate study metadata field")
    m$id <- m[["Participant ID"]]
    m$assay <- m[["External ID"]]
    first <- function(k) {
      keep <- nzchar(trimws(m[[k]]))
      m[[k]][keep][match(m$id, m$id[keep])]
    }
    m$age <- num(first("consent_age"))
    m$young <- m$age < 18
    m$female <- first("sex") == "Female"
    m
  }

  diet <- function(m) {
    stopifnot(length(items) == 21L, !anyDuplicated(items), !anyNA(wg), !anyDuplicated(food_fields))
    vapply(food_fields, function(f) {
      stopifnot(all(m[[f]] %in% c("", food_answers)))
      match(m[[f]], food_answers)
    }, integer(nrow(m)))
  }

  visits <- function(meta, type) {
    m <- meta[meta$data_type == type & meta$diagnosis %in% groups,]
    m$day <- as.Date(m$date_of_receipt)
    m <- m[order(match(m$diagnosis, groups), m$id, m$day, m$assay),]
    m$week <- num(m$week_num)
    m$group <- m$diagnosis
    binary <- function(q, k = q) {
      M <- as.matrix(m[, k, drop = FALSE])
      ok <- m[[q]] %in% c("Yes", "No") & rowSums(M == "Yes" | M == "No") == ncol(M)
      ifelse(ok, as.numeric(rowSums(M == "Yes") > 0), NA_real_)
    }
    m$abx <- binary(med_screen, "Antibiotics")
    m$imm <- binary(med_screen, c("Immunosuppressants (e.g. oral corticosteroids)", "Chemotherapy"))
    m$proc <- binary("2) In the past 2 weeks, have you undergone a colonoscopy or other procedure")
    m$hosp <- binary("5) In the past 2 weeks, have you been hospitalized?")
    m$diarr <- binary("4) In the past 2 weeks, have you had diarrhea?")
    score <- function(name, completed) {
      x <- num(m[[name]])
      ifelse(m[[completed]] == "Yes" & is.finite(x) & x >= 0 & x == floor(x), x, NA_real_)
    }
    m$active <- ifelse(m$group == "CD", score("hbi", "Was HBI completed?"),
                     ifelse(m$group == "UC", score("sccai", "Was SCCAI completed?"), NA_real_))
    m
  }

  clr <- function(P, offset = 1e-6) {
    z <- log2(P + offset)
    z - rowMeans(z)
  }

  events <- c("abx", "imm", "proc", "hosp", "diarr")
  within_mat <- function(x, id) {
    k <- match(id, unique(id))
    x - (rowsum(x, k, reorder = FALSE) / tabulate(k))[k, , drop = FALSE]
  }

  sym_inv <- function(A, eps = 1e-12) {
    e <- eigen(A, symmetric = TRUE)
    k <- which(e$values > max(e$values) * eps)
    v <- e$vectors[, k, drop = FALSE]
    tcrossprod(sweep(v, 2, sqrt(e$values[k]), "/"))
  }

  fit_batch <- function(d, train = d$ok) {
    u <- within_mat(d$U[train, , drop = FALSE], d$m$id[train])
    y <- within_mat(d$Y[train, , drop = FALSE], d$m$id[train])
    sym_inv(crossprod(u)) %*% crossprod(u, y)
  }

  load_profiles <- function(meta, paths) {
    m <- visits(meta, "metagenomics")
    stopifnot(!anyDuplicated(m$assay), !anyNA(m$day), !anyNA(m$week))
    X <- read_genus(paths[2], m$assay)
    key <- paste(m$id, m$day)
    m$usable <- !twins(key) & rowSums(X) > 0
    cd <- m$usable & m$group == "CD"
    short <- sub("^.*[|]g__", "", colnames(X))
    sel <- which(colMeans(X[cd,] > 0) >= .5)
    sel <- sel[order(short[sel])]
    panel <- short[sel]
    stopifnot(length(sel) == 22L, !anyDuplicated(panel))
    P <- X / rowSums(X)
    Y <- clr(P[, sel])
    colnames(Y) <- panel
    m$positive <- rowSums(X[, sel, drop = FALSE]) > 0
    m$batch <- trimws(m[["PDO Number"]])
    m$depth <- log2(num(m$reads_filtered))
    ok <- m$usable & m$positive & m$batch != ""
    bx <- m$batch
    bx[!ok] <- sort(unique(bx[ok]))[1]
    U <- cbind(model.matrix(~factor(bx))[, -1, drop = FALSE], m$depth)
    stopifnot(nrow(U) == nrow(m), all(is.finite(U[ok,])), sum(ok) == 1536L)
    # Fix adjacency before excluding unusable endpoints. A bad day must break a pair.
    k <- which(!duplicated(key))
    a <- head(k, -1)
    b <- tail(k, -1)
    gap <- as.numeric(m$day[b] - m$day[a])
    good <- m$id[a] == m$id[b] & m$usable[a] & m$usable[b] & m$week[b] > m$week[a] & gap >= 7 & gap <= 28
    d <- list(m = m, X = X, P = P, panel = panel, Y = Y, U = U, ok = ok, F = diet(m),
              a = a[good], b = b[good], gap = gap[good])
    d$clean <- d$Y - d$U %*% fit_batch(d)
    d
  }

  support_mask <- function(id, st, sw, keep) {
    key <- paste(id, st)
    keep & key %in% intersect(key[keep & sw], key[keep & !sw])
  }

  intervals <- function(d, j = wg) {
    m <- d$m
    ok <- !is.na(d$F[d$a, j]) & !is.na(d$F[d$b, j])
    a <- d$a[ok]
    b <- d$b[ok]
    A <- d$F[a,] >= 4
    B <- d$F[b,] >= 4
    delta <- B - A
    st <- A[, j]
    sw <- st != B[, j]
    other <- delta[, -j]
    v <- data.frame(id = m$id[a], group = m$group[a], a = a, b = b, st = st, sw = sw, weeks = d$gap[ok] / 7,
                    switches = rowSums(abs(other), na.rm = TRUE), net = rowSums(other, na.rm = TRUE),
                    complete = complete.cases(delta), K = rowSums(abs(delta)), panel = m$positive[a] & m$positive[b],
                    technical = d$ok[a] & d$ok[b], abx_free = m$abx[a] %in% 0 & m$abx[b] %in% 0)
    for (nm in events) v[[nm]] <- m[[nm]][b] - m[[nm]][a]
    for (g in groups[1:2]) v[[g]] <- ifelse(v$group == g, m$active[b] - m$active[a], 0)
    base <- v$panel
    tech <- base & v$technical
    foods <- tech & rowSums(is.na(other)) <= 2
    clinical <- foods & complete.cases(v[, c(events, "CD", "UC")])
    for (i in 0:3) v[[paste0("L", i)]] <- support_mask(v$id, st, sw, list(base, tech, foods, clinical)[[i + 1]])
    v
  }

  subset_set <- function(q, g) if (g == "All") q else q[q$group == g, , drop = FALSE]
  support <- function(q) {
    arm <- function(st) {
      z <- q[q$st == st,]
      c(n_id(z$id), sum(z$sw), sum(!z$sw))
    }
    x <- c(nrow(q), n_id(q$id), arm(FALSE), arm(TRUE))
    names(x) <- c("intervals", "participants", "starting_participants", "starting_switched", "starting_stable",
                  "stopping_participants", "stopping_switched", "stopping_stable")
    as.data.frame(as.list(x))
  }

  # Check the CD sample against the ordered visits before looking at outcomes.
  # An unanswered or ambiguous visit must break a pair, even when skipping it
  # would otherwise leave a gap of 7 to 28 days.
  cd_cohort <- function(d, pairs) {
    m <- d$m
    cd <- m$group == "CD"
    q <- pairs[cd[pairs$a], ]
    usable <- cd & !twins(data.frame(m$id, m$day)) & rowSums(d$X) > 0
    stopifnot(all(usable == (cd & m$usable)), sum(usable) == 722L,
              all(nzchar(m$id[cd])), all(nzchar(m$assay[cd])),
              all(format(m$day[cd], "%Y-%m-%d") == m$date_of_receipt[cd]))
    eligible <- usable & !is.na(d$F[, wg])
    earlier <- seq_len(nrow(m) - 1L)
    later <- earlier + 1L
    days <- as.integer(m$day[later] - m$day[earlier])
    keep <- eligible[earlier] & eligible[later] & m$id[earlier] == m$id[later] &
      days >= 7L & days <= 28L & m$week[later] > m$week[earlier]
    stopifnot(identical(earlier[keep], q$a), identical(later[keep], q$b))

    # Use all usable CD days for prevalence, including days with no food answer.
    detected <- colSums(d$X[usable, , drop = FALSE] > 0)
    panel <- names(detected)[2L * detected >= sum(usable)]
    panel <- panel[order(sub("^.*[|]g__", "", panel), method = "radix")]
    folds <- split_ids(m$id[cd], 20261121L)
    signature <- paste0(names(folds), "\t", folds, "\n", collapse = "")
    hash <- digest::digest(signature, algo = "sha256", serialize = FALSE)
    stopifnot(hash == "6f90a17784c1e79196d55d81998f272e689f48ac3d257c66df32c57cfa8e8a93")

    # Recheck support in each participant and starting state. Repeat matching
    # after changing the recall window or excluding antibiotic exposure.
    match_pairs <- function(start, end, keep) {
      strata <- interaction(q$id, start, drop = TRUE)
      both <- intersect(strata[keep & start != end], strata[keep & start == end])
      keep & strata %in% both
    }
    start <- d$F[q$a, wg]
    end <- d$F[q$b, wg]
    e <- data.frame(
      participant_id = q$id, earlier_id = m$assay[q$a], later_id = m$assay[q$b],
      gap_days = days[keep], outer_fold = unname(folds[q$id]),
      start_y = start >= 4L, end_y = end >= 4L,
      start_three_day = start >= 3L, end_three_day = end >= 3L,
      primary = match_pairs(start >= 4L, end >= 4L, q$panel),
      three_day = match_pairs(start >= 3L, end >= 3L, q$panel),
      antibiotic_negative = match_pairs(start >= 4L, end >= 4L, q$panel & q$abx_free)
    )
    stopifnot(all(e$primary == q$L0), all(e$start_y == q$st), all((e$start_y != e$end_y) == q$sw))
    list(intervals = e, panel = panel, p = d$P[cd, , drop = FALSE],
         all_people = m$id[cd], fold_hash = hash, detected = detected)
  }

  describe_cohort <- function(d, v, s) {
    e <- s$intervals
    panel <- data.frame(genus = sub("^.*[|]g__", "", s$panel),
                        detected_days = unname(s$detected[s$panel]))
    stopifnot(ncol(s$p) == 187L, nrow(panel) == 22L, identical(panel$genus, d$panel),
              nrow(e) == 497L, n_id(e$participant_id) == 52L, sum(e$primary) == 351L,
              sum(v$L2) == 766L, n_id(v$id[v$L2]) == 76L, all(v$weeks >= 1 & v$weeks <= 4))
    pair <- with(e, paste0(ifelse(start_y, "Y", "O"), ifelse(end_y, "Y", "O")))
    labels <- c("OO", "OY", "YO", "YY")
    transitions <- data.frame(pair = labels, eligible = as.integer(table(factor(pair, labels))),
                              matched = as.integer(table(factor(pair[e$primary], labels))))
    list(cohort_flow = cohort_flow(d, v), panel = panel, transitions = transitions)
  }

  # Q1. Primary CD contrasts and three sensitivity analyses ----
  # A positive estimate means a larger relative increase for a switch than
  # for a stable answer. A value of 1 represents a factor of two on the
  # panel-relative scale. We cannot infer absolute bacterial counts.

  # The unadjusted CD comparison uses a fixed pseudocount of 10^-6. Change
  # one assumption at a time for the offset, window and antibiotic checks.

  # All analyses retain people as the resampling unit. Each application restarts
  # the published bootstrap stream and orders contributors by participant ID.
  counts <- function(n, B, seed) {
    set.seed(seed)
    z <- matrix(sample.int(n, B * n, replace = TRUE), n, B)
    t(vapply(seq_len(B), function(i) tabulate(z[, i], nbins = n), integer(n)))
  }

  limits <- function(x) as.numeric(quantile(x, c(.025, .975), type = 7))
  q95 <- function(x) as.numeric(quantile(x, .95, type = 7))

  # Missing entries are unsupported directions, never zero responses.
  average_supported <- function(C, W) {
    ok <- is.finite(C)
    C[!ok] <- 0
    denom <- W %*% (ok * 1)
    stopifnot(all(denom > 0))
    (W %*% C) / denom
  }

  contrast <- function(x, scenario) {
    e <- x$intervals
    flag <- switch(scenario, primary = e$primary, offset = e$primary,
                   window = e$three_day, antibiotics = e$antibiotic_negative)
    q <- e[flag, ]
    start <- if (scenario == "window") q$start_three_day else q$start_y
    end <- if (scenario == "window") q$end_three_day else q$end_y
    eps <- if (scenario == "offset") 1e-4 else 1e-6
    panel <- x$p[, x$panel]
    genus <- sub("^.*[|]g__", "", colnames(panel))
    g <- ncol(panel)
    profiles <- clr(panel, eps)
    delta <- profiles[q$later_id, ] - profiles[q$earlier_id, ]
    stopifnot(all(is.finite(delta)))
    ids <- sort(unique(q$participant_id))
    C <- matrix(NA_real_, nrow = length(ids), ncol = 2 * g)
    for (i in seq_along(ids)) for (s in c(FALSE, TRUE)) {
      pick <- q$participant_id == ids[i] & start == s
      if (!any(pick)) next
      switched <- pick & start != end
      stable <- pick & start == end
      stopifnot(any(switched), any(stable))
      C[i, seq_len(g) + g * s] <- colMeans(delta[switched, , drop = FALSE]) -
                             colMeans(delta[stable, , drop = FALSE])
    }
    out <- data.frame(direction = rep(c("toward", "away"), each = g), genus = rep(genus, 2),
                      contributors = colSums(!is.na(C)), estimate = colMeans(C, na.rm = TRUE))
    out$ratio <- 2^out$estimate
    b <- average_supported(C, counts(nrow(C), 5000L, seeds["CD"]))
    out$boot_se <- apply(b, 2, sd)
    ci <- apply(b, 2, limits)
    out$ci_low <- ci[1,]
    out$ci_high <- ci[2,]
    if (scenario %in% c("primary", "offset")) {
      z <- sweep(sweep(b, 2, out$estimate, "-"), 2, out$boot_se, "/")
      critical <- q95(apply(abs(z), 1, max))
      out$band_low <- out$estimate - critical * out$boot_se
      out$band_high <- out$estimate + critical * out$boot_se
    }
    diagnostics <- NULL
    if (scenario == "primary") {
      set.seed(20261122)
      bb <- matrix(rexp(20000L * nrow(C)), nrow = 20000L, byrow = TRUE)
      out$abs_q95 <- apply(abs(average_supported(C, bb)), 2, q95)
      out$F <- 2^out$abs_q95
      ib <- match("Blautia", genus)
      both <- na.omit(C[, c(ib, ib + g)])
      diagnostics <- data.frame(
        primary_kits = length(union(q$earlier_id, q$later_id)),
        shared_kits = length(intersect(q$earlier_id, q$later_id)),
        median_gap = median(q$gap_days),
        contributors_both = nrow(both), matched_signs = sum(both[, 1] > 0 & both[, 2] < 0),
        reversed_signs = sum(both[, 1] < 0 & both[, 2] > 0), same_signs = sum(both[, 1] * both[, 2] > 0),
        critical = critical, pointwise = sum(out$ci_low > 0 | out$ci_high < 0),
        simultaneous = sum(out$band_low > 0 | out$band_high < 0),
        F_min = min(out$F), F_median = median(out$F), F_max = max(out$F))
    }
    list(table = out, diagnostics = diagnostics)
  }

  study_contrasts <- function(x) {
    main <- contrast(x, "primary")
    out <- list(primary = main$table, diagnostics = main$diagnostics)
    for (s in c("offset", "window", "antibiotics")) {
      out[[s]] <- contrast(x, s)$table
      out$diagnostics[[paste0(s, "_changes")]] <-
        sum(sign(out$primary$estimate) != sign(out[[s]]$estimate))
    }
    out
  }

  # Q1. Adjustment levels L0 to L3 and simultaneous intervals ----

  # L0 is unadjusted. L1 corrects batch, depth and elapsed time. L2 adds the number
  # and net direction of other dietary changes. L3 adds the eligible clinical terms.
  # The two directions have their own coefficients. Equal total weight is
  # given to each observed participant-direction, regardless of pair count.
  zfields <- function(q, L) {
    z <- c("weeks", "switches", "net")[seq_len(c(0L, 1L, 3L, 3L)[1 + L])]
    if (L == 3L) z <- c(z, events[colSums(q[, events] != 0) >= 10], intersect(c("CD", "UC"), q$group))
    z
  }

  wls <- function(X, Y, id) {
    w <- person_weights(id)
    x <- within_mat(as.matrix(X), id)
    y <- within_mat(as.matrix(Y), id)
    sym_inv(crossprod(x, w * x)) %*% crossprod(x, w * y)
  }

  pair_index <- function(q) {
    l <- split(seq_len(nrow(q)), paste(q$id, q$st))
    pairs <- lapply(l, function(i) {
      a <- i[q$sw[i]]
      b <- i[!q$sw[i]]
      stopifnot(length(a) > 0L, length(b) > 0L)
      cbind(a = rep(a, each = length(b)), b = rep(b, length(a)), arm = as.integer(q$st[i[1]]))
    })
    do.call(rbind, pairs)
  }

  fit_contrasts <- function(d, q, L = 2L, Z = NULL) {
    if (is.null(Z)) Z <- as.matrix(q[, zfields(q, L), drop = FALSE])
    X <- if (L > 0) d$clean else d$Y
    Delta <- X[q$b,] - X[q$a,]
    if (ncol(Z)) for (s in c(FALSE, TRUE)) {
      k <- q$st == s
      beta <- wls(cbind(as.numeric(q$sw[k]), Z[k, , drop = FALSE]), Delta[k,], q$id[k])
      Delta[k,] <- Delta[k,] - Z[k, , drop = FALSE] %*% beta[-1, , drop = FALSE]
    }
    ids <- unique(q$id)
    k <- match(q$id, ids)
    mat <- function(s) {
      keep <- q$st == s
      mean_group <- function(switch) {
        take <- keep & q$sw == switch
        r <- rowsum(Delta[take, , drop = FALSE], k[take])
        r[match(seq_along(ids), as.integer(rownames(r))), , drop = FALSE] / tabulate(k[take], length(ids))
      }
      mean_group(TRUE) - mean_group(FALSE)
    }
    C <- cbind(mat(FALSE), mat(TRUE))
    P <- pair_index(q)
    pair <- Delta[P[, 1],] - Delta[P[, 2],]
    eq <- (pair > 0) + .5 * (pair == 0)
    code <- k[P[, 1]] + length(ids) * P[, 3]
    ranks <- rowsum(eq, code) / as.numeric(table(code))
    away <- as.numeric(rownames(ranks)) > length(ids)
    R <- ranks
    R[away,] <- 1 - R[away,]
    G <- length(d$panel)
    summary <- data.frame(genus = d$panel, starting = colMeans(C[, seq_len(G)], na.rm = TRUE),
      stopping = colMeans(C[, G + seq_len(G)], na.rm = TRUE), auc_reversible = colMeans(R),
      auc_after_starting = colMeans(ranks[!away, , drop = FALSE]),
      auc_after_stopping = colMeans(ranks[away, , drop = FALSE]), row.names = NULL)
    list(C = C, ids = ids, q = q, summary = summary)
  }

  # Both the contrast and rank bootstraps refit the batch and depth correction.
  # Reuse the sampled counts for contributors. Resample other eligible people
  # separately so their profiles also contribute to the technical adjustment.
  batch_refits <- function(d, ids, weights, seed) {
    pool <- unique(d$m$id[d$ok])
    others <- which(!pool %in% ids)
    B <- nrow(weights)
    K <- ncol(d$U)
    G <- ncol(d$Y)
    w <- matrix(0, B, length(pool))
    w[, match(ids, pool)] <- weights
    w[, others] <- counts(length(others), B, seed)
    blocks <- split(which(d$ok), factor(d$m$id[d$ok], levels = pool))
    stats <- vapply(blocks, function(i) {
      u <- center(d$U[i, , drop = FALSE])
      y <- center(d$Y[i, , drop = FALSE])
      as.vector(crossprod(u, cbind(u, y)))
    }, numeric(K * (K + G)))
    draws <- w %*% t(stats)
    lapply(seq_len(B), function(b) {
      A <- matrix(draws[b, ], K)
      sym_inv(A[, seq_len(K)]) %*% A[, K + seq_len(G)]
    })
  }

  # Collapse cross-products once per participant. The correction, covariate
  # coefficients and mean contrasts are refitted for every bootstrap draw.
  resample_contrasts <- function(d, q, L, g, B = 5000L) {
    ids <- unique(q$id)
    id <- match(q$id, ids)
    n <- length(ids)
    G <- ncol(d$Y)
    K <- ncol(d$U)
    Z <- as.matrix(q[, zfields(q, L), drop = FALSE])
    h <- ncol(Z) + 1L
    W <- counts(n, B, seeds[g])
    if (L > 0) theta <- batch_refits(d, ids, W, seeds[g] + 1000L)
    X <- cbind(as.numeric(q$sw), Z)
    O <- cbind(d$Y[q$b,] - d$Y[q$a,], d$U[q$b,] - d$U[q$a,])
    part <- function(s) {
      ii <- split(which(q$st == s), factor(id[q$st == s], levels = seq_len(n)))
      ok <- lengths(ii) > 0
      z <- vapply(ii, function(i) {
        if (!length(i)) return(numeric((h + 1L) * (h + G + K)))
        a <- center(X[i, , drop = FALSE])
        y <- center(O[i, , drop = FALSE])
        w <- ifelse(q$sw[i], 1 / sum(q$sw[i]), -1 / sum(!q$sw[i]))
        as.vector(rbind(crossprod(w, cbind(a, y)), crossprod(a, cbind(a, y)) / length(i)))
      }, numeric((h + 1L) * (h + G + K)))
      a <- W %*% t(z)
      total <- rowSums(W[, ok, drop = FALSE])
      stopifnot(all(total > 0))
      j <- seq_len(h)
      k <- h + seq_len(G)
      t <- h + G + seq_len(K)
      t(vapply(seq_len(B), function(b) {
        A <- matrix(a[b,], h + 1L)
        Y <- A[, k]
        if (L > 0) Y <- Y - A[, t] %*% theta[[b]]
        mu <- Y[1,]
        if (h > 1L) {
          coef <- sym_inv(A[-1, j, drop = FALSE]) %*% Y[-1,]
          mu <- mu - A[1, j[-1], drop = FALSE] %*% coef[-1, , drop = FALSE]
        }
        as.numeric(mu / total[b])
      }, numeric(G)))
    }
    cbind(part(FALSE), part(TRUE))
  }

  bands <- function(est, boot) {
    se <- apply(boot, 2, sd)
    T <- abs(sweep(sweep(boot, 2, est), 2, se, "/"))
    crit <- unname(quantile(apply(T, 1, max), .95))
    data.frame(estimate = est, boot_se = se, ci_low = apply(boot, 2, quantile, .025),
      ci_high = apply(boot, 2, quantile, .975),
      band_low = est - crit * se, band_high = est + crit * se, row.names = NULL)
  }

  one_fit <- function(d, v, g, L, B = 5000L) {
    q <- subset_set(v[v[[paste0("L", L)]],], g)
    fit <- fit_contrasts(d, q, L)
    boot <- resample_contrasts(d, q, L, g, B)
    i <- seq_along(d$panel)
    st <- fit$summary
    b <- bands(c(st$starting, st$stopping), boot)
    tab <- data.frame(set = g, level = L, direction = rep(c("starting", "stopping"), each = length(i)),
                      genus = rep(d$panel, 2), contributors = colSums(is.finite(fit$C)), b, row.names = NULL)
    count <- data.frame(set = g, level = L, support(q))
    list(tab = tab, count = count, fit = fit, boot = boot)
  }

  # Q1. Within-person ordering and participant bootstrap ----

  # Refit the technical correction and both nuisance regressions on each
  # cluster bootstrap draw. Paired comparisons receive equal stratum weight.
  rank_intervals <- function(d, fit, g, B = 2000L) {
    q <- fit$q
    id <- match(q$id, fit$ids)
    n <- length(fit$ids)
    G <- ncol(d$Y)
    w <- counts(n, B, seeds[g] + 30000L)
    refits <- batch_refits(d, fit$ids, w, seeds[g] + 31000L)
    X <- cbind(q$sw, as.matrix(q[, zfields(q, 2)]))
    change <- d$Y[q$b,] - d$Y[q$a,]
    tech <- d$U[q$b,] - d$U[q$a,]
    arms <- lapply(c(FALSE, TRUE), function(s) {
      i <- which(q$st == s)
      h <- pair_index(q[i,])
      a <- h[, 1]
      b <- h[, 2]
      k <- id[i]
      list(k = k, x = within_mat(X[i,], k), d = within_mat(change[i,], k), t = within_mat(tech[i,], k),
           D = change[i[a],] - change[i[b],], T = tech[i[a],] - tech[i[b],],
           Z = X[i[a], -1] - X[i[b], -1], who = k[a], den = person_weights(k[a]), w = person_weights(k))
    })
    draws <- t(vapply(seq_len(B), function(b) {
      theta <- refits[[b]]
      total <- mass <- 0
      for (j in 1:2) {
        f <- arms[[j]]
        wi <- w[b, f$k] * f$w
        beta <- sym_inv(crossprod(f$x, wi * f$x)) %*% crossprod(f$x, wi * (f$d - f$t %*% theta))
        D <- f$D - f$T %*% theta - f$Z %*% beta[-1,]
        ww <- w[b, f$who] * f$den
        total <- total + colSums(ww * sign(D)) * (if (j == 1) .5 else -.5)
        mass <- mass + sum(ww)
      }
      .5 + total / mass
    }, numeric(G)))
    ci <- apply(draws, 2, quantile, c(.025, .975))
    a <- fit$summary$auc_reversible
    width <- unname(quantile(apply(abs(sweep(draws, 2, a)), 1, max), .95))
    data.frame(set = g, genus = d$panel, auc = a, low = ci[1, ], high = ci[2, ],
               sim_low = pmax(0, a - width), sim_high = pmin(1, a + width), refits = B, row.names = NULL)
  }

  # Q2. Predicting the later profile in CD ----

  # Estimate the later composition. Features that require the later visit are
  # included only in the updated model. Every split is made by participant.
  split_ids <- function(people, seed) {
    ids <- sort(unique(people))
    set.seed(seed)
    setNames(sample(rep(1:4, length.out = length(ids))), ids)
  }

  ridge_data <- function(study) {
    e <- study$intervals
    p <- study$p
    id <- e$participant_id
    who <- sort(unique(id))
    k <- match(id, who)
    a <- sqrt(p[e$earlier_id, , drop = FALSE])
    b <- sqrt(p[e$later_id, , drop = FALSE])
    x <- with(e, cbind(weeks = gap_days / 7, starting = start_y,
                       toward = !start_y & end_y, away = start_y & !end_y))
    stopifnot(all(is.finite(a)), all(is.finite(b)), all(is.finite(x)))
    list(a = a, b = b, y = b - a, x = x, who = who, k = k, weight = 1 / tabulate(k)[k],
         source = study$all_people, frozen = e$outer_fold)
  }

  # Fit each genus separately. An earlier profile enters one genus at a time.
  # After adding the predicted changes, restore a valid microbial composition.
  loss_grid <- function(d, tr, te, cols, grid) {
    stopifnot(!length(intersect(d$k[tr], d$k[te])))
    predictions <- lapply(seq_len(ncol(d$y)), function(j) {
      x <- cbind(earlier = d$a[, j], d$x[, cols, drop = FALSE])
      y <- d$y[tr, j]
      weights <- d$weight[tr]
      centre <- weighted.mean(y, weights)
      spread <- sqrt(weighted.mean((y - centre)^2, weights))
      if (spread == 0) return(matrix(centre, length(te), length(grid)))
      model <- glmnet::glmnet(x[tr, ], (y - centre) / spread, weights = weights,
                             alpha = 0, lambda = grid, thresh = 1e-22)
      centre + spread * predict(model, newx = x[te, ])
    })
    vapply(seq_along(grid), function(i) {
      change <- do.call(cbind, lapply(predictions, function(p) p[, i]))
      later <- pmax(d$a[te, ] + change, 0)
      empty <- rowSums(later) == 0
      later[empty, ] <- d$a[te[empty], , drop = FALSE]
      later <- later / sqrt(rowSums(later^2))
      stopifnot(max(abs(rowSums(later^2) - 1)) < 1e-10)
      0.5 * rowSums((later - d$b[te, ])^2)  # squared Hellinger distance
    }, numeric(length(te)))
  }

  nested <- function(d, seed, grid = c(1, .1, .01, .001), earlier_check = FALSE) {
    pf <- unname(split_ids(d$source, seed)[d$who])
    f <- pf[d$k]
    stopifnot(!anyNA(f), all(1:4 %in% unique(f)), all(diff(grid) < 0))
    if (seed == 20261121) stopifnot(all(d$frozen == f))
    losses <- cbind(carry = 0.5 * rowSums(d$y^2), baseline = NA_real_, update = NA_real_)
    penalties <- matrix(NA_real_, 4, 2)
    inner <- list()
    for (h in 1:4) {
      for (j in 1:2) {
        cols <- seq_len(if (earlier_check) j else 2 * j)
        inner_sum <- numeric(length(grid))
        for (v in setdiff(1:4, h)) {
          valid <- which(f == v)
          train <- which(f != h & f != v)
          val_loss <- loss_grid(d, train, valid, cols, grid)
          inner_sum <- inner_sum + colSums(d$weight[valid] * val_loss)
        }
        score <- inner_sum / sum(pf != h)
        # Descending grid makes which.min break exact ties in favour of shrinkage.
        best <- grid[which.min(score)]
        penalties[h, j] <- best
        inner[[length(inner) + 1L]] <- data.frame(fold = h, lambda = grid,
          model = colnames(losses)[j + 1L], inner_loss = score)
        losses[f == h, j + 1L] <- loss_grid(d, which(f != h), which(f == h), cols, best)
      }
    }
    person <- rowsum(losses * d$weight, d$k, reorder = TRUE)
    gain <- cbind(baseline = person[, 1] - person[, 2], update = person[, 2] - person[, 3])
    stopifnot(nrow(person) == length(pf), all(is.finite(person)))
    folds <- data.frame(fold = 1:4, people = tabulate(pf), intervals = tabulate(f),
                        gain = as.numeric(tapply(gain[, 2], pf, mean)),
                        lambda_baseline = penalties[, 1], lambda_update = penalties[, 2])
    list(loss = colMeans(person), fold = pf, gain = gain, folds = folds, tuning = do.call(rbind, inner))
  }

  # Paired cluster bootstrap, conditional on the original fits. Keep the four
  # fold sizes fixed. Divide the limits by the observed comparator for percentages.
  gain_table <- function(fit) {
    set.seed(20261129)
    reps <- matrix(0, 5000L, 2L)
    for (h in 1:4) {
      u <- which(fit$fold == h)
      n <- length(u)
      ii <- u[sample.int(n, n * 5000L, replace = TRUE)]
      for (j in 1:2) reps[, j] <- reps[, j] + colSums(matrix(fit$gain[ii, j], nrow = n))
    }
    limits <- apply(reps / length(fit$fold), 2, quantile, c(.025, .975), names = FALSE)
    mean_gain <- colMeans(fit$gain)
    denom <- fit$loss[1:2]
    data.frame(model = c("baseline", "update"), comparator = c("carry", "baseline"),
      loss = unname(fit$loss[2:3]), comparator_loss = unname(denom),
      gain = mean_gain, ci_low = limits[1,], ci_high = limits[2,],
      pct = 100 * mean_gain / denom, pct_low = 100 * limits[1,] / denom, pct_high = 100 * limits[2,] / denom,
      improved = colSums(fit$gain > 0), row.names = NULL)
  }

  predict_study <- function(study, workers) {
    d <- ridge_data(study)
    original <- nested(d, 20261121L)
    # Separate post hoc check. Stage 1 contains the earlier profile and time only.
    # Stage 2 adds the earlier answer. Neither model includes the later answer.
    early_fit <- nested(d, 20261121L, earlier_check = TRUE)
    early <- gain_table(early_fit)
    early$model <- c("profile_time", "baseline")
    early$comparator <- c("carry", "profile_time")
    stopifnot(abs(early$loss[2] - original$loss[2]) < 1e-12)
    by_split <- function(seed) {
      fit <- if (seed == 20261121) original else nested(d, seed)
      data.frame(seed = seed, carry = fit$loss[[1]], baseline = fit$loss[[2]], update = fit$loss[[3]],
        baseline_pct = 100 * mean(fit$gain[, 1]) / fit$loss[[1]],
        update_pct = 100 * mean(fit$gain[, 2]) / fit$loss[[2]])
    }
    partitions <- parallel::mclapply(20261121:20261145, by_split, mc.cores = min(25L, workers),
                                      mc.set.seed = FALSE, mc.allow.recursive = FALSE)
    stopifnot(all(vapply(partitions, is.data.frame, logical(1))))
    splits <- do.call(rbind, partitions)
    list(benchmark = gain_table(original), earlier_check = early, folds = original$folds, tuning = original$tuning,
         splits = splits)
  }

  # Q2. Can the microbial changes identify a switch in the food answer? ----
  # "After starting" means the earlier answer was O. "After stopping"
  # means the earlier answer was Y. "Both" includes both starting states.
  # Each person and starting answer count once when we average the AUC.

  # Classification conditions on the common 22-genus panel. Training data alone
  # determine technical correction, adjustment coefficients, scaling and trees.

  person_weights <- function(id) {
    k <- match(id, unique(id))
    1 / tabulate(k)[k]
  }

  both_states <- function(id, s) {
    !is.na(s) & id %in% intersect(id[s %in% TRUE], id[s %in% FALSE])
  }

  mean_shift <- function(Y, x, id) {
    stopifnot(all(both_states(id, x)))
    a <- rowsum(Y[x, , drop = FALSE], id[x]) / as.vector(table(id[x]))
    b <- rowsum(Y[!x, , drop = FALSE], id[!x]) / as.vector(table(id[!x]))
    a - b
  }

  train_changes <- function(d, q, L, tr) {
    ids <- unique(q$id[tr])
    z <- as.matrix(q[, zfields(q[tr,], L), drop = FALSE])
    X <- d$Y
    if (L > 0) {
      theta <- fit_batch(d, d$ok & d$m$id %in% ids)
      X <- X - d$U %*% theta
    }
    y <- X[q$b,] - X[q$a,]
    if (ncol(z)) for (s in c(FALSE, TRUE)) {
      v <- q$st == s
      j <- intersect(which(v), tr)
      beta <- wls(cbind(q$sw[j], z[j, , drop = FALSE]), y[j,], q$id[j])
      y[v,] <- y[v,] - z[v, , drop = FALSE] %*% beta[-1, , drop = FALSE]
    }
    y
  }

  folds_of <- function(d, id) {
    parts <- lapply(groups, function(g) split_ids(d$m$id[d$m$group == g], 20261121L))
    f <- do.call(c, parts)
    stopifnot(!anyDuplicated(names(f)), all(id %in% names(f)))
    unname(f[id])
  }

  # Use one count per person, then give that count to every interval from
  # that person. Sampling individual rows would break the follow-up history.
  tree_scores <- function(x, y, person, x_test, seed) {
    set.seed(seed)
    group <- match(person, sort(unique(person)))
    n <- max(group)
    mtry <- max(2L, ceiling(sqrt(ncol(x))))

    # Forest. Each tree sees a fresh bootstrap sample of training participants.
    bags <- replicate(48L, tabulate(sample.int(n, n, replace = TRUE), n)[group],
                      simplify = FALSE)
    forest <- ranger::ranger(
      x = x, y = y, num.trees = 48L, inbag = bags, mtry = mtry,
      splitrule = "extratrees", num.random.splits = 1L, min.bucket = 5L,
      max.depth = 5L, num.threads = 1L, oob.error = FALSE, seed = seed
    )
    forest_score <- predict(forest, data = x_test, num.threads = 1L, seed = seed)$predictions

    # Boosting. Fit a small tree to the errors still left after previous trees.
    # Select 80% of training participants and a set of predictors for each tree.
    # The test rows receive predictions only. Their answers never enter the fit.
    set.seed(seed)
    settings <- rpart::rpart.control(maxdepth = 2L, minbucket = 5L, minsplit = 10L,
                                     cp = 0, xval = 0, maxsurrogate = 0, maxcompete = 0)
    profiles <- rbind(x, x_test)
    score <- rep(mean(y), nrow(profiles))
    for (i in seq_len(48L)) {
      rows <- which(group %in% sample.int(n, ceiling(.8 * n)))
      features <- sample.int(ncol(x), 2L * mtry)
      train <- list(error = y[rows] - score[rows], predictors = x[rows, features])
      tree <- rpart::rpart(error ~ predictors, data = train, method = "anova", control = settings)
      score <- score + .08 * predict(tree, newdata = list(predictors = profiles[, features]))
    }
    cbind(forest = forest_score, boosting = tail(score, nrow(x_test)))
  }

  # A ridge score uses all genera with a penalty on large coefficients.
  # Standardise the binary outcome first to keep the penalty at 0.1 in the
  # weighted least-squares objective. Predict on the original outcome scale.
  ridge_score <- function(x, y, weights, x_test) {
    mean_y <- weighted.mean(y, weights)
    sd_y <- sqrt(weighted.mean((y - mean_y)^2, weights))
    stopifnot(sd_y > 0)
    model <- glmnet::glmnet(x, (y - mean_y) / sd_y, weights = weights,
                           alpha = 0, lambda = .1, thresh = 1e-22)
    mean_y + sd_y * drop(predict(model, newx = x_test))
  }

  within_auc <- function(y, p) {
    a <- sum(y)
    b <- length(y) - a
    stopifnot(a > 0, b > 0)
    (sum(rank(p, ties.method = "average")[y]) - a * (a + 1) / 2) / (a * b)
  }

  reverse_model <- function(d, q, g, item, L = 2L, trees = TRUE) {
    id <- q$id
    f <- folds_of(d, id)
    y <- as.numeric(q$sw)
    rules <- c("ridge", if (trees) c("forest", "boosting"))
    scores <- matrix(NA_real_, nrow(q), length(rules), dimnames = list(NULL, rules))
    for (h in 1:4) {
      tr <- which(f != h)
      X <- train_changes(d, q, L, tr)
      if (g == "All") X <- cbind(X, UC = q$group == "UC", nonIBD = q$group == "nonIBD")
      for (s in c(FALSE, TRUE)) {
        a <- which(f != h & q$st == s)
        b <- which(f == h & q$st == s)
        if (!length(b)) next
        stopifnot(!length(intersect(id[a], id[b])))
        train <- X[a, , drop = FALSE]
        test <- X[b, , drop = FALSE]
        scores[b, "ridge"] <- ridge_score(train, y[a], person_weights(id)[a], test)
        if (trees) scores[b, c("forest", "boosting")] <-
          tree_scores(train, y[a], id[a], test, 20261217L + h)
      }
    }
    stopifnot(all(is.finite(scores)))
    strata <- split(seq_along(id), paste(id, q$st))
    s <- vapply(strata, function(i) q$st[i[1]], logical(1))
    bind(lapply(colnames(scores), function(method) {
      score <- vapply(strata, function(i) within_auc(q$sw[i], scores[i, method]), numeric(1))
      bind(lapply(c("after starting", "after stopping", "both"), function(k) {
        take <- switch(k, "after starting" = !s, "after stopping" = s, "both" = rep(TRUE, length(s)))
        data.frame(item = item, set = g, level = L, learner = method, direction = k,
                   participant_directions = sum(take), auc = mean(score[take]))
      }))
    }))
  }

  # Q2. Conditional randomisation and multiplicity correction ----

  # Each draw sets its own seed. Keep columns in draw order regardless of
  # the number of workers so the serial and parallel summaries agree.
  simulate_auc <- function(B, draw, cores, size, label) {
    ids <- seq_len(B)
    scores <- vector("list", B)
    for (chunk in split(ids, ceiling(ids / size))) {
      scores[chunk] <- parallel::mclapply(chunk, draw, mc.cores = min(cores, length(chunk)),
                                          mc.set.seed = FALSE, mc.allow.recursive = FALSE)
      stopifnot(!any(vapply(scores[chunk], inherits, FALSE, "try-error")))
      message(label, " ", max(chunk), "/", B)
    }
    do.call(cbind, scores)
  }

  # A conditional reference for the 36 whole-grain L2 classifiers.
  # Unit = an entire uninterrupted chain of eligible visits BEFORE switch support.
  # Under a homogeneous first-order binary chain within each such run, paths
  # of the same start and transition counts are equiprobable. The conditional
  # null assumes no further association with profiles or time-varying inputs.
  # Food co-changes, timing or higher-order persistence can violate this null.
  path_blocks <- function(q) {
    stopifnot(nrow(q) > 0L, !anyNA(q[, c("id", "a", "b", "st", "sw")]),
              !anyDuplicated(q$a), !anyDuplicated(q$b), all(q$a < q$b))
    jump <- c(TRUE, tail(q$id, -1) != head(q$id, -1) | tail(q$a, -1) != head(q$b, -1))
    ids <- split(seq_len(nrow(q)), cumsum(jump))
    stopifnot(!anyDuplicated(unlist(lapply(ids, function(i) c(q$a[i[1]], q$b[i])))))
    lapply(ids, function(i) {
      y <- c(q$st[i[1]], xor(q$st[i], q$sw[i]))
      stopifnot(all(head(y, -1) == q$st[i]))
      r <- rle(y)
      # For each state, split its visits uniformly into positive run lengths.
      # This preserves both endpoints, the number of stays and each switch count.
      blocks <- lapply(c(FALSE, TRUE), function(s) {
        at <- which(r$values == s)
        n <- sum(r$lengths[at])
        k <- length(at)
        if (k < 2L || n == k) return(NULL)
        list(at = at, n = n, k = k, log_paths = lchoose(n - 1L, k - 1L))
      })
      free <- Filter(Negate(is.null), blocks)
      list(i = i, r = r, free = free, log_paths = sum(vapply(free, "[[", 0.0, "log_paths")))
    })
  }

  draw_path <- function(block) {
    r <- block$r
    for (b in block$free) {
      cuts <- sort.int(sample.int(b$n - 1L, b$k - 1L), method = "radix")
      r$lengths[b$at] <- diff(c(0L, cuts, b$n))
    }
    inverse.rle(r)
  }

  redraw <- function(q, blocks) {
    for (b in blocks) {
      y <- draw_path(b)
      q$st[b$i] <- head(y, -1)
      q$sw[b$i] <- head(y, -1) != tail(y, -1)
    }
    q
  }

  path_population <- function(d, v) {
    # L2 needs two usable panels and batches, with at least 18 other answers.
    D <- d$F[v$b, -wg, drop = FALSE] - d$F[v$a, -wg, drop = FALSE]
    keep <- v$panel & v$technical & rowSums(is.na(D)) <= 2
    stopifnot(identical(as.logical(support_mask(v$id, v$st, v$sw, keep)), as.logical(v$L2)))
    q <- v[keep, c("id", "group", "a", "b", "st", "sw", "weeks", "switches", "net")]
    # No target-dependent covariates (K, Y or masks) travel with these records.
    q <- q[q$id %in% v$id[v$L2],]
    stopifnot(all(d$m$day[q$a] < d$m$day[q$b]), all(d$m$id[q$a] == q$id),
              all(d$m$id[q$b] == q$id), all(d$m$week[q$b] > d$m$week[q$a]))
    q
  }

  with_support <- function(q) q[support_mask(q$id, q$st, q$sw, rep(TRUE, nrow(q))),]
  path_stat <- function(d, q) {
    z <- with_support(q)
    bind(lapply(sets, function(g) reverse_model(d, subset_set(z, g), g, "whole grain", 2L)))
  }

  path_information <- function(q, blocks) {
    bind(lapply(sets, function(g) {
      I <- vapply(blocks, function(b) g == "All" || q$group[b$i[1]] == g, FALSE)
      l <- vapply(blocks[I], "[[", 0.0, "log_paths")
      pid <- vapply(blocks[I], function(b) q$id[b$i[1]], "")
      data.frame(set = g, people = n_id(pid), variable_people = n_id(pid[l > 0]),
         chains = length(pid), variable_chains = sum(l > 0), log10_paths = sum(l) / log(10))
    }))
  }

  test_paths <- function(d, v, cores, B = 999L) {
    q <- path_population(d, v)
    all <- path_blocks(q)
    info <- path_information(q, all)
    free <- Filter(function(b) b$log_paths > 0, all)
    score <- path_stat(d, q)
    stopifnot(nrow(score) == 36L, all(info$variable_people > 0),
              identical(with_support(q)$a, v$a[v$L2]))
    # One family contains 4 populations x 3 learners x 3 directions.
    # A single randomised dataset feeds all groups and learners per replicate.
    # Generate label streams separately from the fixed learner seeds.
    one <- function(i) {
      set.seed(271828L + i)
      sim <- path_stat(d, redraw(q, free))
      stopifnot(identical(sim[1:6], score[1:6]), all(is.finite(sim$auc)))
      sim$auc
    }
    sims <- simulate_auc(B, one, cores, 80L, "Conditional paths:")
    score$draws <- B
    score$null_mean <- rowMeans(sims)
    score$null_sd <- apply(sims, 1, sd)
    score$at_least_observed <- rowSums(sims >= score$auc - 1e-12)
    score$p_path <- (1 + score$at_least_observed) / (B + 1)
    score$p_holm_36 <- p.adjust(score$p_path, "holm")
    score$mc_se <- sqrt(score$p_path * (1 - score$p_path) / B)
    stopifnot(all(score$null_sd > 0))
    list(reverse_paths = score, path_support = info)
  }

  # A post hoc Monte Carlo precision check after the common 999-draw run.
  # Fixed before this independent stream began. Include all three UC ridge
  # directions. Never combine these draws with the original 36 tails.
  uc_precision <- function(d, v, cores) {
    B <- 9999L
    q <- subset_set(path_population(d, v), "UC")
    free <- Filter(function(b) b$log_paths > 0, path_blocks(q))
    fit <- function(z, trees = FALSE) reverse_model(d, with_support(z), "UC", "whole grain", 2L, trees)
    observed <- fit(q)
    full <- subset(fit(q, TRUE), learner == "ridge")
    stopifnot(identical(observed, full), nrow(observed) == 3L)
    draw <- function(i) {
      set.seed(811000L + i)
      z <- redraw(q, free)
      x <- fit(z)
      if (i <= 5L) stopifnot(identical(x, subset(fit(z, TRUE), learner == "ridge")))
      stopifnot(identical(x[1:6], observed[1:6]), all(is.finite(x$auc)))
      x$auc
    }
    sims <- simulate_auc(B, draw, cores, 1000L, "UC ridge precision check")
    n <- rowSums(sims >= observed$auc - 1e-12)
    limits <- t(vapply(n, function(k) as.numeric(binom.test(k, B)$conf.int), numeric(2)))
    data.frame(observed, draws = B, at_least_observed = n, raw_mc = (1 + n) / (B + 1),
       mc_low_95 = limits[, 1], mc_high_95 = limits[, 2], row.names = NULL)
  }

  # Q3. Can the three diagnostic groups inform each other? ----
  # Each genus has two directions in each of three groups. The hierarchy
  # lets uncertain estimates move towards a common response. We retain the
  # covariance of the two directions and average over the prior scale grid.

  # For g in {CD, UC, nonIBD} and s = +1 toward Y or -1 away, use
  # alpha + a[g] + s * (beta + b[g]). Bootstrap covariances are scaled
  # by sqrt(n / (n - 3)) on each axis for the small diagnostic groups.

  # Three diagnoses x two directions per genus. Two independent shared terms
  # and two sets of diagnosis deviations have separate half-normal scales.
  model_inputs <- function(fits) {
    G <- nrow(fits[[1]]$fit$summary)
    y <- matrix(0, 6, G)
    S <- array(0, c(6, 6, G))
    for (g in seq_along(groups)) {
      f <- fits[[g]]
      idx <- 2 * g - c(1, 0)
      n <- f$tab$contributors[c(1, G + 1)]
      sc <- sqrt(n / (n - 3))
      for (j in seq_len(G)) {
        jj <- c(j, j + G)
        y[idx, j] <- f$tab$estimate[jj]
        S[idx, idx, j] <- cov(f$boot[, jj]) * tcrossprod(sc)
      }
    }
    list(y = y, S = S, genus = fits[[1]]$fit$summary$genus)
  }

  spread_loglik <- function(y, S, v) {
    # Rotate each 2x2 covariance into half-sum and half-difference axes.
    # Integrate the group deviations, then apply a two-column determinant
    # lemma for the common terms. The Jacobian is constant on the grid.
    m <- length(v)
    ta <- rep(v^2, m)
    tb <- rep(v^2, each = m)
    oa <- rep(v^2, m)
    ob <- rep(v^2, each = m)
    ll <- matrix(0, m * m, m * m)
    for (j in seq_len(ncol(y))) {
      a <- b <- c0 <- f <- h <- q <- ld <- numeric(m * m)
      for (g in seq_len(3)) {
        i <- 2 * g - 1L
        k <- i + 1L
        X <- (y[i, j] + y[k, j]) / 2
        Y <- (y[i, j] - y[k, j]) / 2
        A <- (S[i, i, j] + S[k, k, j] + 2 * S[i, k, j]) / 4 + oa
        B <- (S[i, i, j] + S[k, k, j] - 2 * S[i, k, j]) / 4 + ob
        C <- (S[i, i, j] - S[k, k, j]) / 4
        det <- A * B - C * C
        stopifnot(min(det) > 0)
        a <- a + B / det
        b <- b + A / det
        c0 <- c0 - C / det
        f <- f + (B * X - C * Y) / det
        h <- h + (A * Y - C * X) / det
        q <- q + (B * X^2 + A * Y^2 - 2 * C * X * Y) / det
        ld <- ld + log(det)
      }
      D <- 1 + outer(ta, a) + outer(tb, b) + outer(ta * tb, a * b - c0^2)
      reduction <- outer(ta, f^2) + outer(tb, h^2) + outer(ta * tb, b * f^2 + a * h^2 - 2 * c0 * f * h)
      ll <- ll - .5 * sweep(log(D) - reduction / D, 2, ld + q, "+")
    }
    array(ll, rep(m, 4))
  }

  normalise <- function(logw) {
    a <- exp(logw - max(logw))
    a / sum(a)
  }

  spread_fit <- function(inp, m = 32L, upper = 1.2) {
    v <- upper * seq(0, 1, length.out = m)^2
    edges <- c(0, (v[-1] + head(v, -1)) / 2, upper)
    ll <- spread_loglik(inp$y, inp$S, v)
    # Unit half-normal prior, with quadrature weights for the nonuniform grid.
    lp <- log(diff(edges)) - v^2 / 2
    for (i in 1:4) ll <- sweep(ll, i, lp, "+")
    list(p = normalise(ll), v = v)
  }

  posterior_effects <- function(inp, grid, B = 4000L) {
    # Conditional Gaussian simulation. A shared sampled grid cell is used
    # across genera on a given draw. No Markov chain is required.
    set.seed(20261241)
    cells <- arrayInd(sample.int(length(grid$p), B, replace = TRUE, prob = as.numeric(grid$p)), dim(grid$p))
    scale <- matrix(grid$v[cells], B, 4)[, c(1, 2, 3, 3, 3, 4, 4, 4)]
    group <- diag(3)[rep(1:3, each = 2),]
    s <- rep(c(1, -1), 3)
    Z <- cbind(1, s, group, group * s)
    M <- rbind(cbind(1, c(1, -1), matrix(0, 2, 6)), Z)
    out <- lapply(seq_along(inp$genus), function(j) {
      y <- inp$y[, j]
      S <- inp$S[, , j]
      simulated <- matrix(rnorm(8 * B), B) * scale
      eps <- matrix(rnorm(6 * B), B) %*% chol(S)
      residual <- matrix(y, B, 6, byrow = TRUE) - simulated %*% t(Z) - eps
      draws <- t(vapply(seq_len(B), function(b) {
        A <- t(Z) * scale[b,]^2
        simulated[b,] + as.numeric(A %*% solve(S + Z %*% A, residual[b,]))
      }, numeric(8)))
      D <- draws %*% t(M)
      q <- apply(D, 2, quantile, c(.025, .5, .975))
      data.frame(genus = inp$genus[j], group = rep(c("shared by the groups", groups), each = 2),
                 direction = rep(c("starting", "stopping"), 4), observed = c(NA, NA, y),
                 standard_error_used = c(NA, NA, sqrt(diag(S))), posterior_median = q[2,],
                 low = q[1,], high = q[3,], prob_positive = colMeans(D > 0), row.names = NULL)
    })
    bind(out)
  }

  # Q3. Validation across 40 participant splits ----

  plug_in <- function(C, genus) {
    G <- length(genus)
    S <- array(0, c(6, 6, G))
    y <- matrix(0, 6, G)
    for (g in 1:3) {
      M <- C[[g]]
      n <- colSums(is.finite(M))
      stopifnot(all(n > 3))
      mu <- colMeans(M, na.rm = TRUE)
      z <- sweep(M, 2, mu)
      z[!is.finite(z)] <- 0
      z <- sweep(z, 2, sqrt(n * (n - 3)), "/")
      h <- 2 * g - c(1L, 0L)
      for (j in seq_len(G)) {
        i <- j + c(0L, G)
        y[h, j] <- mu[i]
        S[h, h, j] <- crossprod(z[, i])
      }
    }
    list(y = y, S = S, genus = genus)
  }

  holdout_contrasts <- function(d, q, tr) {
    y <- train_changes(d, q, 2, which(q$id %in% tr))
    ids <- unique(q$id)
    C <- do.call(cbind, lapply(c(FALSE, TRUE), function(s) {
      ok <- q$st == s
      a <- mean_shift(y[ok, , drop = FALSE], q$sw[ok], q$id[ok])
      a[match(ids, rownames(a)), , drop = FALSE]
    }))
    list(train = C[ids %in% tr, , drop = FALSE], test = C[!ids %in% tr, , drop = FALSE])
  }

  response_validation <- function(d, mods, B = 40L) {
    # Internal stress test with new R splits and a plug-in covariance. A
    # smaller grid is used for validation. No holdout informs an adjustment.
    set.seed(20261247)
    fs <- lapply(groups, function(g) mods[[paste0(g, 2)]]$fit)
    results <- lapply(seq_len(B), function(b) {
      dd <- lapply(fs, function(f) {
        repeat {
          take <- sample.int(length(f$ids), round(.7 * length(f$ids)))
          if (all(colSums(is.finite(f$C[take,])) >= 5) && all(colSums(is.finite(f$C[-take,])) >= 2)) break
        }
        holdout_contrasts(d, f$q, f$ids[take])
      })
      inp <- plug_in(lapply(dd, "[[", "train"), d$panel)
      grid <- spread_fit(inp, m = 9L)
      # Integrate the conditional posterior means over 80 shared grid draws.
      B0 <- 80L
      draw <- arrayInd(sample.int(length(grid$p), B0, TRUE, as.numeric(grid$p)), dim(grid$p))
      scale <- matrix(grid$v[draw], B0, 4)
      H <- diag(3)[rep(1:3, each = 2),]
      s <- rep(c(1, -1), 3)
      Z <- cbind(1, s, H, s * H)
      pred <- inp$y * 0
      for (i in seq_len(B0)) {
        prior <- tcrossprod(sweep(Z, 2, scale[i, c(1, 2, 3, 3, 3, 4, 4, 4)], "*"))
        for (j in seq_along(d$panel)) {
          pred[, j] <- pred[, j] + prior %*% solve(prior + inp$S[, , j], inp$y[, j]) / B0
        }
      }
      error <- function(p) {
        losses <- unlist(lapply(1:3, function(g) {
          gg <- 2 * g - c(1, 0)
          diff <- sweep(dd[[g]]$test, 2, c(t(p[gg,])))
          rowMeans(diff^2, na.rm = TRUE)
        }))
        mean(losses)
      }
      null <- error(inp$y * 0)
      c(zero = null, training_means = error(inp$y), hierarchical = error(pred))
    })
    a <- do.call(rbind, results)
    skill <- 1 - a / a[, 1]
    data.frame(model = colnames(a), splits = B, mean_mse = colMeans(a), mean_skill = colMeans(skill),
               split_q025 = apply(skill, 2, quantile, .025), split_q975 = apply(skill, 2, quantile, .975),
               fraction_positive = colMeans(skill > 0), row.names = NULL)
  }

  # Q3. Does similarity in diet or in the microbiome predict similar shifts? ----
  # Distance here refers to profile similarity.
  # The same visits define similarity and response, so this is descriptive.

  # Distances are profile similarities. They have no geographic interpretation.
  positions <- function(d, fit) {
    q <- fit$q
    kits <- lapply(fit$ids, function(id) unique(c(q$a[q$id == id], q$b[q$id == id])))
    means <- function(x) t(vapply(kits, function(i) colMeans(x[i, , drop = FALSE], na.rm = TRUE), numeric(ncol(x))))
    info <- d$m[match(fit$ids, d$m$id),]
    F <- center(means(d$F))
    F <- sweep(F, 2, sqrt(colMeans(F^2)), "/")
    stopifnot(all(is.finite(F)))
    # Age and sex enter as indicators for recorded under-18 and recorded female.
    info$young <- info$young %in% TRUE
    info$female <- info$female %in% TRUE
    list(microbiome = means(d$clean), diet = F, group = info$group,
         age_sex = cbind(young = info$young, female = info$female))
  }

  adjust_response <- function(x, pos) {
    H <- diag(3)[match(pos$group, groups), , drop = FALSE]
    H <- H[, colSums(H) > 0, drop = FALSE]
    Z <- pos$age_sex
    out <- x
    for (j in seq_len(ncol(x))) {
      i <- is.finite(x[, j])
      design <- cbind(H[i, , drop = FALSE], Z[i, , drop = FALSE])
      fit <- lm.fit(design, x[i, j])
      out[i, j] <- fit$residuals
    }
    out
  }

  gp_loglik <- function(Y, dist, lens, rho) {
    n <- nrow(Y)
    t(vapply(lens, function(l) {
      e <- eigen(exp(-dist / l), symmetric = TRUE)
      d <- 1 + outer(pmax(0, e$values) - 1, rho)
      v <- colSums(e$vectors)
      u <- crossprod(e$vectors, Y)
      c0 <- colSums(v^2 / d)
      a <- crossprod(u^2, 1 / d)
      b <- crossprod(u * v, 1 / d)
      q <- a - sweep(b^2, 2, c0, "/")
      stopifnot(min(q) > 0)
      -.5 * (colSums(log(d)) + log(c0)) * ncol(Y) - .5 * (n - 1) * colSums(log(q))
    }, numeric(length(rho))))
  }

  # One length scale and one variance share per grid cell, shared across the
  # 22 genera and both directions. These are descriptive panel-level estimates.
  spatial_models <- function(d, mods) {
    pooled <- positions(d, mods$All2$fit)
    ratio <- median(dist(pooled$diet)) / median(dist(pooled$microbiome))
    rows <- list()
    for (space in c("microbiome", "diet")) for (g in c("CD", "All")) {
      f <- mods[[paste0(g, 2)]]$fit
      pos <- positions(d, f)
      y <- adjust_response(f$C, pos)
      distances <- as.matrix(dist(pos[[space]]))
      lengths <- 5 * 2^((0:12) / 3) * (if (space == "diet") ratio else 1)
      rho <- (0:99) / 100
      ll <- matrix(0, length(lengths), length(rho))
      G <- length(d$panel)
      for (arm in 0:1) {
        j <- seq_len(G) + arm * G
        keep <- is.finite(y[, j[1]])
        ll <- ll + gp_loglik(y[keep, j], distances[keep, keep], lengths, rho)
      }
      # Marginalise over the uniform length-scale grid.
      p <- colSums(normalise(ll))
      stopifnot(abs(sum(p) - 1) < 1e-10)
      r <- vapply(c(.025, .5, .975), function(a) rho[which(cumsum(p) >= a)[1]], numeric(1))
      rows[[length(rows) + 1L]] <- data.frame(
        space = space, set = g, participants = length(f$ids),
        rho_median = r[2], rho_low = r[1], rho_high = r[3])
    }
    bind(rows)
  }

  # Q4. Food screen, turnover and clinical sensitivity ----
  # Compare whole grains with each other eligible food under the same rules.
  # Treat high ranks as exploratory leads for independent follow-up.

  cohort_flow <- function(d, v) {
    f <- function(g) {
      m <- d$m
      k <- m$group == g | g == "All"
      good <- k & m$usable & !is.na(d$F[, wg])
      q <- subset_set(v, g)
      c(n_id(m$id[k]), sum(k), n_id(paste(m$id[k], m$day[k])), sum(k & m$usable), sum(good), n_id(m$id[good]),
        nrow(q), n_id(q$id), sum(q$panel), sum(q$complete), n_id(q$id[q$complete]), sum(q$L0), n_id(q$id[q$L0]))
    }
    stages <- c("source participants", "assays", "participant-days", "days with a positive full profile",
          "days also with a whole-grain answer", "participants with such a day", "eligible pairs",
          "participants with an eligible pair", "pairs with positive panel abundance", "pairs with all 21 items",
          "participants with all 21 items", "primary pairs", "primary participants")
    data.frame(stage = stages, CD = f("CD"), UC = f("UC"), nonIBD = f("nonIBD"), All = f("All"))
  }

  food_fits <- function(d) {
    results <- list()
    for (j in seq_along(items)) {
      v <- intervals(d, j)
      q <- v[v$L2,]
      # Both directions must reach 10 people in every group, or 15 for CD alone.
      smallest_arm <- vapply(groups, function(g) {
        z <- subset_set(q, g)
        min(n_id(z$id[z$st]), n_id(z$id[!z$st]))
      }, integer(1))
      include <- if (all(smallest_arm >= 10L)) sets else
        if (smallest_arm["CD"] >= 15L) "CD" else character()
      for (g in include) {
        f <- fit_contrasts(d, subset_set(q, g))
        results[[length(results) + 1L]] <- data.frame(set = g, item = items[j],
          pairs = nrow(f$q), participants = length(f$ids), can_start = sum(is.finite(f$C[, 1])),
          can_stop = sum(is.finite(f$C[, ncol(f$C)])), f$summary)
      }
    }
    stopifnot(length(results) == 30L)
    bind(results)
  }

  turnover_check <- function(d, v, g, B = 5000L) {
    q <- subset_set(v[v$complete,], g)
    X <- cbind(k3 = q$K / 3, weeks = q$weeks)
    X <- cbind(X, diff_batch = d$m$batch[q$a] != d$m$batch[q$b],
                                abs_depth = abs(d$m$depth[q$b] - d$m$depth[q$a]))
    y <- .5 * rowSums(abs(d$P[q$b,] - d$P[q$a,]))
    p <- ncol(X)
    id <- match(q$id, unique(q$id))
    n <- max(id)
    M <- within_mat(cbind(X, y), id)
    H <- vapply(split(seq_along(id), id), function(i) {
      as.numeric(crossprod(M[i, seq_len(p), drop = FALSE], M[i, , drop = FALSE]) / length(i))
    }, numeric(p * (p + 1)))
    W <- rbind(rep(1, n), counts(n, B, seeds[g]))
    A <- W %*% t(H)
    stats <- vapply(seq_len(nrow(A)), function(i) {
      a <- matrix(A[i,], p)
      solve(a[, seq_len(p)], a[, p + 1], tol = 1e-14)[1]
    }, numeric(1))
    sim <- stats[1 + seq_len(B)]
    data.frame(set = g, intervals = nrow(q), participants = n, slope_k3 = stats[1],
               ci_low = unname(quantile(sim, .025)), ci_high = unname(quantile(sim, .975)))
  }

  adjust_individual <- function(d, v) {
    Z <- (d$F[v$b,] >= 4) - (d$F[v$a,] >= 4)
    Z[is.na(Z)] <- 0
    z <- cbind(weeks = v$weeks, switches = v$switches, Z[, -wg])
    bind(lapply(sets, function(g) {
      k <- v$L2 & (g == "All" | v$group == g)
      data.frame(set = g, fit_contrasts(d, v[k,], Z = z[k,])$summary)
    }))
  }

  # Refit L2 on exactly the L3 participants and intervals. This separates
  # selection into the clinical subset from adjustment on that subset.
  clinical_bridge <- function(d, fits) {
    bind(lapply(sets, function(g) {
      clinical <- fits[[paste0(g, 3)]]$fit
      z <- clinical$q
      before <- fit_contrasts(d, z, 2L)$summary
      after <- clinical$summary
      data.frame(set = g, genus = d$panel, intervals = nrow(z), people = n_id(z$id),
                 towards_restricted = before$starting, away_restricted = before$stopping,
                 towards_clinical = after$starting, away_clinical = after$stopping)
    }))
  }

  # Q4. Sparse stool assay and within-person contrasts ----

  # Read the hash-pinned sparse BIOM 1.0 source in chunks. Parsing the full JSON
  # array at once would create millions of temporary R objects.
  read_metabolomics <- function(path, ids) {
    # Six rows in acid_id order. Check the identifiers after reading the BIOM metadata.
    feature_row <- c(41390L, 41448L, 41472L, 41391L, 41428L, 41460L)
    con <- gzfile(path, "rb")
    on.exit(close(con), add = TRUE)
    chunk_size <- 4L * 1024L^2L
    read_chunk <- function() rawToChar(readBin(con, "raw", n = chunk_size))
    first <- read_chunk()
    marker <- '"data": ['
    start <- regexpr(marker, first, fixed = TRUE)[1L]
    stopifnot(start > 0L)
    prefix <- paste0(substr(first, 1L, start - 1L), '"data": []')
    header <- jsonlite::fromJSON(paste0(prefix, "}"), simplifyVector = FALSE)
    stopifnot(identical(header$matrix_type, "sparse"),
              identical(unlist(header$shape), c(81867L, 546L)))
    values <- matrix(0, nrow = 546L, ncol = length(feature_row))
    buffer <- substr(first, start + nchar(marker), nchar(first))
    last_position <- 0
    entries <- 0
    repeat {
      end <- regexpr("]]", buffer, fixed = TRUE)[1L]
      if (end > 0L) {
        boundary <- end
      } else {
        separators <- gregexpr("],", buffer, fixed = TRUE)[[1L]]
        boundary <- tail(separators, 1L)
        if (boundary < 1L) stop("Truncated or malformed BIOM data")
      }
      tokens <- chartr("[],", "   ", substr(buffer, 1L, boundary))
      triplets <- scan(text = tokens, what = double(), quiet = TRUE)
      stopifnot(length(triplets) > 0L, length(triplets) %% 3L == 0L)
      i <- seq.int(1L, length(triplets), by = 3L)
      feature_index <- triplets[i]
      sample_index <- triplets[i + 1L]
      intensity <- triplets[i + 2L]
      stopifnot(all(feature_index == trunc(feature_index) & feature_index >= 0 & feature_index < 81867L),
                all(sample_index == trunc(sample_index) & sample_index >= 0 & sample_index < 546L),
                all(is.finite(intensity) & intensity >= 0))
      positions <- feature_index * 546L + sample_index + 1L
      stopifnot(positions[1L] > last_position, !is.unsorted(positions, strictly = TRUE))
      target <- match(feature_index + 1L, feature_row)
      keep <- !is.na(target)
      values[cbind(sample_index[keep] + 1L, target[keep])] <- intensity[keep]
      last_position <- tail(positions, 1L)
      entries <- entries + length(positions)
      if (end > 0L) break
      next_chunk <- read_chunk()
      if (!nzchar(next_chunk)) stop("Missing BIOM data terminator")
      buffer <- paste0(substr(buffer, boundary + 2L, nchar(buffer)), next_chunk)
    }

    suffix <- substr(buffer, end + 2L, nchar(buffer))
    repeat {
      part <- read_chunk()
      if (!nzchar(part)) break
      suffix <- paste0(suffix, part)
    }
    metadata <- jsonlite::fromJSON(paste0(prefix, suffix))
    stopifnot(nrow(metadata$columns) == 546L, nrow(metadata$rows) == 81867L,
              !anyDuplicated(metadata$columns$id), !anyDuplicated(metadata$rows$id))
    selected <- match(ids, metadata$columns$id)
    stopifnot(!anyNA(selected), entries == 27348904)
    matrix <- values[selected, , drop = FALSE]
    features <- metadata$rows[feature_row, , drop = FALSE]
    dimnames(matrix) <- list(ids, features$id)
    list(intensity = matrix, features = features)
  }

  load_acids <- function(meta, paths) {
    m <- visits(meta, "metabolomics")
    m <- m[m$assay != "" & m$site_sub_coll != "" & !twins(m$assay) & !twins(paste(m$id, m$site_sub_coll)),]
    raw <- read_metabolomics(paths[3], m$assay)
    stopifnot(raw$features$metadata$Method[1] == "HILIC-neg",
              raw$features$metadata$Metabolite[1] == "butyrate")
    stopifnot(all(colnames(raw$intensity) == unname(acid_id)), nrow(m) == 546L, all(raw$intensity > 0))
    logY <- log2(raw$intensity)
    colnames(logY) <- names(acid_id)
    list(m = m, Y = logY, F = diet(m))
  }

  metabolomics <- function(ac) {
    m <- ac$m
    F <- ac$F >= 4
    Y <- ac$Y
    visits_by_group <- bind(lapply(groups, function(g) {
      i <- which(m$group == g)
      days <- as.numeric(diff(m$day[i]))
      days <- days[head(m$id[i], -1) == tail(m$id[i], -1)]
      data.frame(group = g, kept_rows = length(i), participants = n_id(m$id[i]),
          positive_all_six_acids = sum(complete.cases(Y[i,])), whole_grain_answered = sum(!is.na(F[i, wg])),
          all_items_answered = sum(complete.cases(F[i,])),
          all_items_participants = n_id(m$id[i][complete.cases(F[i,])]),
          median_days_between_visits = median(days), consecutive_visits_7_to_28_days = sum(days >= 7 & days <= 28))
    }))
    # Metagenomes and metabolomics do not share the same sampling calendar.
    # Use visits in both recall states for the same person within each diagnosis.
    whole <- F[, wg]
    paired <- function(rows) rows[both_states(m$id[rows], whole[rows])]
    results <- bind(lapply(groups, function(g) {
      i <- paired(which(m$group == g))
      delta <- mean_shift(Y[i, ], whole[i], m$id[i])
      n <- nrow(delta)
      ci <- apply(counts(n, 5000L, seeds[g]) %*% delta / n, 2, quantile, c(.025, .975))
      data.frame(group = g, acid = colnames(Y), participants = n,
                 visits_y = sum(whole[i]), visits_o = sum(!whole[i]),
                 log2_ratio = colMeans(delta), ci_low = ci[1, ], ci_high = ci[2, ],
                 row.names = NULL)
    }))
    # The geometric ratio and both limits are back-transformed from log2 units.
    b <- subset(results, group == "CD" & acid == "butyrate")
    butyrate <- with(b, data.frame(participants, visits_y, visits_o,
        log2_difference = log2_ratio, fold_ratio = 2^log2_ratio, ci_low, ci_high,
        fold_ci_low = 2^ci_low, fold_ci_high = 2^ci_high))

    # In CD, compare the same antibiotic-negative visits before and after
    # adjustment. A binary covariate needs at least ten paired observations.
    i <- paired(which(m$group == "CD" & m$abx %in% 0))
    eligible <- function(x) {
      good <- is.finite(x)
      n <- table(m$id[i][good], factor(x[good], levels = 0:1))
      sum(pmin(n[, 1], n[, 2])) >= 10L
    }
    binary <- c("abx", "diarr")
    cov <- c(binary[vapply(m[i, binary], eligible, logical(1))], "active")
    i <- paired(i[complete.cases(m[i, cov, drop = FALSE])])
    z <- as.matrix(m[i, cov, drop = FALSE])
    fit <- wls(cbind(as.numeric(whole[i]), z), Y[i, ], m$id[i])
    adjusted <- Y[i, ] - z %*% fit[-1, , drop = FALSE]
    before <- mean_shift(Y[i, ], whole[i], m$id[i])
    after <- mean_shift(adjusted, whole[i], m$id[i])
    restriction <- data.frame(group = "CD", acid = "butyrate",
        covariates = paste(cov, collapse = " + "), complete_participants = nrow(after),
        complete_visits_y = sum(whole[i]), complete_visits_o = sum(!whole[i]),
        unadjusted_same_visits = mean(before[, "butyrate"]), adjusted = mean(after[, "butyrate"]))
    list(acid_visits = visits_by_group, acid_whole_grain = results,
         butyrate = butyrate, acid_antibiotic_free = restriction)
  }

  # Draw Figures 1 to 4 from the estimates ----

  # Report figures generated only from validated aggregate tables.
  course_plots <- function(t, out) {
    ink <- "#203953"
    teal <- "#06766B"
    pale <- "#B6CDDE"
    start_png <- function(name, h) {
      png(file.path(out, paste0(name, ".png")), width = 8, height = h, units = "in",
          res = 320, pointsize = 11,
          type = if (capabilities("cairo")) "cairo" else getOption("bitmapType"), bg = "white")
      par(family = "sans", col = ink, col.axis = ink, col.lab = ink, col.main = ink, las = 1,
          xaxs = "i", yaxs = "i", bty = "n", mgp = c(1.7, .45, 0), tcl = 0)
    }
    start_png("flow", 2.3)
    par(mar = c(.25, 10, 0, .4))
    d <- t$transitions
    y <- 4:1
    plot.new()
    plot.window(xlim = c(0, 310), ylim = c(.5, 5.23))
    legend(140, 5.17, xjust = .5, yjust = 1, fill = c(pale, teal), border = NA, bty = "n", horiz = TRUE, cex = .96,
           legend = c(sprintf("All eligible intervals (%d)", sum(d$eligible)),
                    sprintf("Matched intervals (%d)", sum(d$matched))))
    rect(0, y + .021, d$eligible, y + .36, col = pale, border = NA)
    rect(0, y - .36, d$matched, y - .021, col = teal, border = NA)
    text(d$eligible + 4, y + .19, d$eligible, adj = 0, font = 2, cex = .95)
    text(d$matched + 4, y - .19, d$matched, adj = 0, font = 2, cex = .95)
    axis(2, y, labels = c("Other to other", "Other to yesterday", "Yesterday to other",
                      "Yesterday to yesterday"), tick = FALSE, cex.axis = .97)
    dev.off()
  }

  # All coordinates are calculated from the verified aggregate tables.
  model_plots <- function(tbl, out) {
    ink <- "#19334C"
    mid <- "#47617A"
    teal <- "#096D68"
    pale <- "#B0C7D9"
    copper <- "#B0481B"
    fontcol <- "#122E49"
    open <- function(file, h) {
      png(file.path(out, file), width = 8, height = h, units = "in", res = 320, pointsize = 12,
          type = if (capabilities("cairo")) "cairo" else getOption("bitmapType"), bg = "white")
      par(mar = rep(0, 4), xaxs = "i", yaxs = "i", family = "sans", col = ink, fg = ink, lend = "round")
      plot.new()
      plot.window(xlim = c(0, 100), ylim = c(0, 100))
    }
    tx <- function(x, y, t, col = ink, cex = 1, font = 1, adj = 0)
      text(x, y, t, col = col, cex = cex, font = font, adj = c(adj, .5))
    vline <- function(x, y0, y1) segments(x, y0, x, y1, col = "#D4DFE6", lwd = .85)
    num <- function(x) sub("-", "−", sprintf("%+.2f", x), fixed = TRUE)
    int <- function(l, u, digits = 3) {
      f <- paste0("%.", digits, "f")
      char <- sprintf(paste0("[", f, ", ", f, "]"), l, u)
      gsub("-", "−", char, fixed = TRUE)
    }
    r <- tbl$rank_refits
    g <- rep(c("Blautia", "Collinsella"), each = 3)
    s <- rep(c("CD", "UC", "nonIBD"), 2)
    r <- r[match(paste(g, s), paste(r$genus, r$set)),]
    stopifnot(nrow(r) == 6L, !anyNA(r))
    open("rank.png", 3.06)
    x <- function(z) 25.2 + 43 * z
    y <- c(78, 66.5, 55, 40, 28.5, 17)
    rect(0, 0, 100, 100, col = "white", border = NA)
    rect(0, 87, 100, 100, col = "#E8F0F5", border = NA)
    tx(1, 93.3, "Genus", font = 2)
    tx(14.7, 93.3, "Group", font = 2, cex = .91)
    tx(46.7, 93.3, "Within-person ordering", font = 2, cex = .99, adj = .5)
    tx(73.5, 93.3, "AUC", font = 2, cex = .95, adj = .5)
    tx(89.3, 93.3, "95% joint band", font = 2, adj = .5, cex = .9)
    segments(0, 47.5, 100, 47.5, lwd = 1.2, col = "#D5DFE5")
    for (j in c(0, .25, .5, .75, 1)) {
      if (j == .5) segments(x(j), 10.5, x(j), 85, col = mid, lwd = 1.35, lty = 2) else vline(x(j), 10.5, 85)
      tx(x(j), 5, format(j, nsmall = if (j %% 1 == 0) 0 else 2), mid, cex = .83, adj = .5)
    }
    tx(1, y[c(1, 4)], c("Blautia", "Collinsella"), font = 4, cex = .95)
    key <- c(TRUE, FALSE, FALSE, FALSE, TRUE, FALSE)
    for (i in 1:6) {
      line <- if (key[i]) teal else mid
      tx(14.7, y[i], rep(c("CD", "UC", "Non-IBD"), 2)[i], font = if (key[i]) 2 else 1, cex = .88)
      segments(x(r$sim_low[i]), y[i], x(r$sim_high[i]), y[i], col = pale, lwd = 5.1, lend = "butt")
      segments(x(r$low[i]), y[i], x(r$high[i]), y[i], col = line, lwd = 2.7, lend = "butt")
      points(x(r$auc[i]), y[i], pch = 21, bg = line, col = "white", lwd = 1.1, cex = 1.18)
      tx(73.5, y[i], sprintf("%.3f", r$auc[i]), line, .97, 2, .5)
      tx(89.3, y[i], int(r$sim_low[i], r$sim_high[i]), ink, .88, 1, .5)
    }
    dev.off()
    a <- tbl$hierarchical_shifts
    id <- paste(a$genus, a$group, a$direction)
    a <- a[match(c("Blautia CD starting", "Blautia CD stopping", "Collinsella CD stopping",
                   "Collinsella UC stopping", "Collinsella nonIBD stopping"), id),]
    stopifnot(nrow(a) == 5L, !anyNA(a))
    open("pooling.png", 2.78)
    x <- function(z) 34 + 37 * (z + 1.4) / 3.7
    y <- c(77, 64, 47.5, 34.5, 21.5)
    rect(0, 86, 100, 100, col = "#E8F0F5", border = NA)
    tx(1, 93, "Genus", font = 2, cex = .92)
    tx(14.5, 93, "Group", font = 2, cex = .90)
    tx(24, 93, "Switch", font = 2, cex = .90)
    tx(52.5, 93, "Contrast in log₂ ratios", font = 2, cex = .99, adj = .5)
    tx(85.7, 93, "Median and 95% CrI", font = 2, cex = .93, adj = .5)
    segments(0, 55.8, 100, 55.8, lwd = 1.2, col = "#D5DFE5")
    for (j in -1:2) {
      if (j == 0) segments(x(j), 14.5, x(j), 84, col = mid, lwd = 1.4, lty = 2) else vline(x(j), 14.5, 84)
      tx(x(j), 7.3, c("−1", "0", "+1", "+2")[j + 2], mid, cex = .84, adj = .5)
    }
    tx(1, y[c(1, 3)], c("Blautia", "Collinsella"), font = 4, cex = .95)
    tx(14.5, y, c("CD", "CD", "CD", "UC", "Non-IBD"), cex = .88)
    tx(24.4, y, c("O to Y", rep("Y to O", 4)), cex = .86)
    segments(x(a$low), y, x(a$high), y, col = teal, lwd = 2.7, lend = "butt")
    points(x(a$observed), y, pch = 23, bg = "white", col = copper, lwd = 1.85, cex = 1.23)
    points(x(a$posterior_median), y, pch = 21, bg = teal, col = "white", lwd = 1, cex = 1.15)
    tx(78.4, y, num(a$posterior_median), col = teal, font = 2, cex = .88, adj = 1)
    tx(99.1, y, int(a$low, a$high, 2), cex = .88, adj = 1)
    dev.off()
    # Log2 mean shift away from yesterday, pooled across groups. The individual
    # interval and the 44-comparison simultaneous band concern the same estimate.
    co <- subset(tbl$all_shifts, set == "All" & genus == "Collinsella" & direction == "stopping")
    stopifnot(identical(as.integer(co$level), 0:3))
    open("clinical.png", 2.32)
    rect(0, 84, 100, 100, col = "#E8F0F5", border = NA)
    tx(1, 92, "Adjustment", font = 2, cex = .91)
    tx(28, 92, "n", font = 2, cex = .94, adj = .5)
    tx(51, 92, "Mean shift in log₂ ratios", font = 2, cex = .9, adj = .5)
    tx(74.4, 92, "Shift", font = 2, cex = .89, adj = .5)
    tx(90, 92, "95% joint band", font = 2, cex = .89, adj = .5)
    x <- function(z) 32 + 38 * (z + .55) / 4.2
    for (j in 0:3) {
      if (j == 0) segments(x(j), 15, x(j), 82, col = mid, lty = 2, lwd = 1.5) else vline(x(j), 15, 82)
      tx(x(j), 6.6, j, mid, adj = .5, cex = .82)
    }
    for (j in 1:4) {
      y <- 75 - (j - 1) * 16.4
      line <- if (j == 3) teal else mid
      tx(1, y, c("Unadjusted", "Batch, depth and time", "Add other foods", "Add clinical variables")[j],
         line, .9, if (j == 3) 2 else 1)
      tx(28, y, co$contributors[j], ink, .88, 1, .5)
      segments(x(co$band_low[j]), y, x(co$band_high[j]), y, lwd = 5, col = pale, lend = "butt")
      segments(x(co$ci_low[j]), y, x(co$ci_high[j]), y, lwd = 2.7, col = line, lend = "butt")
      points(x(co$estimate[j]), y, pch = 21, bg = line, col = "white", cex = 1.17, lwd = 1)
      tx(74.4, y, num(co$estimate[j]), line, .90, 2, .5)
      tx(90, y, int(co$band_low[j], co$band_high[j]), ink, .84, 1, .5)
    }
    dev.off()
  }

  # Build Tables 1 to 3 and the index of manuscript findings ----

  report_tables <- function(x) {
    # Table 1. Distinct participants at each stage of the analysis.
    a <- x$cohort_flow[c(1, 2, 7, 8, 12, 13), ]
    a$stage <- c("People with metagenomes", "Metagenomic assays", "Eligible intervals",
                 "People with intervals", "Matched intervals", "People with matches")
    names(a) <- c("Eligible observations", "CD", "UC", "Non-IBD", "Total")
    stopifnot(all(rowSums(a[, 2:4]) == a$Total))

    # Table 2 describes the three prediction rules in ridge_data() and nested().
    b <- data.frame(
      model = c("Carry-forward", "Baseline ridge", "Updated ridge"),
      inputs = c("Reuse the earlier profile for all 187 genera.",
                 "Earlier proportion of that genus on the square-root scale, elapsed weeks and earlier whole-grain category.",
                 "Baseline inputs plus indicators for switching towards yesterday or away from yesterday."))
    names(b) <- c("Model", "Information used to estimate the later profile")

    # Table 3. Display the posterior median with its central 95% credible interval.
    gp <- x$spatial_foods
    rho <- function(space) {
      z <- gp[gp$space == space, ]
      stopifnot(identical(z$set, c("CD", "All")))
      sprintf("%.2f [%.2f, %.2f]", z$rho_median, z$rho_low, z$rho_high)
    }
    g <- data.frame(Participants = sprintf("%s (%d)", c("CD", "All groups"), gp$participants[1:2]),
                    "Microbiome space" = rho("microbiome"), "Diet space" = rho("diet"),
                    check.names = FALSE)
    list(table_1_cohort = a, table_2_models = b, table_3_similarity = g)
  }

  # This index uses fitted values before display rounding. The full interval limits,
  # comparator estimates and denominators are in the corresponding estimates files.
  report_findings <- function(x) {
    s <- x$all_shifts
    b <- subset(s, set == "CD" & genus == "Blautia" & level == 2)
    co <- subset(s, set == "All" & genus == "Collinsella" & direction == "stopping")
    h <- x$hierarchical_shifts
    uc <- subset(h, group == "UC" & genus == "Collinsella" & direction == "stopping")
    shared <- subset(h, group == "shared by the groups" & genus == "Collinsella" & direction == "stopping")
    hb <- subset(h, group == "CD" & genus == "Blautia")
    scores <- x$hierarchical_holdout
    food_b <- subset(x$food_contrasts, set == "CD" & genus == "Blautia")
    food_c <- subset(x$food_contrasts, set == "All" & genus == "Collinsella")
    other <- x$other_foods_fixed
    paths <- subset(x$reverse_paths, set == "UC" & learner == "ridge" & direction == "both")
    metabolites <- x$acid_whole_grain
    rows <- function(section, ...) {
      m <- list(...)
      stopifnot(all(lengths(m) == 1L), all(is.finite(unlist(m))))
      data.frame(section = section, measure = names(m), value = unlist(m, use.names = FALSE))
    }
    bind(list(
      rows("CD primary",
        contrasts = nrow(x$primary), individual_excluding_zero = x$diagnostics$pointwise,
        simultaneous_excluding_zero = x$diagnostics$simultaneous,
        median_fold_magnitude = x$diagnostics$F_median,
        sign_changes_three_day = x$diagnostics$window_changes,
        blautia_both_directions = x$diagnostics$contributors_both,
        blautia_both_signs = x$diagnostics$matched_signs),
      rows("All adjustment levels",
        contrasts = nrow(s), simultaneous_excluding_zero = sum(s$band_low > 0 | s$band_high < 0)),
      rows("Adjusted contrasts and ranks at L2",
        blautia_cd_toward_log2 = b$estimate[b$direction == "starting"],
        blautia_cd_away_log2 = b$estimate[b$direction == "stopping"],
        blautia_cd_auc = subset(x$rank_refits, set == "CD" & genus == "Blautia")$auc,
        collinsella_uc_auc = subset(x$rank_refits, set == "UC" & genus == "Collinsella")$auc,
        collinsella_pooled_away_log2 = co$estimate[co$level == 2]),
      rows("CD prediction",
        baseline_gain_pct = x$benchmark$pct[1], profile_time_gain_pct = x$earlier_check$pct[1],
        update_gain_pct = x$benchmark$pct[2], partitions_improved = sum(x$splits$update_pct > 0)),
      rows("Switch classification",
        uc_ridge_auc = paths$auc, uc_p_raw = paths$p_path, uc_p_holm = paths$p_holm_36,
        family_rejections = sum(x$reverse_paths$p_holm_36 < .05),
        uc_people_with_alternative_histories = subset(x$path_support, set == "UC")$variable_people,
        uc_extra_p_raw = subset(x$uc_precision, direction == "both")$raw_mc),
      rows("Hierarchical estimates",
        blautia_cd_toward_log2 = hb$posterior_median[hb$direction == "starting"],
        blautia_cd_away_log2 = hb$posterior_median[hb$direction == "stopping"],
        collinsella_uc_away_log2 = uc$posterior_median,
        collinsella_uc_probability_positive = uc$prob_positive,
        collinsella_shared_away_log2 = shared$posterior_median,
        separate_gain_pct = 100 * scores$mean_skill[scores$model == "training_means"],
        pooled_gain_pct = 100 * scores$mean_skill[scores$model == "hierarchical"],
        improved_splits = with(subset(scores, model == "hierarchical"), fraction_positive * splits)),
      rows("Food comparisons and clinical adjustment",
        eligible_foods_blautia = nrow(food_b),
        whole_grain_rank_blautia = with(food_b, rank(-auc_reversible)[item == "whole grain"]),
        eligible_foods_collinsella = nrow(food_c),
        whole_grain_rank_collinsella = with(food_c, rank(-stopping)[item == "whole grain"]),
        blautia_cd_other_foods_auc = subset(other, set == "CD" & genus == "Blautia")$auc_reversible,
        collinsella_other_foods_log2 = subset(other, set == "All" & genus == "Collinsella")$stopping,
        collinsella_l2_on_l3_sample_log2 =
          subset(x$complete_case_check, set == "All" & genus == "Collinsella")$away_restricted,
        collinsella_l3_log2 = co$estimate[co$level == 3]),
      rows("Turnover and metabolites",
        nonibd_bray_curtis_per_three_switches = subset(x$diet_turnover, set == "nonIBD")$slope_k3,
        individual_excluding_zero = with(metabolites, sum(ci_low > 0 | ci_high < 0)),
        nonibd_lactate_log2 = subset(metabolites, group == "nonIBD" & acid == "lactate")$log2_ratio,
        nonibd_succinate_log2 = subset(metabolites, group == "nonIBD" & acid == "succinate")$log2_ratio,
        cd_butyrate_ratio = x$butyrate$fold_ratio,
        cd_butyrate_restricted_log2 = x$acid_antibiotic_free$unadjusted_same_visits,
        cd_butyrate_restricted_adjusted_log2 = x$acid_antibiotic_free$adjusted)
    ))
  }

  write_tables <- function(tables, directory) {
    stopifnot(!anyDuplicated(names(tables)))
    for (name in names(tables)) {
      data <- tables[[name]]
      stopifnot(is.data.frame(data), nrow(data) > 0,
                !any(names(data) %in% c("id", "participant_id", "participant", "assay", "date", "site")))
      write.csv(data, file.path(directory, paste0(name, ".csv")), row.names = FALSE, na = "")
    }
  }

  # Running the script and recording the session ----

  function(raw_dir = Sys.getenv("HMP2_RAW_DIR", "data/raw"),
           output_dir = "HMP2_results",
           workers = Sys.getenv("HMP2_WORKERS", "1")) {
    started <- Sys.time()
    need <- c("digest", "jsonlite", "ranger", "rpart", "glmnet")
    missing <- need[!vapply(need, requireNamespace, logical(1), quietly = TRUE)]
    if (length(missing)) stop("Please install the following R packages first: ", paste(missing, collapse = ", "))
    if (!"min.bucket" %in% names(formals(ranger::ranger)))
      stop("This script needs ranger with min.bucket support. Tested with ranger 0.17.0.")
    if (!capabilities("png")) stop("A build of R with PNG support is required.")
    if (!nzchar(output_dir) || file.exists(output_dir)) stop("Please choose a new output directory.")
    if (!nzchar(raw_dir) || !file.exists(raw_dir))
      stop("Supply the directory or ZIP containing the three HMP2 source files listed at the top.")
    if (!grepl("^[1-9][0-9]*$", workers) || as.numeric(workers) > 32)
      stop("Choose an integer worker count between 1 and 32.")
    workers <- as.integer(workers)
    if (.Platform$OS.type != "unix" || identical(Sys.getenv("RSTUDIO"), "1")) workers <- 1L

    old <- options(stringsAsFactors = FALSE, digits = 15, OutDec = ".")
    previous_locale <- Sys.getlocale("LC_COLLATE")
    previous_rng <- RNGkind()
    previous_seed <- get0(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
    stage <- tempfile("hmp2-inputs-")
    on.exit({
      if (dir.exists(stage)) unlink(stage, recursive = TRUE)
      options(old)
      Sys.setlocale("LC_COLLATE", previous_locale)
      do.call(RNGkind, as.list(previous_rng))
      if (!is.null(previous_seed)) {
        assign(".Random.seed", previous_seed, envir = .GlobalEnv)
      } else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
        rm(".Random.seed", envir = .GlobalEnv)
      }
    }, add = TRUE)
    if (!nzchar(suppressWarnings(Sys.setlocale("LC_COLLATE", "C.UTF-8"))))
      stopifnot(nzchar(Sys.setlocale("LC_COLLATE", "C")))
    RNGkind("Mersenne-Twister", "Inversion", "Rejection")

    message("Checking file versions and building the study cohort")
    paths <- input_paths(raw_dir, stage)
    stopifnot(dir.create(output_dir, recursive = TRUE))
    out <- normalizePath(output_dir)
    for (subdir in c("estimates", "tables", "figures"))
      stopifnot(dir.create(file.path(out, subdir)))
    message("Output directory: ", out)
    study <- analyse(paths, out, workers)
    writeLines(c(R.version.string, paste("Platform", R.version$platform),
                 paste("LC_COLLATE", Sys.getlocale("LC_COLLATE")), paste("Workers", workers),
                 paste("RNG", paste(RNGkind(), collapse = ", ")),
                 vapply(need, function(p) paste(p, as.character(packageVersion(p))), ""),
                 paste("SHA-256", inputs$file, inputs$sha256),
                 paste("SHA-256 CD folds", study$fold_hash),
                 sprintf("Elapsed minutes %.2f", as.numeric(difftime(Sys.time(), started, units = "mins")))),
               file.path(out, "session.txt"))
    # Read the central results without searching through the exported tables.
    primary <- subset(study$findings, section == "CD primary")
    value <- setNames(study$findings$value, study$findings$measure)
    message(sprintf("Q1  %d of %d primary CD contrasts exclude zero after joint adjustment.",
                    primary$value[primary$measure == "simultaneous_excluding_zero"],
                    primary$value[primary$measure == "contrasts"]))
    message(sprintf("Q2  Prediction error changed by %+.2f%% when we added the later answer.",
                    -value[["update_gain_pct"]]))
    message(sprintf("    UC ridge AUC %.3f, raw p %.4f, Holm p %.4f over 36 tests.",
                    value[["uc_ridge_auc"]], value[["uc_p_raw"]], value[["uc_p_holm"]]))
    message(sprintf("Q3  Partial pooling beat the zero-contrast prediction in %.0f of 40 splits.",
                    value[["improved_splits"]]))
    message(sprintf("Q4  The within-person CD butyrate ratio (yesterday vs other) was %.2f.",
                    value[["cd_butyrate_ratio"]]))
    message("ANALYSIS_OK  ", out)
    invisible(study$findings)
  }

})

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) > 3L || any(args %in% c("-h", "--help"))) {
    cat("Usage: Rscript --vanilla HMP2_Analysis_script.R RAW_FOLDER_OR_ZIP NEW_OUTPUT_DIR [WORKERS]\n",
        "Defaults: HMP2_RAW_DIR or data/raw, HMP2_results, HMP2_WORKERS or 1.\n",
        "Keep the compressed taxonomic profiles and stool BIOM files intact.\n", sep = "")
    if (length(args) > 3L) quit(status = 1L)
  } else {
    invisible(do.call(run_hmp2, as.list(args)))
  }

}
