# Run from the repository root with Rscript --vanilla tests/test_descriptive_plots.R.
source("R/02_cohort.R")
source("R/04_longitudinal.R")
source("R/06_descriptive_plots.R")

test_descriptive_plots <- function() {
  dictionary <- read.csv("data/diet_items.csv", stringsAsFactors = FALSE)
  grain_col <- diet_source_field("whole_grains")
  med_screen <- "1) In the past 2 weeks, have you received any of the following medications"
  o_none <- food_answers[1L]
  o_2to3 <- food_answers[3L]
  y_1to2 <- food_answers[4L]
  y_3plus <- food_answers[5L]

  # Invalid diet item must fail fast
  stopifnot(inherits(try(diet_source_field("not_a_real_item"), silent = TRUE), "try-error"))

  # Synthetic dataset with:
  # - P1 (CD): 5 valid longitudinal kits (S1..S5) supporting all 4 transition arms
  # - P2 (CD): 5 valid longitudinal kits (S6..S10) supporting all 4 transition arms
  # - P3 (nonIBD): S11 (must be excluded from CD-only plots/denominators)
  # - P4 (CD): S12a & S12b on the SAME date_of_receipt (both dropped by single-day filter)
  # - P5 (CD): S13 all-zero profile (dropped by rowSums > 0)
  # - P6 (CD): S14 blank med_screen despite Antibiotics == "No" (kept in prevalence, dropped in Shannon)
  # - P7 (CD): S15 missing whole_grains answer "" (kept in prevalence, dropped in Shannon)
  visits <- data.frame(
    "Participant ID" = c("P1", "P1", "P1", "P1", "P1",
                         "P2", "P2", "P2", "P2", "P2",
                         "P3", "P4", "P4", "P5", "P6", "P7"),
    "External ID" = c("S1", "S2", "S3", "S4", "S5",
                      "S6", "S7", "S8", "S9", "S10",
                      "S11", "S12a", "S12b", "S13", "S14", "S15"),
    date_of_receipt = as.Date("2020-01-01") + c(0L, 14L, 28L, 42L, 56L,
                                                0L, 14L, 28L, 42L, 56L,
                                                0L, 7L, 7L, 0L, 0L, 0L),
    week_num = c(0, 2, 4, 6, 8,
                 0, 2, 4, 6, 8,
                 0, 1, 1, 0, 0, 0),
    diagnosis = c(rep("CD", 10L), "nonIBD", rep("CD", 5L)),
    data_type = rep("metagenomics", 16L),
    Antibiotics = c("No", "No", "Yes", "No", "No",
                    "No", "No", "No", "Yes", "No",
                    "No", "No", "No", "No", "No", "No"),
    check.names = FALSE,
    stringsAsFactors = FALSE
  )
  visits[[med_screen]] <- "No"
  visits[[med_screen]][visits[["External ID"]] == "S14"] <- ""

  for (sf in dictionary$source_field) visits[[sf]] <- o_none
  visits[[grain_col]] <- c(
    o_2to3, o_none, y_1to2, y_3plus, o_none,
    o_none, o_2to3, y_3plus, y_1to2, o_2to3,
    y_1to2, o_none, y_1to2, o_none, o_none, ""
  )

  # 187 genera; valid CD days for prevalence = S1..S10, S14, S15 (12 valid days total):
  #   Genus1: present in 12/12 valid CD days (100% prevalence)
  #   Genus2: present in 6/12 valid CD days (exact 50% boundary -> included)
  #   Genus3: present in 5/12 valid CD days (41.67% -> excluded; S11 nonIBD & S12a/b dupes don't count!)
  profiles <- matrix(0, nrow = 187L, ncol = nrow(visits),
                     dimnames = list(NULL, paste0(visits[["External ID"]], "_profile")))
  profiles[1L, paste0(c(paste0("S", 1:10), "S12a", "S12b", "S14", "S15"), "_profile")] <- 0.5
  profiles[2L, paste0(paste0("S", 1:6), "_profile")] <- 0.5
  profiles[3L, paste0(c("S1", "S2", "S3", "S4", "S5", "S11", "S12a", "S12b"), "_profile")] <- 0.1
  taxonomy <- paste0("k__Bacteria|g__Genus", seq_len(187L))

  files <- tempfile(c("meta-plots-", "taxa-plots-", "biom-plots-"))
  on.exit(unlink(files), add = TRUE)
  write.csv(visits, files[1L], row.names = FALSE)
  write.table(data.frame(taxon = taxonomy, profiles, check.names = FALSE),
              files[2L], sep = "\t", quote = FALSE, row.names = FALSE)
  writeLines("mock-biom", files[3L])

  cohorts <- build_mgx_cohorts(files[1L], files[2L])
  stopifnot(length(cohorts$panel) == 2L,
            setequal(cohorts$panel, taxonomy[1:2]))

  # 1. Transitions plot & table (8 intervals across P1 and P2)
  trans_res <- plot_whole_grain_transitions(cohorts$intervals)
  stopifnot(inherits(trans_res$plot, "ggplot"),
            nrow(trans_res$table) == 8L,
            all(trans_res$table$intervals == 2L),
            all(trans_res$table$participants == 2L))

  # 2. Shannon diversity plot & summary table:
  #    Only S1..S10 pass all filters (S11=nonIBD, S12a/b=same-day dup, S13=all-zero,
  #    S14=blank med_screen, S15=blank whole_grains are all excluded)
  shannon_res <- plot_shannon_diversity(files[1L], files[2L])
  stopifnot(inherits(shannon_res$plot, "ggplot"),
            nrow(shannon_res$samples) == 10L,
            sum(shannon_res$summary$days) == 10L,
            all(is.finite(shannon_res$samples$shannon)),
            all(shannon_res$samples$shannon >= 0))
  
  # S6 has equal Genus1 & Genus2 (0.5, 0.5) -> Shannon = log(2); S7 has only Genus1 -> Shannon = 0
  stopifnot(
    abs(shannon_res$samples$shannon[shannon_res$samples$sample_id == "S6"] - log(2)) < 1e-12,
    abs(shannon_res$samples$shannon[shannon_res$samples$sample_id == "S7"]) < 1e-12
  )

  # 3 & 4. Prevalence & ranked panel plots + 187-genus stats table (both explicit & NULL core_panel)
  genus_res <- build_genus_prevalence_plots(files[1L], files[2L], core_panel = cohorts$panel)
  genus_auto <- build_genus_prevalence_plots(files[1L], files[2L], core_panel = NULL)
  stopifnot(inherits(genus_res$prevalence, "ggplot"),
            inherits(genus_res$core_ranked, "ggplot"),
            nrow(genus_res$stats) == 187L,
            genus_res$stats$total_valid_days[1L] == 12L,
            sum(genus_res$stats$is_common_panel) == 2L,
            identical(genus_res$stats$is_common_panel, genus_auto$stats$is_common_panel),
            abs(genus_res$stats$prevalence_pct[genus_res$stats$genus == "Genus2"] - 50) < 1e-12)

  # 5. Within-person butyrate plot & participant means table (unbalanced visit counts + error guard)
  had_read_mbx <- exists("read_metabolomics", envir = .GlobalEnv, inherits = FALSE)
  if (had_read_mbx) {
    orig_read_mbx <- get("read_metabolomics", envir = .GlobalEnv, inherits = FALSE)
  }
  on.exit({
    if (had_read_mbx) {
      assign("read_metabolomics", orig_read_mbx, envir = .GlobalEnv)
    } else if (exists("read_metabolomics", envir = .GlobalEnv, inherits = FALSE)) {
      rm("read_metabolomics", envir = .GlobalEnv)
    }
  }, add = TRUE)

  assign("read_metabolomics", function(biom_path, ids, feature_row = 41390L) {
    mat <- matrix(c(4, 16, 32, 16, 64, 0), nrow = 6L, ncol = 1L,
                  dimnames = list(c("M1a", "M1b", "M2", "M3", "M4", "M_zero"), "HILn_QI36"))
    list(intensity = mat[ids, , drop = FALSE])
  }, envir = .GlobalEnv)

  # P1 has TWO O visits (log2(4)=2 and log2(16)=4 -> mean = 3) and ONE Y visit (log2(32)=5)
  mbx_visits <- data.frame(
    participant_id = c("P1", "P1", "P1", "P2", "P2"),
    sample_id = c("M1a", "M1b", "M2", "M3", "M4"),
    collection_id = c("C1a", "C1b", "C2", "C3", "C4"),
    whole_grain = c(o_none, o_2to3, y_1to2, o_2to3, y_3plus),
    yesterday = c(FALSE, FALSE, TRUE, FALSE, TRUE),
    stringsAsFactors = FALSE
  )
  but_res <- plot_butyrate_within_person(mbx_visits, files[3L])
  p1_o <- but_res$person_means[but_res$person_means$participant_id == "P1" &
                                 but_res$person_means$state == "2-7+ days ago (O)", ]
  stopifnot(inherits(but_res$plot, "ggplot"),
            nrow(but_res$person_means) == 4L,
            identical(p1_o$visits, 2L),
            abs(p1_o$log2_intensity - 3) < 1e-12)

  # Zero intensity must fail stopifnot guard
  bad_mbx <- rbind(mbx_visits, data.frame(
    participant_id = "P2", sample_id = "M_zero", collection_id = "C5",
    whole_grain = o_none, yesterday = FALSE, stringsAsFactors = FALSE
  ))
  stopifnot(inherits(try(plot_butyrate_within_person(bad_mbx, files[3L]), silent = TRUE), "try-error"))
}

test_descriptive_plots()
message("Synthetic descriptive plot checks passed.")