library(ggplot2)

PLOT_PALETTE <- c(
  primary = "#2166AC",
  all_intervals = "#92C5DE",
  toward = "#1B9E77",
  No = "#2166AC",
  Yes = "#D95F02",
  BLUE = "#2166AC",
  ORANGE = "#D95F02",
  GREY = "#999999"
)

clean_genus_label <- function(raw_names) {
  sub("^.*[|]g__", "", raw_names)
}

diet_source_field <- function(item_name, dict_path = "data/diet_items.csv") {
  dictionary <- read.csv(dict_path, colClasses = "character")
  stopifnot(
    all(c("item", "source_field") %in% names(dictionary)),
    !anyDuplicated(dictionary$item),
    item_name %in% dictionary$item
  )
  dictionary$source_field[match(item_name, dictionary$item)]
}

# Eligible 7-28 Day Whole-Grain Transitions in CD (All 497 vs. Primary 351)
plot_whole_grain_transitions <- function(intervals) {
  stopifnot(is.data.frame(intervals),
            all(c("participant_id", "start_y", "end_y", "primary") %in% names(intervals)))

  make_transition <- function(df) {
    start_lbl <- ifelse(df$start_y, "Y", "O")
    end_lbl <- ifelse(df$end_y, "Y", "O")
    factor(paste0(start_lbl, " -> ", end_lbl),
           levels = c("O -> O", "O -> Y", "Y -> O", "Y -> Y"))
  }

  summarize_cohort <- function(df, cohort_label) {
    tr <- make_transition(df)
    tab <- as.data.frame(table(transition = tr), stringsAsFactors = FALSE)
    names(tab)[2L] <- "intervals"
    tab$participants <- vapply(tab$transition, function(lvl) {
      length(unique(df$participant_id[as.character(tr) == lvl]))
    }, integer(1L))
    tab$cohort <- cohort_label
    tab[, c("cohort", "transition", "intervals", "participants")]
  }

  all_label <- sprintf("All eligible (n = %d)", nrow(intervals))
  pri_df <- intervals[intervals$primary, , drop = FALSE]
  pri_label <- sprintf("Primary supported (n = %d)", nrow(pri_df))

  counts <- rbind(
    summarize_cohort(intervals, all_label),
    summarize_cohort(pri_df, pri_label)
  )
  levels_cohort <- c(all_label, pri_label)
  counts$cohort <- factor(counts$cohort, levels = levels_cohort)
  counts$transition <- factor(counts$transition, levels = c("O -> O", "O -> Y", "Y -> O", "Y -> Y"))

  p <- ggplot(counts, aes(x = transition, y = intervals, fill = cohort)) +
    geom_col(position = position_dodge(width = 0.8), width = 0.72) +
    geom_text(aes(label = intervals), position = position_dodge(width = 0.8),
              vjust = -0.35, size = 3.2) +
    scale_fill_manual(
      values = setNames(c(PLOT_PALETTE[["all_intervals"]], PLOT_PALETTE[["primary"]]),
                        levels_cohort),
      name = "CD Cohort (7-28d)"
    ) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.12))) +
    labs(
      title = "Eligible 7-28 Day Whole-Grain Transitions (Crohn's Disease)",
      subtitle = "Y = Yesterday | O = 2-7+ days ago",
      x = "Transition (Kit A -> Kit B)",
      y = "Intervals"
    ) +
    theme_minimal()

  out_table <- counts
  out_table$cohort <- as.character(out_table$cohort)
  out_table$transition <- as.character(out_table$transition)

  list(plot = p, table = out_table)
}

# Genus-Level Shannon Diversity on Unambiguous CD Days
plot_shannon_diversity <- function(metadata_path, taxon_path, dict_path = "data/diet_items.csv") {
  med_screen <- "1) In the past 2 weeks, have you received any of the following medications"
  grain_col <- diet_source_field("whole_grains", dict_path = dict_path)
  fields <- c("Participant ID", "External ID", "date_of_receipt", "Antibiotics", med_screen, grain_col)
  cd <- read_study_metadata(metadata_path, fields, "metagenomics")

  receipt <- as.Date(cd$date_of_receipt, format = "%Y-%m-%d")
  day <- data.frame(cd[["Participant ID"]], receipt)
  single <- !duplicated(day) & !duplicated(day, fromLast = TRUE)

  taxon_headers <- names(read.delim(taxon_path, nrows = 0L, check.names = FALSE,
                                    quote = "", comment.char = ""))
  has_profile <- paste0(cd[["External ID"]], "_profile") %in% taxon_headers
  keep_meta <- single & has_profile &
    cd[[med_screen]] %in% c("Yes", "No") &
    cd$Antibiotics %in% c("No", "Yes") &
    cd[[grain_col]] %in% food_answers

  cd <- cd[keep_meta, , drop = FALSE]
  ab <- read_genus(taxon_path, cd[["External ID"]])
  pos <- rowSums(ab) > 0
  cd <- cd[pos, , drop = FALSE]
  ab <- ab[pos, , drop = FALSE]

  rel <- ab / rowSums(ab)
  shannon <- -rowSums(ifelse(rel > 0, rel * log(rel), 0))
  y_str <- c("Yesterday, 1 to 2 times", "Yesterday, 3 or more times")

  df <- data.frame(
    participant_id = cd[["Participant ID"]],
    sample_id = cd[["External ID"]],
    date_of_receipt = cd$date_of_receipt,
    intake = factor(ifelse(cd[[grain_col]] %in% y_str, "Yesterday (Y)", "2-7+ days ago (O)"),
                    levels = c("2-7+ days ago (O)", "Yesterday (Y)")),
    antibiotics = factor(cd$Antibiotics, levels = c("No", "Yes")),
    shannon = shannon,
    stringsAsFactors = FALSE
  )

  p <- ggplot(df, aes(x = intake, y = shannon, fill = antibiotics)) +
    geom_boxplot(width = 0.65, outlier.size = 1.4) +
    scale_fill_manual(values = PLOT_PALETTE[c("No", "Yes")], name = "Antibiotics (2w)") +
    labs(
      title = "Genus-Level Shannon Diversity (Crohn's Disease)",
      subtitle = "Unambiguous days with answered medication screen and whole-grain recall",
      x = NULL,
      y = "Shannon Index"
    ) +
    theme_minimal()

  # Group-level summary table alongside sample-level values
  groups <- split(df, list(df$intake, df$antibiotics), drop = TRUE)
  summary_table <- do.call(rbind, lapply(groups, function(g) {
    q <- unname(quantile(g$shannon, probs = c(0.25, 0.5, 0.75)))
    data.frame(
      intake = as.character(g$intake[1L]),
      antibiotics = as.character(g$antibiotics[1L]),
      days = nrow(g),
      participants = length(unique(g$participant_id)),
      mean_shannon = mean(g$shannon),
      sd_shannon = sd(g$shannon),
      median_shannon = q[2L],
      iqr_low = q[1L],
      iqr_high = q[3L],
      stringsAsFactors = FALSE
    )
  }))
  rownames(summary_table) <- NULL

  list(plot = p, summary = summary_table, samples = df)
}

# Genus Prevalence vs. Abundance (722 Valid CD Days) & Ranked Common Panel (22 Genera)
build_genus_prevalence_plots <- function(metadata_path, taxon_path, core_panel = NULL) {
  cd <- read_study_metadata(metadata_path, c("Participant ID", "External ID", "date_of_receipt"),
                            "metagenomics")
  receipt <- as.Date(cd$date_of_receipt, format = "%Y-%m-%d")
  day <- data.frame(cd[["Participant ID"]], receipt)
  single <- !duplicated(day) & !duplicated(day, fromLast = TRUE)

  taxon_headers <- names(read.delim(taxon_path, nrows = 0L, check.names = FALSE,
                                    quote = "", comment.char = ""))
  ids <- cd[["External ID"]][single & paste0(cd[["External ID"]], "_profile") %in% taxon_headers]
  ab <- read_genus(taxon_path, ids)
  ab <- ab[rowSums(ab) > 0, , drop = FALSE]

  detected <- colSums(ab > 0)
  n_days <- nrow(ab)
  is_core <- if (is.null(core_panel)) {
    2L * detected >= n_days
  } else {
    colnames(ab) %in% core_panel
  }

  taxa_stats <- data.frame(
    raw_name = colnames(ab),
    genus = clean_genus_label(colnames(ab)),
    detected_days = detected,
    total_valid_days = n_days,
    prevalence_pct = (detected / n_days) * 100,
    mean_abundance_pct = colMeans(ab) * 100,
    is_common_panel = is_core,
    stringsAsFactors = FALSE
  )
  taxa_stats <- taxa_stats[order(-taxa_stats$is_common_panel, -taxa_stats$mean_abundance_pct), , drop = FALSE]
  rownames(taxa_stats) <- NULL

  p_prev <- ggplot(taxa_stats, aes(x = prevalence_pct, y = mean_abundance_pct + 1e-4)) +
    geom_point(aes(color = is_common_panel), alpha = 0.78, size = 2.1) +
    geom_vline(xintercept = 50, linetype = "dashed", color = PLOT_PALETTE[["ORANGE"]]) +
    scale_color_manual(
      values = c("FALSE" = PLOT_PALETTE[["GREY"]], "TRUE" = PLOT_PALETTE[["BLUE"]]),
      labels = c("< 50% days", sprintf(">= 50%% days (n = %d)", sum(taxa_stats$is_common_panel)))
    ) +
    scale_y_log10() +
    labs(
      title = sprintf("Genus Prevalence vs. Abundance (%d Common Genera across %d CD Days)",
                      sum(taxa_stats$is_common_panel), n_days),
      x = "Prevalence (% of valid CD participant-days)",
      y = "Mean relative abundance (% + 1e-4, log10)",
      color = "Common Panel"
    ) +
    theme_minimal()

  core_df <- taxa_stats[taxa_stats$is_common_panel, , drop = FALSE]
  core_df <- core_df[order(core_df$mean_abundance_pct), , drop = FALSE]
  core_df$genus <- factor(core_df$genus, levels = core_df$genus)

  p_core <- ggplot(core_df, aes(x = mean_abundance_pct + 1e-4, y = genus, color = prevalence_pct)) +
    geom_segment(aes(x = 1e-4, xend = mean_abundance_pct + 1e-4, y = genus, yend = genus),
                 color = "grey80", linewidth = 0.6) +
    geom_point(size = 2.8) +
    scale_x_log10() +
    scale_color_gradient(low = "#56B1F7", high = PLOT_PALETTE[["BLUE"]], name = "Prevalence (%)") +
    labs(
      title = sprintf("Common Genus Panel Ranked by Abundance (n = %d)", nrow(core_df)),
      subtitle = sprintf("Detected on >= %d of %d valid CD days", ceiling(n_days / 2), n_days),
      x = "Mean relative abundance (% + 1e-4, log10)",
      y = NULL
    ) +
    theme_minimal() +
    theme(panel.grid.minor = element_blank())

  list(prevalence = p_prev, core_ranked = p_core, stats = taxa_stats)
}

# Stool Butyrate (HILn_QI36) Within-Person Paired Description (31 CD Participants, 164 Visits)
plot_butyrate_within_person <- function(butyrate_visits, biom_path) {
  stopifnot(is.data.frame(butyrate_visits),
            all(c("participant_id", "sample_id", "yesterday") %in% names(butyrate_visits)))

  assay <- read_metabolomics(biom_path, butyrate_visits$sample_id, feature_row = 41390L)
  vals <- assay$intensity[butyrate_visits$sample_id, "HILn_QI36"]
  stopifnot(all(is.finite(vals) & vals > 0))

  visits <- butyrate_visits
  visits$intensity <- vals
  visits$log2_intensity <- log2(vals)
  visits$state <- factor(ifelse(visits$yesterday, "Yesterday (Y)", "2-7+ days ago (O)"),
                         levels = c("2-7+ days ago (O)", "Yesterday (Y)"))

  person_means <- aggregate(log2_intensity ~ participant_id + state, data = visits, FUN = mean)
  visit_counts <- as.data.frame(table(participant_id = visits$participant_id, state = visits$state))
  person_summary <- merge(person_means, visit_counts, by = c("participant_id", "state"))
  names(person_summary)[names(person_summary) == "Freq"] <- "visits"
  person_summary$state <- as.character(person_summary$state)
  person_summary <- person_summary[order(person_summary$participant_id, person_summary$state), ]
  rownames(person_summary) <- NULL

  p <- ggplot(visits, aes(x = state, y = log2_intensity)) +
    geom_boxplot(aes(fill = state), width = 0.45, alpha = 0.35, outlier.shape = NA) +
    geom_line(data = person_means, aes(group = participant_id),
              color = "grey55", alpha = 0.55, linewidth = 0.45) +
    geom_point(data = person_means, aes(color = state), size = 2.1, alpha = 0.9) +
    scale_fill_manual(values = c("2-7+ days ago (O)" = PLOT_PALETTE[["all_intervals"]],
                                 "Yesterday (Y)" = PLOT_PALETTE[["toward"]]), guide = "none") +
    scale_color_manual(values = c("2-7+ days ago (O)" = PLOT_PALETTE[["BLUE"]],
                                  "Yesterday (Y)" = PLOT_PALETTE[["toward"]]), guide = "none") +
    labs(
      title = "Stool Butyrate (HILn_QI36) Within-Person Distribution (CD)",
      subtitle = sprintf("Points & lines show participant means across %d people (%d visits)",
                         length(unique(visits$participant_id)), nrow(visits)),
      x = NULL,
      y = "log2(Intensity)"
    ) +
    theme_minimal()

  visits_out <- visits
  visits_out$state <- as.character(visits_out$state)

  list(plot = p, person_means = person_summary, visits = visits_out)
}