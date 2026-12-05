source("R/01_sources.R")
source("R/02_cohort.R")
source("R/03_metabolomics.R")
source("R/04_longitudinal.R")
source("R/05_butyrate.R")
source("R/06_descriptive_plots.R")

paths <- study_inputs("R/build_figures.R")
metadata_path <- paths[["hmp2_metadata_2018-08-20.csv"]]
taxon_path <- paths[["taxonomic_profiles_3.tsv.gz"]]
biom_path <- paths[["HMP2_metabolomics_w_metadata.biom.gz"]]

members <- readRDS("data/processed/study_cohorts.rds")

trans_res <- plot_whole_grain_transitions(members$mgx_intervals)
shannon_res <- plot_shannon_diversity(metadata_path, taxon_path)
genus_res <- build_genus_prevalence_plots(metadata_path, taxon_path,
                                          core_panel = members$genus_panel)
butyrate_res <- plot_butyrate_within_person(members$butyrate_visits, biom_path)

save_png <- function(plot_obj, width = 7.5, height = 5.2) {
  function(path) {
    ggsave(path, plot = plot_obj, device = "png", width = width, height = height, dpi = 300)
  }
}

save_csv <- function(df) {
  function(path) {
    write.csv(df, path, row.names = FALSE)
  }
}

# Figures
write_output("results/figures/01_whole_grain_transitions.png", save_png(trans_res$plot))
write_output("results/figures/02_shannon_diversity.png", save_png(shannon_res$plot))
write_output("results/figures/03_genus_prevalence_abundance.png", save_png(genus_res$prevalence))
write_output("results/figures/04_common_genera_ranked.png", save_png(genus_res$core_ranked, height = 6.2))
write_output("results/figures/05_butyrate_within_person.png", save_png(butyrate_res$plot))

# Corresponding Descriptive CSV Tables
write_output("results/tables/01_whole_grain_transitions.csv", save_csv(trans_res$table))
write_output("results/tables/02_shannon_diversity_summary.csv", save_csv(shannon_res$summary))
write_output("results/tables/03_genus_prevalence_abundance.csv", save_csv(genus_res$stats))
write_output("results/tables/04_butyrate_within_person_means.csv", save_csv(butyrate_res$person_means))