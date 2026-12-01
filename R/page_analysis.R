#' Analysis tabs (single-experiment pages)
#'
#' App v2 places them in the level menus (PLAN.md): Motif metaplot under Meta-loci; Codon dwell
#' time, Differential expression and Translation under Global / differential; Frame bias and FastQ
#' report under QC / metadata. Tab values are unchanged, so old URLs keep working.
#' @return named list of tabPanels: meta, codon, deg, translation, quality, fastq
#' @noRd
analysis_ui <- function(id, all_exp, browser_options, libs, metadata,
                        label = "Analysis") {
  list(
    meta = heatmap_ui("Heatmap", all_exp, browser_options, libs),
    codon = codon_ui("Codon", all_exp, browser_options, libs),
    deg = DEG_ui("DEG", all_exp, browser_options),
    translation = translation_ui("translation"),
    quality = quality_ui("quality", all_exp, browser_options, libs),
    fastq = fastq_ui("FastQ_report", all_exp, browser_options, libs)
  )
}

analysis_server <- function(id, all_experiments, without_readlengths_env,
                         with_readlengths_env, df, df_with, experiments,
                         tx, cds, libs, org, gene_name_list, rv, metadata,
                         names_init, browser_options) {
  rv <- heatmap_server("Heatmap", all_experiments, with_readlengths_env,
                df_with, experiments, tx, cds, libs, org, gene_name_list, rv)
  rv <- codon_server("Codon", all_experiments, without_readlengths_env,
                     df, experiments, tx, cds, libs, org, gene_name_list, rv)
  rv <- DEG_server("DEG", all_experiments, without_readlengths_env, df,
                   experiments, libs, org, gene_name_list, rv)
  rv <- quality_server("quality", all_experiments, with_readlengths_env,
                df_with, experiments, tx, cds, libs, org, gene_name_list, rv)
  rv <- fastq_server("FastQ_report", all_experiments, df, experiments, libs, org, rv)
  return(rv)
}
