
  audit <- data.frame(
    metric = c("rank", "se_column", "seed", "input_protein_rows", "significant_protein_rows",
               "unmapped_input_symbols", "ranked_entrez_ids", "enrichgo_entrez_ids",
               "gsea_fdr_lt_0.05", "gsea_negative_nes_fdr_lt_0.05"),
    value = c(args$rank, if (args$rank == "z") args[["se-column"]] else NA_character_,
              args$seed, nrow(statin), nrow(sig), length(setdiff(unique(statin$Omics), mapped_symbols)),
              length(rank_scores), length(significant_scores), nrow(gsea_significant),
              sum(gsea_significant$NES < 0, na.rm = TRUE))
  )
  data.table::fwrite(audit, file.path(gsea_dir, "run_summary.tsv"), sep = "\t", na = "NA")
  writeLines(capture.output(sessionInfo()), file.path(gsea_dir, "session_info.txt"))

  # The Count filter is used for the EnrichGO plots only.
  ora_plot <- ora
  ora_plot@result <- subset(as.data.frame(ora), Count > 5)
  if (nrow(ora_plot@result) > 0L) {
    save_png(file.path(ora_dir, "statin_enrichgo_dotplot.png"),
             enrichplot::dotplot(ora_plot, showCategory = nrow(ora_plot@result)) +
               ggplot2::labs(title = NULL, colour = "FDR"))
  }

  if (nrow(top_terms) > 0L) {
    top_terms$term <- factor(top_terms$ID, levels = rev(top_terms$ID))
    term_labels <- setNames(top_terms$Description, top_terms$ID)
    gsea_plot <- ggplot2::ggplot(
      top_terms, ggplot2::aes(x = NES, y = term, size = setSize, colour = p.adjust)
    ) +
      ggplot2::geom_point() +
      ggplot2::scale_y_discrete(labels = term_labels) +
      ggplot2::labs(x = "Normalized enrichment score", y = NULL, size = "Set size", colour = "FDR") +
      ggplot2::theme_bw()

    save_png(file.path(gsea_dir, "figure_s11_dotplot.png"), gsea_plot, 1400, 1200)
  }
  message("Completed. Results in: ", out)
}

if (sys.nframe() == 0L) main()
