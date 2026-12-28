# Reproduce GO Biological Process enrichment for the statin proteome.

parse_args <- function(args) {
  usage <- paste(
    "Usage: Rscript run_statin_enrichment.R [--input FILE] [--out-dir DIR]",
    "       [--rank z|beta] [--se-column NAME] [--seed INTEGER]",
    sep = "\n"
  )
  if (identical(args, "--help")) {
    cat(usage, "\n")
    quit(status = 0L)
  }

  options <- list(rank = "z", "se-column" = "Std. Err.", seed = "2026")
  valid <- c("input", "out-dir", names(options))
  seen <- character()
  if (length(args) %% 2L != 0L) stop(usage, call. = FALSE)
  for (i in seq_along(args)[seq_along(args) %% 2L == 1L]) {
    flag <- args[[i]]
    key <- sub("^--", "", flag)
    if (!startsWith(flag, "--") || !key %in% valid || key %in% seen ||
        !nzchar(args[[i + 1L]]) || startsWith(args[[i + 1L]], "--")) {
      stop("Invalid or repeated option: ", flag, "\n", usage, call. = FALSE)
    }
    options[[key]] <- args[[i + 1L]]
    seen <- c(seen, key)
  }
  if (!options$rank %in% c("z", "beta")) stop("--rank must be z or beta.", call. = FALSE)
  options$seed <- suppressWarnings(as.integer(options$seed))
  if (is.na(options$seed)) stop("--seed must be an integer.", call. = FALSE)
  options
}

resolve_paths <- function(options) {
  if (is.null(options$input) || is.null(options[["out-dir"]])) {
    script_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
    if (length(script_arg) != 1L) {
      stop("Run with Rscript or supply both --input and --out-dir.", call. = FALSE)
    }
    script_dir <- dirname(normalizePath(sub("^--file=", "", script_arg), mustWork = TRUE))

    # Locate the checkout from the script, so the working directory does not matter.
    repo_root <- script_dir
    while (!file.exists(file.path(repo_root, ".git")) && dirname(repo_root) != repo_root) {
      repo_root <- dirname(repo_root)
    }
    if (!file.exists(file.path(repo_root, ".git"))) {
      # A GitHub ZIP does not include .git. Infer the root from the documented layout.
      repo_root <- if (basename(script_dir) == "enrichment" &&
                       basename(dirname(script_dir)) == "analysis") {
        dirname(dirname(script_dir))
      } else if (dir.exists(file.path(script_dir, "data"))) {
        script_dir
      } else {
        dirname(script_dir)
      }
    }

    if (is.null(options$input)) {
      options$input <- file.path(repo_root, "data", "processed_result", "full_time_span_result_m2.csv")
    }
    if (is.null(options[["out-dir"]])) {
      options[["out-dir"]] <- file.path(repo_root, "result", "statin_enrichment")
    }
  }

  if (!file.exists(options$input) || dir.exists(options$input)) {
    stop("Input CSV not found: ", options$input,
         "\nUse --input /path/to/full_time_span_result_m2.csv to select it.", call. = FALSE)
  }
  options
}

save_png <- function(path, plot, width = 1200, height = 1000) {
  grDevices::png(path, width = width, height = height, res = 150)
  on.exit(grDevices::dev.off(), add = TRUE)
  print(plot)
}

write_results <- function(result, directory, label, map = NULL) {
  simplified <- if (nrow(as.data.frame(result)) > 0L) {
    clusterProfiler::simplify(result, cutoff = 0.7, by = "p.adjust", select_fun = min)
  } else {
    result
  }

  to_table <- function(x) {
    tab <- as.data.frame(x)
    tab$type <- rep("BP", nrow(tab))
    if (!is.null(map) && "core_enrichment" %in% names(tab)) {
      symbols <- split(map$SYMBOL, map$ENTREZID)
      tab$core_genes_symbol <- vapply(
        strsplit(as.character(tab$core_enrichment), "/", fixed = TRUE),
        function(ids) paste(unique(unlist(symbols[ids], use.names = FALSE)), collapse = "/"),
        character(1)
      )
    }
    tab
  }

  data.table::fwrite(to_table(result), file.path(directory, paste0(label, "_unsimplified.csv")))
  data.table::fwrite(to_table(simplified), file.path(directory, paste0(label, "_simplified.csv")))
}

main <- function(cli_args = commandArgs(trailingOnly = TRUE)) {
  args <- resolve_paths(parse_args(cli_args))
  for (package in c("clusterProfiler", "org.Hs.eg.db", "enrichplot", "data.table", "ggplot2")) {
    if (!requireNamespace(package, quietly = TRUE)) stop("Install R package: ", package)
  }
  org_db <- org.Hs.eg.db::org.Hs.eg.db

  input <- as.data.frame(data.table::fread(args$input))
  required <- c("bandwidth", "kernel", "types", "year", "omics_type", "drug",
                "Omics", "Coeff", "P.BH")
  if (args$rank == "z") required <- unique(c(required, args[["se-column"]]))
  missing <- setdiff(required, names(input))
  if (length(missing)) stop("Missing input columns: ", paste(missing, collapse = ", "))

  statin <- subset(input, bandwidth == "mserd" & kernel == "Uniform" &
                     types == "Conventional" & year == 3 & omics_type == "P" & drug == "C10AA")
  if (nrow(statin) == 0L) stop("No statin protein rows match the manuscript filters.")
  statin$Omics <- trimws(as.character(statin$Omics))
  if (anyNA(statin$Omics) || any(!nzchar(statin$Omics))) stop("Missing gene symbols.")
  if (!is.numeric(statin$Coeff) || any(!is.finite(statin$Coeff))) {
    stop("Coeff must contain finite numeric values.")
  }
  if (!is.numeric(statin$P.BH) ||
      any(!is.na(statin$P.BH) & (!is.finite(statin$P.BH) | statin$P.BH < 0 | statin$P.BH > 1))) {
    stop("P.BH must contain numeric values between 0 and 1, or NA.")
  }

  statin$rank_score <- statin$Coeff
  if (args$rank == "z") {
    se <- statin[[args[["se-column"]]]]
    if (!is.numeric(se) || any(!is.finite(se) | se <= 0)) {
      stop("Z ranking requires positive, finite SEs. Use the unrounded model results.")
    }
    statin$rank_score <- statin$Coeff / se
    if (any(!is.finite(statin$rank_score))) stop("Non-finite Beta/SE rank score.")
  }
  sig <- subset(statin, !is.na(P.BH) & P.BH < 0.05)
  if (nrow(sig) == 0L) stop("No statin protein rows satisfy P.BH < 0.05.")

  map <- clusterProfiler::bitr(
    unique(statin$Omics), fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org_db
  )
  map <- unique(map[!is.na(map$ENTREZID), c("SYMBOL", "ENTREZID")])
  if (nrow(map) == 0L) stop("No input symbols mapped to Entrez IDs.")

  map_scores <- function(rows, column) {
    mapped <- merge(rows[, c("Omics", column), drop = FALSE], map,
                    by.x = "Omics", by.y = "SYMBOL")
    scores <- unique(mapped[, c("ENTREZID", column), drop = FALSE])
    ambiguous <- unique(scores$ENTREZID[duplicated(scores$ENTREZID)])
    if (length(ambiguous)) {
      stop("Multiple distinct ", column, " values for Entrez IDs: ",
           paste(head(ambiguous, 10L), collapse = ", "),
           ". Resolve duplicate protein features upstream and document the rule.")
    }
    setNames(scores[[column]], scores$ENTREZID)
  }

  rank_scores <- map_scores(statin, "rank_score")
  if (length(rank_scores) < 2L) stop("GSEA requires at least two ranked Entrez IDs.")
  rank_scores <- rank_scores[order(-unname(rank_scores), names(rank_scores))]
  significant_scores <- map_scores(sig, "Coeff")
  if (!length(significant_scores)) stop("No significant protein symbols mapped to Entrez IDs.")

  out <- args[["out-dir"]]
  ora_dir <- file.path(out, "enrichgo")
  gsea_dir <- file.path(out, paste0("gsea_", args$rank))
  for (directory in c(ora_dir, gsea_dir)) {
    dir.create(directory, recursive = TRUE, showWarnings = FALSE)
    if (!dir.exists(directory)) stop("Cannot create output directory: ", directory)
  }

  mapped_symbols <- unique(map$SYMBOL)
  mapping_audit <- unique(statin[, "Omics", drop = FALSE])
  mapping_audit <- merge(mapping_audit, map, by.x = "Omics", by.y = "SYMBOL", all.x = TRUE)
  data.table::fwrite(mapping_audit, file.path(out, "symbol_to_entrez.tsv"), sep = "\t", na = "NA")
  data.table::fwrite(
    data.frame(ENTREZID = names(rank_scores), score = unname(rank_scores)),
    file.path(gsea_dir, "ranked_entrez.tsv"), sep = "\t"
  )

  # Keep the background implicit, as in the supplied analysis.
  ora <- clusterProfiler::enrichGO(
    gene = names(significant_scores), keyType = "ENTREZID", OrgDb = org_db,
    ont = "BP", pAdjustMethod = "BH", qvalueCutoff = 0.05, pvalueCutoff = 0.05,
    minGSSize = 1, readable = TRUE
  )
  if (is.null(ora)) stop("enrichGO returned no result. Check the gene IDs and GO annotations.")
  write_results(ora, ora_dir, "statin_enrichgo")

  set.seed(args$seed)
  gsea <- clusterProfiler::gseGO(
    geneList = rank_scores, OrgDb = org_db, keyType = "ENTREZID", ont = "BP",
    pAdjustMethod = "BH", minGSSize = 1, pvalueCutoff = 0.05, verbose = FALSE
  )
  if (is.null(gsea)) stop("gseGO returned no result. Check the ranked input and GO annotations.")
  write_results(gsea, gsea_dir, "statin_gsea", map)

  gsea_table <- as.data.frame(gsea)
  gsea_significant <- subset(gsea_table, !is.na(p.adjust) & p.adjust < 0.05)
  gsea_significant <- gsea_significant[order(gsea_significant$NES, gsea_significant$ID), , drop = FALSE]
  top_terms <- head(gsea_significant, 20L)
  data.table::fwrite(top_terms, file.path(gsea_dir, "figure_s11_terms.csv"))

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
