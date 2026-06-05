# Wrapper: ORA + KEGG‑Module enrichment (and optional GSEA) for every age_groups_foodtype level vs reference (Ag1)
# -------------------------------------------------------------------------------------------------------------
# Requires: phyloseq, DESeq2, clusterProfiler (≥4.4), enrichplot, pathview,
#           data.table, purrr, ggplot2
# Example:
#   ps_kegg <- readRDS("ps_kegg.rds")
#   ora_kegg_all_vs_ref(ps_kegg,
#                       ref_level       = "All_Ag1_breastmilk",
#                       top_n_pathview  = 5,
#                       run_gsea        = TRUE)
# -------------------------------------------------------------------------------------------------------------

ora_kegg_all_vs_ref <- function(ps_kegg,
                                group_var        = "age_groups_all_foodtype",
                                ref_level        = "All_Ag1_breastmilk",
                                comp_levels      = NULL,
                                padj_cutoff      = 0.05,
                                lfc_cutoff       = 1,
                                outdir           = "ORA_All_vs_Ag1",
                                run_gsea         = FALSE,
                                top_n_pathview   = 3) {

  # -------------------- Load packages (explicit) ---------------------------
  library(data.table)
  library(purrr)
  library(phyloseq)
  library(DESeq2)
  library(clusterProfiler)
  library(enrichplot)
  library(ggplot2)
  library(pathview)

  # -------------------------------------------------------------------------
  # 0.  Ensure reference level is first in the metadata factor ---------------
  meta <- sample_data(ps_kegg)
  meta[[group_var]] <- factor(meta[[group_var]])
  meta[[group_var]] <- factor(meta[[group_var]],
                              levels = c(ref_level,
                                         setdiff(levels(meta[[group_var]]), ref_level)))
  sample_data(ps_kegg) <- meta

  # -------------------------------------------------------------------------
  # 1.  Build DESeq2 object --------------------------------------------------
  dds <- phyloseq_to_deseq2(ps_kegg, as.formula(paste0("~", group_var)))
  dds <- DESeq(dds, test = "Wald", quiet = TRUE)

  # Non‑reference levels to test
  if(is.null(comp_levels)) {
    comp_levels <- setdiff(levels(colData(dds)[[group_var]]), ref_level)
  }

  dir.create(outdir, showWarnings = FALSE, recursive = T)


  plotlist <- NULL
  # -------------------------------------------------------------------------
  # 2.  Loop over contrasts --------------------------------------------------
  for(lvl in comp_levels) {

    message("Contrast: ", lvl, " vs ", ref_level)

    # Sub‑folder for this contrast
    cdir <- file.path(outdir, paste0(lvl, "_vs_", ref_level))
    dir.create(cdir, showWarnings = FALSE)

    # Differential results ---------------------------------------------------
    res <- results(dds, contrast = c(group_var, lvl, ref_level), alpha = padj_cutoff)
    # coef_name <- paste0(group_var, "_", lvl, "_vs_", ref_level)

    # res <- lfcShrink(dds, coef = coef_name, res = res, type = "ashr")
    res <- lfcShrink(dds, contrast = c(group_var, lvl, ref_level), res = res, type = "ashr")


    res_dt <- data.table(KO = rownames(res), as.data.frame(res))[!is.na(padj)]

    # Significant KOs --------------------------------------------------------
    sig_kos <- res_dt[padj < padj_cutoff , KO]
    if (length(sig_kos) == 0) {
      warning("No significant KOs for ", lvl, "; skipping enrichment.")
      next
    }
    # Universe
    universe_kos <- rownames(res) # KOs before dropping NAs

    # -----------------------------------------------------------------------
    # 3.  Enrichment analyses -------------------------------------------------
    kegg_ora <- enrichKEGG(gene         = sig_kos,
                           universe     = universe_kos,
                           organism     = "ko",
                           keyType      = "kegg",
                           pvalueCutoff = padj_cutoff, # 0.05,
                           qvalueCutoff = padj_cutoff  # 0.25
                           )

    kegg_mod <- enrichMKEGG(gene         = sig_kos,
                            universe     = universe_kos,
                            organism     = "ko",
                            keyType      = "kegg",
                            pvalueCutoff = padj_cutoff, # 0.05,
                            qvalueCutoff = padj_cutoff  # 0.25
                            )

    if (run_gsea) {
      geneList <- res_dt$log2FoldChange
      names(geneList) <- res_dt$KO
      geneList <- sort(geneList, decreasing = TRUE)
      kegg_gsea <- gseKEGG(geneList     = geneList,
                           organism     = "ko",
                           keyType      = "kegg",
                           eps          = 0,
                           pvalueCutoff = padj_cutoff # 0.05
                           )
    }

    # -----------------------------------------------------------------------
    # 4.  Save tables with data.table::fwrite --------------------------------
    fwrite(res_dt, file.path(cdir, sprintf("DESeq2_KO_%s_vs_%s.tsv", lvl, ref_level)), sep = "\t")
    fwrite(as.data.table(kegg_ora@result), file.path(cdir, sprintf("ORA_pathway_%s_vs_%s.tsv", lvl, ref_level)), sep = "\t")
    fwrite(as.data.table(kegg_mod@result), file.path(cdir, sprintf("ORA_module_%s_vs_%s.tsv", lvl, ref_level)), sep = "\t")
    if (run_gsea) fwrite(as.data.table(kegg_gsea@result), file.path(cdir, sprintf("GSEA_%s_vs_%s.tsv", lvl, ref_level)), sep = "\t")

    # -----------------------------------------------------------------------
    # 5.  Visualisations ------------------------------------------------------

    if (sum(kegg_ora@result$p.adjust <= padj_cutoff)  > 0) {
      dot_path <- dotplot(kegg_ora, showCategory = 20) + ggtitle(sprintf("Pathway ORA: %s vs %s", lvl, ref_level))
      ggsave(file.path(cdir, "ORA_pathway_dotplot.png"), dot_path, width = 7, height = 5, dpi = 300)
    } else { dot_path <- NULL }

    if (sum(kegg_mod@result$p.adjust <= padj_cutoff)  > 0) {
      dot_mod  <- dotplot(kegg_mod, showCategory = 20) + ggtitle(sprintf("Module ORA: %s vs %s", lvl, ref_level))
      ggsave(file.path(cdir, "ORA_module_dotplot.png"), dot_mod,  width = 7, height = 5, dpi = 300)
    } else { dot_mod <- NULL }

    # Optional cnetplots – skip if <2 categories
    fc <- res_dt$log2FoldChange
    names(fc) <- res_dt$KO

    if (sum(kegg_ora@result$p.adjust <= padj_cutoff)  > 1) {
      cnet_path <- cnetplot(kegg_ora, showCategory = 10, foldChange = fc)
      ggsave(file.path(cdir, "ORA_pathway_CNETplot.png"), cnet_path, width = 7, height = 5, dpi = 300)
    } else { cnet_path <- NULL }
    if (sum(kegg_mod@result$p.adjust <= padj_cutoff)  > 1) {
      cnet_mod  <- cnetplot(kegg_mod, showCategory = 10, foldChange = fc)
      ggsave(file.path(cdir, "ORA_module_CNETplot.png"), cnet_mod,  width = 7, height = 5, dpi = 300)
    } else { cnet_mod <- NULL }

    # -----------------------------------------------------------------------
    # 6.  Pathview overlays for top N pathways – wrapped in tryCatch ---------
    if (!is.null(kegg_ora) && nrow(kegg_ora@result) > 0 && top_n_pathview > 0) {
      top_paths <- head(kegg_ora@result$ID, n = top_n_pathview)
      lfc_vec   <- setNames(res_dt$log2FoldChange, res_dt$KO)
      walk(top_paths, function(pid) {
        tryCatch({
          pathview(gene.data   = lfc_vec,
                   pathway.id  = pid,
                   species     = "ko",
                   kegg.native = TRUE,
                   out.suffix  = sprintf("%s_vs_%s", lvl, ref_level),
                   out.path    = cdir)
          if (dev.cur() != 1) dev.off()

        }, error = function(e) message("Pathview failed for ", pid, ": ", e$message))
      })
    }

    # -----------------------------------------------------------------------
    # 7.  Save R objects for reproducibility ---------------------------------
    saveRDS(list(res_dt   = res_dt,
                 ORA_path = kegg_ora,
                 ORA_mod  = kegg_mod,
                 GSEA     = if (run_gsea) kegg_gsea else NULL),
            file = file.path(cdir, "objects.RDS"))

    if (is.null(plotlist)) plotlist <- list()
    plotlist[[lvl]] <- list(dot_path=dot_path, dot_mod=dot_mod, cnet_path=cnet_path, cnet_mod=cnet_mod)


  }  # end walk

  return(plotlist)
  # invisible(outdir)
}
