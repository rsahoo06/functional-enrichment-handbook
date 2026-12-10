# ============================================================
# Chapter 9: gene set enrichment analysis (GSEA) of a gene table
# Input : gene table (CSV/TSV), one row per gene with a gene ID and a ranking number (RANK_COL).
# Output: OUTDIR/tables, OUTDIR/plots, OUTDIR/dropped, GSEA_results.rds, provenance.txt
# KEGG needs internet (set RUN_KEGG <- FALSE to skip).
# ============================================================

# ---------------------------- SETTINGS --------------------------------------
# Gene table
GENE_FILE  <- "gene_table.csv"     # path to the gene table (.csv, .tsv or .txt)
OUTDIR     <- "GSEA_results"
ID_COL     <- "gene_id"            # gene identifier column
ID_TYPE    <- "ENSEMBL"            # OrgDb key type: "ENSEMBL", "SYMBOL", "ENTREZID" (yeast: "ORF", "GENENAME")
ORGDB      <- "org.Hs.eg.db"       # mouse: "org.Mm.eg.db"; yeast: "org.Sc.sgd.db"
RANK_COL   <- "log2FoldChange"     # numeric column used to rank the genes. Positive = higher in the test group, so flip the sign
                                   # beforehand if needed. Examples: log2 fold change, DESeq2 Wald statistic "stat", rNMP difference

# Database
ONTOLOGY   <- "BP"                 # GO branch: "BP", "MF" or "CC"
RUN_KEGG   <- TRUE
KEGG_ORG   <- "hsa"                # mouse: "mmu"; yeast: "sce"

# Gene sets and filters
GS_MIN <- 10;  GS_MAX <- 500       # smallest and largest gene set tested (small sets are unstable, large sets
                                   # uninformative; the limits also set the number of tests)
GSEA_FDR     <- 0.05               # report terms with BH-adjusted p-value < GSEA_FDR (commonly 0.05 to 0.25)
SIMPLIFY_CUT <- 0.7                # GO only: merge terms with semantic (Wang) similarity above this, keeping the
                                   # most significant; lower = more merging
TOP_TERMS     <- 30                # enrichment maps: draw at most this many terms per map
SEED         <- 42                 # seed for the permutations (report it)
# -----------------------------------------------------------------------------

suppressPackageStartupMessages({ library(clusterProfiler); library(enrichplot); library(ggplot2)
                                 library(ORGDB, character.only = TRUE) })
OrgDb <- get(ORGDB)
for (d in c("tables", "plots", "dropped")) dir.create(file.path(OUTDIR, d), recursive = TRUE, showWarnings = FALSE)

# ---- 1. Read and validate the gene table -----------------------------------
read_table_file <- function(f) if (grepl("\\.(tsv|txt)$", f)) read.delim(f, check.names = FALSE) else read.csv(f, check.names = FALSE)
raw  <- read_table_file(GENE_FILE)
need <- c(ID_COL, RANK_COL)
stopifnot("Missing required column(s)" = all(need[!is.na(need)] %in% names(raw)))

raw$id    <- trimws(as.character(raw[[ID_COL]]))
if (ID_TYPE == "ENSEMBL") raw$id <- sub("\\..*$", "", raw$id)          # remove version suffix
raw$value <- as.numeric(raw[[RANK_COL]])

no_id <- is.na(raw$id) | raw$id == ""
write.csv(raw[no_id, ], file.path(OUTDIR, "dropped", "missing_id.csv"), row.names = FALSE)
raw <- raw[!no_id, ]
raw <- raw[order(-abs(raw$value)), ]                                   # keep the largest |value| per ID
dup <- duplicated(raw$id)
write.csv(raw[dup, ], file.path(OUTDIR, "dropped", "duplicate_ids.csv"), row.names = FALSE)
gene_tbl <- raw[!dup, ]
cat("Rows read:", nrow(raw) + sum(no_id), "| missing ID:", sum(no_id), "| duplicates removed:", sum(dup), "\n")

# ---- 2. Background: genes that could have been ranked ----------------------
# The background is every gene in the table that has a ranking number, so remove genes that could not
# have been ranked (for example undetected genes) from the table before running the script.
bg_tbl <- gene_tbl[!is.na(gene_tbl$value), ]
cat("Background genes:", nrow(bg_tbl), "of", nrow(gene_tbl), "\n")

# ---- 3. Map IDs to Entrez --------------------------------------------------
if (ID_TYPE == "ENTREZID") {
  map <- data.frame(src = bg_tbl$id, ENTREZID = bg_tbl$id)
} else {
  map <- suppressMessages(suppressWarnings(
    bitr(unique(bg_tbl$id), fromType = ID_TYPE, toType = "ENTREZID", OrgDb = OrgDb, drop = TRUE)))
  names(map)[1] <- "src"
  map <- unique(map[!is.na(map$ENTREZID), ])
}
unmapped <- setdiff(bg_tbl$id, map$src)
write.csv(bg_tbl[bg_tbl$id %in% unmapped, ], file.path(OUTDIR, "dropped", "unmapped_to_entrez.csv"), row.names = FALSE)
background <- unique(map$ENTREZID)
cat("Unmapped:", length(unmapped), "| background with Entrez ID:", length(background), "\n")

# ---- 4. Rank all background genes ------------------------------------------
r <- bg_tbl[, "id", drop = FALSE]
r$rank <- bg_tbl$value
r <- merge(r[!is.na(r$rank), ], map, by.x = "id", by.y = "src")
r <- r[order(-abs(r$rank)), ]
r <- r[!duplicated(r$ENTREZID), ]                                       # one row per Entrez ID (largest |rank|)
geneList <- sort(setNames(r$rank, r$ENTREZID), decreasing = TRUE)
cat("Ranked genes:", length(geneList), "| tied values:", sum(duplicated(geneList)), "\n")

# ---- 5. Helper: filter and save one result ---------------------------------
readable <- function(obj) tryCatch(setReadable(obj, OrgDb, "ENTREZID"), error = function(e) obj)
save_plot <- function(name, plot, w = 10, h = 7)                         # a failed plot is skipped, not fatal
  tryCatch(ggsave(file.path(OUTDIR, "plots", name), plot, width = w, height = h, dpi = 200),
           error = function(e) message("Plot skipped (", name, "): ", conditionMessage(e)))
final_objs <- list()

process <- function(res, label, is_go) {
  write.csv(readable(res)@result, file.path(OUTDIR, "tables", paste0(label, "_all.csv")), row.names = FALSE)
  ok <- !is.na(res@result$p.adjust) & res@result$p.adjust < GSEA_FDR   # gene sets below the FDR threshold
  sig <- res; sig@result <- res@result[ok, ]; n_final <- 0
  if (nrow(sig@result) > 0) {
    if (is_go && nrow(sig@result) > 1) sig <- clusterProfiler::simplify(sig, cutoff = SIMPLIFY_CUT, by = "p.adjust", select_fun = min)
    sig <- readable(sig); n_final <- nrow(sig@result)
    write.csv(sig@result, file.path(OUTDIR, "tables", paste0(label, "_final.csv")), row.names = FALSE)
    final_objs[[label]] <<- sig
    save_plot(paste0(label, "_dotplot.png"), dotplot(sig, showCategory = 10, split = ".sign", title = label) + facet_grid(. ~ .sign))
  }
  cat(label, ": tested", nrow(res@result), "| FDR <", GSEA_FDR, ":", sum(ok), "| final", n_final, "\n")
  data.frame(Analysis = label, RankedGenes = length(geneList), TermsTested = nrow(res@result),
             TermsSignificant = sum(ok), TermsFinal = n_final)
}

# ---- 6. Run GO and KEGG ----------------------------------------------------
summary_rows <- list()
set.seed(SEED)
gse <- gseGO(geneList = geneList, OrgDb = OrgDb, keyType = "ENTREZID", ont = ONTOLOGY, minGSSize = GS_MIN,
             maxGSSize = GS_MAX, pvalueCutoff = 1, pAdjustMethod = "BH", seed = TRUE, verbose = FALSE)
if (!is.null(gse) && nrow(gse@result) > 0) summary_rows$GO <- process(gse, paste0("GSEA_GO", ONTOLOGY), TRUE)

if (RUN_KEGG) {
  set.seed(SEED)
  gk <- tryCatch(gseKEGG(geneList = geneList, organism = KEGG_ORG, keyType = "ncbi-geneid", minGSSize = GS_MIN,
                         maxGSSize = GS_MAX, pvalueCutoff = 1, pAdjustMethod = "BH", seed = TRUE, verbose = FALSE,
                         use_internal_data = FALSE),
                 error = function(e) { message("KEGG failed: ", conditionMessage(e)); NULL })
  if (!is.null(gk) && nrow(gk@result) > 0) summary_rows$KEGG <- process(gk, "GSEA_KEGG", FALSE)
}

# ---- 7. Additional plots ---------------------------------------------------
for (label in names(final_objs)) {
  obj <- final_objs[[label]]
  save_plot(paste0(label, "_running_score.png"), gseaplot2(obj, geneSetID = seq_len(min(3, nrow(obj@result)))), w = 8, h = 6)  # top 3 terms
  save_plot(paste0(label, "_ridgeplot.png"), ridgeplot(obj, showCategory = 15))        # distribution of ranking values per term
}

# Enrichment maps: one map per direction (NES > 0 and NES < 0) for each result, then both side by side
emap_panel <- function(obj, keep, title) {
  obj@result <- obj@result[keep, , drop = FALSE]
  tryCatch(emapplot(pairwise_termsim(obj), showCategory = min(nrow(obj@result), TOP_TERMS), color = "NES") + labs(title = title),
           error = function(e) ggplot() + theme_void() + labs(title = title, subtitle = paste("No map:", conditionMessage(e))))
}
for (label in names(final_objs)) {
  obj <- final_objs[[label]]
  dirs <- list(higher = obj@result$NES > 0, lower = obj@result$NES < 0)    # higher / lower in the test group
  dirs <- dirs[vapply(dirs, sum, numeric(1)) > 0]                          # skip a direction with no terms
  panels <- lapply(names(dirs), function(d) emap_panel(obj, dirs[[d]], paste0(label, ": ", d)))
  for (i in seq_along(dirs)) save_plot(paste0(label, "_emapplot_", names(dirs)[i], ".png"), panels[[i]])
  if (length(dirs) > 1 && requireNamespace("patchwork", quietly = TRUE))
    save_plot(paste0(label, "_emapplot_both.png"),
              patchwork::wrap_plots(lapply(panels, function(p) patchwork::wrap_elements(full = p)), nrow = 1),
              w = 18, h = 8)
}

# ---- 8. Record settings and versions ---------------------------------------
write.csv(do.call(rbind, summary_rows), file.path(OUTDIR, "tables", "GSEA_summary.csv"), row.names = FALSE)
nm <- c("GENE_FILE", "ID_COL", "ID_TYPE", "ORGDB", "RANK_COL", "ONTOLOGY", "RUN_KEGG", "KEGG_ORG", "GS_MIN", "GS_MAX", "GSEA_FDR", "SIMPLIFY_CUT", "TOP_TERMS", "SEED")
write.csv(data.frame(Setting = nm, Value = vapply(nm, function(n) as.character(get(n)), "")),
          file.path(OUTDIR, "tables", "GSEA_settings_used.csv"), row.names = FALSE)
saveRDS(final_objs, file.path(OUTDIR, "GSEA_results.rds"))
writeLines(c(paste("Run date:", Sys.Date()),
             if (RUN_KEGG) c("KEGG release:", tryCatch(KEGGREST::keggInfo(KEGG_ORG), error = function(e) "unreachable")),
             capture.output(sessionInfo())), file.path(OUTDIR, "provenance.txt"))
