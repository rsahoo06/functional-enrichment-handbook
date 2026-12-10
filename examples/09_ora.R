# ============================================================
# Chapter 9: over-representation analysis (ORA) of a gene table
# Input : gene table (CSV/TSV), one row per gene with a column of group labels (section 9.5).
# Output: OUTDIR/tables, OUTDIR/plots, OUTDIR/dropped, ORA_results.rds, provenance.txt
# KEGG needs internet (set RUN_KEGG <- FALSE to skip).
# ============================================================

# ---------------------------- SETTINGS --------------------------------------
# Gene table
GENE_FILE  <- "gene_table.csv"     # path to the gene table (.csv, .tsv or .txt)
OUTDIR     <- "ORA_results"
ID_COL     <- "gene_id"            # gene identifier column
ID_TYPE    <- "ENSEMBL"            # OrgDb key type: "ENSEMBL", "SYMBOL", "ENTREZID" (yeast: "ORF", "GENENAME")
ORGDB      <- "org.Hs.eg.db"       # mouse: "org.Mm.eg.db"; yeast: "org.Sc.sgd.db"
GROUP_COL  <- "group"              # column of group labels that you added to the table (e.g. "up" / "down", or "Q1" to "Q4").
                                   # ORA runs once per label; genes with an empty label are in no group but stay in the background

# Database
ONTOLOGY   <- "BP"                 # GO branch: "BP", "MF" or "CC"
RUN_KEGG   <- TRUE
KEGG_ORG   <- "hsa"                # mouse: "mmu"; yeast: "sce"

# Gene-set size and term filters (example values, all optional; change or loosen them as needed)
GS_MIN <- 10;  GS_MAX <- 500       # smallest and largest gene set tested (small sets are unstable, large sets
                                   # uninformative; the limits also set the number of tests)
TERM_FDR       <- 0.01             # keep terms with BH-adjusted p-value < TERM_FDR
TERM_FE        <- 2                # ... and fold enrichment >= TERM_FE
TERM_MIN_COUNT <- 3                # ... and at least this many selected genes in the term
SIMPLIFY_CUT   <- 0.7              # GO only: merge terms with semantic (Wang) similarity above this, keeping the
                                   # most significant; lower = more merging
TOP_TERMS     <- 30                # enrichment maps: draw at most this many terms per map
# -----------------------------------------------------------------------------

suppressPackageStartupMessages({ library(clusterProfiler); library(enrichplot); library(ggplot2)
                                 library(ORGDB, character.only = TRUE) })
OrgDb <- get(ORGDB)
for (d in c("tables", "plots", "dropped")) dir.create(file.path(OUTDIR, d), recursive = TRUE, showWarnings = FALSE)

# ---- 1. Read and validate the gene table -----------------------------------
read_table_file <- function(f) if (grepl("\\.(tsv|txt)$", f)) read.delim(f, check.names = FALSE) else read.csv(f, check.names = FALSE)
raw  <- read_table_file(GENE_FILE)
need <- c(ID_COL, GROUP_COL)
stopifnot("Missing required column(s)" = all(need[!is.na(need)] %in% names(raw)))

raw$id    <- trimws(as.character(raw[[ID_COL]]))
if (ID_TYPE == "ENSEMBL") raw$id <- sub("\\..*$", "", raw$id)          # remove version suffix
raw$group <- trimws(as.character(raw[[GROUP_COL]])); raw$group[raw$group %in% c("", "NA")] <- NA

no_id <- is.na(raw$id) | raw$id == ""
write.csv(raw[no_id, ], file.path(OUTDIR, "dropped", "missing_id.csv"), row.names = FALSE)
raw <- raw[!no_id, ]
n_lab <- tapply(paste(raw$group), raw$id, function(z) length(unique(z)))   # an ID listed twice with different labels
conflict <- raw$id %in% names(n_lab)[n_lab > 1]                           # is ambiguous, so all its rows are removed
dup <- conflict | duplicated(raw$id)                                      # otherwise the first row is kept
write.csv(raw[dup, ], file.path(OUTDIR, "dropped", "duplicate_ids.csv"), row.names = FALSE)
gene_tbl <- raw[!dup, ]
cat("Rows read:", nrow(raw) + sum(no_id), "| missing ID:", sum(no_id), "| duplicates removed:", sum(dup), "\n")

# ---- 2. Background: genes that could have been selected --------------------
# The background is every gene in the table, so remove genes that could not have been selected
# (for example undetected genes) from the table before running the script.
bg_tbl <- gene_tbl
cat("Background genes:", nrow(bg_tbl), "\n")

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

# ---- 4. Define the groups to test (the foreground) -------------------------
# Each label in GROUP_COL is one group; later steps run once per group.
lab <- bg_tbl$group
sel <- split(bg_tbl$id[!is.na(lab)], gsub("[^A-Za-z0-9_.-]", "_", lab[!is.na(lab)]))
stopifnot("No group labels found in the background genes" = length(sel) > 0)
cat("Genes per group:", paste(names(sel), lengths(sel), sep = " = ", collapse = " | "),
    "| background =", length(background), "\n")

# ---- 5. Helper: filter and save one result ---------------------------------
ratio    <- function(x) vapply(strsplit(x, "/"), function(z) as.numeric(z[1]) / as.numeric(z[2]), numeric(1))
readable <- function(obj) tryCatch(setReadable(obj, OrgDb, "ENTREZID"), error = function(e) obj)
save_plot <- function(name, plot, w = 9, h = 7)                          # a failed plot is skipped, not fatal
  tryCatch(ggsave(file.path(OUTDIR, "plots", name), plot, width = w, height = h, dpi = 200),
           error = function(e) message("Plot skipped (", name, "): ", conditionMessage(e)))
final_objs <- list()

process <- function(res, label, n_genes, is_go) {
  r <- res@result
  r$FoldEnrichment <- ratio(r$GeneRatio) / ratio(r$BgRatio)               # GeneRatio / BgRatio
  r$RichFactor     <- r$Count / as.numeric(sub("/.*", "", r$BgRatio))     # selected genes / genes of the term in the background
  res@result <- r
  write.csv(readable(res)@result, file.path(OUTDIR, "tables", paste0(label, "_all.csv")), row.names = FALSE)

  pass <- r$p.adjust < TERM_FDR & r$FoldEnrichment >= TERM_FE & r$Count >= TERM_MIN_COUNT
  final <- res; final@result <- r[pass, ]; n_final <- 0
  if (sum(pass) > 0) {
    write.csv(readable(final)@result, file.path(OUTDIR, "tables", paste0(label, "_passing.csv")), row.names = FALSE)
    if (is_go && sum(pass) > 1) final <- clusterProfiler::simplify(final, cutoff = SIMPLIFY_CUT, by = "p.adjust", select_fun = min)
    final <- readable(final); n_final <- nrow(final@result)
    write.csv(final@result, file.path(OUTDIR, "tables", paste0(label, "_final.csv")), row.names = FALSE)
    final_objs[[label]] <<- final
    save_plot(paste0(label, "_dotplot.png"), dotplot(final, showCategory = 20, title = label))
  }
  cat(label, ": tested", nrow(r), "| passing", sum(pass), "| final", n_final, "\n")
  data.frame(Analysis = label, SelectedGenes = n_genes, BackgroundGenes = length(background),
             TermsTested = nrow(r), TermsPassing = sum(pass), TermsFinal = n_final)
}

# ---- 6. Run GO and KEGG for each group -------------------------------------
summary_rows <- list()
for (grp in names(sel)) {
  genes <- intersect(unique(map$ENTREZID[map$src %in% sel[[grp]]]), background)
  if (length(genes) < 3) { cat(grp, ": fewer than 3 mapped genes, skipped\n"); next }

  ego <- enrichGO(gene = genes, universe = background, OrgDb = OrgDb, keyType = "ENTREZID", ont = ONTOLOGY,
                  pAdjustMethod = "BH", pvalueCutoff = 1, qvalueCutoff = 1, minGSSize = GS_MIN, maxGSSize = GS_MAX)
  if (!is.null(ego) && nrow(ego@result) > 0)
    summary_rows[[paste0("GO_", grp)]] <- process(ego, paste0("ORA_GO", ONTOLOGY, "_", grp), length(genes), TRUE)

  if (RUN_KEGG) {
    kk <- tryCatch(enrichKEGG(gene = genes, universe = background, organism = KEGG_ORG, keyType = "ncbi-geneid",
                              pAdjustMethod = "BH", pvalueCutoff = 1, qvalueCutoff = 1,
                              minGSSize = GS_MIN, maxGSSize = GS_MAX, use_internal_data = FALSE),
                   error = function(e) { message("KEGG failed: ", conditionMessage(e)); NULL })
    if (!is.null(kk) && nrow(kk@result) > 0)
      summary_rows[[paste0("KEGG_", grp)]] <- process(kk, paste0("ORA_KEGG_", grp), length(genes), FALSE)
  }
}

# ---- 7. Additional plots ---------------------------------------------------
# Bar plot and gene-concept network: one per GO result (dot plots were saved in step 6)
for (label in grep("^ORA_GO", names(final_objs), value = TRUE)) {
  obj <- final_objs[[label]]
  save_plot(paste0(label, "_barplot.png"),  barplot(obj, showCategory = 20))             # gene count per term
  save_plot(paste0(label, "_cnetplot.png"), cnetplot(obj, showCategory = 5))             # terms linked to their genes
}

# Enrichment maps: one map per group, for GO and for KEGG, then all groups side by side
emap_panel <- function(obj, title)                                       # a map that cannot be drawn becomes a text panel
  tryCatch(emapplot(pairwise_termsim(obj), showCategory = min(nrow(obj@result), TOP_TERMS)) + labs(title = title),
           error = function(e) ggplot() + theme_void() + labs(title = title, subtitle = paste("No map:", conditionMessage(e))))
for (db in c("ORA_GO", "ORA_KEGG")) {
  labels <- grep(paste0("^", db), names(final_objs), value = TRUE)
  if (length(labels) == 0) next
  panels <- lapply(labels, function(l) emap_panel(final_objs[[l]], sub("^ORA_", "", l)))
  for (i in seq_along(labels)) save_plot(paste0(labels[i], "_emapplot.png"), panels[[i]])
  if (length(labels) > 1 && requireNamespace("patchwork", quietly = TRUE))
    save_plot(paste0(db, "_emapplot_all_groups.png"),
              patchwork::wrap_plots(lapply(panels, function(p) patchwork::wrap_elements(full = p)), nrow = 1),
              w = 9 * length(labels), h = 8)
}

# Compare groups: fold enrichment (colour) and gene count (size) of the final GO terms in every group
go_names <- grep("^ORA_GO", names(final_objs), value = TRUE)
if (length(go_names) > 1) {
  d <- do.call(rbind, lapply(go_names, function(n) {
    x <- final_objs[[n]]@result; x$Group <- sub("^ORA_GO[A-Z]+_", "", n); x }))
  save_plot("ORA_GO_group_comparison.png",
            ggplot(d, aes(Group, reorder(Description, FoldEnrichment), size = Count, fill = FoldEnrichment)) +
              geom_point(shape = 21) + scale_fill_viridis_c() + labs(x = NULL, y = NULL) + theme_bw(), h = 9)
}

# ---- 8. Record settings and versions ---------------------------------------
write.csv(do.call(rbind, summary_rows), file.path(OUTDIR, "tables", "ORA_summary.csv"), row.names = FALSE)
nm <- c("GENE_FILE", "ID_COL", "ID_TYPE", "ORGDB", "GROUP_COL", "ONTOLOGY", "RUN_KEGG", "KEGG_ORG", "GS_MIN", "GS_MAX",
        "TERM_FDR", "TERM_FE", "TERM_MIN_COUNT", "SIMPLIFY_CUT", "TOP_TERMS")
write.csv(data.frame(Setting = nm, Value = vapply(nm, function(n) as.character(get(n)), "")),
          file.path(OUTDIR, "tables", "ORA_settings_used.csv"), row.names = FALSE)
saveRDS(final_objs, file.path(OUTDIR, "ORA_results.rds"))
writeLines(c(paste("Run date:", Sys.Date()),
             if (RUN_KEGG) c("KEGG release:", tryCatch(KEGGREST::keggInfo(KEGG_ORG), error = function(e) "unreachable")),
             capture.output(sessionInfo())), file.path(OUTDIR, "provenance.txt"))
