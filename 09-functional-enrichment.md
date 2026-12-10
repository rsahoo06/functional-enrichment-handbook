# 9. Functional enrichment: ORA and GSEA

**Owner:** Rishika · [Resources and troubleshooting](10-resources.md) · [RNA-seq home](README.md)

## 9.1 Purpose

Functional enrichment summarises a list of genes as biological functions. An experiment often changes hundreds or thousands of genes, and a list of gene names does not show what the cell is doing. Enrichment analysis groups genes by annotation (a GO term or a KEGG pathway, for example "DNA repair") and tests whether a term contains more genes from the group of interest than expected by chance. It does not establish mechanism.

**Example with expression.** RNA-seq of a knockout (KO) and a wild type (WT) gives each gene a log2 expression change (KO vs WT).

- Genes with a positive change (higher in the KO) form one group and genes with a negative change (lower in the KO) form another.
- Each group is tested separately, because up- and down-regulated genes often reflect different biology.
- If many of the up-regulated genes are annotated to "response to DNA damage", that term is enriched in the up-regulated group.

This chapter covers two methods in clusterProfiler. Over-representation analysis (ORA) tests groups of genes that you define. Gene set enrichment analysis (GSEA) forms no groups; it ranks all genes. ORA is described first (sections 9.5 to 9.8) and GSEA after it (section 9.9). Each has its own self-contained script that prepares the table, runs the analysis and draws the plots.

**Terms used in this chapter**

- **Gene ID:** the name of a gene in a database. Ensembl IDs look like `ENSG00000141510`; symbols look like `TP53`. Entrez IDs are numbers (for example `7157`) that clusterProfiler uses internally; the scripts convert to them.
- **Gene set, GO term, KEGG pathway:** a named list of genes that share a function or location, for example "DNA repair". GO (Gene Ontology) and KEGG are databases of such lists.
- **Foreground and background:** the foreground is the genes of interest (for example the up-regulated genes). The background is all genes that could have been selected.
- **Fold enrichment:** how many times more of a term's genes are in the foreground than expected by chance. 1 = as expected, 4 = four times more.
- **p-value and FDR:** a p-value is the probability of a result at least this extreme by chance. Thousands of terms are tested, so p-values are corrected; the corrected value is the adjusted p-value or false discovery rate (FDR). A term is called significant when its adjusted p-value is below a threshold such as 0.05.

## 9.2 ORA and GSEA

**ORA** compares the number of selected genes in a gene set with the number expected by chance. With 20,000 background genes, a 200-gene term and 1,000 selected genes, 10 are expected in the term; observing 40 is a fold enrichment of 4. ORA needs group labels and a background.

**Flexible grouping with ORA.** ORA needs only a list of genes and a background, so any split of the genes works. For example, genes can be split by expression change and by a second measurement such as rNMP enrichment, giving four groups (higher or lower expression, each with enriched or depleted rNMPs), each tested against the same background. The groups are defined by a column of labels that you add to the gene table (section 9.5). GSEA uses a single ranking and cannot represent such groups directly.

**GSEA** ranks all genes by the value, from most positive to most negative. A running score increases at each gene in the set and decreases at each gene outside it. The maximum deviation, normalised across gene sets, is the normalised enrichment score (NES). NES > 0 indicates concentration among the highest-ranked genes; NES < 0, among the lowest-ranked. GSEA needs no selection cutoff and detects small, coordinated shifts.

**Recommendation.** Run both when the gene table supports both. Terms supported by both methods are more reliable. A term found by only one usually reflects the ORA cutoff (ORA only) or a small coordinated shift (GSEA only).

## 9.3 Choosing a database

The database defines the gene sets that are tested. Decide it from the biological question before running the analysis.

| Database | Gene sets | Notes |
|---|---|---|
| GO Biological Process (BP) | Processes (e.g. DNA repair, translation) | Most commonly used. Thousands of overlapping terms; reduced with `simplify()`. **Start here** |
| GO Molecular Function (MF) | Activities (e.g. kinase activity) | Secondary to BP |
| GO Cellular Component (CC) | Locations and complexes (e.g. nucleosome) | Secondary to BP |
| KEGG | Curated pathways (organisms with a KEGG code: `hsa`, `mmu`, `sce`) | Commonly used with GO BP. **Start here.** Fewer, non-hierarchical sets; downloaded at run time (internet required); no `simplify()` |
| Disease Ontology (DO) | Human disease terms | Human only; less common. Provided by the DOSE package; not in the scripts |

Start with GO BP and KEGG. Add MF and CC only if the question concerns molecular activities or location, and DO only for human disease datasets. The scripts run one GO branch at a time (`ONTOLOGY`) and KEGG when `RUN_KEGG <- TRUE`; to run another branch, change `ONTOLOGY` and rerun.

## 9.4 Where to run

Run the scripts in RStudio, on PACE (Phoenix, through Open OnDemand) or on a personal computer.

**PACE (OnDemand).** Connect to the GT VPN, open `ondemand-phoenix.pace.gatech.edu` and select **Interactive Apps, then RStudio**. Launch settings: R 4.5.2 + Bioconductor; charge account `gts-<PI username>` (obtain from the lab; `pace-quota` lists the accounts); quality of service `inferno` or `embers` as the lab specifies; CPU-only, 1 node, 4 cores, 4 GB per core, 2 hours. Cancel the session when finished, because the account is charged while it runs. Upload the scripts and the gene table to PACE storage (the **Files** app); RStudio on a compute node cannot read files on a personal computer. Download the output folder before ending the session.

**Personal computer.** Install R and RStudio Desktop and place the scripts and the gene table in one folder.

In both cases, set the working directory to that folder (`setwd()`) and install the packages once per R version:

```r
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
BiocManager::install(c("clusterProfiler", "enrichplot", "org.Hs.eg.db"), update = FALSE, ask = FALSE)
install.packages(c("patchwork", "ggridges"))   # patchwork: side-by-side enrichment maps; ggridges: GSEA ridge plot
```

Install the annotation package of a non-human organism in the same way (`org.Mm.eg.db`, `org.Sc.sgd.db`). Versions used in the lab for related work: R 4.6.1, clusterProfiler 4.20.0, enrichplot 1.32.0, org.Hs.eg.db 3.23.1.

## 9.5 ORA: the gene table and the background

**Gene table.** ORA needs a table (`.csv`, `.tsv` or `.txt`) with one row per gene and a gene ID. Each gene also needs a group label, which is decided from a number that you have for every gene, for example the difference in expression between two groups.

| gene_id | log2FoldChange | group |
|---|---|---|
| ENSG00000141510 | 1.8 | up |
| ENSG00000012048 | -0.9 | down |
| ENSG00000139618 | 0.1 | *(empty)* |

Here `group` was made from `log2FoldChange`: genes above a cutoff are `up`, genes below the negative cutoff are `down`, and the rest are left empty. The same number is what GSEA uses (section 9.9). GSEA ranks the genes by it continuously, and ORA cuts it into groups with cutoffs. Only the `group` column is read by `09_ora.R`; the number column is there to make the labels.

**Making the labels.** Add the `group` column before running the script, in Excel or in R. The label can be any text, and ORA runs once per label. A gene with an empty label is in no group but stays in the background. For example, two groups from a log2 fold change, using 0.58 (1.5-fold) as an example cutoff:

```r
tbl <- read.csv("gene_table.csv")
tbl$group <- NA
tbl$group[tbl$log2FoldChange >=  0.58] <- "up"
tbl$group[tbl$log2FoldChange <= -0.58] <- "down"
write.csv(tbl, "gene_table.csv", row.names = FALSE)
```

Groups can also combine two numbers, for example rNMP enrichment (`rG.diff`) and expression (`exp.diff.wt`) give four groups:

```r
tbl$group <- NA
tbl$group[tbl$rG.diff > 0 & tbl$exp.diff.wt > 0] <- "Q1"
tbl$group[tbl$rG.diff < 0 & tbl$exp.diff.wt > 0] <- "Q2"
tbl$group[tbl$rG.diff < 0 & tbl$exp.diff.wt < 0] <- "Q3"
tbl$group[tbl$rG.diff > 0 & tbl$exp.diff.wt < 0] <- "Q4"
```

State the direction of the comparison (for example "KO vs WT; positive = higher in KO"). The gene ID can be an Ensembl ID or a symbol (set `ID_TYPE`).

**Background.** The background is the set of genes that could have been selected. ORA expects a term's genes to appear in a group in proportion to the term's share of the background, so the background defines "by chance". The script uses every gene in the table as the background. This means the table should contain only genes that could have been in a group: remove genes that were not detected or not tested before labelling (for example genes with no expression in either condition, or genes with a blank p-value). Using all genes in the genome instead is incorrect, because most tissues express only a subset of the genome and terms for active processes would appear enriched regardless of the treatment. Use the same background for every group and report its size.

## 9.6 ORA: filtering the results

These filters are applied by clusterProfiler or by the script after the test. The values are examples that can be changed.

| Filter | Setting | Example | What it does |
|---|---|---|---|
| Gene-set size | `GS_MIN`, `GS_MAX` | 10 to 500 genes | Sets which gene sets are tested. It changes the number of tests, so it changes every adjusted p-value |
| Adjusted p-value (FDR) | `TERM_FDR` | < 0.01 | Keeps terms unlikely to be chance after correcting for the number of terms tested |
| Fold enrichment | `TERM_FE` | ≥ 2 | Keeps terms with at least this many times more genes than expected |
| Gene count | `TERM_MIN_COUNT` | ≥ 3 | Keeps terms with at least this many genes from the group |
| Redundant GO terms | `SIMPLIFY_CUT` | 0.7 | Merges similar GO terms and keeps the most significant |

The p-value here is calculated by clusterProfiler for each term. It is separate from any gene-level p-value from the expression analysis, which is used, if at all, when labelling the genes. The script also saves the rich factor (the share of a term's background genes that are in the group) for every term, but does not filter on it (section 9.11). Never filter the gene table using the enrichment results.

## 9.7 ORA script (`09_ora.R`)

One script, run from top to bottom. Only the settings block needs editing; each setting is explained in its comments.

```r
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
```

### Step 0. Setup

Loads the packages and the annotation database (`OrgDb`) and creates the output folders: `tables/`, `plots/` and `dropped/` (genes removed, with the reason).

```r
suppressPackageStartupMessages({ library(clusterProfiler); library(enrichplot); library(ggplot2)
                                 library(ORGDB, character.only = TRUE) })
OrgDb <- get(ORGDB)
for (d in c("tables", "plots", "dropped")) dir.create(file.path(OUTDIR, d), recursive = TRUE, showWarnings = FALSE)
```

### Step 1. Read the gene table

Checks that the columns exist, removes Ensembl version suffixes and rows without an ID, and reads the group labels. An ID listed more than once with different labels is ambiguous and all its rows are removed; otherwise the first row is kept.

```r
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
```

### Step 2. Define the background

Sets the background (`bg_tbl`) to every gene in the table.

```r
# ---- 2. Background: genes that could have been selected --------------------
# The background is every gene in the table, so remove genes that could not have been selected
# (for example undetected genes) from the table before running the script.
bg_tbl <- gene_tbl
cat("Background genes:", nrow(bg_tbl), "\n")
```

### Step 3. Map IDs to Entrez

clusterProfiler uses Entrez IDs, so the IDs are converted once with `bitr()` and the same mapping is used for GO and KEGG. Genes that do not map are written to `dropped/unmapped_to_entrez.csv`.

```r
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
```

### Step 4. Define the groups

`sel` is a named list of gene IDs, one entry per label. Later steps run once per group. The console prints the number of genes per group; a group with very few genes returns no terms.

```r
# ---- 4. Define the groups to test (the foreground) -------------------------
# Each label in GROUP_COL is one group; later steps run once per group.
lab <- bg_tbl$group
sel <- split(bg_tbl$id[!is.na(lab)], gsub("[^A-Za-z0-9_.-]", "_", lab[!is.na(lab)]))
stopifnot("No group labels found in the background genes" = length(sel) > 0)
cat("Genes per group:", paste(names(sel), lengths(sel), sep = " = ", collapse = " | "),
    "| background =", length(background), "\n")
```

### Step 5. Helper that filters and saves one result

`process()` adds fold enrichment (`GeneRatio / BgRatio`), saves every tested term (`_all.csv`), keeps the terms that pass the term filters (`_passing.csv`), merges redundant GO terms with `simplify()` (`_final.csv`) and draws a dot plot. A plot that fails is skipped with a message and does not stop the script.

```r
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
```

### Step 6. Run GO and KEGG for each group

`enrichGO()` and `enrichKEGG()` test each group against the background (`universe = background`). `pvalueCutoff = 1` and `qvalueCutoff = 1` keep every tested term so the full result is saved; filtering is done in `process()`. KEGG is downloaded at run time, so its release is recorded in `provenance.txt`. Groups with fewer than 3 mapped genes are skipped.

```r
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
```

## 9.8 ORA: plots and outputs

### Step 7. Plots

A dot plot is saved for every result in Step 6. Step 7 adds a bar plot and a gene-concept network for every GO result, one enrichment map per group (GO and KEGG) with all groups side by side, and, when there is more than one group, a group-comparison dot plot. `TOP_TERMS` sets the maximum number of terms per map. The side-by-side figure needs the `patchwork` package (`install.packages("patchwork")` if it is missing).

| Plot | How to read it | What it conveys | When to show it |
|---|---|---|---|
| Dot plot | One row per term. x axis: gene ratio (share of the group's genes in the term). Size: gene count. Colour: adjusted p-value | Which terms are best supported and by how many genes | Main overview of one group |
| Group-comparison dot plot | Rows are terms, columns are groups. Colour: fold enrichment. Size: gene count. A term in one column is specific to that group | How groups differ | **Main figure whenever there is more than one group** |
| Bar plot | Bar length: gene count; colour: adjusted p-value | Terms ranked by number of genes | Simple alternative to the dot plot; supplement |
| Gene-concept network | Large nodes are terms, small nodes are genes; a gene linked to several terms is shared | Which genes drive a term and which terms overlap | One or a few terms of interest; unreadable with many terms |
| Enrichment map (one per group) | Nodes are terms, edges are shared genes, clusters are themes; size: gene count; colour: adjusted p-value | The themes behind a long list of terms, and how they differ between groups | When more than about 20 terms pass |

Show the dot plot or group-comparison plot as the main figure, the enrichment map when the list is long, and the others as supporting material. Plot the final (simplified) terms, and use the same number of terms and colour scale in plots that are compared.

```r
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
```

### Step 8. Record settings and versions

Saves the summary of every run, the settings used, the final results (`.rds`, for re-plotting without rerunning) and the R and package versions, plus the KEGG release.

```r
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
```

Outputs in `ORA_results/`: `tables/ORA_<GO|KEGG>_<group>_all.csv`, `_passing.csv` and `_final.csv`; `tables/ORA_summary.csv` (genes, background, terms tested, passing and final per run; use it to compare cutoffs); `tables/ORA_settings_used.csv`; `plots/`; `dropped/`; `ORA_results.rds`; `provenance.txt`.

## 9.9 GSEA

GSEA does not need groups or selection cutoffs. It ranks all genes by one number and tests whether the genes of a gene set sit mostly near the top or the bottom of the ranking. It is run with its own script, `09_gsea.R`.

### Input table

GSEA needs a table (`.csv`, `.tsv` or `.txt`) with one row per gene: a gene ID and a number that is positive when a gene is higher in the test group and negative when it is lower.

| gene_id | log2FoldChange |
|---|---|
| ENSG00000141510 | 1.8 |
| ENSG00000012048 | -0.9 |
| ENSG00000139618 | 0.1 |

This is the same number that is cut into groups for ORA (section 9.5). GSEA does not cut it; it ranks all genes from the highest to the lowest number, so it needs no group labels and no cutoffs. The number can be a log2 fold change, the DESeq2 Wald statistic (`stat`), or an rNMP enrichment difference. Flip the sign beforehand if the column is calculated the other way, and never use an unsigned value such as a p-value.

The background is every gene in the table that has a number, so remove genes that were not detected or not tested before running the script; weakly expressed genes have noisy values and can distort a ranking.

### Filtering

The filters are the clusterProfiler ones: gene-set size (`GS_MIN`, `GS_MAX`), the adjusted p-value threshold `GSEA_FDR` (commonly 0.05 to 0.25) and `SIMPLIFY_CUT` for GO. The script prints the number of tied ranking numbers; many ties make the ranking arbitrary.

### Script settings

```r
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
```

### Step 0. Setup

Loads the packages and the annotation database and creates the output folders.

```r
suppressPackageStartupMessages({ library(clusterProfiler); library(enrichplot); library(ggplot2)
                                 library(ORGDB, character.only = TRUE) })
OrgDb <- get(ORGDB)
for (d in c("tables", "plots", "dropped")) dir.create(file.path(OUTDIR, d), recursive = TRUE, showWarnings = FALSE)
```

### Step 1. Read the gene table

Checks that the columns exist, removes Ensembl version suffixes and rows without an ID, and reads the ranking number. For a duplicated ID the row with the largest absolute ranking number is kept.

```r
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
```

### Step 2. Define the background

Sets the background to every gene that has a ranking number. The ranked list is the background.

```r
# ---- 2. Background: genes that could have been ranked ----------------------
# The background is every gene in the table that has a ranking number, so remove genes that could not
# have been ranked (for example undetected genes) from the table before running the script.
bg_tbl <- gene_tbl[!is.na(gene_tbl$value), ]
cat("Background genes:", nrow(bg_tbl), "of", nrow(gene_tbl), "\n")
```

### Step 3. Map IDs to Entrez

Converts the IDs once with `bitr()`; genes that do not map are written to `dropped/unmapped_to_entrez.csv`.

```r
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
```

### Step 4. Rank the genes

One row is kept per Entrez ID (largest absolute ranking number). `geneList` is the named, decreasing vector passed to GSEA, from the highest to the lowest ranking number.

```r
# ---- 4. Rank all background genes ------------------------------------------
r <- bg_tbl[, "id", drop = FALSE]
r$rank <- bg_tbl$value
r <- merge(r[!is.na(r$rank), ], map, by.x = "id", by.y = "src")
r <- r[order(-abs(r$rank)), ]
r <- r[!duplicated(r$ENTREZID), ]                                       # one row per Entrez ID (largest |rank|)
geneList <- sort(setNames(r$rank, r$ENTREZID), decreasing = TRUE)
cat("Ranked genes:", length(geneList), "| tied values:", sum(duplicated(geneList)), "\n")
```

### Step 5. Helper that filters and saves one result

`process()` saves every gene set (`_all.csv`), keeps those with an adjusted p-value below `GSEA_FDR`, merges redundant GO terms with `simplify()`, saves the result (`_final.csv`) and draws a dot plot split by the sign of the normalised enrichment score (NES).

```r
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
```

### Step 6. Run GO and KEGG

`gseGO()` and `gseKEGG()` need no gene selection. The seed is set before each run because the p-values are permutation-based.

```r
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
```

### Step 7. Plots

A dot plot split by the sign of the NES is saved for every result in Step 6. Step 7 adds a running-score plot, a ridge plot, and an enrichment map for each direction (NES > 0 and NES < 0) with the two maps side by side. `TOP_TERMS` sets the maximum number of terms per map; the side-by-side figure needs the `patchwork` package.

| Plot | How to read it | What it conveys | When to show it |
|---|---|---|---|
| Dot plot, split by NES sign | One row per term. Left panel: NES > 0 (higher in the test group). Right panel: NES < 0 (lower). x axis: share of the set's genes in the leading edge. Size: set size. Colour: adjusted p-value | Which processes are higher or lower in the test group | **Main GSEA figure** |
| Running-score plot | Upper curve: running enrichment score along the ranking; its peak is the enrichment score. Marks below: positions of the set's genes. A peak at the left means the set is concentrated among the highest-ranked genes (NES > 0); at the right, among the lowest-ranked | Whether the signal is a broad shift (marks spread over one side) or a few extreme genes (marks in a tight cluster) | One to three key terms |
| Enrichment map (one per direction) | Nodes are terms, edges are shared genes, clusters are themes; size: set size; colour: NES | The themes behind the higher and the lower terms | When many terms are significant |
| Ridge plot | One ridge per term, showing the distribution of ranking values of its leading-edge genes. A ridge shifted right means higher in the test group | Direction and size of the shift for several terms side by side | Comparing terms; supplement |

Show the split dot plot as the main figure and one running-score plot for the term that matters most.

```r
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
```

### Step 8. Record settings and versions

Saves the summary, the settings used, the final results and the R and package versions, plus the KEGG release.

```r
# ---- 8. Record settings and versions ---------------------------------------
write.csv(do.call(rbind, summary_rows), file.path(OUTDIR, "tables", "GSEA_summary.csv"), row.names = FALSE)
nm <- c("GENE_FILE", "ID_COL", "ID_TYPE", "ORGDB", "RANK_COL", "ONTOLOGY", "RUN_KEGG", "KEGG_ORG", "GS_MIN", "GS_MAX", "GSEA_FDR", "SIMPLIFY_CUT", "TOP_TERMS", "SEED")
write.csv(data.frame(Setting = nm, Value = vapply(nm, function(n) as.character(get(n)), "")),
          file.path(OUTDIR, "tables", "GSEA_settings_used.csv"), row.names = FALSE)
saveRDS(final_objs, file.path(OUTDIR, "GSEA_results.rds"))
writeLines(c(paste("Run date:", Sys.Date()),
             if (RUN_KEGG) c("KEGG release:", tryCatch(KEGGREST::keggInfo(KEGG_ORG), error = function(e) "unreachable")),
             capture.output(sessionInfo())), file.path(OUTDIR, "provenance.txt"))
```

Outputs in `GSEA_results/`: `tables/GSEA_<GO|KEGG>..._all.csv` and `_final.csv`; `tables/GSEA_summary.csv`; `tables/GSEA_settings_used.csv`; `plots/`; `dropped/`; `GSEA_results.rds`; `provenance.txt`.

## 9.10 Tuning the cutoffs

The cutoffs in the scripts and in the examples above are example values, not rules. In the analysis from which this chapter was developed they were chosen after several rounds of testing. The right values depend on the number of replicates, depth, the size of the changes and the number of genes in the background, so a new dataset will probably need different values.

1. Fix the biological question and the contrast first.
2. Run at the defaults and record the counts in `ORA_summary.csv` and `GSEA_summary.csv`.
3. Change one cutoff at a time across a sensible range (for example a labelling cutoff of 0.3, 0.58, 1; `TERM_FE` 1.5, 2, 3). For example, repeat ORA at expression-change cutoffs of 0.1, 0.3, 0.58 and 1.0 (log2) and compare which terms remain.
4. Treat terms that persist across the range as robust and terms found at one setting only as fragile.
5. Choose the final values before interpreting individual terms. Do not adjust cutoffs to obtain a particular term. Report every cutoff (`*_settings_used.csv` records them).

## 9.11 Interpreting results

**ORA.** Let N be the number of background genes with an annotation, M the number annotated to the term, n the number of selected genes with an annotation, and k the number of those annotated to the term.

| Column | Definition | Meaning |
|---|---|---|
| `GeneRatio` | k / n | Share of the selected genes in the term |
| `BgRatio` | M / N | Share of the background in the term; the proportion expected by chance |
| `Count` | k | Selected genes in the term |
| `FoldEnrichment` | `GeneRatio` / `BgRatio` | How many times more common the term is than expected |
| `RichFactor` | k / M | Share of the term's background genes that were selected |
| `pvalue` | One-sided hypergeometric test | Not corrected for the number of terms |
| `p.adjust` | Benjamini-Hochberg correction across all terms tested | Report this, not `pvalue` |

A small `p.adjust` with a fold enrichment near 1 is statistically detectable but of little biological interest.

**GSEA.** `setSize` is the number of genes of the set in the ranked list. `NES` is the enrichment score normalised for set size: positive means concentration among the highest-ranked genes (higher in the test group), negative among the lowest-ranked, and a larger absolute value is stronger. `pvalue` and `p.adjust` are permutation-based and BH-corrected. `core_enrichment` lists the leading-edge genes that drive the signal.

**Checks.** Confirm the direction (NES > 0 matches the intended group) with a gene of known behaviour. Record the numbers of background, selected and ranked genes; a very small or very large selected set indicates a threshold or filtering problem. Inspect the genes behind the top terms, not only the term names.

## 9.12 Limitations

- **Background:** an incorrect background causes false enrichment of whole categories (section 9.5).
- **Detectability:** weakly measured genes have noisy values and enter selected lists disproportionately. Remove undetected genes from the table before the analysis and check that terms hold when the cutoffs are changed.
- **Gene length (RNA-seq):** long genes are more often significant, favouring terms rich in long genes. Compare lengths of selected and background genes; consider goseq.
- **Redundancy and gene families:** one finding can appear as many terms, and one tandem family can drive a term. Use `simplify()` and inspect the genes.
- **Annotation bias:** well-studied genes have more annotations. Prefer specific terms.
- **Multiple testing:** FDR is controlled within a run, not across runs. Report the number of runs and prefer terms found by both ORA and GSEA.
- **Association, not mechanism:** state findings as "enriched for genes annotated to X" and test mechanisms directly.

## 9.13 Troubleshooting

- **Most IDs fail to map:** wrong `ID_TYPE`, or version suffixes. Check `dropped/unmapped_to_entrez.csv`.
- **ORA returns no terms:** too few selected genes or too strict a cutoff. Check the genes-per-group counts printed in Step 4 of the ORA script.
- **GSEA warns about ties:** many genes share a ranking value. Check the tie count and that undetected genes were removed from the table.
- **GSEA results change between runs:** seed not set. Use `SEED`.
- **KEGG fails:** no network or server busy. Retry later; GO runs independently.
- **Warning `Arguments in ... must be used ... by = "Count"` when drawing the bar plot:** a version message from `enrichplot` and `ggplot2`. The bar plot is still saved.
- **A plot is missing:** the console prints "Plot skipped" with the reason (for example too few terms for an enrichment map).

## 9.14 Reporting

Record: R, clusterProfiler and annotation package versions; KEGG release; contrast and direction; selection rule; background and filter; ranking value; gene-set size limits; FDR thresholds; seed.

> Over-representation analysis of GO Biological Process terms was performed with clusterProfiler [version] on genes assigned to groups by [grouping criteria and cutoffs] (n = [genes per group]), against a background of [n] genes ([background definition and any filtering of the table]). Gene set enrichment analysis ranked all [n] background genes by [value or statistic] (seed [s]). Gene sets of [10 to 500] genes were tested. P-values were adjusted by the Benjamini-Hochberg method; ORA terms with FDR < [0.01], fold enrichment ≥ [2] and at least [3] selected genes were retained, and redundant GO terms were reduced with `simplify()` (Wang similarity, cutoff [0.7]).

## 9.15 References

- clusterProfiler documentation: <https://www.bioconductor.org/packages/release/bioc/html/clusterProfiler.html>
- Wu T, et al. clusterProfiler 4.0: a universal enrichment tool for interpreting omics data. *The Innovation* 2021.
- Subramanian A, et al. Gene set enrichment analysis: a knowledge-based approach for interpreting genome-wide expression profiles. *PNAS* 2005.
- Young MD, et al. Gene ontology analysis for RNA-seq: accounting for selection bias. *Genome Biology* 2010.
- Love MI, Huber W, Anders S. Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2. *Genome Biology* 2014.

*Maintainer: Rishika.*
