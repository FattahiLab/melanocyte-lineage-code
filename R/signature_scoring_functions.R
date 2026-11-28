# Reference cluster signatures -> module scores in query datasets.
# Extracted verbatim from the revision working notebook; used by Figure_S8.Rmd.

## =============================================================================
## Reference cluster signatures -> module scores in query datasets -> one heatmap
##
##  reference.signatures()        FindAllMarkers once on the reference, then keep every
##                                gene that passes marker-quality filters (not a fixed top 100)
##  cluster.signature.scoring()   score one query with those signatures (AddModuleScore);
##                                same call style as before, returns the query
##  signature.score.heatmap()     rows = reference signatures, columns = query datasets
##                                (or dataset: cluster), fill = mean module score
##
## All objects are expected to use the same gene naming (human symbols, the "_hsg" objects).
## Needs: Seurat, ComplexHeatmap, circlize.
## =============================================================================
suppressPackageStartupMessages({ library(Seurat); library(ComplexHeatmap); library(circlize) })

## ---- 0. Genes to keep out of signatures --------------------------------------------------------
# Returns, for each gene, the category it is excluded for ("" = keep). Human symbols; mouse
# symbols are matched case-insensitively. Categories:
#   ribosomal        RPL*/RPS*/RPLP*, and mitochondrial ribosomal MRPL*/MRPS*
#   mitochondrial    MT- genes
#   cell_cycle       Seurat's S and G2/M genes (cc.genes.updated.2019) plus other proliferation /
#                    chromatin genes (CCND1, STMN1, HMGN2, H2AZ1, TUBA1B, histones, ...)
#   heat_shock       HSP* chaperones and DNAJ* co-chaperones
#   immediate_early  dissociation / stress response genes (FOS, JUN, EGR1, ATF3, ...).
#                    EGR2 (KROX20, the myelinating Schwann cell regulator) is deliberately NOT included.
CELL_CYCLE_EXTRA <- c("CCND1", "CCND2", "STMN1", "HMGN2", "HMGB1", "HMGB2", "HMGB3", "H2AZ1", "H2AFZ",
                      "H2AZ2", "H2AFV", "TUBA1B", "TUBB", "TUBB4B", "TUBA1C", "CKS1B", "CKS2", "PTTG1",
                      "CDKN3", "CDK1", "CCNA2", "CCNB1", "CCNB2", "CCNE1", "CCNE2", "MCM2", "MCM3",
                      "MCM4", "MCM5", "MCM6", "MCM7", "TYMS", "DUT", "RRM1", "RRM2", "PCLAF", "MKI67",
                      "TOP2A", "BIRC5", "UBE2C", "UBE2S", "CENPF", "CENPA", "CENPE", "CENPU", "ZWINT",
                      "NUSAP1", "PRC1", "ASPM", "KIF11", "KIF20A", "KIF22", "KIF2C", "KIF23", "KIF4A",
                      "SMC2", "SMC4", "H1-2", "H1-4", "H1-5", "H1F0", "HIST1H4C")
IMMEDIATE_EARLY <- c("FOS", "FOSB", "FOSL1", "FOSL2", "JUN", "JUNB", "JUND", "EGR1", "EGR3", "EGR4",
                     "IER2", "IER3", "IER5", "IER5L", "ATF3", "NR4A1", "NR4A2", "NR4A3", "DUSP1",
                     "DUSP6", "ZFP36", "ZFP36L1", "BTG2", "KLF2", "KLF4", "KLF6", "CCN1", "CYR61",
                     "PPP1R15A", "GADD45B", "GADD45G", "SOCS3", "MYC", "ARC", "NPAS4", "SRF", "CEBPD")
exclusion.category <- function(genes, categories = c("ribosomal", "mitochondrial", "cell_cycle",
                                                      "heat_shock", "immediate_early"),
                               extra = NULL, keep = NULL) {
  G <- toupper(genes)
  cc <- unique(c(toupper(unlist(Seurat::cc.genes.updated.2019)), CELL_CYCLE_EXTRA))
  rules <- list(
    ribosomal       = grepl("^RP[SL]\\d+[A-Z]?\\d*$|^RPLP\\d$|^RPSA$|^MRP[SL]\\d+", G),
    mitochondrial   = grepl("^MT-", G),
    cell_cycle      = G %in% cc | grepl("^HIST\\d|^H2A[CW]|^H2B[CU]|^H3C\\d|^H4C\\d|^H1-\\d", G),
    heat_shock      = grepl("^HSPA\\d|^HSPB\\d|^HSPD\\d|^HSPE\\d|^HSPH\\d|^HSP90|^DNAJ", G),
    immediate_early = G %in% IMMEDIATE_EARLY)
  out <- rep("", length(genes))
  for (k in rev(intersect(names(rules), categories))) out[rules[[k]]] <- k
  if (length(extra)) out[G %in% toupper(extra)] <- "user_excluded"
  if (length(keep))  out[G %in% toupper(keep)]  <- ""
  out
}

## ---- 1. Signatures from the reference -----------------------------------------------------
# A gene joins a cluster's signature if, in FindAllMarkers:
#   adjusted p < max.p.adj, avg_log2FC >= min.log2FC, detected in >= min.pct.in of the
#   cluster's cells, and pct.1 - pct.2 >= min.pct.diff (expressed clearly more often in the
#   cluster than in the rest).
# exclusive = TRUE gives each gene to the ONE cluster where its log2FC is highest, so
# signatures don't share genes (shared genes blur the comparison between related types).
# Genes are ranked by log2FC x (pct.1 - pct.2); signatures are capped at max.genes.
# `genes.keep`: restrict to genes present in every query (pass the shared gene list), so
# every dataset is scored with exactly the same genes.
reference.signatures <- function(reference, reference.grouping, reference.assay = "RNA",
                                 markers.df = NULL, genes.keep = NULL,
                                 max.p.adj = 0.01, min.log2FC = 1, min.pct.in = 0.25,
                                 min.pct.diff = 0.2, exclusive = TRUE,
                                 max.genes = 200, min.genes = 10,
                                 DE.min.pct = 0.1, DE.logfc.threshold = 0.25,
                                 max.cells.per.ident = 2000, seed = 1,
                                 exclude = c("ribosomal", "mitochondrial", "cell_cycle",
                                             "heat_shock", "immediate_early"),
                                 exclude.genes = NULL, keep.genes = NULL) {
  # exclude: categories from exclusion.category() to keep out of the signatures (character(0) = none)
  # exclude.genes / keep.genes: extra genes to drop / genes to rescue from the categories
  # The filter is applied to an existing marker table too, so saved results can be re-filtered
  # without rerunning FindAllMarkers: reference.signatures(NULL, NULL, markers.df = old$markers)
  if (is.null(markers.df)) {
    Idents(reference) <- reference.grouping
    DefaultAssay(reference) <- reference.assay
    message("FindAllMarkers on ", nlevels(Idents(reference)), " reference groups (",
            max.cells.per.ident, " cells max per group)")
    markers.df <- FindAllMarkers(reference, only.pos = TRUE, min.pct = DE.min.pct,
                                 logfc.threshold = DE.logfc.threshold,
                                 max.cells.per.ident = max.cells.per.ident, random.seed = seed,
                                 verbose = FALSE)
  }
  m <- markers.df
  m$cluster <- as.character(m$cluster)
  m$pct.diff <- m$pct.1 - m$pct.2
  m$rank.score <- m$avg_log2FC * m$pct.diff
  good <- m$p_val_adj < max.p.adj & m$avg_log2FC >= min.log2FC &
          m$pct.1 >= min.pct.in & m$pct.diff >= min.pct.diff
  if (!is.null(genes.keep)) good <- good & m$gene %in% genes.keep
  m$excluded <- exclusion.category(m$gene, exclude, extra = exclude.genes, keep = keep.genes)
  m$passes_before_exclusion <- good
  if (any(good & m$excluded != "")) {
    message("Excluded from signatures (passing gene-cluster pairs, unique genes):")
    ex <- m[good & m$excluded != "", ]
    print(data.frame(category = names(table(ex$excluded)), pairs = as.vector(table(ex$excluded)),
                     genes = as.vector(tapply(ex$gene, ex$excluded, function(x) length(unique(x))))), row.names = FALSE)
  }
  good <- good & m$excluded == ""
  m$passes <- good
  g <- m[good, ]
  if (exclusive) {                                       # each gene to its strongest cluster
    g <- g[order(g$gene, -g$avg_log2FC), ]
    g <- g[!duplicated(g$gene), ]
  }
  sigs <- lapply(split(g, g$cluster), function(d) head(d$gene[order(-d$rank.score)], max.genes))
  all_groups <- unique(m$cluster)
  sigs <- sigs[intersect(all_groups, names(sigs))]
  n <- lengths(sigs)
  summary <- data.frame(cluster = all_groups,
                        markers_tested = as.vector(table(factor(m$cluster, all_groups))),
                        excluded = as.vector(table(factor(m$cluster[m$passes_before_exclusion & m$excluded != ""], all_groups))),
                        passing = as.vector(table(factor(m$cluster[good], all_groups))),
                        in_signature = as.vector(n[all_groups]))
  summary$in_signature[is.na(summary$in_signature)] <- 0
  print(summary, row.names = FALSE)
  small <- names(n)[n < min.genes]
  if (length(small)) warning("Signatures with fewer than ", min.genes, " genes: ",
                             paste0(small, " (", n[small], ")", collapse = ", "),
                             ". Loosen the filters or treat these scores with caution.")
  missing <- setdiff(all_groups, names(sigs))
  if (length(missing)) warning("No genes passed for: ", paste(missing, collapse = ", "))
  list(signatures = sigs, markers = m, summary = summary,
       params = list(max.p.adj = max.p.adj, min.log2FC = min.log2FC, min.pct.in = min.pct.in,
                     min.pct.diff = min.pct.diff, exclusive = exclusive, max.genes = max.genes,
                     exclude = exclude, exclude.genes = exclude.genes, keep.genes = keep.genes))
}

## ---- 2. Score one query --------------------------------------------------------------------
# method = "AddModuleScore": Seurat module score (signature mean minus expression-matched control
#          genes). Control genes are chosen from the whole object, so scores shift with what
#          else is in the dataset.
# method = "AUCell": rank-based. Genes are ranked within each cell, and the score is the area
#          under the recovery curve of the signature genes among the cell's top `aucMaxRank`
#          genes. A cell's score depends only on that cell, never on the other cells.
#          For scores comparable across datasets, rank every dataset over the SAME genes
#          (`universe`, e.g. the genes shared by all queries) with the same aucMaxRank.
# Columns are prefixed "sig_" (AddModuleScore) or "auc_" (AUCell), so both can coexist.
cluster.signature.scoring <- function(query, reference = NULL, reference.grouping = NULL,
                                      query.grouping = NULL, query.assay = NULL,
                                      signatures = NULL, method = c("AddModuleScore", "AUCell"),
                                      universe = NULL, aucMaxRank = NULL, aucMaxRank.frac = 0.05,
                                      block.size = 5000, seed = 1, plot = TRUE, ...) {
  method <- match.arg(method)
  query.assay <- query.assay %||% DefaultAssay(query)
  if (is.null(signatures)) {
    if (is.null(reference) || is.null(reference.grouping)) stop("Give `signatures`, or `reference` and `reference.grouping`")
    signatures <- reference.signatures(reference, reference.grouping, genes.keep = rownames(query[[query.assay]]), ...)
  }
  sigs <- if (is.list(signatures) && !is.null(signatures$signatures)) signatures$signatures else signatures
  genes_avail <- rownames(query[[query.assay]])
  if (method == "AUCell" && !is.null(universe)) genes_avail <- intersect(genes_avail, universe)
  sigs <- lapply(sigs, intersect, genes_avail)
  lost <- names(sigs)[lengths(sigs) == 0]
  if (length(lost)) { warning("No signature genes in the query for: ", paste(lost, collapse = ", ")); sigs <- sigs[lengths(sigs) > 0] }

  prefix <- if (method == "AUCell") "auc_" else "sig_"
  clean <- paste0(prefix, gsub("[^A-Za-z0-9]+", "_", names(sigs)))
  query@meta.data[intersect(clean, colnames(query@meta.data))] <- NULL   # drop old scores if re-run

  if (method == "AddModuleScore") {
    # AddModuleScore appends a number to each name; name them ourselves afterwards
    tmp <- AddModuleScore(query, features = unname(sigs), assay = query.assay, name = "TMPSIG", seed = seed)
    sc <- tmp[[paste0("TMPSIG", seq_along(sigs))]]
  } else {
    obj <- tryCatch(JoinLayers(query, assay = query.assay), error = function(e) query)
    counts <- LayerData(obj, assay = query.assay, layer = "counts")
    if (!is.null(universe)) counts <- counts[intersect(rownames(counts), universe), , drop = FALSE]
    maxRank <- aucMaxRank %||% ceiling(aucMaxRank.frac * nrow(counts))
    message("AUCell: ranking ", nrow(counts), " genes per cell, aucMaxRank = ", maxRank)
    sc <- aucell_scores(counts, sigs, maxRank, block.size = block.size, seed = seed)
    query@misc$aucell_params <- list(n_genes_ranked = nrow(counts), aucMaxRank = maxRank)
  }
  sc <- as.data.frame(sc)
  colnames(sc) <- clean; rownames(sc) <- colnames(query)
  query <- AddMetaData(query, sc)
  query@misc$signature_columns <- setNames(clean, names(sigs))            # latest run (used by default)
  query@misc$signature_columns_by_method[[method]] <- setNames(clean, names(sigs))

  if (plot) {
    grp <- if (is.null(query.grouping)) as.character(Idents(query)) else as.character(query[[query.grouping, drop = TRUE]])
    M <- do.call(rbind, lapply(split(sc, grp), colMeans))                # groups x signatures
    colnames(M) <- names(sigs)
    draw(Heatmap(t(M), name = paste0("Mean\n", method), cluster_rows = FALSE, cluster_columns = FALSE,
                 row_names_side = "left", column_title = deparse(substitute(query)),
                 col = colorRamp2(c(min(M), mean(range(M)), max(M)), c("darkblue", "white", "firebrick"))))
  }
  query
}

# AUCell in blocks of cells, so the dense ranking matrix never covers the whole dataset at once
aucell_scores <- function(counts, sigs, aucMaxRank, block.size = 5000, seed = 1) {
  if (!requireNamespace("AUCell", quietly = TRUE)) stop("Install AUCell: BiocManager::install('AUCell')")
  blocks <- split(seq_len(ncol(counts)), ceiling(seq_len(ncol(counts)) / block.size))
  out <- lapply(seq_along(blocks), function(b) {
    set.seed(seed + b)                                                    # AUCell breaks ties at random
    rk <- AUCell::AUCell_buildRankings(counts[, blocks[[b]], drop = FALSE], plotStats = FALSE, verbose = FALSE)
    auc <- AUCell::AUCell_calcAUC(sigs, rk, aucMaxRank = aucMaxRank, verbose = FALSE)
    t(AUCell::getAUC(auc))[, names(sigs), drop = FALSE]
  })
  do.call(rbind, out)
}

## ---- 2b. Calibrate against the reference's own cells -------------------------------------------
# Scores the reference with its own signatures (same method and settings as the queries) and
# records, for each signature k:
#   self = mean score of reference cells of cluster k        (the "best achievable" score)
#   base = median of the other clusters' mean scores on k    (what a non-member typically gets)
# normalize.signature.means() then rescales query means:
#   "minmax": (score - base) / (self - base)   1 = like the reference cells of k, 0 = like non-members
#   "ratio":  score / self                      fraction of the reference self-score
# Use EXACTLY the same scoring settings as for the queries (method, universe, aucMaxRank), or the
# reference and query scores are on different scales.
signature.reference.calibration <- function(reference, signatures, reference.grouping,
                                            method = c("AUCell", "AddModuleScore"),
                                            reference.assay = "RNA", universe = NULL,
                                            aucMaxRank = NULL, aucMaxRank.frac = 0.05,
                                            max.cells.per.group = 2000, seed = 1) {
  method <- match.arg(method)
  if (method == "AddModuleScore")
    warning("AddModuleScore depends on what else is in each dataset, so a mixed reference and a glia-only query ",
            "are not on the same scale and normalised values will be biased (usually downward). Prefer AUCell.")
  sig_names <- if (is.list(signatures) && !is.null(signatures$signatures)) names(signatures$signatures) else names(signatures)
  grp <- as.character(reference[[reference.grouping, drop = TRUE]])
  missing <- setdiff(sig_names, unique(grp))
  if (length(missing)) stop("Signatures with no matching reference group in '", reference.grouping, "': ",
                            paste(missing, collapse = ", "))
  set.seed(seed)                                                # cap cells per group to keep it fast
  cells <- unlist(lapply(split(colnames(reference), grp), function(x) if (length(x) > max.cells.per.group) sample(x, max.cells.per.group) else x))
  ref <- subset(reference, cells = cells)
  ref <- cluster.signature.scoring(ref, signatures = signatures, method = method, query.assay = reference.assay,
                                   universe = universe, aucMaxRank = aucMaxRank, aucMaxRank.frac = aucMaxRank.frac,
                                   seed = seed, plot = FALSE)
  sc_cols <- ref@misc$signature_columns_by_method[[method]]
  sc <- ref[[unname(sc_cols)]]; colnames(sc) <- names(sc_cols)
  g <- as.character(ref[[reference.grouping, drop = TRUE]])
  means <- do.call(rbind, lapply(split(sc, g), colMeans))[, sig_names, drop = FALSE]   # groups x signatures
  self <- setNames(sapply(sig_names, function(k) means[k, k]), sig_names)
  base <- setNames(sapply(sig_names, function(k) stats::median(means[setdiff(rownames(means), k), k])), sig_names)
  if (any(self <= base)) warning("Signatures whose own cells don't outscore other clusters: ",
                                 paste(sig_names[self <= base], collapse = ", "))
  print(round(rbind(self = self, base = base), 3))
  list(method = method, self = self, base = base, group_means = means,
       params = list(universe_size = if (is.null(universe)) NA else length(universe),
                     aucMaxRank = ref@misc$aucell_params$aucMaxRank, reference.grouping = reference.grouping))
}

# Rescale a signatures x columns matrix of mean scores with a calibration
normalize.signature.means <- function(M, calibration, normalize = c("minmax", "ratio")) {
  normalize <- match.arg(normalize)
  k <- rownames(M)
  if (!all(k %in% names(calibration$self))) stop("Calibration lacks signatures: ", paste(setdiff(k, names(calibration$self)), collapse = ", "))
  if (normalize == "ratio") return(M / calibration$self[k])
  (M - calibration$base[k]) / (calibration$self[k] - calibration$base[k])
}

## ---- 3. One heatmap across all query datasets ---------------------------------------------------
# query.list: named list of scored queries. group.by: NULL = one column per dataset (all cells),
# or a metadata column to split each dataset into dataset: cluster columns.
# scale: "column" = z-score the signatures within each column (asks: which reference type is
#        this population most like? the main question, and robust to AddModuleScore's
#        dataset-specific baseline); "row" = z-score each signature across columns;
#        "none" = raw mean scores.
# calibration: output of signature.reference.calibration(); when given, mean scores are rescaled
#   (normalize = "minmax" or "ratio") before plotting, and show.reference = TRUE adds the reference
#   clusters themselves as the first columns (diagonal = 1 by construction) as a benchmark.
signature.score.heatmap <- function(query.list, signatures, group.by = NULL, method = NULL,
                                    scale = c("column", "row", "none"),
                                    calibration = NULL, normalize = c("minmax", "ratio"),
                                    show.reference = TRUE,
                                    column.groups = NULL, row.order = NULL,
                                    show.values = TRUE, title = "Reference signature scores") {
  scale <- match.arg(scale); normalize <- match.arg(normalize)
  if (!is.null(calibration)) {
    if (!is.null(method) && method != calibration$method) stop("calibration was made with method '", calibration$method, "', not '", method, "'")
    method <- method %||% calibration$method
  }
  sig_names <- if (is.list(signatures) && !is.null(signatures$signatures)) names(signatures$signatures) else names(signatures)
  cols <- list()
  if (!is.null(calibration) && show.reference)
    for (g in rownames(calibration$group_means)) cols[[paste0("Reference: ", g)]] <- calibration$group_means[g, sig_names]
  for (nm in names(query.list)) {
    q <- query.list[[nm]]
    sc_cols <- if (is.null(method)) q@misc$signature_columns else q@misc$signature_columns_by_method[[method]]
    if (is.null(sc_cols)) stop(nm, " has not been scored", if (!is.null(method)) paste0(" with method '", method, "'"),
                               "; run cluster.signature.scoring() first")
    sc <- q[[unname(sc_cols)]]; colnames(sc) <- names(sc_cols)
    grp <- if (is.null(group.by)) rep(nm, ncol(q)) else paste0(nm, ": ", q[[group.by, drop = TRUE]])
    for (g in unique(grp)) cols[[g]] <- colMeans(sc[grp == g, , drop = FALSE])[sig_names]
  }
  M <- do.call(cbind, cols)                                   # signatures x columns
  rownames(M) <- sig_names
  if (!is.null(row.order)) M <- M[intersect(row.order, rownames(M)), , drop = FALSE]
  raw <- M
  if (!is.null(calibration)) M <- normalize.signature.means(M, calibration, normalize)
  if (scale == "column") M <- scale(M)
  if (scale == "row") M <- t(scale(t(M)))
  M[!is.finite(M)] <- 0
  lim <- max(abs(M))
  if (!is.null(calibration) && show.reference && !is.null(column.groups)) column.groups <- c(Reference = "Reference", column.groups)
  split_cols <- if (!is.null(column.groups)) factor(column.groups[sub(": .*", "", colnames(M))],
                                                    levels = unique(column.groups)) else NULL
  legend_name <- switch(scale, column = "z-score\n(within\ncolumn)", row = "z-score\n(within\nrow)",
                        none = if (is.null(calibration)) paste0("Mean\n", method %||% "score")
                               else if (normalize == "minmax") "Relative to\nreference\n(0 = non-member,\n1 = member)"
                               else "Fraction of\nreference\nself-score")
  cell_fun <- if (show.values) function(j, i, x, y, w, h, fill)
    grid::grid.text(sprintf("%.2f", if (abs(M[i, j]) < 0.005) 0 else M[i, j]), x, y, gp = grid::gpar(fontsize = 7)) else NULL
  ht <- Heatmap(M, name = legend_name,
                col = colorRamp2(c(-lim, 0, lim), c("darkblue", "white", "firebrick")),
                cluster_rows = FALSE, cluster_columns = FALSE, row_names_side = "left",
                column_split = split_cols, column_title = if (is.null(split_cols)) NULL else "%s",
                cell_fun = cell_fun,
                row_title = "Reference signatures", column_names_rot = 45)
  draw(ht, column_title = title)
  invisible(list(heatmap = ht, values = M, raw = raw))
}

## ---- helpers ----------------------------------------------------------------
get_counts <- function(obj, assay = "RNA") {
  obj <- tryCatch(JoinLayers(obj, assay = assay), error = function(e) obj)
  tryCatch(LayerData(obj, assay = assay, layer = "counts"),
           error = function(e) GetAssayData(obj, assay = assay, slot = "counts"))
}
# Mouse symbols -> human symbols, strict one-to-one orthologs only
mouse_to_human <- function(counts) {
  map <- as.data.frame(babelgene::orthologs(genes = rownames(counts), species = "mouse", human = FALSE))
  map <- map[!is.na(map$symbol) & !is.na(map$human_symbol), c("symbol", "human_symbol")]
  map <- map[!map$symbol %in% map$symbol[duplicated(map$symbol)] &
             !map$human_symbol %in% map$human_symbol[duplicated(map$human_symbol)], ]
  out <- counts[map$symbol, , drop = FALSE]
  rownames(out) <- map$human_symbol
  message("   ", nrow(out), " of ", nrow(counts), " mouse genes mapped one-to-one")
  out
}

seurat_mouse_to_human <- function(obj, assay = "RNA", keep_reductions = TRUE) {
  counts <- get_counts(obj, assay = assay)
  if (mean(grepl("^ENSMUSG", rownames(counts))) > 0.5) stop("Gene names look like Ensembl IDs; convert them to mouse symbols first")
  counts_h <- mouse_to_human(counts)
  meta <- obj[[]]
  meta[c("nCount_RNA", "nFeature_RNA")] <- NULL                # recomputed on the kept genes
  new <- CreateSeuratObject(counts = counts_h, meta.data = meta, assay = assay)
  new <- NormalizeData(new, verbose = FALSE)
  if (keep_reductions) {
    for (r in Reductions(obj)) {                               # coordinates only; gene loadings no longer apply
      emb <- Embeddings(obj, r)[colnames(new), , drop = FALSE]
      new[[r]] <- CreateDimReducObject(embeddings = emb, key = Key(obj[[r]]), assay = assay)
    }
  }
  Idents(new) <- Idents(obj)[colnames(new)]
  new
}
