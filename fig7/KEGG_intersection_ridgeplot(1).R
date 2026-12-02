# ============================================================
options(stringsAsFactors = FALSE, timeout = 600)

# 1. Settings ------------------------------------------------
workdir <- "C:/Users/Administrator/Desktop/toxicityML/20.KEGG"
pvalueFilter <- 0.05
p.adjustFilter <- 1              # same as original; 0.05 for FDR
showNum <- 10L
score_label <- "log2 fold change"  # change for a different score
score_column <- "logFC"           # named column in gene_scores.txt
palette_style <- "blue_red"       # or "spectral" (low P = red)
highlight_terms <- character(0)   # e.g. c("Cell cycle", "DNA replication")
background_file <- NULL          # optional measured gene universe file

# Choose the original input manually if the default directory does not exist.
input_file <- file.path(workdir, "interFeatureGenes.txt")
if (!file.exists(input_file)) {
  message("Select interFeatureGenes.txt")
  input_file <- file.choose()
  workdir <- dirname(input_file)
}
score_file <- file.path(workdir, "gene_scores.txt")
outdir <- file.path(workdir, "KEGG_Ridgeplot")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

# 2. Packages ------------------------------------------------
if (!requireNamespace("BiocManager", quietly = TRUE))
  install.packages("BiocManager", repos = "https://cloud.r-project.org")
for (p in c("clusterProfiler", "org.Hs.eg.db", "AnnotationDbi")) {
  if (!requireNamespace(p, quietly = TRUE))
    BiocManager::install(p, ask = FALSE, update = FALSE)
}
for (p in c("ggplot2", "ggridges", "scales", "ggtext", "RColorBrewer")) {
  if (!requireNamespace(p, quietly = TRUE))
    install.packages(p, repos = "https://cloud.r-project.org")
}
suppressPackageStartupMessages({
  library(clusterProfiler)
  library(org.Hs.eg.db)
  library(ggplot2)
  library(ggridges)
})

# 3. Read intersection genes and convert SYMBOL to ENTREZID ----
read_genes <- function(path) {
  z <- read.delim(path, header = FALSE, sep = "\t", quote = "", 
                  comment.char = "", fill = TRUE, colClasses = "character",
                  check.names = FALSE, na.strings = c("", "NA"))
  x <- trimws(sub("^\ufeff", "", z[[1]]))
  x <- x[!is.na(x) & nzchar(x)]
  if (length(x) && tolower(x[1]) %in% c("gene", "genes", "symbol", "genesymbol", "gene_symbol", "geneid", "id")) x <- x[-1]
  unique(x)
}
map_genes <- function(symbols) {
  valid <- intersect(symbols, AnnotationDbi::keys(org.Hs.eg.db, keytype = "SYMBOL"))
  if (!length(valid)) stop("No valid human gene symbols found.")
  m <- suppressMessages(AnnotationDbi::select(org.Hs.eg.db, keys = valid,
                    columns = "ENTREZID", keytype = "SYMBOL"))
  unique(m[!is.na(m$ENTREZID), c("SYMBOL", "ENTREZID"), drop = FALSE])
}
write_tsv <- function(x, name) write.table(x, file.path(outdir, name),
  sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
genes <- read_genes(input_file)
map <- map_genes(genes)
write_tsv(map, "Gene_ID_mapping.txt")
write_tsv(data.frame(GeneSymbol = setdiff(genes, map$SYMBOL)), "Unmapped_genes.txt")
entrez <- unique(map$ENTREZID)
message("Input genes: ", length(genes), "; mapped Entrez IDs: ", length(entrez))

# 4. KEGG ORA -------------------------------------------------
args <- list(gene = entrez, organism = "hsa", pvalueCutoff = 1,
             qvalueCutoff = 1, pAdjustMethod = "BH")
if (!is.null(background_file)) {
  bg <- map_genes(read_genes(background_file))
  args$universe <- unique(bg$ENTREZID)
  if (!all(entrez %in% args$universe)) stop("Input genes not all in background universe.")
}
message("Running KEGG enrichment (online KEGG database)...")
kk <- do.call(clusterProfiler::enrichKEGG, args)
KEGG <- as.data.frame(kk)
if (!nrow(KEGG)) stop("No KEGG enrichment results.")
KEGG$EntrezIDs <- KEGG$geneID
id_to_symbols <- split(map$SYMBOL, map$ENTREZID)
KEGG$geneID <- vapply(strsplit(KEGG$EntrezIDs, "/", fixed = TRUE),
  function(ids) paste(unique(unlist(id_to_symbols[ids], use.names = FALSE)), collapse = "/"), character(1))
KEGG <- KEGG[order(KEGG$p.adjust, KEGG$pvalue, KEGG$ID), , drop = FALSE]
write_tsv(KEGG, "KEGG_all.txt")
KEGG <- subset(KEGG, is.finite(pvalue) & is.finite(p.adjust) &
                 pvalue < pvalueFilter & p.adjust < p.adjustFilter)
write_tsv(KEGG, "KEGG.txt")
if (!nrow(KEGG)) stop("No pathways passed the specified cutoffs. See KEGG_all.txt.")
message("Selected pathways: ", nrow(KEGG), "; BH FDR < 0.05: ", sum(KEGG$p.adjust < 0.05))

# 5. Prepare Top10 and plot theme -----------------------------
top <- head(KEGG, showNum)
# Use pathway IDs internally, avoiding duplicated pathway names.
lev <- rev(as.character(top$ID))
labels <- setNames(as.character(top$Description), top$ID)
top$Pathway <- factor(top$ID, levels = lev)
top$Ratio <- vapply(strsplit(top$GeneRatio, "/", fixed = TRUE),
                   function(z) as.numeric(z[1]) / as.numeric(z[2]), numeric(1))
write_tsv(top, "KEGG_Top10.txt")
if (palette_style == "spectral") {
  # Spectral is red -> blue by default; low adjusted P = red.
  cols <- RColorBrewer::brewer.pal(11, "Spectral")
} else {
  cols <- c("#689BD0", "#F7F3F3", "#D95358")
}
base_theme <- theme_classic(base_size = 12, base_family = "sans") +
  theme(plot.title = element_text(hjust = 0.5, size = 14, face = "plain"),
        axis.title.y = element_blank(), axis.text.y = element_text(size = 11, colour = "black"),
        axis.text.x = element_text(size = 10, colour = "black"),
        axis.line.y = element_blank(), axis.ticks.y = element_blank(),
        axis.line.x = element_line(linewidth = 0.65, colour = "black"),
        legend.title = element_text(size = 11, face = "italic"),
        legend.text = element_text(size = 10),
        legend.key.height = grid::unit(0.65, "cm"),
        plot.margin = margin(10, 14, 10, 12),
        panel.grid = element_blank())
# Safely escape pathway labels for optional coloured text.
xml_escape <- function(x) { x <- gsub("&", "&amp;", x, fixed = TRUE); x <- gsub("<", "&lt;", x, fixed = TRUE); gsub(">", "&gt;", x, fixed = TRUE) }
axis_labels <- function(x) {
  plain <- unname(labels[as.character(x)])
  safe <- xml_escape(plain)
  ifelse(plain %in% highlight_terms, paste0("<span style='color:#E95C42'>", safe, "</span>"), safe)
}
y_scale <- function() scale_y_discrete(limits = lev, labels = axis_labels,
                    drop = FALSE, expand = expansion(add = c(0.15, 0.45)))
fill_scale <- function() scale_fill_gradientn(colours = cols, name = "p.adjust",
                    labels = function(x) format(x, digits = 2, scientific = any(x > 0 & x < 0.0001), trim = TRUE), guide = guide_colourbar(reverse = TRUE))
color_scale <- function() scale_colour_gradientn(colours = cols, name = "p.adjust",
                    labels = function(x) format(x, digits = 2, scientific = any(x > 0 & x < 0.0001), trim = TRUE), guide = guide_colourbar(reverse = TRUE))
plot_theme <- base_theme + theme(axis.text.y = ggtext::element_markdown(size = 11, colour = "black"))
plot_width <- max(7.5, 5.8 + 0.075 * max(nchar(top$Description)))
plot_height <- max(4, 1.5 + 0.43 * nrow(top))
save_plot <- function(p, name, w = plot_width, h = plot_height) {
  device_pdf <- if (capabilities("cairo")) grDevices::cairo_pdf else grDevices::pdf
  ggsave(file.path(outdir, paste0(name, ".pdf")), p, device = device_pdf,
         width = w, height = h, units = "in", bg = "white")
  ggsave(file.path(outdir, paste0(name, ".png")), p, width = w, height = h,
         units = "in", dpi = 600, bg = "white")
}

# 6. Bar and bubble plots: valid even without gene-level scores -
bar <- ggplot(top, aes(Count, Pathway, fill = p.adjust)) +
  geom_col(width = 0.68) + y_scale() + fill_scale() + plot_theme +
  labs(x = "Gene count", title = "Enriched KEGG Pathways (Top 10)")
bubble <- ggplot(top, aes(Ratio, Pathway)) +
  geom_point(aes(size = Count, colour = p.adjust)) +
  scale_size_continuous(range = c(2.8, 7), name = "Count") +
  y_scale() + color_scale() + plot_theme +
  labs(x = "Gene ratio", title = "Enriched KEGG Pathways (Top 10)")
save_plot(bar, "KEGG_Barplot")
save_plot(bubble, "KEGG_Bubbleplot")

# 7. Ridgeline: real per-gene values ---------------------------
# gene_scores.txt must have a header and at least two columns:
# GeneSymbol <TAB> logFC
# If using virtual KO scores, change score_column and score_label above.
if (!file.exists(score_file)) {
  template <- data.frame(GeneSymbol = genes, logFC = NA_real_)
  write_tsv(template, "gene_scores_TEMPLATE.txt")
  message("No gene_scores.txt: bar/bubble finished. Fill the template with real gene-level values, save as gene_scores.txt in ", workdir, " and rerun for ridgeline.")
} else {
  raw <- read.delim(score_file, header = TRUE, check.names = FALSE,
                    colClasses = "character", comment.char = "")
  if (!score_column %in% names(raw)) stop("Score column not found: ", score_column)
  if (identical(names(raw)[1], score_column)) stop("First column must contain gene symbols.")
  scores <- data.frame(GeneSymbol = trimws(raw[[1]]),
                       Score = suppressWarnings(as.numeric(raw[[score_column]])))
  scores <- scores[!is.na(scores$GeneSymbol) & nzchar(scores$GeneSymbol) & is.finite(scores$Score), , drop = FALSE]
  # Repeated gene values are averaged; same scoring metric is required.
  if (!nrow(scores)) stop("No finite numeric gene scores found.")
  scores <- aggregate(Score ~ GeneSymbol, scores, mean)
  score_vec <- setNames(scores$Score, scores$GeneSymbol)
  ridge_data <- do.call(rbind, lapply(seq_len(nrow(top)), function(i) {
    gs <- unique(strsplit(top$geneID[i], "/", fixed = TRUE)[[1]])
    data.frame(ID = top$ID[i], Description = top$Description[i],
               GeneSymbol = gs, Score = unname(score_vec[gs]), p.adjust = top$p.adjust[i])
  }))
  ridge_data$Pathway <- factor(ridge_data$ID, levels = lev)
  write_tsv(ridge_data, "KEGG_Ridgeplot_gene_data.txt")
  valid <- ridge_data[is.finite(ridge_data$Score), , drop = FALSE]
  if (!nrow(valid)) stop("No gene scores overlap with genes in the top KEGG pathways.")
  stat <- do.call(rbind, lapply(seq_len(nrow(top)), function(i) {
    a <- ridge_data[ridge_data$ID == top$ID[i], , drop = FALSE]
    s <- a$Score[is.finite(a$Score)]
    data.frame(ID = top$ID[i], Pathway = top$Description[i], Genes = nrow(a),
               Matched = length(s), UniqueValues = length(unique(s)))
  }))
  stat$PlotType <- ifelse(stat$Matched >= 3 & stat$UniqueValues >= 2, "Density",
                          ifelse(stat$Matched > 0, "Points only", "No scores"))
  write_tsv(stat, "KEGG_Ridgeplot_score_coverage.txt")
  eligible <- stat$ID[stat$PlotType == "Density"]
  density_data <- valid[valid$ID %in% eligible, , drop = FALSE]
  sparse <- valid[!valid$ID %in% eligible, , drop = FALSE]
  p <- ggplot()
  if (nrow(density_data)) {
    by_path <- split(density_data$Score, density_data$ID)
    bw <- median(vapply(by_path, stats::bw.nrd0, numeric(1)))
    if (!is.finite(bw) || bw <= 0) stop("Could not estimate a positive bandwidth.")
    p <- p + geom_density_ridges(data = density_data,
      aes(x = Score, y = Pathway, group = Pathway, fill = p.adjust),
      bandwidth = bw, scale = 1.45, rel_min_height = 0.008,
      colour = "#414141", linewidth = 0.45, alpha = 0.92)
  }
  if (nrow(sparse)) {
    p <- p + geom_point(data = sparse, aes(x = Score, y = Pathway, fill = p.adjust),
                         shape = 21, colour = "#414141", stroke = 0.35, size = 2.5)
  }
  p <- p + scale_y_discrete(limits = lev, labels = axis_labels, drop = FALSE,
                              expand = expansion(add = c(0.2, 1.65))) +
    scale_x_continuous(expand = expansion(mult = c(0.05, 0.07))) +
    fill_scale() + plot_theme +
    labs(x = score_label, title = "Enriched KEGG Pathways (Top 10)")
  if (any(stat$PlotType != "Density")) {
    message("Some pathways have too few or no distinct gene scores: see coverage table. Points or blank rows are shown rather than artificial densities.")
    p <- p + labs(caption = "Points: fewer than 3 scored genes or no score variation; blank: no scores.") +
      theme(plot.caption = element_text(size = 8, hjust = 0))
  }
  save_plot(p, "KEGG_Ridgeplot", h = plot_height + 0.45)
  if (interactive()) print(p)
}
message("Finished. Output directory: ", outdir)
