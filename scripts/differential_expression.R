# Differential expression analysis of GSE84591 (human) and GSE83543 (mouse).
#
# Usage: Rscript scripts/differential_expression.R
# Output: output/<comparison>_all.csv, _top250.csv, _volcano.png,
#         plus a box plot and a sample correlation heatmap for each dataset

library(GEOquery)
library(limma)
library(ggplot2)
library(ggrepel)
library(pheatmap)

out_dir <- "output"
top_n <- 250
dir.create(out_dir, showWarnings = FALSE)

gsm <- function(from, to) paste0("GSM", from:to)

datasets <- list(
  # PBMCs before (T0) and after (T1) extra virgin olive oil intake
  GSE84591 = list(
    groups = list(Before = gsm(2242388, 2242399), After = gsm(2242400, 2242411)),
    contrasts = c(After_vs_Before = "After-Before"),
    symbol = "Symbol",
    filter_low = TRUE
  ),
  # Mouse brain: n-3 PUFA enriched (ERD), balanced (BLD), standard diet (STD)
  GSE83543 = list(
    groups = list(ERD = gsm(2208796, 2208800), BLD = gsm(2208801, 2208805),
                  STD = gsm(2208806, 2208810)),
    contrasts = c(ERD_vs_STD = "ERD-STD", BLD_vs_STD = "BLD-STD"),
    symbol = "GENE_SYMBOL",
    filter_low = FALSE  # values are log ratios, so a median cutoff has no meaning
  )
)

# Log2-transform only when the values are on a linear scale
to_log2 <- function(x) {
  if (quantile(x, 0.99, na.rm = TRUE) > 100) {
    x[x <= 0] <- NA
    x <- log2(x)
  }
  x
}

save_png <- function(name, plot_fun) {
  png(file.path(out_dir, name), width = 1600, height = 1200, res = 200)
  on.exit(dev.off())
  plot_fun()
}

volcano <- function(res, title) {
  res$status <- "Not significant"
  res$status[res$P.Value < 0.05 & res$logFC > 0] <- "Up"
  res$status[res$P.Value < 0.05 & res$logFC < 0] <- "Down"
  labelled <- head(res[!is.na(res$Symbol) & res$Symbol != "", ], 20)
  ggplot(res, aes(logFC, -log10(P.Value), colour = status)) +
    geom_point(alpha = 0.4, size = 1) +
    geom_text_repel(data = labelled, aes(label = Symbol), colour = "black",
                    size = 3, max.overlaps = Inf) +
    geom_hline(yintercept = -log10(0.05), linetype = "dashed") +
    scale_colour_manual(values = c(Up = "red", Down = "blue",
                                   `Not significant` = "grey60")) +
    labs(title = title, x = "log2 fold change", y = "-log10 p-value (unadjusted)",
         colour = NULL) +
    theme_bw()
}

analyse <- function(gse, id, cfg) {
  sample_ids <- unlist(cfg$groups, use.names = FALSE)
  missing <- setdiff(sample_ids, colnames(gse))
  if (length(missing) > 0) {
    stop(id, ": samples not found: ", paste(missing, collapse = ", "))
  }
  if (!cfg$symbol %in% colnames(fData(gse))) {
    stop(id, ": no '", cfg$symbol, "' column in the platform annotation")
  }
  gse <- gse[, sample_ids]
  group <- factor(rep(names(cfg$groups), lengths(cfg$groups)),
                  levels = names(cfg$groups))
  expr <- to_log2(exprs(gse))
  symbols <- as.character(fData(gse)[[cfg$symbol]])

  save_png(paste0(id, "_boxplot.png"), function()
    boxplot(expr, outline = FALSE, las = 2, col = as.integer(group) + 1, main = id))
  save_png(paste0(id, "_correlation.png"), function()
    pheatmap(cor(expr, use = "pairwise.complete.obs"), main = id,
             annotation_col = data.frame(group = group, row.names = sample_ids)))

  # Keep probes expressed above the overall median in more than two samples
  if (cfg$filter_low) {
    keep <- rowSums(expr > median(expr, na.rm = TRUE), na.rm = TRUE) > 2
    expr <- expr[keep, ]
    symbols <- symbols[keep]
  }

  design <- model.matrix(~ 0 + group)
  colnames(design) <- levels(group)
  fit <- lmFit(expr, design)
  contrast_matrix <- makeContrasts(contrasts = cfg$contrasts, levels = design)
  fit <- eBayes(contrasts.fit(fit, contrast_matrix))

  for (i in seq_along(cfg$contrasts)) {
    name <- paste(id, names(cfg$contrasts)[i], sep = "_")
    res <- topTable(fit, coef = i, number = Inf, sort.by = "P",
                    genelist = data.frame(Probe = rownames(expr), Symbol = symbols))
    write.csv(res, file.path(out_dir, paste0(name, "_all.csv")), row.names = FALSE)
    write.csv(head(res, top_n), file.path(out_dir, paste0(name, "_top250.csv")),
              row.names = FALSE)
    ggsave(file.path(out_dir, paste0(name, "_volcano.png")), volcano(res, name),
           width = 8, height = 6, dpi = 200)
    message(name, ": ", sum(res$adj.P.Val < 0.05, na.rm = TRUE),
            " probes with adjusted p < 0.05")
  }
}

if (sys.nframe() == 0) {
  for (id in names(datasets)) {
    message("Downloading ", id)
    analyse(getGEO(id)[[1]], id, datasets[[id]])
  }
}
