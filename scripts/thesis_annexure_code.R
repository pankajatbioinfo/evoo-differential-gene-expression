# R code from Annexure 1 of the thesis, kept as printed for reference.
# To run the analysis, use differential_expression.R.

install.packages("Rcmdr", dependencies = TRUE)
seqdata <- read.delim("C:/Users/panka/OneDrive/Desktop/New folder/GSE84591_series_matrix.txt", stringsAsFactors = FALSE)
sampleinfo <- read.delim("C:/Users/panka/OneDrive/Desktop/New folder/SampleInfo.csv",
stringsAsFactors = TRUE)
install.packages("BiocManager")
install.packages("forcats")
install.packages("stringr")
install.packages("ggplot2")
install.packages("ggrepel")
install.packages("readr")
install.packages("tidyr")
install.packages("survminer")
BiocManager::install("GEOquery")
BiocManager::install("limma")
BiocManager::install("pheatmap")
BiocManager::install("org.Hs.eg.db")
library(dplyr)
library(GEOquery)
my_id <- "GSE84591"
gse <- getGEO(my_id)
length(gse)
gse <- gse[[1]]
pData(gse)
fData(gse)
exprs(gse)
exprs(gse) <- log2(exprs(gse))
boxplot(exprs(gse),outline=FALSE)
library(pheatmap)
corMatrix <- cor(exprs(gse),use="c")
pheatmap(corMatrix)
sampleInfo <- pData(gse)
sampleInfo
sampleInfo1 <- select(sampleInfo, characteristics_ch1.1,characteristics_ch1)
sampleInfo1
rownames(sampleInfo1)
colnames(corMatrix)
rownames(sampleInfo) <- colnames(corMatrix)
pheatmap(corMatrix,
     annotation_col=sampleInfo1)
library(ggplot2)
library(ggrepel)
pca <- prcomp(t(exprs(gse)))
group = sampleInfo1$characteristics_ch1.1
patient=characteristics_ch1
cbind(sampleInfo, pca$x) %>%
ggplot(aes(x = PC1, y=PC2, col=group,label=paste("Patient", patient=characteristics_ch1)))
+ geom_point() + geom_text_repel()
outlier_samples <- c(1,2,3)
gse <- gse[,-outlier_samples]
library(readr)
full_output <- cbind(fData(gse),exprs(gse))
write_csv(full_output, path="gse_full_output.csv")
library(GEOquery)
my_id <- "GSE84591"
gse <- getGEO(my_id)
length(gse)
gse <- gse[[1]]
features <- fData(gse)
View(features)
features <- select(features,Symbol,Entrez_Gene_ID,Chromosome,Cytoband)
full_output <- cbind(features,exprs(gse))
write_csv(full_output, path="gse_full_output1.csv")
library(limma)
design <- model.matrix(~0+sampleInfo1$characteristics_ch1)
View(design)
colnames(design) <- c("Control","Treated")
summary(exprs(gse))
## calculate median expression level
cutoff <- median(exprs(gse))
## TRUE or FALSE for whether each gene is "expressed" in each sample
is_expressed <- exprs(gse) > cutoff
## Identify genes expressed in more than 2 samples
keep <- rowSums(is_expressed) > 2
## check how many genes are removed / retained.
table(keep)
## subset to just those expressed genes
gse <- gse[keep,]
View(exprs(gse))
fit <- lmFit(exprs(gse),design)
head(fit$coefficients)
contrasts <- makeContrasts(Treated - Control, levels=design)
fit2 <- contrasts.fit(fit, contrasts)
fit2 <- eBayes(fit2)
topTable(fit2)
topTable(fit2, coef=1)
decideTests(fit2)
table(decideTests(fit2))
anno <- fData(gse)
anno
anno <- select(anno,Symbol,Entrez_Gene_ID,Chromosome,Cytoband)
fit2$genes <- anno
topTable(fit2)
full_results <- topTable(fit2, number=Inf)
full_results <- tibble::rownames_to_column(full_results,"ID")
library(ggplot2)
ggplot(full_results,aes(x = logFC, y=B)) + geom_point()
p_cutoff <- 0.05
fc_cutoff <- 1
full_results %>%
 mutate(Significant = adj.P.Val < p_cutoff, abs(logFC) > fc_cutoff ) %>%
 ggplot(aes(x = logFC, y = B, col=Significant)) + geom_point()
library(ggrepel)
p_cutoff <- 0.05
fc_cutoff <- 1
topN <- 20
vol_plot<- ggplot(data = full_results, aes(x = logFC, y = -log10(full_results$P.Value),
colour=expression, label = full_results$label)) + geom_point(alpha=0.4, size=3.5) +
scale_color_manual(values=c("blue", "grey","red")) + xlim(c(-4.5, 4.5)) +
geom_vline(xintercept=c(-1,1),lty=4,col="black",lwd=0.8) + geom_hline(yintercept =
1.301,lty=4,col="black",lwd=0.8) + labs(x="log2(Fold change)", y="-log10 (P-value)",
title="Differential expression") + theme_bw()+ theme(plot.title = element_text(hjust = 0.5),
legend.position="right", legend.title = element_blank())
vol_plot
separation<-as_tibble(full_results)
data_up<-separation %>% filter(full_results['expression']=="Up")
View(data_up)
data_down<-separation %>% filter(full_results['expression']=="Down")
View(data_down)
full_results %>%
 mutate(Significant = adj.P.Val < p_cutoff, abs(logFC) > fc_cutoff ) %>%
 mutate(Rank = 1:n(), Label = ifelse(Rank < topN, Symbol,"")) %>%
 ggplot(aes(x = logFC, y = B, col=Significant,label=Label)) + geom_point() +
geom_text_repel(col="black")
# volcano plot (log P-value vs log fold change)
colnames(fit2)
ct <- 1
volcanoplot(fit2, coef=ct, main=colnames(fit2)[ct], pch=20,
          highlight=length(which(dT[,ct]!=0)), names=rep('+', nrow(fit2)))
# box- plot
ord <- order(gs)
palette(c("#1B9E77", "#7570B3", "#E7298A", "#E6AB02", "#D95F02",
      "#66A61E", "#A6761D", "#B32424", "#B324B3", "#666666"))
par(mar=c(7,4,2,1))
title <- paste ("GSE84591", "/", annotation(gset), sep ="")
boxplot(ex[,ord], boxwex=0.6, notch=T, main=title, outline=FALSE, las=2, col=gs[ord])
legend("topleft", groups, fill=palette(), bty="n")
