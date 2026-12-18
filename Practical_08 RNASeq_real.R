install.packages('BiocManager')
library(BiocManager)
install(c('tximport', 'DESeq2', 'biomaRt', 'pheatmap'))
library(tximport)
library(DESeq2)
library(biomaRt)
library(pheatmap)
library(tidyverse)
library(dplyr)


####Set colour scheme to Color Blind Friendly Dark2 Theme####
install.packages("RColorBrewer")
library(RColorBrewer)
display.brewer.all(colorblindFriendly = TRUE)
my_colours <- brewer.pal(n = 3, name = "Paired")
print(my_colours)

######Downloading Data and Read Count Data#######
setwd("https://github.com/mariaajosephine/c00465137_Lab-Report/blob/main/counts.zip") #need to change when making script
unzip("counts.zip")
sample_table = read.csv('https://raw.githubusercontent.com/sjcockell/mmb8052/main/practicals/practical_08/data/sample_table.csv')
files = pull(sample_table, Run)
files = paste0('counts/', files, '/quant.sf')
names(files) = pull(sample_table, Run)
gene_map = read.csv('https://github.com/sjcockell/mmb8052/raw/main/practicals/practical_08/extdata/gene_map.csv')
library(tximport)
txi = tximport(files, 
                 type='salmon',
                 tx2gene=gene_map,
                 ignoreTxVersion=TRUE)

#Salmon = tool performing quasi-alignment to assign sequencing reads to their transcript of origin.
#Reads are assigned fractionally based on abundance estimates of possible transcripts made. 
#Product of Salmon = fractional transcript abundances

#tximport = Read data produced by Salmon, summaries its transcript-lvl counts to a gene-level abundance estimaee.
#ignoreTxVersion - FALSE) in the R/Bioconductor package tximport that strips version suffixes 
#(everything from the . character onward) from transcript IDs when matching quantification files to a tx2gene mapping table.


#######Normalisation, Dispersion Estimates, and Applying Statistics using DESeq2#########
#Modelling biological noise#

library(DESeq2) #Model based on negative binomial distribution for testing differential expression
#Provides normalisation and stabilisation procedures for processing the count output from Salmon.

#APPLYING STATISTICS - WALD'S NEGATIVE BINOMIAL TEST#
dds = DESeqDataSetFromTximport(txi, colData = sample_table, design = ~ Group)
dds = estimateSizeFactors(dds)
dds = estimateDispersions(dds)
dds = nbinomWaldTest(dds)
# the above 3 commands can be replaced by dds = DESeq(dds)
DispEst_plot <- plotDispEsts(dds, 
             genecol = "grey",
             fitcol = "maroon",
             finalcol = "#8DA0CB",
             xlab = "Mean of Normalised Counts",
             ylab = "Dispersion",
             main = "Dispersion Estimates")
             

counts(dds)
colData(dds)
normalizationFactors(dds)
counts(dds, normalized=FALSE)/normalizationFactors(dds)


###########DATA QUALITY CONTROL###########
######Sample Distance Analysis#######
#There are different methods to identify outliers. SDA is used to examine statistical distance (Euclidian distance) of samples from one another.
rld = rlog(dds)
# vst = varianceStabilizingTransformation(dds)

####Figure 2: Plot of principal components for GSE116583#####
PCA = (plotPCA(rld, intgroup='Group') + 
  scale_color_manual(values = my_colours) +
  ggtitle("PCA of Sample Groups") +
  theme(plot.title = element_text(hjust = 0.5)))
sample_distance = dist(t(assay(rld)), method='euclidian')   #Calculating the euclidian distance
sample_distance_matrix = as.matrix(sample_distance)     #Convert object into matrix
print (PCA)

###MAKE A SCREE PLOT####
# 1. Extract the top 500 most variable genes (matching plotPCA's default behavior)
rv <- rowVars(assay(rld))
select <- order(rv, decreasing = TRUE)[seq_len(min(500, length(rv)))]

# 2. Run PCA on the transposed expression matrix
pca_res <- prcomp(t(assay(rld)[select, ]))

# 3. Calculate the percentage of variance explained by each PC
percentVar <- (pca_res$sdev^2 / sum(pca_res$sdev^2)) * 100

# 4. Create a data frame for plotting
scree_df <- data.frame(PC = factor(paste0("PC", seq_along(percentVar)), 
              levels = paste0("PC", seq_along(percentVar))),
  Variance = percentVar)
# 5. Plot the Scree Plot (showing the top 10 PCs)
scree_plot <- ggplot(head(scree_df, 10), aes(x = PC, y = Variance)) +
  geom_col(fill = "#E78AC3", width = 0.5) +
  geom_line(aes(group = 1), color = "black", linewidth = 0.8) +
  geom_point(size = 2.5) +
  geom_text(aes(label = paste0(round(Variance, 1), "%")), vjust = -0.6, size = 3.5) +
  ylim(0, max(scree_df$Variance) * 1.15) +
  labs(title = "Scree Plot of Principal Components", x = "Principal Component", y = "Percentage of Variance Explained (%)") +
  theme_minimal() +
  theme(plot.title = element_text(hjust = 0.5))

print(scree_plot)

####Figure 3 Heatmap of sample distances for GSE116583####

library(pheatmap)
names(my_colours) <- c("Allo24h", "Allo2h", "Naive")
plot_matrix <- as.matrix(sample_distance_matrix)
mode(plot_matrix) <- "numeric"
diag(plot_matrix) <- NA
plot_matrix[plot_matrix == 0] <- NA
                      
heatmap_colours <- colorRampPalette(brewer.pal(n = 9, name = "PuRd"))(100)
breaks_list <- seq(min(plot_matrix, na.rm = TRUE), max(plot_matrix, na.rm = TRUE), length.out = 101)
heatmap_annotation <- data.frame(group=colData(dds)[,c('Group')], row.names=rownames(colData(dds)))
annotation_colours <- setNames(list(my_colours), colnames(heatmap_annotation)[1])
HEATMAP <- pheatmap(sample_distance_matrix,
           clustering_distance_rows=sample_distance,
           clustering_distance_cols=sample_distance,
           annotation_col = heatmap_annotation,
         annotation_colors = annotation_colours,
         color = heatmap_colours,
         breaks = breaks_list,
         na_col = "grey85",
         main = "Sample-to-Sample Distance Matrix")
print(HEATMAP)


###########DETECTING DIFFERENTIALLY EXPRESSED GENES##############
install.packages("ggrepel")
library(ggrepel)
#24h versus naive#

results_table = results(dds, contrast= c('Group', 'Allo24h', 'Naive'))
summary(results_table)
print(results_table)
# filter any rows with an NA anywhere:
results_tibble = as_tibble(results_table, rownames='ensembl_gene_id')
filtered_results = filter(results_tibble, complete.cases(results_tibble))
print(filtered_results)

###Volcano Plot 24h vs naive###
filtered_results = mutate(filtered_results, logPVal = -log10(padj))

#Assign downregulated or upregulated to filtered_results table
filtered_results$diffexpressed <- 'NO'
filtered_results$diffexpressed [!is.na(filtered_results$padj) & filtered_results$log2FoldChange < -1 & filtered_results$padj < 0.05] <- 'DOWN'
filtered_results$diffexpressed [!is.na(filtered_results$padj) & filtered_results$log2FoldChange > 1 & filtered_results$padj < 0.05] <- 'UP'
print(filtered_results)


ggplot(filtered_results, aes(x=log2FoldChange, y=logPVal, colour=diffexpressed)) +
  geom_point(size = 2) +
  geom_vline(xintercept = c(-1, 1), linetype = "dashed", colour = "blue") +
geom_hline(yintercept = -log10(0.05), linetype="dashed", colour="blue") +
  scale_color_manual(values = c("UP" = "#FC8D62", "NO" = "grey", "DOWN" = "#8DA0CB"),
                     breaks = c("UP", "NO", "DOWN"),
                     labels = c("Upregulated", "Not significant", "Downregulated")) +
  labs(title = "24hrs versus naive DEG", colour = "Expression")

#2h versus naive#
results_table_2h= results(dds, contrast= c('Group', 'Allo2h', 'Naive'))
summary(results_table_2h)
# filter any rows with an NA anywhere:
results_tibble_2h= as_tibble(results_table_2h, rownames='ensembl_gene_id')
filtered_results_2h = filter(results_tibble_2h, complete.cases(results_tibble_2h))

# Volcano plot 2h vs naive
filtered_results_2h = mutate(filtered_results_2h, logPVal = -log10(padj))
filtered_results_2h$diffexpressed <- 'NO'
filtered_results_2h$diffexpressed [!is.na(filtered_results_2h$padj) & filtered_results_2h$log2FoldChange < -1 & filtered_results_2h$padj < 0.05] <- 'DOWN'
filtered_results_2h$diffexpressed [!is.na(filtered_results_2h$padj) & filtered_results_2h$log2FoldChange > 1 & filtered_results_2h$padj < 0.05] <- 'UP'
print(filtered_results_2h)

ggplot(filtered_results_2h, aes(x=log2FoldChange, y=logPVal, colour=diffexpressed)) +
  geom_point(size = 2) +
  geom_vline(xintercept = c(-1, 1), linetype = "dashed", colour = "blue") +
  geom_hline(yintercept = -log10(0.05), linetype="dashed", colour="blue") +
  scale_color_manual(values = c("UP" = "#FC8D62", "NO" = "grey", "DOWN" = "#8DA0CB"),
                     breaks = c("UP", "NO", "DOWN"),
                     labels = c("Upregulated", "Not significant", "Downregulated")) +
  labs(title = "2hrs versus naive DEG", colour = "Expression")


#2h vs 24h Temporal Change#
results_table_2vs24 = results(dds, contrast= c('Group', 'Allo24h', 'Allo2h')) #Sets 2h as the denominator (control)
summary(results_table_2vs24)

# filter any rows with an NA anywhere:
results_tibble_2vs24= as_tibble(results_table_2vs24, rownames='ensembl_gene_id')
filtered_results_2vs24 = filter(results_tibble_2vs24, complete.cases(results_tibble_2vs24))

# Volcano plot 2h vs naive
filtered_results_2vs24 = mutate(filtered_results_2vs24, logPVal = -log10(padj))
filtered_results_2vs24$diffexpressed <- 'NO'
filtered_results_2vs24$diffexpressed [!is.na(filtered_results_2vs24$padj) & filtered_results_2vs24$log2FoldChange < -1 & filtered_results_2vs24$padj < 0.05] <- 'DOWN'
filtered_results_2vs24$diffexpressed [!is.na(filtered_results_2vs24$padj) & filtered_results_2vs24$log2FoldChange > 1 & filtered_results_2vs24$padj < 0.05] <- 'UP'

ggplot(filtered_results_2vs24, aes(x=log2FoldChange, y=logPVal, colour=diffexpressed)) +
  geom_point(size = 2) +
  geom_vline(xintercept = c(-1, 1), linetype = "dashed", colour = "blue") +
  geom_hline(yintercept = -log10(0.05), linetype="dashed", colour="blue") +
  scale_color_manual(values = c("UP" = "#FC8D62", "NO" = "grey", "DOWN" = "#8DA0CB"),
                     breaks = c("UP", "NO", "DOWN"),
                     labels = c("Upregulated", "Not significant", "Downregulated")) +
  labs(title = "2hrs versus 24hrs after allograft DEG", colour = "Expression")




########ANNOTATING RESULTS TABLE#########
#Filter the top 10 genes by adjPval, then match EnsemblID with BiomaRt#

#24 hours top 10 Upregulated Genes#
library(biomaRt)
annotation = read_csv("C:/Users/maria/OneDrive - Newcastle University/MMB8052 - Bioinformatics for Biomedical Scientists/Lab Report/ens_annotation.csv") 
annot_results = left_join(filtered_results, annotation)
annot_results = arrange(annot_results, padj)
View(head(annot_results, 10))

up_degs_24h = arrange(filter(annot_results, log2FoldChange > 1 & padj < 0.05), desc(log2FoldChange))
view(head(up_degs_24h, 10))

# 24 hours top 10 Downregulated Genes
down_degs_24h = arrange(filter(annot_results, log2FoldChange < -1 & padj < 0.05), log2FoldChange)
View(head(down_degs_24h, 10))

#Total number of DEGs in 24h vs Naive is 1,510#
abs_degs = filter(annot_results, abs(log2FoldChange) > 1 & padj < 0.05)
summary(abs_degs)
print(abs_degs)


#2 hours top 10 Upregulated Genes#
annotation = read_csv("https://github.com/mariaajosephine/c00465137_Lab-Report/blob/main/ens_annotation.csv")
annot_results_2h = left_join(filtered_results_2h, annotation)
annot_results_2h= arrange(annot_results_2h, padj)
View(head(annot_results_2h, 10))

up_degs_2h = arrange(filter(annot_results_2h, log2FoldChange > 1 & padj < 0.05), desc(log2FoldChange))
view(head(up_degs_2h, 10))

# 2 hours top 10 Downregulated Genes
down_degs_2h = arrange(filter(annot_results_2h, log2FoldChange < -1 & padj < 0.05), log2FoldChange)
View(head(down_degs_2h, 10))

#Total number of DEGs in 2h vs Naive is 1,268#
abs_degs_2h = filter(annot_results_2h, abs(log2FoldChange) > 1 & padj < 0.05)
print(abs_degs_2h)


#2vs24hrs top 10 Upregulated Genes#
annotation = read_csv("C:/Users/maria/OneDrive - Newcastle University/MMB8052 - Bioinformatics for Biomedical Scientists/Lab Report/ens_annotation.csv") #need to change when making script
annot_results_2vs24 = left_join(filtered_results_2vs24, annotation)
annot_results_2vs24= arrange(annot_results_2vs24, padj)
View(head(annot_results_2vs24, 10))

up_degs_2vs24 = arrange(filter(annot_results_2vs24, log2FoldChange > 1 & padj < 0.05), desc(log2FoldChange))
view(head(up_degs_2vs24, 10))

# 2 hours top 10 Downregulated Genes
down_degs_2vs24 = arrange(filter(annot_results_2vs24, log2FoldChange < -1 & padj < 0.05), log2FoldChange)
View(head(down_degs_2vs24, 10))

#Total number of DEGs in 2h vs Naive is 2,495#
abs_degs_2vs24 = filter(annot_results_2vs24, abs(log2FoldChange) > 1 & padj < 0.05)
print(abs_degs_2vs24)




#####24H VOLCANO PLOT WITH ANNOTATED TOP 10 UP AND DOWNREGULATED GENES######
# Bind rows of top 10 up and downregulated genes

top10_up_24h<- head(up_degs_24h, 10)
top10_down_24h <- head(down_degs_24h, 10)
top_degs_24h <- bind_rows(top10_up_24h, top10_down_24h)
VOLCANOPLOTFINAL_24h <- ggplot(annot_results, aes(x = log2FoldChange, y = logPVal, colour = diffexpressed)) +
  geom_point(size = 2, alpha = 0.7) +
  #Highlight top 10 UP in dark magenta + black outline
   geom_point(data = top10_up_24h, aes(x = log2FoldChange, y = logPVal),
              fill = "#C83B04", colour = "black", shape = 21, size = 3, stroke = 0.6) +
  #Highlight top 10 DOWN in dark forest + black outline
  geom_point(data = top10_down_24h, aes(x = log2FoldChange, y = logPVal),
            fill = "#40578C", colour = "black", shape = 21, size = 3, stroke = 0.6) +
  
  geom_vline(xintercept = c(-1, 1), linetype = "dashed", colour = "blue") +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", colour = "blue") +
  geom_text_repel(data = top_degs_24h,
    aes(label = external_gene_name),
    colour = "black",
    size = 3.2,
    nudge_y = 10,
    box.padding = 0.5,
    point.padding = 0.4,
    force = 10,
    force_pull = 0.5,
    max.iter = 10000,
    min.segment.length = 0,
    segment.colour = "black",
    segment.size = 0.3,
    max.overlaps = Inf,
    show.legend = FALSE) +
  ylim(c(-5, 200)) +
  scale_color_manual(values = c("UP" = "#FC8D62", "NO" = "grey", "DOWN" = "#8DA0CB"),
    breaks = c("UP", "NO", "DOWN"),
    labels = c("Upregulated", "Not significant", "Downregulated")) +
  labs(title = "24h Post-Allograft vs Naive", colour = "Expression") +
  theme_minimal() +
  theme(plot.title = element_text(hjust = 0.5))
print(VOLCANOPLOTFINAL_24h)

#####2hr VOLCANO PLOT WITH ANNOTATED TOP 10 UP AND DOWNREGULATED GENES#####
top10_up_2h<- head(up_degs_2h, 10)
top10_down_2h <- head(down_degs_2h, 10)
top_degs_2h <- bind_rows(top10_up_2h, top10_down_2h)
VOLCANOPLOTFINAL_2h <- ggplot(annot_results_2h, aes(x = log2FoldChange, y = logPVal, colour = diffexpressed)) +
  geom_point(size = 2, alpha = 0.7) +
  #Highlight top 10 UP in dark magenta + black outline
  geom_point(data = top10_up_2h, aes(x = log2FoldChange, y = logPVal),
             fill = "#C83B04", colour = "black", shape = 21, size = 3, stroke = 0.6) +
  #Highlight top 10 DOWN in dark forest + black outline
  geom_point(data = top10_down_2h, aes(x = log2FoldChange, y = logPVal),
             fill = "#40578C", colour = "black", shape = 21, size = 3, stroke = 0.6) +
  
  geom_vline(xintercept = c(-1, 1), linetype = "dashed", colour = "blue") +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", colour = "blue") +
  geom_text_repel(data = top_degs_2h,
                  aes(label = external_gene_name),
                  colour = "black",
                  size = 3.2,
                  nudge_y = 10,
                  box.padding = 0.5,
                  point.padding = 0.4,
                  force = 10,
                  force_pull = 0.5,
                  max.iter = 10000,
                  min.segment.length = 0,
                  segment.colour = "black",
                  segment.size = 0.3,
                  max.overlaps = Inf,
                  show.legend = FALSE) +
  ylim(c(-5, 100))+
  xlim(c(-20, 20))+
  scale_color_manual(values = c("UP" = "#FC8D62", "NO" = "grey", "DOWN" = "#8DA0CB"),
                     breaks = c("UP", "NO", "DOWN"),
                     labels = c("Upregulated", "Not significant", "Downregulated")) +
  labs(title = "2h Post-Allograft vs Naive", colour = "Expression") +
  theme_minimal() +
  theme(plot.title = element_text(hjust = 0.5))
print(VOLCANOPLOTFINAL_2h)

#TWO 2 vs 24h VOLCANO PLOT WITH ANNOTATED TOP 10 UP AND DOWNREGULATED GENES####
top10_up_2vs24<- head(up_degs_2vs24, 10)
top10_down_2vs24 <- head(down_degs_2vs24, 10)
top_degs_2vs24 <- bind_rows(top10_up_2vs24, top10_down_2vs24)
VOLCANOPLOTFINAL_2vs24 <- ggplot(annot_results_2vs24, aes(x = log2FoldChange, y = logPVal, colour = diffexpressed)) +
  geom_point(size = 2, alpha = 0.7) +
  #Highlight top 10 UP in dark magenta + black outline
  geom_point(data = top10_up_2vs24, aes(x = log2FoldChange, y = logPVal),
             fill = "#C83B04", colour = "black", shape = 21, size = 3, stroke = 0.6) +
  #Highlight top 10 DOWN in dark forest + black outline
  geom_point(data = top10_down_2vs24, aes(x = log2FoldChange, y = logPVal),
             fill = "#40578C", colour = "black", shape = 21, size = 3, stroke = 0.6) +
  
  geom_vline(xintercept = c(-1, 1), linetype = "dashed", colour = "blue") +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", colour = "blue") +
  geom_text_repel(data = top_degs_2vs24,
                  aes(label = external_gene_name),
                  colour = "black",
                  size = 3.2,
                  nudge_y = 10,
                  box.padding = 0.5,
                  point.padding = 0.4,
                  force = 10,
                  force_pull = 0.5,
                  max.iter = 10000,
                  min.segment.length = 0,
                  segment.colour = "black",
                  segment.size = 0.3,
                  max.overlaps = Inf,
                  show.legend = FALSE) +
  ylim(c(-5, 200)) +
  xlim(c(-20, 20)) +
  scale_color_manual(values = c("UP" = "#FC8D62", "NO" = "grey", "DOWN" = "#8DA0CB"),
                     breaks = c("UP", "NO", "DOWN"),
                     labels = c("Upregulated", "Not significant", "Downregulated")) +
  labs(title = "2h vs 24h Post-Allograft", colour = "Expression") +
  theme_minimal() +
  theme(plot.title = element_text(hjust = 0.5))
print(VOLCANOPLOTFINAL_2vs24)

#FILTERED FOR POLYA RNA-SEQ 24H######
# Define non-polyA, pseudogene, and unconfirmed biotypes to exclude
exclude_patterns <- "rRNA|tRNA|snRNA|snoRNA|miRNA|misc_RNA|scaRNA|sRNA|ribozyme|vault_RNA|pseudogene|artifact|TEC"

# Filter out unwanted biotypes, Gm genes, and missing/empty gene names BEFORE taking the top 10
top10_up_24h_filtered <- up_degs_24h %>%
  filter(!is.na(external_gene_name),
         external_gene_name != "",
         !grepl("^Gm[0-9]+", external_gene_name),
         !grepl(exclude_patterns, gene_biotype)) %>%
  head(10)

top10_down_24h_filtered <- down_degs_24h %>%
  filter(!is.na(external_gene_name),
         external_gene_name != "",
         !grepl("^Gm[0-9]+", external_gene_name),
         !grepl(exclude_patterns, gene_biotype)) %>%
  head(10)

top_degs_24h_filtered <- bind_rows(top10_up_24h_filtered, top10_down_24h_filtered)


VOLCANOPLOTFINAL_24h_filtered <- ggplot(annot_results, aes(x = log2FoldChange, y = logPVal, colour = diffexpressed)) +
  geom_point(size = 2, alpha = 0.7) +
  # Highlight top 10 UP (no Gm)
  geom_point(data = top10_up_24h_filtered, aes(x = log2FoldChange, y = logPVal),
             fill = "#C83B04", colour = "black", shape = 21, size = 3, stroke = 0.6) +
  # Highlight top 10 DOWN (no Gm)
  geom_point(data = top10_down_24h_filtered, aes(x = log2FoldChange, y = logPVal),
             fill = "#40578C", colour = "black", shape = 21, size = 3, stroke = 0.6) +
  
  geom_vline(xintercept = c(-1, 1), linetype = "dashed", colour = "blue") +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", colour = "blue") +
  geom_text_repel(data = top_degs_24h_filtered,
                  aes(label = external_gene_name),
                  colour = "black",
                  size = 3.2,
                  nudge_y = 10,
                  box.padding = 0.5,
                  point.padding = 0.4,
                  force = 10,
                  force_pull = 0.5,
                  max.iter = 10000,
                  min.segment.length = 0,
                  segment.colour = "black",
                  segment.size = 0.3,
                  max.overlaps = Inf,
                  show.legend = FALSE) +
  ylim(c(-10, 200)) +
  xlim(c(-20, 20)) +
  scale_color_manual(values = c("UP" = "#FC8D62", "NO" = "grey", "DOWN" = "#8DA0CB"),
                     breaks = c("UP", "NO", "DOWN"),
                     labels = c("Upregulated", "Not significant", "Downregulated")) +
  labs(title = "24h Post-Allograft vs Naive", colour = "Expression") +
  theme_minimal() +
  theme(plot.title = element_text(hjust = 0.5))

print(VOLCANOPLOTFINAL_24h_filtered)


#FILTERED FOR POLYA RNA-SEQ VERSION 2H#
top10_up_2h_filtered <- up_degs_2h %>%
  filter(!is.na(external_gene_name),
         external_gene_name != "",
         !grepl("^Gm[0-9]+", external_gene_name),
         !grepl(exclude_patterns, gene_biotype)) %>%
  head(10)

top10_down_2h_filtered <- down_degs_2h %>%
  filter(!is.na(external_gene_name),
         external_gene_name != "",
         !grepl("^Gm[0-9]+", external_gene_name),
         !grepl(exclude_patterns, gene_biotype)) %>%
  head(10)

top_degs_2h_filtered <- bind_rows(top10_up_2h_filtered, top10_down_2h_filtered)


VOLCANOPLOTFINAL_2h_filtered <- ggplot(annot_results, aes(x = log2FoldChange, y = logPVal, colour = diffexpressed)) +
  geom_point(size = 2, alpha = 0.7) +
  # Highlight top 10 UP (no Gm)
  geom_point(data = top10_up_2h_filtered, aes(x = log2FoldChange, y = logPVal),
             fill = "#C83B04", colour = "black", shape = 21, size = 3, stroke = 0.6) +
  # Highlight top 10 DOWN (no Gm)
  geom_point(data = top10_down_2h_filtered, aes(x = log2FoldChange, y = logPVal),
             fill = "#40578C", colour = "black", shape = 21, size = 3, stroke = 0.6) +
  
  geom_vline(xintercept = c(-1, 1), linetype = "dashed", colour = "blue") +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", colour = "blue") +
  geom_text_repel(data = top_degs_2h_filtered,
                  aes(label = external_gene_name),
                  colour = "black",
                  size = 3.2,
                  nudge_y = 10,
                  box.padding = 0.5,
                  point.padding = 0.4,
                  force = 10,
                  force_pull = 0.5,
                  max.iter = 10000,
                  min.segment.length = 0,
                  segment.colour = "black",
                  segment.size = 0.3,
                  max.overlaps = Inf,
                  show.legend = FALSE) +
  ylim(c(-10, 200)) +
  xlim(c(-20, 20)) +
  scale_color_manual(values = c("UP" = "#FC8D62", "NO" = "grey", "DOWN" = "#8DA0CB"),
                     breaks = c("UP", "NO", "DOWN"),
                     labels = c("Upregulated", "Not significant", "Downregulated")) +
  labs(title = "2h Post-Allograft vs Naive", colour = "Expression") +
  theme_minimal() +
  theme(plot.title = element_text(hjust = 0.5))

print(VOLCANOPLOTFINAL_2h_filtered)


######FILTERED BY POLY A RNA-SEQ 2VS24#

top10_up_2vs24_filtered <- up_degs_2vs24 %>%
  filter(!is.na(external_gene_name),
         external_gene_name != "",
         !grepl("^Gm[0-9]+", external_gene_name),
         !grepl(exclude_patterns, gene_biotype)) %>%
  head(10)

top10_down_2vs24_filtered <- down_degs_2vs24 %>%
  filter(!is.na(external_gene_name),
         external_gene_name != "",
         !grepl("^Gm[0-9]+", external_gene_name),
         !grepl(exclude_patterns, gene_biotype)) %>%
  head(10)

top_degs_2vs24_filtered <- bind_rows(top10_up_2vs24_filtered, top10_down_2vs24_filtered)


VOLCANOPLOTFINAL_2vs24_filtered <- ggplot(annot_results, aes(x = log2FoldChange, y = logPVal, colour = diffexpressed)) +
  geom_point(size = 2, alpha = 0.7) +
  # Highlight top 10 UP (filtered)
  geom_point(data = top10_up_2vs24_filtered, aes(x = log2FoldChange, y = logPVal),
             fill = "#C83B04", colour = "black", shape = 21, size = 3, stroke = 0.6) +
  # Highlight top 10 DOWN (filtered)
  geom_point(data = top10_down_2vs24_filtered, aes(x = log2FoldChange, y = logPVal),
             fill = "#40578C", colour = "black", shape = 21, size = 3, stroke = 0.6) +
  
  geom_vline(xintercept = c(-1, 1), linetype = "dashed", colour = "blue") +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", colour = "blue") +
  geom_text_repel(data = top_degs_2vs24_filtered,
                  aes(label = external_gene_name),
                  colour = "black",
                  size = 3.2,
                  nudge_y = 10,
                  box.padding = 0.5,
                  point.padding = 0.4,
                  force = 10,
                  force_pull = 0.5,
                  max.iter = 10000,
                  min.segment.length = 0,
                  segment.colour = "black",
                  segment.size = 0.3,
                  max.overlaps = Inf,
                  show.legend = FALSE) +
  ylim(c(-10, 200)) +
  xlim(c(-20, 20)) +
  scale_color_manual(values = c("UP" = "#FC8D62", "NO" = "grey", "DOWN" = "#8DA0CB"),
                     breaks = c("UP", "NO", "DOWN"),
                     labels = c("Upregulated", "Not significant", "Downregulated")) +
  labs(title = "2vs24 Post-Allograft vs Naive", colour = "Expression") +
  theme_minimal() +
  theme(plot.title = element_text(hjust = 0.5))

print(VOLCANOPLOTFINAL_2vs24_filtered)



#######TABLES OF 2H AND 24H TOP 10 UP AND DOWNREGULATED GENES######
install.packages("writexl")
library(writexl)
write_xlsx(top_degs_24h, path = "top_degs_24h.xlsx")
write_xlsx(top_degs_2h, path = "top_degs_2h.xlsx")
write_xlsx(top_degs_2vs24, path = "top_degs_2vs24.xlsx")

write_xlsx(top_degs_2vs24_filtered, path = "top_degs_2vs24_filtered.xlsx")
write_xlsx(top_degs_2h_filtered, path = "top_degs_2h_filtered.xlsx")
write_xlsx(top_degs_24h_filtered, path = "top_degs_24h_filtered.xlsx")


#####Identifying amount of differentially expressed genes after polyA filtering#####
up_24h_filtered <- up_degs_24h %>%
  filter(!is.na(external_gene_name),
         external_gene_name != "",
         !grepl("^Gm[0-9]+", external_gene_name),
         !grepl(exclude_patterns, gene_biotype))

down_24h_filtered <- down_degs_24h %>%
  filter(!is.na(external_gene_name),
         external_gene_name != "",
         !grepl("^Gm[0-9]+", external_gene_name),
         !grepl(exclude_patterns, gene_biotype))

bind_rows(up_24h_filtered, down_24h_filtered)
#24 hour filtered differentially expressed genes: 1,311###

up_2h_filtered <- up_degs_2h %>%
  filter(!is.na(external_gene_name),
         external_gene_name != "",
         !grepl("^Gm[0-9]+", external_gene_name),
         !grepl(exclude_patterns, gene_biotype))

down_2h_filtered <- down_degs_2h %>%
  filter(!is.na(external_gene_name),
         external_gene_name != "",
         !grepl("^Gm[0-9]+", external_gene_name),
         !grepl(exclude_patterns, gene_biotype))

bind_rows(up_2h_filtered, down_2h_filtered)
#2 hour filtered differentially expressed genes: 875###

up_2vs24_filtered <- up_degs_2vs24 %>%
  filter(!is.na(external_gene_name),
         external_gene_name != "",
         !grepl("^Gm[0-9]+", external_gene_name),
         !grepl(exclude_patterns, gene_biotype))

down_2vs24_filtered <- down_degs_2vs24 %>%
  filter(!is.na(external_gene_name),
         external_gene_name != "",
         !grepl("^Gm[0-9]+", external_gene_name),
         !grepl(exclude_patterns, gene_biotype))

bind_rows(up_2vs24_filtered, down_2vs24_filtered)

#2vs24 hour filtered differentially expressed genes: 1,901###
