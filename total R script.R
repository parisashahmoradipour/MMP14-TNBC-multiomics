#Step 1: Install and load packages
#if (!requireNamespace("BiocManager", quietly = TRUE))
 # install.packages("BiocManager")
#BiocManager::install("GEOquery")
########################
library(GEOquery)
library(limma)
library(ggplot2)
library(clusterProfiler)
library(org.Hs.eg.db)
library(enrichplot)

setwd("E:\\R script")
#Step 2: Download data from GEO
gse1 <- getGEO("GSE31448", GSEMatrix = TRUE)[[1]]
gse2 <- getGEO("GSE45827", GSEMatrix = TRUE)[[1]]
gse3 <- getGEO("GSE65194", GSEMatrix = TRUE)[[1]]

#Step 3: Extract sample information
samples_gse1 <- pData(gse1)
samples_gse2 <- pData(gse2)
samples_gse3 <- pData(gse3)

#Step 4: Filter the desired samples
selected_gse1 <- grep("Breast cancer tumor", samples_gse1$title, ignore.case = TRUE)
selected_gse2 <- grep("Basal Sample", samples_gse2$title, ignore.case = TRUE)
selected_gsen2 <- grep("Normal Sample", samples_gse2$title, ignore.case = TRUE)
selected_gse3 <- grep("TNBC", samples_gse3$title, ignore.case = TRUE)

#Step 5: Extract gene expression data for the selected samples
expr_gse1 <- exprs(gse1)[, selected_gse1]
expr_gse2 <- exprs(gse2)[, selected_gse2]
expr_gsen2 <- exprs(gse2)[, selected_gsen2]
expr_gse3 <- exprs(gse3)[, selected_gse3]

#Step 6: Identify common genes 
#Create a list of all dataset row names
gene_lists <- list(
  rownames(expr_gse1),   # Breast cancer tumor from GSE31448
  rownames(expr_gse2),   # other data
  rownames(expr_gsen2),  # normal data from GSE27447
  rownames(expr_gse3)   # other data
  
)
#Find common genes
common_genes <- Reduce(intersect, gene_lists)

#Check the result
length(common_genes)
head(common_genes)

#Step 7: Filter data based on common genes
expr_gse1 <- expr_gse1[common_genes, ]
expr_gse2 <- expr_gse2[common_genes, ]
expr_gsen2 <- expr_gsen2[common_genes, ]
expr_gse3 <- expr_gse3[common_genes, ]

#Step 8: Merge the data
merged_expr <- cbind(expr_gse1, expr_gse2,expr_gsen2,expr_gse3)

#Step 9: Save the output to a CSV file
write.csv(merged_expr, "Merged_GSE31448_GSE27447_Expression.csv")

#Step 10: Normalize across samples using the quantile method
norm_expr <- normalizeBetweenArrays(merged_expr, method = "quantile")

#Step 11: Construct a design matrix for grouping samples
#Assume we have 4 groups: gse1 = Tumor1, gse2 = Tumor2, gsen2 = Normal, gse3 = Tumor3

group_labels <- c(
  rep("Tumor", ncol(expr_gse1)),
  rep("Tumor", ncol(expr_gse2)),
  rep("Normal", ncol(expr_gsen2)),
  rep("Tumor", ncol(expr_gse3))
)

group <- factor(group_labels)
design <- model.matrix(~0 + group)
colnames(design) <- levels(group)

#Step 12: Run the limma model
fit <- lmFit(norm_expr, design)

#Step 13: Define comparisons between groups
contrast.matrix <- makeContrasts(Tumor_vs_Normal = Tumor - Normal, levels = design)
fit2 <- contrasts.fit(fit, contrast.matrix)
fit2 <- eBayes(fit2)
####


#Step 14: Extract DEG results (this was missing!)
deg_results <- topTable(
  fit2,
  coef = "Tumor_vs_Normal",
  number = Inf,
  adjust.method = "BY"
)




#step 15: Loading packages
library(hgu133plus2.db)
library(AnnotationDbi)
library(biomaRt)
#step 16: Extracting probe IDs from DEG results
probe_ids <- rownames(deg_results)


#step 17: Mapping to gene names using hgu133plus2.db
gene_symbols <- mapIds(hgu133plus2.db,
                       keys = probe_ids,
                       column = "SYMBOL",
                       keytype = "PROBEID",
                       multiVals = "first")

#step 18: Adding a new column to deg_results
deg_results$GeneSymbol <- gene_symbols

#step 19: Connecting to the Ensembl database 
ensembl <- useMart("ensembl", dataset = "hsapiens_gene_ensembl")

#step 20: Mapping from SYMBOL to Ensembl ID using biomaRt
ensembl_map <- getBM(
  attributes = c("hgnc_symbol", "ensembl_gene_id"),
  filters = "hgnc_symbol",
  values = gene_symbols,
  mart = ensembl
)

#step 21: Merging Ensembl mapping with deg_results
deg_results$EnsemblID <- ensembl_map$ensembl_gene_id[match(deg_results$GeneSymbol, ensembl_map$hgnc_symbol)]
write.csv(deg_results, "DEG_with_GeneSymbols_Ensembl.csv")
write.table(deg_results, file = "DEG_with_GeneSymbols_Ensembl.txt", sep = "\t", row.names = FALSE, quote = FALSE)

#step 22: Filtering DEG results
deg_filtered <- subset(deg_results, P.Value < 0.05 & logFC > 2)

#step 23: Saving filtered results to a text file
write.table(deg_filtered, file = "DEG_filtered_pval0.05_logFC2.txt", sep = "\t", row.names = FALSE, quote = FALSE)
##########################

#Selecting only the desired columns
deg_subset <- deg_filtered[, c("GeneSymbol", "logFC")]

#Saving to a text file
write.table(deg_subset, file = "DEG_GeneSymbol_logFC.txt", sep = "\t", row.names = FALSE, quote = FALSE)
######################################

#Extracting only the GeneSymbol column
gene_names <- deg_filtered$GeneSymbol

#Saving to a text file
write.table(gene_names, file = "DEG_GeneSymbols_only.txt", sep = "\t", row.names = FALSE, col.names = FALSE, quote = FALSE)

###############################
# Upregulated genes
#deg_up <- subset(deg_results, P.Value < 0.05 & logFC > 2)

# Downregulated genes
#deg_down <- subset(deg_results, P.Value < 0.05 & logFC < -2)

# Save each in a separate file
#write.table(deg_up, file = "DEG_Upregulated.txt", sep = "\t", row.names = FALSE, quote = FALSE)
#write.table(deg_down, file = "DEG_Downregulated.txt", sep = "\t", row.names = FALSE, quote = FALSE)
##################

#deg_updown <- subset(deg_results, P.Value < 0.05 & abs(logFC) > 2)
#write.table(deg_updown, file = "DEG_all_filtered.txt", sep = "\t", row.names = FALSE, quote = FALSE)
#deg_updown <- read.table("DEG_all_filtered.txt", header = TRUE, sep = "\t", stringsAsFactors = FALSE)
##gene_names <- deg_updown$GeneSymbol
#gene_names <- gene_names[!is.na(gene_names)]      # remove NA
#gene_names <- unique(gene_names)                  # remove duplicates (optional)
#write.table(gene_names, file = "Filtered_GeneSymbols.txt",quote = FALSE, row.names = FALSE, col.names = FALSE)
# Load file
###genes <- readLines("Filtered_GeneSymbols.txt")

# Remove empty or invalid lines
#
#genes <- genes[genes != "" & !is.na(genes)]

# Save again
#writeLines(genes, "Filtered_GeneSymbols_cleaned.txt")


##############################################################
#volcano plot

library(dplyr)

deg_results.meanigful <- deg_results %>%
  mutate(
    negLogP = -log10(adj.P.Val),   # اگر adj.P.Val داری
    Regulation = case_when(
      adj.P.Val < 0.05 & logFC > 0 ~ "Upregulated",
      adj.P.Val < 0.05 & logFC < 0 ~ "Downregulated",
      TRUE ~ "Not Significant"
    )
  )
deg_results.meanigful <- deg_results %>%
  mutate(
    negLogP = -log10(P.Value),   
    Regulation = case_when(
      P.Value < 0.05 & logFC > 0 ~ "Upregulated",
      P.Value < 0.05 & logFC < 0 ~ "Downregulated",
      TRUE ~ "Not Significant"
    )
  )
colnames(deg_results.meanigful)
head(deg_results.meanigful)


target_genes <- c("MMP1", "MMP14", "MMP9")

deg_targets_top <- deg_results.meanigful %>%
  filter(GeneSymbol %in% target_genes) %>%             
  group_by(GeneSymbol) %>%                            
  slice_max(order_by = abs(logFC), n = 1) %>%          
  ungroup()
##############
volcano_plot <- ggplot(deg_results.meanigful, aes(x = logFC, y = negLogP)) +
  geom_point(aes(color = Regulation), alpha = 0.7, size = 2) +
  geom_label(
    data = deg_targets_top,
    aes(label = GeneSymbol),
    size = 3,
    linewidth = 0.3,
    label.padding = unit(0.15, "lines"),
    fill = "white",
    alpha = 0.85,
    fontface = "bold"
  ) +
  scale_color_manual(values = c(
    "Upregulated" = "#1F4570",      # dark blue
    "Downregulated" = "#9BB3D3",      # light blue
    "Not Significant" = "grey"
  )) +
  labs(
    title = "Volcano Plot — Highlighted Target Genes",
    x = "Fold change (log2)",
    y = "-log10(P-value)"
  ) +
  theme_minimal() +
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    axis.line = element_line(color = "black", linewidth = 1),
    axis.title.x = element_text(face = "bold", size = 13),
    axis.title.y = element_text(face = "bold", size = 13),
    axis.text = element_text(color = "black")
  )

# print
print(volcano_plot)


####################################################################################
#Loading packages
library(clusterProfiler)
library(org.Hs.eg.db)
library(enrichplot)
library(ggplot2)

#Step 1: Filtering significant genes
deg_updown <- subset(deg_results, adj.P.Val < 0.01 & abs(logFC) > 2 & !is.na(GeneSymbol))
write.table(deg_updown, file = "DEG_all_filtered(0.01).txt", sep = "\t", row.names = FALSE, quote = FALSE)

#Step 2: Extracting gene names
gene_names <- unique(deg_updown$GeneSymbol)
write.table(gene_names, file = "DEG_GeneSymbols_only1.txt", quote = FALSE, row.names = FALSE, col.names = FALSE)

# Step 3: Mapping to Entrez ID
entrez_ids <- bitr(gene_names, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db)

# Step 4: GO analysis for biological pathways
ego <- enrichGO(gene = entrez_ids$ENTREZID,
                OrgDb = org.Hs.eg.db,
                ont = "BP",
                pAdjustMethod = "BH",
                pvalueCutoff = 0.05,
                qvalueCutoff = 0.2,
                readable = TRUE)

#Step 5: Filtering pathways related to metastasis
metastasis_terms <- c("metastasis", "migration", "invasion", "EMT", "adhesion", "angiogenesis")
ego_metastasis <- ego
ego_metastasis@result <- ego@result[
  grepl(paste(metastasis_terms, collapse = "|"), ego@result$Description, ignore.case = TRUE),
]

#Step 6: Extracting genes involved in metastasis pathways
gene_nodes <- unique(unlist(strsplit(ego_metastasis@result$geneID, "/")))

#Step 7: Creating custom colors for nodes
gene_colors <- rep("grey", length(gene_nodes))
names(gene_colors) <- gene_nodes
gene_colors["MMP14"] <- "blue"  # بولد کردن ژن MMP14

#Step 8: Drawing a circular network
cnetplot(ego_metastasis, circular = TRUE, colorEdge = TRUE,
         showCategory = length(ego_metastasis@result$ID),
         node_color = gene_colors)

#step 8: Saving the plot
ggsave("Metastasis_Circular_Network_MMP14.pdf", width = 10, height = 8)
##############################################################################

library(clusterProfiler)
library(enrichplot)
library(ggplot2)

#Drawing the network and saving it into a variable
p <- cnetplot(ego_metastasis,
              circular = TRUE,
              colorEdge = TRUE,
              showCategory = length(ego_metastasis@result$ID))

#Adding custom colors and sizes for selected genes
highlight_genes <- c("MMP14", "MMP1", "MMP9")

p <- p + 
  geom_point(data = subset(p$data, name %in% highlight_genes),
             aes(x = x, y = y),
             color = c("red", "blue", "Purple")[match(subset(p$data, name %in% highlight_genes)$name, highlight_genes)],
             size = 6) +
  geom_text(data = subset(p$data, name %in% highlight_genes),
            aes(x = x, y = y, label = name),
            color = c("red", "blue", "Purple")[match(subset(p$data, name %in% highlight_genes)$name, highlight_genes)],
            size = 5, fontface = "bold", vjust = -1)

# print
print(p)

# Save plot
ggsave("Metastasis_Circular_Network_Bold_MMPs.pdf", plot = p, width = 10, height = 8)
ggsave("volcano_plot_high_res.png", volcano_plot,
       width = 8, height = 6, dpi = 600)



