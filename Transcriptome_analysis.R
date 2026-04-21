######Transcriptome analysis######
rm(list=ls())

######One. Differential expression analysis######
library(dplyr)
library(ggplot2)
library(DESeq2)
count=read.csv("D:/MASH/input_data/TRANS_count.csv")
rownames(count)=count$gene_id
geneid_ref=count%>%dplyr::select(gene_id,gene_name)

tissues <- c("Blood", "Liver", "Muscle", "WAT", "Cho", "BAT")
deseq_results <- list()
for (tissue in tissues) {
    control_samples <- paste0(tissue, "R_N", 1:3)
    treatment_samples <- paste0(tissue, "R_G", 1:3)
    
    
    expr_matrix <- count[, c(control_samples, treatment_samples)]
    rownames(expr_matrix) <- count$gene_id
    colSums(expr_matrix) 
    
    
    condition <- factor(c(rep("Control", 3), rep("Treatment", 3)))
    coldata <- data.frame(row.names = colnames(expr_matrix),
                          condition = condition)
    
    dds <- DESeqDataSetFromMatrix(countData = expr_matrix,
                                  colData = coldata,
                                  design = ~ condition)
    
    # filtered
    dds <- dds[rowSums(counts(dds)) > 0, ]
    dds <- DESeq(dds)
    res <- results(dds)
    
    vsd <- vst(dds, blind = FALSE)
    
    # add gene_name and gene_description
    res_df <- as.data.frame(res)
    res_df$gene_id <- rownames(res_df)
    res_annotated <- res_df %>%
        left_join(count[, c("gene_id", "gene_name", "gene_description")], by = "gene_id")
    
    # Save
    res_annotated <- res_annotated[order(res_annotated$pvalue), ]
    deseq_results[[tissue]] <- res_annotated
    
    rownames(res_annotated) <- res_annotated$gene_id
    res_annotated=res_annotated%>%
        dplyr::select(-gene_id)
    write.csv(res_annotated,
              file = paste0("D:/MASH/output_data/TRANS_DEG/", tissue, "_deg.csv"))
}

######Two. PCA analysis######
library(dplyr)
library(ggplot2)
fpkm = read.csv("D:/MASH/input_data/TRANS_fpkm.csv", row.names = 1)
colnames(fpkm)

# 输入输出路径
input_path <- "D:/MASH/output_data/TRANS_CLEAN"
out_dir <- "D:/MASH/output_data/TRANS_PCA"
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

tissues <- c("Blood", "Liver",  "WAT", "BAT","Muscle","Cho")

tissue_colors <- c(
    "Blood" = "#E41A1C",
    "Liver" = "#377EB8",
    "WAT" = "#984EA3",
    "BAT" = "#FFD700",
    "Muscle" = "#4DAF4A",
    "Cho" = "#FF7F00"
)
tissue_display <- c(
    "Blood"  = "Blood",
    "Liver"  = "Liver",
    "WAT"    = "WAT",
    "BAT"    = "BAT",
    "Muscle" = "Muscle",
    "Cho"    = "Gallbladder"
)
# ---- remove zero var ----
filter_zero_var <- function(mat, var_cut = 1e-6) {
    row_vars <- apply(mat, 1, function(x) var(x, na.rm = TRUE))
    mat[row_vars > var_cut, , drop = FALSE]
}

#
for (tissue in tissues) {
    cols <- grep(paste0("^", tissue, "R?_(N|G)[123]$"), colnames(fpkm), value = TRUE)
    if (length(cols) == 0) next
    
    dat <- fpkm[, cols, drop = FALSE]
    dat <- dat[rowSums(dat) > 0, , drop = FALSE]
    dat <- filter_zero_var(dat)
    
    if (nrow(dat) < 2) {
        message("pass ", tissue, "few gene")
        next
    }
    
    dat_log <- log2(dat + 1)
    pca_res <- prcomp(t(dat_log), scale. = TRUE)
    
    Groups <- sub(".*_(N|G)[123]$", "\\1", cols)
    Groups <- ifelse(Groups == "N", "NCD", "GAN")
    
    pca_df <- data.frame(pca_res$x, Group = Groups)
    
    p <- ggplot(pca_df, aes(PC1, PC2, color = Group)) +
        geom_point(size = 4) +
        scale_color_manual(values = c("NCD" = "#1F77B4", "GAN" = "#D62728")) +
        theme_bw(base_size = 14) +
        labs(
            title = tissue_display[tissue],
            x = paste0("PC1 (", round(summary(pca_res)$importance[2, 1] * 100, 1), "%)"),
            y = paste0("PC2 (", round(summary(pca_res)$importance[2, 2] * 100, 1), "%)")
        ) +
        theme(plot.title = element_text(hjust = 0.5, face = "bold"))
    
    ggsave(file.path(out_dir, paste0(tissue, "_PCA.png")),
           plot = p, width = 4, height = 4, dpi = 300)
}

# all tissue in one figure
expr_cols <- grep("_(N|G)[123]$", colnames(fpkm), value = TRUE)

expr <- fpkm[, expr_cols, drop = FALSE]
expr <- expr[rowSums(expr) > 0, , drop = FALSE]
expr <- filter_zero_var(expr)
expr_log <- log2(expr + 1)

sample_info <- data.frame(
    Sample = expr_cols,
    Tissue = sub("R_.*", "", expr_cols),
    Group = sub(".*_(N|G)[123]$", "\\1", expr_cols)
)
sample_info$Group <- ifelse(sample_info$Group == "N", "NCD", "GAN")

pca_all <- prcomp(t(expr_log), scale. = TRUE)
pca_all_df <- data.frame(pca_all$x, sample_info)

p_all <- ggplot(pca_all_df, aes(PC1, PC2, color = Tissue, shape = Group)) +
    geom_point(size = 3) +
    scale_color_manual(values = tissue_colors) +
    scale_shape_manual(values = c("NCD" = 16, "GAN" = 17)) +
    theme_bw(base_size = 14) +
    labs(
        title = "",
        x = paste0("PC1 (", round(summary(pca_all)$importance[2, 1] * 100, 1), "%)"),
        y = paste0("PC2 (", round(summary(pca_all)$importance[2, 2] * 100, 1), "%)")
    ) +
    theme(plot.title = element_text(hjust = 0.5, face = "bold"))

ggsave(file.path(out_dir, "All_Tissues_PCA.png"),
       plot = p_all, width = 6, height = 5, dpi = 600)

######Three.DEGs######
library(dplyr)
library(readr)
library(VennDiagram)
library(ggplot2)
library(UpSetR)

deg_dir <- "D:/MASH/output_data/TRANS_DEG"
tissues <- c("Blood", "Liver", "WAT", "BAT", "Muscle","Cho")
tissue_colors <- c(
    "Blood" = "#E41A1C",
    "Liver" = "#377EB8",
    "WAT" = "#984EA3",
    "BAT" = "#FFD700",
    "Muscle" = "#4DAF4A",
    "Cho" = "#FF7F00"
)
set_colors <- c(
    "Blood" = "#E41A1C",
    "Liver" = "#377EB8",
    "WAT" = "#984EA3",
    "BAT" = "#FFD700",
    "Muscle" = "#4DAF4A",
    "Cho" = "#FF7F00"
)
tissue_display <- c(
    "Blood"  = "Blood",
    "Liver"  = "Liver",
    "WAT"    = "WAT",
    "BAT"    = "BAT",
    "Muscle" = "Muscle",
    "Cho"    = "Gallbladder"
)

get_genes <- function(file_path) {
    df <- read_csv(file_path)
    up <- df %>% filter(log2FoldChange > 0.585 & pvalue < 0.05) %>% pull(gene_name) %>% na.omit() %>% unique()
    down <- df %>% filter(log2FoldChange < -0.585 & pvalue < 0.05) %>% pull(gene_name) %>% na.omit() %>% unique()
    all_genes <- union(up, down)
    list(ALL = all_genes, UP = up, DOWN = down)
}
volcano_dir <- file.path(deg_dir, "Volcano")
dir.create(volcano_dir, showWarnings = FALSE, recursive = TRUE)

# volcano plot function
plot_volcano <- function(df, tissue) {
    
    df <- df %>%
        mutate(
            Significant = case_when(
                log2FoldChange > 0.585 & pvalue < 0.05  ~ "Up",
                log2FoldChange < -0.585 & pvalue < 0.05 ~ "Down",
                TRUE ~ "No sig"
            )
        )
    
    # summary count
    n_down <- sum(df$Significant == "Down")
    n_ns   <- sum(df$Significant == "No sig")
    n_up   <- sum(df$Significant == "Up")
    
    df$Significant <- factor(
        df$Significant,
        levels = c("Down", "No sig", "Up")
    )
    
    # label
    legend_labels <- c(
        "Down"   = paste0("Down (", n_down, ")"),
        "No sig" = paste0("No sig (", n_ns, ")"),
        "Up"     = paste0("Up (", n_up, ")")
    )
    
    p <- ggplot(df, aes(x = log2FoldChange, y = -log10(pvalue))) +
        geom_point(aes(color = Significant), size = 1.2, alpha = 0.8) +
        scale_color_manual(
            values = c(
                "Down"   = "#286faf",
                "No sig" = "grey80",
                "Up"     = "#b52330"
            ),
            breaks = c("Down", "No sig", "Up"),
            labels = legend_labels
        ) +
        geom_vline(xintercept = c(-0.585, 0.585), linetype = "dashed") +
        geom_hline(yintercept = -log10(0.05), linetype = "dashed") +
        theme_classic(base_size = 20) +
        labs(
            title = tissue_display[tissue],
            x = expression(Log[2]~"(Fold Change)"),
            y = expression(-Log[10]~"(p.value)")
        ) +
        theme(
            plot.title = element_text(hjust = 0.5, face = "bold"),
            
            axis.text.x = element_text(size = 18),
            axis.text.y = element_text(size = 18),
            
            legend.position = "right",
            legend.direction = "vertical",
            legend.title = element_blank(),
            legend.key.size = unit(1, "cm"),
            legend.text = element_text(size = 15)
        )
    
    ggsave(
        filename = file.path(volcano_dir, paste0(tissue, "_Volcano.png")),
        plot = p,
        width = 7,
        height = 6,
        dpi = 600
    )
}
for (tissue in tissues) {
    deg_file <- file.path(deg_dir, paste0(tissue, "_deg.csv"))
    if (!file.exists(deg_file)) next
    
    df <- read_csv(deg_file)
    plot_volcano(df, tissue)
}

gene_list <- list(ALL = list(), UP = list(), DOWN = list())
for (tissue in tissues) {
    deg_file <- file.path(deg_dir, paste0(tissue, "_deg.csv"))
    genes <- get_genes(deg_file)
    gene_list$ALL[[tissue]] <- genes$ALL
    gene_list$UP[[tissue]] <- genes$UP
    gene_list$DOWN[[tissue]] <- genes$DOWN
}

output_dir <- deg_dir
dir.create(output_dir, showWarnings = FALSE)

# ---------------------------
# UP UpSet
# ---------------------------

gene_sets <- gene_list$UP[sapply(gene_list$UP, length) > 0]
gene_counts <- sapply(gene_sets, length)
sorted_tissues <- names(sort(gene_counts, decreasing = TRUE))
gene_sets_sorted <- gene_sets[sorted_tissues]
upset_data <- fromList(gene_sets_sorted)
colnames(upset_data) <- tissue_display[colnames(upset_data)]
colors_sorted <- set_colors[sorted_tissues]

png(file.path(output_dir, "UpSet_UP.png"), width = 800, height = 500)
upset(
    upset_data,
    nsets = length(gene_sets_sorted),
    order.by = "freq",
    nintersects = 12, 
    point.size = 5, 
    line.size = 2, 
    sets.bar.color = colors_sorted,
    main.bar.color = "#b52330",
    # main.bar.color = "#286faf",
    matrix.color = "black",
    text.scale = c(2, 3, 2, 2.5, 3, 3)
)
dev.off()

# ---------------------------
# DOWN UpSet
# ---------------------------
gene_sets <- gene_list$DOWN[sapply(gene_list$DOWN, length) > 0]
gene_counts <- sapply(gene_sets, length)
sorted_tissues <- names(sort(gene_counts, decreasing = TRUE))
gene_sets_sorted <- gene_sets[sorted_tissues]
upset_data <- fromList(gene_sets_sorted)
colnames(upset_data) <- tissue_display[colnames(upset_data)]
colors_sorted <- set_colors[sorted_tissues]

png(file.path(output_dir, "UpSet_DOWN.png"), width = 800, height = 500)
upset(
    upset_data,
    nsets = length(gene_sets_sorted),
    order.by = "freq",
    nintersects = 12, 
    point.size = 5, 
    line.size = 2, 
    sets.bar.color = colors_sorted,
    # main.bar.color = "#b52330",
    main.bar.color = "#286faf",
    matrix.color = "black",
    text.scale = c(2, 3, 2, 2.5, 3, 3)
)
dev.off()

# ---------------------------
# ALL UpSet 
# ---------------------------
gene_sets <- gene_list$ALL
gene_sets <- gene_sets[sapply(gene_sets, length) > 0]
gene_counts <- sapply(gene_sets, length)
sorted_tissues <- names(sort(gene_counts, decreasing = TRUE))
gene_sets_sorted <- gene_sets[sorted_tissues]
upset_data <- fromList(gene_sets_sorted)
colors_sorted <- set_colors[sorted_tissues]

png(file.path(output_dir, "UpSet_ALL.png"), width = 1400, height = 900)
upset(
    upset_data,
    nsets = length(gene_sets_sorted),
    order.by = "freq",
    sets.bar.color = colors_sorted,
    main.bar.color = "#56B4E9",
    matrix.color = "#FF5733",
    text.scale = c(2, 3, 1.5, 1.5, 3, 2)
)
dev.off()

######Four.DEGs across tissues######
library(dplyr)
library(ggplot2)

tissues <- c("Blood", "Liver",  "WAT", "BAT","Muscle","Cho" )

deseq_results <- list()

for (tissue in tissues) {
    file_path <- paste0("D:/MASH/output_data/TRANS_DEG/", tissue, "_deg.csv")
    df <- read.csv(file_path, stringsAsFactors = FALSE)
    rownames(df) <- df$gene_id  # 如果需要保留行名
    deseq_results[[tissue]] <- df
}

tissue_colors <-c(
    "Blood" = "#E41A1C",
    "Liver" = "#377EB8",
    "WAT" = "#984EA3",
    "BAT" = "#FFD700",
    "Muscle" = "#4DAF4A",
    "Cho" = "#FF7F00"
)
tissue_display <- c(
    "Blood"  = "Blood",
    "Liver"  = "Liver",
    "WAT"    = "WAT",
    "BAT"    = "BAT",
    "Muscle" = "Muscle",
    "Cho"    = "Gallbladder"
)


head(df)

# 
gene_lists <- list(ALL = list(), UP = list(), DOWN = list())

for (tissue in tissues) {
    res_df <- deseq_results[[tissue]]
    
    # define sig
    res_df$sig <- "nosig"
    res_df$sig[res_df$pvalue < 0.05 & res_df$log2FoldChange > 0.585] <- "UP"
    res_df$sig[res_df$pvalue < 0.05 & res_df$log2FoldChange < -0.585] <- "DOWN"
    
    deseq_results[[tissue]] <- res_df
    
    all_genes <- res_df %>% filter(sig %in% c("UP", "DOWN")) %>% pull(gene_name) %>% na.omit() %>% unique()
    up_genes <- res_df %>% filter(sig == "UP" & !is.na(gene_name)) %>% pull(gene_name)
    down_genes <- res_df %>% filter(sig == "DOWN" & !is.na(gene_name)) %>% pull(gene_name)
    
    gene_lists$ALL[[tissue]] <- all_genes
    gene_lists$UP[[tissue]] <- up_genes
    gene_lists$DOWN[[tissue]] <- down_genes
}
#sig gene
deseq_results_sig <- lapply(deseq_results, function(df) df %>% filter(sig %in% c("UP", "DOWN")))

output_dir <- "D:/MASH/output_data/TRANS_acrosstissue_gene"
if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)

# summary freq and reorder
count_genes_across_tissues <- function(gene_list_per_tissue) {
    
    all_genes <- unlist(gene_list_per_tissue)
    
    gene_freq <- table(all_genes)
    
    df <- as.data.frame(gene_freq, stringsAsFactors = FALSE)
    colnames(df) <- c("gene", "tissue_count")
    
    df$tissue <- sapply(df$gene, function(g){
        tissues_hit <- names(gene_list_per_tissue)[sapply(gene_list_per_tissue, function(x) g %in% x)]
        paste(tissues_hit, collapse = "/")
    })
    
    df <- df[order(-df$tissue_count), ]
    
    return(df)
}

for (type in c("ALL", "UP", "DOWN")) {
    
    message("Processing TRANS: ", type)
    
    # 1）freq
    gene_freq_df <- count_genes_across_tissues(gene_lists[[type]])
    
    # 2）info
    sig_info_df <- read.csv(
        file.path(output_dir, paste0(type, "_sig_gene_info.csv")),
        stringsAsFactors = FALSE
    )
    
    # 3）average log2FC
    geo_fc_df <- sig_info_df %>%
        group_by(gene_name) %>%
        summarise(
            geo_log2FC = mean(abs(log2FoldChange)) 
        ) %>% ungroup()
    
    # 4）merge freq and geo_log2FC
    merged_df <- gene_freq_df %>%
        rename(gene_name = gene) %>%
        left_join(geo_fc_df, by = "gene_name") %>%
        arrange(desc(tissue_count), desc(abs(geo_log2FC)))
# 
#     5）save
    write.csv(
        merged_df,
        file = file.path(output_dir, paste0(type, "_gene_across_tissues.csv")),
        row.names = FALSE
    )
}


# create output directory 
sig_info_dir <- "D:/MASH/output_data/TRANS_acrosstissue_gene"
if (!dir.exists(sig_info_dir)) dir.create(sig_info_dir, recursive = TRUE)

# 
sig_gene_tables <- list(ALL = data.frame(), UP = data.frame(), DOWN = data.frame())

for (tissue in tissues) {
    df <- deseq_results[[tissue]]
    sig_df <- df %>% filter(sig %in% c("UP", "DOWN"))
    if (nrow(sig_df) == 0) next
    
    # add tissue information
    sig_df$tissue <- tissue
    
    # 
    sig_gene_tables$ALL <- rbind(sig_gene_tables$ALL, sig_df)
    sig_gene_tables$UP  <- rbind(sig_gene_tables$UP, sig_df %>% filter(sig == "UP"))
    sig_gene_tables$DOWN <- rbind(sig_gene_tables$DOWN, sig_df %>% filter(sig == "DOWN"))
}

# save all,up,down data
write.csv(sig_gene_tables$ALL,  file.path(sig_info_dir, "ALL_sig_gene_info.csv"),  row.names = FALSE)
write.csv(sig_gene_tables$UP,   file.path(sig_info_dir, "UP_sig_gene_info.csv"),   row.names = FALSE)
write.csv(sig_gene_tables$DOWN, file.path(sig_info_dir, "DOWN_sig_gene_info.csv"), row.names = FALSE)

tissue_colors <-c(
    "Blood" = "#E41A1C",
    "Liver" = "#377EB8",
    "WAT" = "#984EA3",
    "BAT" = "#FFD700",
    "Muscle" = "#4DAF4A",
    "Cho" = "#FF7F00"
)
tissue_display <- c(
    "Blood"  = "Blood",
    "Liver"  = "Liver",
    "WAT"    = "WAT",
    "BAT"    = "BAT",
    "Muscle" = "Muscle",
    "Cho"    = "Gallbladder"
)

all=read.csv("D:/MASH/output_data/TRANS_acrosstissue_gene/ALL_gene_across_tissues.csv")
info=read.csv("D:/MASH/output_data/TRANS_acrosstissue_gene/ALL_sig_gene_info.csv")
head(all)
head(info)
top40_genes <- all$gene_name[1:40]
library(dplyr)

plot_df <- info %>%
    filter(gene_name %in% top40_genes) %>%
    mutate(
        neglog10p = -log10(pvalue),   # ← 这里用 p
        Direction = sig
    )
plot_df$Direction <- factor(
    plot_df$Direction,
    levels = c("UP", "DOWN"),
    labels = c("Up", "Down")
)
plot_df$gene_name <- factor(
    plot_df$gene_name,
    levels = rev(top20_genes)
)
tissue_order <- c("Blood", "Liver",  "WAT",  "BAT" ,"Muscle","Cho")
plot_df$tissue <- factor(
    plot_df$tissue,
    levels = tissue_order
)
p <- ggplot(
    plot_df,
    aes(x = tissue, y = gene_name)
) +
    geom_point(
        aes(
            size  = neglog10p,
            fill  = tissue,
            shape = Direction
        ),
        alpha  = 1,
        stroke = 1,
        color  = "black"
    ) +
    scale_fill_manual(values = tissue_colors, labels = tissue_display) +  
    scale_shape_manual(
        values = c(
            "Up"   = 24,  # ▲
            "Down" = 25   # ▼
        )
    ) +
    scale_size(range = c(1, 6)) +
    guides(
        fill = guide_legend(
            order = 1,
            override.aes = list(shape = 24, size = 5, alpha = 1)
        ),
        shape = guide_legend(
            order = 2,
            override.aes = list(size = 5, fill = "grey70", alpha = 1)
        ),
        size = guide_legend(
            order = 3,
            title = expression(-Log[10](pvalue)),
            override.aes = list(shape = 24, fill = "grey70", alpha = 1)
        )
    ) +
    labs(
        title = "",
        x     = "",
        y     = "",
        fill  = "Tissue",
        shape = "GAN/NCD",
        size  = expression(-Log[10](p.value))
    ) +
    theme_bw() +
    theme(
        axis.text.x = element_text(angle = 45, hjust = 1, size  = 12),
        axis.text.y = element_text(size = 12),
        axis.title.x = element_text(size = 14, face = "bold"),
        axis.title.y = element_text(size = 14, face = "bold"),
        legend.title = element_text(size = 13, face = "bold"),
        legend.text  = element_text(size = 11),
        plot.title   = element_text(size = 16, face = "bold", hjust = 0.5)
    ) +
    scale_x_discrete(labels = tissue_display)  # <- x 轴也改

print(p)
ggsave("D:/MASH/output_data/TRANS_acrosstissue_gene/BOTH_top40_bubble_enhanced.png",
       plot = p, width = 7, height = 8, dpi = 600)

#####Five. GO and KEGG enrichment######
library(clusterProfiler)
library(org.Mm.eg.db) 
library(AnnotationDbi)
library(ggplot2)
library(dplyr)
library(tools)
tissues <- c("Blood", "Liver",  "WAT", "BAT", "Muscle", "Cho")
tissue_display <- c(
    "Blood"  = "Blood",
    "Liver"  = "Liver",
    "WAT"    = "WAT",
    "BAT"    = "BAT",
    "Muscle" = "Muscle",
    "Cho"    = "Gallbladder"
)

deseq_results <- list()

for (tissue in tissues) {
    file_path <- paste0("D:/MASH/output_data/TRANS_DEG/", tissue, "_deg.csv")
    df <- read.csv(file_path, stringsAsFactors = FALSE)
    rownames(df) <- df$gene_id 
    deseq_results[[tissue]] <- df
}
options(timeout = 300)

go_results_list <- list()
kegg_results_list <- list()
diffgene_stat_list <- list()

deseq_results
for (tissue in names(deseq_results)) {
    
    res_df <- deseq_results[[tissue]]
    
    # 1.sig info
    res_df$sig <- "nosig"
    res_df$sig[res_df$pvalue < 0.05 & res_df$log2FoldChange > 0.585] <- "UP"
    res_df$sig[res_df$pvalue < 0.05 & res_df$log2FoldChange < -0.585] <- "DOWN"
    
    
    # 2.count
    diffgene_stat_list[[tissue]] <- data.frame(
        tissue = tissue,
        UP = sum(res_df$sig == "UP"),
        DOWN = sum(res_df$sig == "DOWN"),
        unchange = sum(res_df$sig == "nosig")
    )
    # 3. Get UP and Down gene list
    all_genes_symbol <- res_df %>% filter(sig %in% c("UP", "DOWN")) %>% pull(gene_name) %>% na.omit() %>% unique()
    up_genes_symbol <- res_df %>% filter(sig == "UP" & !is.na(gene_name)) %>% pull(gene_name)
    down_genes_symbol <- res_df %>% filter(sig == "DOWN" & !is.na(gene_name)) %>% pull(gene_name)
    
    # 4. GO enrichment
    go_all <- enrichGO(gene = all_genes_symbol, OrgDb = org.Mm.eg.db,
                       keyType = "SYMBOL", ont = "BP",
                       pvalueCutoff = 1, qvalueCutoff = 1, readable = TRUE)
    go_up <- enrichGO(gene = up_genes_symbol, OrgDb = org.Mm.eg.db,
                      keyType = "SYMBOL", ont = "BP",
                      pvalueCutoff = 1, qvalueCutoff = 1, readable = TRUE)
    go_down <- enrichGO(gene = down_genes_symbol, OrgDb = org.Mm.eg.db,
                        keyType = "SYMBOL", ont = "BP",
                        pvalueCutoff = 1, qvalueCutoff = 1, readable = TRUE)
    
    # Filtered p<0.05,q<0.1
    process_go_df <- function(go_obj) {
        df <- as.data.frame(go_obj@result) %>%
            filter(pvalue < 0.05 & qvalue < 0.1) %>%
            mutate(logp = -log10(qvalue),
                   Description = toTitleCase(as.character(Description))) %>%
            arrange(desc(logp), desc(Count)) %>%
            mutate(Description = factor(Description, levels = rev(Description)))
        go_obj@result <- df
        return(go_obj)
    }
    
    go_all <- process_go_df(go_all)
    go_up <- process_go_df(go_up)
    go_down <- process_go_df(go_down)
    
    # Kegg enrichment
    all_genes_entrez <- mapIds(org.Mm.eg.db, keys = all_genes_symbol, column = "ENTREZID", keytype = "SYMBOL", multiVals = "first") %>% na.omit() %>% unique()
    up_genes_entrez <- mapIds(org.Mm.eg.db, keys = up_genes_symbol, column = "ENTREZID", keytype = "SYMBOL", multiVals = "first") %>% na.omit() %>% unique()
    down_genes_entrez <- mapIds(org.Mm.eg.db, keys = down_genes_symbol, column = "ENTREZID", keytype = "SYMBOL", multiVals = "first") %>% na.omit() %>% unique()
    
    kegg_all <- enrichKEGG(gene = all_genes_entrez, organism = "mmu", keyType = "kegg", pvalueCutoff = 1, qvalueCutoff = 1)
    kegg_up <- enrichKEGG(gene = up_genes_entrez, organism = "mmu", keyType = "kegg", pvalueCutoff = 1, qvalueCutoff = 1)
    kegg_down <- enrichKEGG(gene = down_genes_entrez, organism = "mmu", keyType = "kegg", pvalueCutoff = 1, qvalueCutoff = 1)
    
    kegg_all <- setReadable(kegg_all, OrgDb = org.Mm.eg.db, keyType = "ENTREZID")
    kegg_up <- setReadable(kegg_up, OrgDb = org.Mm.eg.db, keyType = "ENTREZID")
    kegg_down <- setReadable(kegg_down, OrgDb = org.Mm.eg.db, keyType = "ENTREZID")
    
    # filtered p<0.05,q<0.1 
    process_kegg_df <- function(kegg_obj) {
        df <- as.data.frame(kegg_obj@result) %>%
            filter(pvalue < 0.05 & qvalue < 0.1) %>%
            mutate(logp = -log10(qvalue),
                   Description = toTitleCase(as.character(Description))) %>%
            arrange(desc(logp), desc(Count)) %>%
            mutate(Description = factor(Description, levels = rev(Description)))
        kegg_obj@result <- df
        return(kegg_obj)
    }
    
    kegg_all <- process_kegg_df(kegg_all)
    kegg_up <- process_kegg_df(kegg_up)
    kegg_down <- process_kegg_df(kegg_down)
    
    # save list
    go_results_list[[tissue]] <- list(ALL = go_all, UP = go_up, DOWN = go_down)
    kegg_results_list[[tissue]] <- list(ALL = kegg_all, UP = kegg_up, DOWN = kegg_down)
    
    #save CSV
    write.csv(as.data.frame(go_all), paste0("D:/MASH/output_data/TRANS_GOenrichment/", tissue, "_GO_ALL.csv"), row.names = FALSE)
    write.csv(as.data.frame(go_up), paste0("D:/MASH/output_data/TRANS_GOenrichment/", tissue, "_GO_UP.csv"), row.names = FALSE)
    write.csv(as.data.frame(go_down), paste0("D:/MASH/output_data/TRANS_GOenrichment/", tissue, "_GO_DOWN.csv"), row.names = FALSE)
    
    write.csv(as.data.frame(kegg_all), paste0("D:/MASH/output_data/TRANS_KEGGenrichment/", tissue, "_KEGG_ALL.csv"), row.names = FALSE)
    write.csv(as.data.frame(kegg_up), paste0("D:/MASH/output_data/TRANS_KEGGenrichment/", tissue, "_KEGG_UP.csv"), row.names = FALSE)
    write.csv(as.data.frame(kegg_down), paste0("D:/MASH/output_data/TRANS_KEGGenrichment/", tissue, "_KEGG_DOWN.csv"), row.names = FALSE)
} 
#Go and KEGG bubble plot

tissues <- c("Blood", "Liver", "WAT", "BAT", "Muscle", "Cho")
types <- c("ALL", "UP", "DOWN")

# 路径
go_path <- "D:/MASH/output_data/TRANS_GOenrichment"
kegg_path <- "D:/MASH/output_data/TRANS_KEGGenrichment"

# GO color set
get_go_colors <- function(type) {
    col_low <- switch(type, ALL="#fee8c8", UP="#f3e3d6", DOWN="#e7f0f2")
    col_high <- switch(type, ALL="#e34a33", UP="#b52330", DOWN="#286faf")
    return(list(low=col_low, high=col_high))
}

# KEGG color set
get_kegg_colors <- function(type) {
    col_low <- switch(type, ALL="#fff8b0", UP="#e8daf8", DOWN="#d4efdf")
    col_high <- switch(type, ALL="#d4a017", UP="#6a0dad", DOWN="#1e6823")
    return(list(low=col_low, high=col_high))
}


# Bubblt plot function
plot_from_csv <- function(csv_file, save_path, type, is_kegg = TRUE) {
    if(!file.exists(csv_file)) return(NULL)
    df <- read.csv(csv_file, stringsAsFactors = FALSE)
    if(nrow(df) == 0) return(NULL)
    
    df$logp <- -log10(df$qvalue)
    df <- df %>%
        arrange(desc(logp), desc(Count)) %>%
        mutate(Description = factor(Description, levels = rev(Description)))
    
    df_plot <- head(df, min(10, nrow(df)))  # 可改成前 20 条
    size_col <- if("FoldEnrichment" %in% colnames(df_plot)) "FoldEnrichment" else "Count"
    
    cols <- if(is_kegg) get_kegg_colors(type) else get_go_colors(type)
    
    p <- ggplot(df_plot, aes(x=1, y=Description, size=.data[[size_col]], color=logp)) +
        geom_point(alpha=0.7) +
        scale_size(range=c(3,10)) +
        scale_color_gradient(low=cols$low, high=cols$high, name=expression(-Log[10](q.value))) +
        theme_classic() +
        guides(
            color = guide_colorbar(order = 1),
            size  = guide_legend(order = 2)
        ) +
        theme(axis.text.x=element_blank(), axis.ticks.x=element_blank()) +
        labs(x="", y="", size=size_col)
    
    ggsave(save_path, plot=p, width=6, height=4)
}

for(tissue in tissues) {
    for(type in types) {
        csv_file <- file.path(go_path, paste0(tissue, "_GO_", type, ".csv"))
        save_file <- file.path(go_path, paste0(tissue, "_GO_", type, "_bubble.png"))
        plot_from_csv(csv_file, save_file, type, is_kegg = FALSE)
        message("Saved GO: ", save_file)
    }
}

for(tissue in tissues) {
    for(type in types) {
        csv_file <- file.path(kegg_path, paste0(tissue, "_KEGG_", type, ".csv"))
        save_file <- file.path(kegg_path, paste0(tissue, "_KEGG_", type, "_bubble.png"))
        plot_from_csv(csv_file, save_file, type, is_kegg = TRUE)
        message("Saved KEGG: ", save_file)
    }
}

saveRDS(go_results_list, file = "D:/MASH/output_data/TRANS_GOenrichment/go_results_list.rds")
saveRDS(kegg_results_list, file = "D:/MASH/output_data/TRANS_KEGGenrichment/kegg_results_list.rds")

#all tissue difgene number summary
diffgene_num <- do.call(rbind, diffgene_stat_list)
library(tidyr)
library(dplyr)
tissue_colors <- c(
    "Blood" = "#E41A1C",
    "Liver" = "#377EB8",
    "WAT" = "#984EA3",
    "BAT" = "#FFD700",
    "Muscle" = "#4DAF4A",
    "Cho" = "#FF7F00"
)
plot_data <- diffgene_num %>%
    dplyr::select(tissue, UP, DOWN) %>%
    pivot_longer(cols = c("UP", "DOWN"),
                 names_to = "Direction",
                 values_to = "Count") %>%
    mutate(tissue_display = tissue_display[tissue])

plot_data$Direction <- factor(
    plot_data$Direction,
    levels = c("DOWN", "UP"),
    labels = c("Down", "Up")
)
plot_data$tissue_display <- factor(
    plot_data$tissue_display,
    levels = tissue_display
)

ggplot(plot_data, aes(x = tissue_display, y = Direction)) +
    geom_point(aes(size = Count, color = tissue), alpha = 0.8) +
    scale_color_manual(
        values = tissue_colors,              
        breaks = names(tissue_colors),        
        labels = tissue_display[names(tissue_colors)]  
    ) +
    scale_size(range = c(5, 20)) + 
    theme_classic(base_size = 14) +
    labs(
        title = "",
        x = "Tissue",
        y = "",
        color = "Tissue"
    ) +
    theme(
        axis.text.x = element_text(size = 16, angle = 45, hjust = 1),
        axis.text.y = element_text(size = 16),
        
        axis.title.x = element_text(size = 18, face = "bold"),
        axis.title.y = element_text(size = 18, face = "bold"),
        
        legend.text  = element_text(size = 15),
        legend.title = element_text(size = 16, face = "bold"),
        
        plot.title = element_text(size = 20, hjust = 0.5, face = "bold")
    ) +
    guides(size = "none")
ggsave("D:/MASH/output_data/TRANS_DEG/diffgene_num_bubbleplot.png",
       width = 8, height =4, dpi = 600)

######Six. Pathway analysis across tissues######
library(dplyr)
library(ggplot2)
library(tools)

tissue_colors <- c(
    "Blood" = "#D62728",
    "Liver" = "#FF7F0E",
    "WAT" = "#FFD700",
    "BAT" = "#8B4513",
    "Muscle" = "#1F77B4",
    "Cho" = "#9467BD",
    "Pancreas" = "#2CA02C"
)

# read enrichment results
go_results_list <- readRDS("D:/MASH/output_data/TRANS_GOenrichment/go_results_list.rds")
kegg_results_list <- readRDS("D:/MASH/output_data/TRANS_KEGGenrichment/kegg_results_list.rds")
convert_description_titlecase <- function(results_list) {
    tissues <- names(results_list)
    groups <- c("ALL", "UP", "DOWN")
    
    for (tissue in tissues) {
        for (grp in groups) {
            res <- results_list[[tissue]][[grp]]
            if (!is.null(res)) {
                df <- res@result
                if (!is.null(df) && "Description" %in% colnames(df)) {
                    res@result <- df
                    results_list[[tissue]][[grp]] <- res
                }
            }
        }
    }
    return(results_list)
}
go_results_list <- convert_description_titlecase(go_results_list)
kegg_results_list <- convert_description_titlecase(kegg_results_list)
head(kegg_results_list$Liver$ALL@result$Description)

# Function to extract pathway details and summary across tissues
extract_pathway_details_complete <- function(results_list, group = c("ALL","UP","DOWN")) {
    group <- match.arg(group)
    all_tissues <- names(results_list)
    
    all_entries <- do.call(rbind, lapply(all_tissues, function(tissue) {
        x <- results_list[[tissue]]
        if (!is.null(x[[group]])) {
            df <- x[[group]]@result
            if (!is.null(df) && nrow(df) > 0) {
                df <- df[, c("ID", "Description", "FoldEnrichment", "qvalue")]
                df$tissue <- tissue
                return(df)
            }
        }
        return(NULL)
    }))
    
    if (is.null(all_entries) || nrow(all_entries) == 0) return(NULL)
    
    all_pathways <- unique(all_entries[, c("ID", "Description")])
    colnames(all_pathways) <- c("Pathway_ID", "Description")
    
    detail_df <- do.call(rbind, lapply(1:nrow(all_pathways), function(i) {
        pid <- all_pathways$Pathway_ID[i]
        desc <- all_pathways$Description[i]
        
        do.call(rbind, lapply(all_tissues, function(tissue) {
            res <- results_list[[tissue]][[group]]
            if (!is.null(res)) {
                row <- res@result[res@result$ID == pid, ]
                if (nrow(row) > 0) {
                    return(data.frame(
                        Pathway_ID = pid,
                        Description = desc,
                        Tissue = tissue,
                        FoldEnrichment = row$FoldEnrichment,
                        qvalue = row$qvalue,
                        stringsAsFactors = FALSE
                    ))
                }
            }
            return(data.frame(
                Pathway_ID = pid,
                Description = desc,
                Tissue = tissue,
                FoldEnrichment = NA,
                qvalue = NA,
                stringsAsFactors = FALSE
            ))
        }))
    }))

    summary_df <- detail_df %>%
        filter(!is.na(qvalue)) %>%
        group_by(Pathway_ID, Description) %>%
        summarise(
            Enriched_Tissue_Count = n(),
            GeomMean_log10p = exp(mean(log(-log10(qvalue)))),  # 几何平均值
            .groups = "drop"
        )
    
    return(list(
        detail = detail_df,
        summary = summary_df
    ))
}


# Function: top20 pathway bubble plot

plot_top20_pathways <- function(detail_df, summary_df, title = "Pathway enrichment scatterplot") {
    top20_pathways <- summary_df %>%
        arrange(desc(Enriched_Tissue_Count), desc(GeomMean_log10p)) %>%
        slice_head(n = 20)
    
    plot_df <- detail_df %>%
        filter(Pathway_ID %in% top20_pathways$Pathway_ID) %>%
        mutate(
            log10_qvalue = -log10(qvalue),
            Tissue = factor(Tissue, levels = names(tissue_colors)),
            Description = factor(Description, levels = rev(top20_pathways$Description))
        )
    
    p <- ggplot(plot_df, aes(x = Tissue, y = Description)) +
        geom_point(aes(size = log10_qvalue, color = Tissue), alpha = 0.8) +
        scale_color_manual(values = tissue_colors) +
        scale_size(range = c(2, 10)) +
        labs(
            title = title,
            x = "Tissue",
            y = "Pathway Description",
            size = expression(-log[10](qvalue)),
            color = "Tissue"
        ) +
        guides(
            color = guide_legend(order = 1),
            size = guide_legend(order = 2)
        ) +
        theme_minimal() +
        theme(
            axis.text.x = element_text(angle = 45, hjust = 1),
            axis.text.y = element_text(size = 12),
            plot.title = element_text(hjust = 0.5)
        )
    
    return(p)
}


# top20 bubble

groups <- c("ALL","UP","DOWN")
for(gr in groups){
    go_summary <- extract_pathway_details_complete(go_results_list, gr)
    kegg_summary <- extract_pathway_details_complete(kegg_results_list, gr)
    
    if(!is.null(go_summary)){
        p <- plot_top20_pathways(go_summary$detail, go_summary$summary, paste0("GO ", gr, " Top20 Pathways"))
        ggsave(paste0("D:/MASH/output_data/GO_", gr, "_top20_scatter.png"), p, width = 10, height = 8)
    }
    
    if(!is.null(kegg_summary)){
        p <- plot_top20_pathways(kegg_summary$detail, kegg_summary$summary, paste0("KEGG ", gr, " Top20 Pathways"))
        ggsave(paste0("D:/MASH/output_data/KEGG_", gr, "_top20_scatter.png"), p, width = 10, height = 8)
    }
}


#liver作为关注重点
plot_top20_by_liver <- function(detail_df, title = "Top 20 Pathways (sorted by Liver p-value)") {
    
    # 1. 提取 Liver 并按 p 值排序
    liver_df <- detail_df %>%
        filter(Tissue == "Liver", !is.na(qvalue)) %>%
        arrange(qvalue)
    
    # 取前 20 条通路（不足 20 会自动处理）
    top_n <- min(20, nrow(liver_df))
    top20_pathways <- liver_df$Pathway_ID[1:top_n]
    top20_desc <- liver_df$Description[1:top_n]
    
    # 2. 提取所有组织中的这 20 条通路
    plot_df <- detail_df %>%
        filter(Pathway_ID %in% top20_pathways) %>%
        mutate(
            Tissue = factor(Tissue, levels = names(tissue_colors)),
            Description = factor(Description, levels = top20_desc)
        )
    
    # 3. 绘图
    p <- ggplot(plot_df, aes(x = Tissue, y = Description)) +
        geom_point(
            aes(
                size = -log10(qvalue),
                color = Tissue
            ),
            alpha = 0.8
        ) +
        scale_color_manual(values = tissue_colors) +
        scale_size(range = c(2, 10)) +
        labs(
            title = title,
            x = "Tissue",
            y = "Pathway Description",
            color = "Tissue",
            size = expression(-log[10](qvalue))
        ) +
        guides(
            color = guide_legend(order = 1),
            size = guide_legend(order = 2)
        ) +
        theme_minimal() +
        scale_y_discrete(limits = rev) +
        theme(
            axis.text.x = element_text(angle = 45, hjust = 1),
            axis.text.y = element_text(size = 12),
            plot.title = element_text(hjust = 0.5)
        )
    
    return(p)
}
run_Liver_sorted_plots <- function(go_results_list, kegg_results_list, outdir = "D:/NAFLD/output_data/") {
    
    groups <- c("ALL", "UP", "DOWN")
    
    for (gr in groups) {
        
        # 1. 先运行你的提取函数（你之前写的）
        go_s <- extract_pathway_details_complete(go_results_list, gr)
        kegg_s <- extract_pathway_details_complete(kegg_results_list, gr)
        
        # 2. GO 图
        if (!is.null(go_s)) {
            p_go <- plot_top20_by_liver(
                go_s$detail,
                paste0("GO ", gr, " - Top 20 Sorted by Liver p-value")
            )
            ggsave(
                paste0(outdir, "GO_", gr, "_Liver_sorted_top20.png"),
                p_go, width = 10, height = 8
            )
        }
        
        # 3. KEGG 图
        if (!is.null(kegg_s)) {
            p_kegg <- plot_top20_by_liver(
                kegg_s$detail,
                paste0("KEGG ", gr, " - Top 20 Sorted by Liver p-value")
            )
            ggsave(
                paste0(outdir, "KEGG_", gr, "_Liver_sorted_top20.png"),
                p_kegg, width = 10, height = 8
            )
        }
    }
}

run_Liver_sorted_plots(go_results_list, kegg_results_list)

######Seven. Merge UP/DOWN pathway and plot across tissues######
library(dplyr)
library(tidyr)
library(ggplot2)
library(readr)

# ===========================
# ===========================
tissues <- c("Blood", "Liver", "WAT", "BAT", "Muscle", "Cho", "Pancreas")
tissue_colors <- c(
    "Blood" = "#E41A1C",
    "Liver" = "#377EB8",
    "WAT" = "#984EA3",
    "BAT" = "#FFD700",
    "Muscle" = "#4DAF4A",
    "Cho" = "#FF7F00",
    "Pancreas" = "#A6761D"
)
tissue_order <- names(tissue_colors)
tissue_display <- c(
    "Blood"  = "Blood",
    "Liver"  = "Liver",
    "WAT"    = "WAT",
    "BAT"    = "BAT",
    "Muscle" = "Muscle",
    "Cho"    = "Gallbladder",
    "Pancreas" = "Pancreas"
)

# ---------------------------
# 函数：合并 UP / DOWN
# ---------------------------
merge_UP_DOWN_to_BOTH <- function(up_file, down_file, tissue_name){
    read_safe <- function(file){
        if(!file.exists(file)) return(tibble())
        df <- read.csv(file, check.names = FALSE, stringsAsFactors = FALSE)
        if(nrow(df) == 0) return(tibble())
        df
    }
    
    df_up <- read_safe(up_file) %>%
        mutate(Direction = "UP", Tissue = tissue_name) %>%
        mutate(across(everything(), as.character))
    
    df_down <- read_safe(down_file) %>%
        mutate(Direction = "DOWN", Tissue = tissue_name) %>%
        mutate(across(everything(), as.character))
    
    bind_rows(df_up, df_down)
}

# ---------------------------
# Function

geom_mean_safe_both <- function(x){
    x <- x[!is.na(x)]
    if(length(x) == 0) return(NA_real_)
    x[x <= 0] <- .Machine$double.xmin
    exp(mean(log(x)))
}

summarise_BOTH <- function(both_detail_df){
    summary_df <- both_detail_df %>%
        filter(!is.na(qvalue)) %>%
        group_by(Description) %>%
        summarise(Enriched_Tissue_Count = n_distinct(Tissue), .groups = "drop")
    
    ranking_df <- both_detail_df %>%
        filter(!is.na(qvalue)) %>%
        group_by(Description) %>%
        summarise(
            Enriched_Tissue_Count = n_distinct(Tissue),
            p_gmean = geom_mean_safe_both(as.numeric(qvalue)),
            .groups = "drop"
        ) %>%
        arrange(desc(Enriched_Tissue_Count), p_gmean)
    
    list(summary = summary_df, ranking = ranking_df)
}

plot_BOTH_top20 <- function(both_detail_df, both_ranking_df, out_png, title_prefix="GO", top_n=20){
    both_detail_df <- both_detail_df %>%
        mutate(neglog10p = -log10(ifelse(is.na(qvalue) | as.numeric(qvalue) <= 0, .Machine$double.xmin, as.numeric(qvalue))))
    
    top_keys <- head(both_ranking_df$Description, top_n)
    ordered_desc <- both_ranking_df %>%
        filter(Description %in% top_keys) %>%
        pull(Description)
    
    plot_df <- both_detail_df %>%
        filter(Description %in% top_keys) %>%
        mutate(
            Description = factor(Description, levels = rev(unique(ordered_desc))),
            Tissue = factor(Tissue, levels = tissue_order),
            Direction = factor(Direction, levels=c("UP","DOWN"), labels=c("Up","Down"))
        )
    
    p <- ggplot(plot_df, aes(x=Tissue, y=Description)) +
        geom_point(aes(size=neglog10p, fill=Tissue, shape=Direction),
                   stroke=1, alpha=0.3) +
        scale_fill_manual(values=tissue_colors) +
        scale_shape_manual(values=c("Up"=24,"Down"=25)) +
        scale_size(range=c(2,10)) +
        guides(
            fill = guide_legend(order=1, override.aes=list(shape=24, size=5, alpha=0.3)),
            shape = guide_legend(order=2, title="Direction", override.aes=list(size=5, fill="grey70", alpha=1)),
            size = guide_legend(order=3, title=expression(-Log[10](q.value)),
                                override.aes=list(shape=24, color="black", fill="grey70", alpha=1))
        ) +
        labs(
            title = paste0(title_prefix, " Top ", top_n, " Pathways"),
            x="Tissue", y="Pathway",
            size=expression(-log[10](qvalue)),
            fill="Tissue", shape="Direction"
        ) +
        theme_minimal() +
        theme(
            axis.text.x = element_text(angle=45, hjust=1, size=10),   # X轴字体
            axis.text.y = element_text(size=10),                       # Y轴字体
            axis.title.x = element_text(size=10),                     # X轴标题
            axis.title.y = element_text(size=10)                     # Y轴标题
        ) +
        scale_x_discrete(labels=tissue_display)
    
    ggsave(out_png, p, width=8, height=10, dpi=600)
    return(p)
}

# ===========================
# 1. GO
# ===========================
trans_go_dir <- "D:/MASH/output_data/TRANS_GOenrichment"
trans_go_output <- "D:/MASH/output_data/TRANS_Acrosstissues_GO"
dir.create(trans_go_output, showWarnings = FALSE, recursive = TRUE)

both_detail_list <- lapply(tissues, function(tis){
    up_file <- file.path(trans_go_dir, paste0(tis, "_GO_UP.csv"))
    down_file <- file.path(trans_go_dir, paste0(tis, "_GO_DOWN.csv"))
    merge_UP_DOWN_to_BOTH(up_file, down_file, tis)
})
both_detail_df <- bind_rows(both_detail_list)

write.csv(both_detail_df, file.path(trans_go_output, "TRANS_GO_BOTH_detail.csv"), row.names=FALSE)
both_stat <- summarise_BOTH(both_detail_df)
write.csv(both_stat$summary, file.path(trans_go_output, "TRANS_GO_BOTH_summary.csv"), row.names=FALSE)
write.csv(both_stat$ranking, file.path(trans_go_output, "TRANS_GO_BOTH_ranking.csv"), row.names=FALSE)

plot_BOTH_top20(
    both_detail_df = both_detail_df,
    both_ranking_df = both_stat$ranking,
    out_png = file.path(trans_go_output, "TRANS_GO_BOTH_Top20_bubble.png"),
    title_prefix = "GO"
)
# 2.KEGG
# ===========================
trans_kegg_dir <- "D:/MASH/output_data/TRANS_KEGGenrichment"
trans_kegg_output <- "D:/MASH/output_data/TRANS_Acrosstissues_KEGG"
dir.create(trans_kegg_output, showWarnings = FALSE, recursive = TRUE)

both_detail_list <- lapply(tissues, function(tis){
    up_file <- file.path(trans_kegg_dir, paste0(tis, "_KEGG_UP.csv"))
    down_file <- file.path(trans_kegg_dir, paste0(tis, "_KEGG_DOWN.csv"))
    merge_UP_DOWN_to_BOTH(up_file, down_file, tis)
})
both_detail_df <- bind_rows(both_detail_list)

write.csv(both_detail_df, file.path(trans_kegg_output, "TRANS_KEGG_BOTH_detail.csv"), row.names=FALSE)
both_stat <- summarise_BOTH(both_detail_df)
write.csv(both_stat$summary, file.path(trans_kegg_output, "TRANS_KEGG_BOTH_summary.csv"), row.names=FALSE)
write.csv(both_stat$ranking, file.path(trans_kegg_output, "TRANS_KEGG_BOTH_ranking.csv"), row.names=FALSE)

plot_BOTH_top20(
    both_detail_df = both_detail_df,
    both_ranking_df = both_stat$ranking,
    out_png = file.path(trans_kegg_output, "TRANS_KEGG_BOTH_Top20_bubble.png"),
    title_prefix = "KEGG"
)


#以liver为关注
library(dplyr)
library(ggplot2)
library(readr)

# ===========================
# 配置
# ===========================
tissues <- c("Blood", "Liver", "WAT", "BAT", "Muscle", "Cho", "Pancreas")
tissue_colors <- c(
    "Blood" = "#E41A1C",
    "Liver" = "#377EB8",
    "WAT" = "#984EA3",
    "BAT" = "#FFD700",
    "Muscle" = "#4DAF4A",
    "Cho" = "#FF7F00",
    "Pancreas" = "#A6761D"
)
tissue_order <- names(tissue_colors)
tissue_display <- c(
    "Blood"  = "Blood",
    "Liver"  = "Liver",
    "WAT"    = "WAT",
    "BAT"    = "BAT",
    "Muscle" = "Muscle",
    "Cho"    = "Gallbladder",
    "Pancreas" = "Pancreas"
)

build_Liver_anchor_ranking <- function(both_detail_df){
    
    both_detail_df %>%
        filter(Tissue == "Liver", !is.na(qvalue)) %>%
        group_by(ID, Description) %>%
        summarise(Liver_q_min = min(qvalue), .groups="drop") %>%
        arrange(Liver_q_min)
}

get_Liver_top20_keys <- function(liver_rank_df, top_n = 20){
    liver_rank_df %>%
        slice(1:top_n) %>%
        mutate(PW_key = ID) %>%
        pull(PW_key)
}

plot_BOTH_Liver_anchor_top20 <- function(
        both_detail_df,
        liver_rank_df,
        out_png,
        title_prefix = "Liver-anchored",
        top_n = 20
){
    both_detail_df <- both_detail_df %>%
        mutate(
            PW_key = ID,
            neglog10p = -log10(ifelse(qvalue <= 0 | is.na(qvalue), .Machine$double.xmin, qvalue))
        )
    
    top_keys <- get_Liver_top20_keys(liver_rank_df, top_n)
    
    ordered_desc <- liver_rank_df %>%
        slice(1:top_n) %>%
        pull(Description)
    
    plot_df <- both_detail_df %>%
        filter(PW_key %in% top_keys) %>%
        mutate(
            Description = factor(Description, levels = rev(ordered_desc)),
            Tissue = factor(Tissue, levels = tissue_order),
            Direction = factor(Direction, levels=c("UP","DOWN"), labels=c("Up","Down"))
        )
    
    p <- ggplot(plot_df, aes(x=Tissue, y=Description)) +
        geom_point(aes(size=neglog10p, fill=Tissue, shape=Direction),
                   alpha=0.3, stroke=1) +
        scale_fill_manual(values=tissue_colors) +
        scale_shape_manual(values=c("Up"=24,"Down"=25)) +
        scale_size(range=c(2,10)) +
        guides(
            fill = guide_legend(order=1, override.aes=list(shape=24, size=5, alpha=0.3)),
            shape = guide_legend(order=2, title="Direction",
                                 override.aes=list(size=5, fill="grey70", alpha=1)),
            size = guide_legend(order=3, title=expression(-Log[10](q.value)),
                                override.aes=list(shape=24, color="black", fill="grey70", alpha=1))
        ) +
        labs(
            title = paste0(title_prefix, " (Liver-anchored Top ", top_n, ")"),
            x="Tissue", y="Pathway",
            size=expression(-Log[10](q.value)),
            fill="Tissue", shape="Direction"
        ) +
        theme_minimal()  +
        theme(
            axis.text.x = element_text(angle=45, hjust=1, size=10),   # X轴字体
            axis.text.y = element_text(size=10),                       # Y轴字体
            axis.title.x = element_text(size=10),                     # X轴标题
            axis.title.y = element_text(size=10)                     # Y轴标题
        ) +
        scale_x_discrete(labels = tissue_display)
    
    ggsave(out_png, p, width=8, height=10, dpi=600)
    return(p)
}
pro_go_output <- "D:/NAFLD/output_data/PRO_Acrosstissues_GO"
go_both_df <- read.csv(file.path(pro_go_output, "PRO_GO_BOTH_detail.csv"))

go_liver_rank <- build_Liver_anchor_ranking(go_both_df)

plot_BOTH_Liver_anchor_top20(
    both_detail_df = go_both_df,
    liver_rank_df = go_liver_rank,
    out_png = file.path(pro_go_output, "GO_BOTH_Liver_Top20_bubble.png"),
    title_prefix = "GO BOTH"
)
pro_kegg_output <- "D:/NAFLD/output_data/PRO_Acrosstissues_KEGG"
kegg_both_df <- read.csv(file.path(pro_kegg_output, "KEGG_BOTH_detail.csv"))

kegg_liver_rank <- build_Liver_anchor_ranking(kegg_both_df)

plot_BOTH_Liver_anchor_top20(
    both_detail_df = kegg_both_df,
    liver_rank_df = kegg_liver_rank,
    out_png = file.path(pro_kegg_output, "KEGG_BOTH_Liver_Top20_bubble.png"),
    title_prefix = "KEGG BOTH"
)
trans_go_output <- "D:/NAFLD/output_data/TRANS_Acrosstissues_GO"
trans_go_df <- read.csv(file.path(trans_go_output, "TRANS_GO_BOTH_detail.csv"))

trans_go_liver_rank <- build_Liver_anchor_ranking(trans_go_df)

plot_BOTH_Liver_anchor_top20(
    both_detail_df = trans_go_df,
    liver_rank_df = trans_go_liver_rank,
    out_png = file.path(trans_go_output, "TRANS_GO_BOTH_Liver_Top20_bubble.png"),
    title_prefix = "GO BOTH"
)

# ===========================
# 转录组 KEGG
# ===========================
trans_kegg_output <- "D:/NAFLD/output_data/TRANS_Acrosstissues_KEGG"
trans_kegg_df <- read.csv(file.path(trans_kegg_output, "TRANS_KEGG_BOTH_detail.csv"))

trans_kegg_liver_rank <- build_Liver_anchor_ranking(trans_kegg_df)

plot_BOTH_Liver_anchor_top20(
    both_detail_df = trans_kegg_df,
    liver_rank_df = trans_kegg_liver_rank,
    out_png = file.path(trans_kegg_output, "TRANS_KEGG_BOTH_Liver_Top20_bubble.png"),
    title_prefix = "KEGG BOTH"
)


######Eight. select gene and compare between GAN/NCD######

# count2tpm
count = read.csv("D:/MASH/input_data/TRANS_count.csv", row.names = 1)
head(count)
stopifnot("gene_length" %in% colnames(count))
anno_cols <- c(
    "gene_name", "gene_chr", "gene_start", "gene_end",
    "gene_strand", "gene_length", "gene_biotype",
    "gene_description", "tf_family"
)

count_cols <- setdiff(colnames(count), anno_cols)
count_mat <- as.matrix(count[, count_cols])
gene_length_bp <- count$gene_length
rpk <- sweep(
    count_mat,
    1,
    gene_length_bp / 1000,
    FUN = "/"
)
tpm_mat <- sweep(
    rpk,
    2,
    colSums(rpk, na.rm = TRUE),
    FUN = "/"
) * 1e6
tpm <- cbind(
    count[, anno_cols],
    as.data.frame(tpm_mat, check.names = FALSE)
)
write.csv(tpm, "D:/MASH/input_data/TRANS_tpm.csv", row.names = T)
#log2(tpm+1)
library(dplyr)
library(tidyr)
library(ggplot2)
library(ggpubr)
library(ggthemes)
trans_tpm<-read.csv("D:/MASH/input_data/TRANS_tpm.csv")
colnames(trans_tpm)
liver_cols <- c(
    "gene_name",         
    "LiverR_N1", "LiverR_N2", "LiverR_N3",  # Liver N 三重复
    "LiverR_G1", "LiverR_G2", "LiverR_G3"   # Liver G 三重复
)


trans_tpm_liver <- trans_tpm[, liver_cols]
liver_gene <- c("Tnf","Il1b","Ccl2",
                "Acta2","Col1a1","Timp1",
                "Mmp2","Mmp12","Mmp13")
table(liver_gene %in% trans_tpm_liver$gene_name)
plot_data <- trans_tpm_liver %>%
    filter(gene_name %in% liver_gene)

# long data
plot_long <- plot_data %>%
    pivot_longer(
        cols = starts_with("LiverR_"),
        names_to = "Sample",
        values_to = "TPM"
    )%>%
    mutate(
        Group = ifelse(grepl("N", Sample), "NCD", "GAN"),
        Group = factor(Group, levels = c("NCD", "GAN"))  # 固定顺序
    )
plot_long$TPM=log2(plot_long$TPM+1)


plot_long$gene_name <- factor(plot_long$gene_name, levels = liver_gene)

ggplot(
    plot_long,
    aes(x = Group, y = TPM, color = Group)
) +
    geom_point(
        size = 2.0,
        alpha = 0.8,
        stroke = 0.6
    ) +
    facet_wrap(
        ~ gene_name,
        scales = "free_y",
        ncol = 3
    ) +
    stat_compare_means(
        aes(group = Group),
        method = "t.test",
        label = "p.format",
        size = 3.5,
        label.y.npc = 0.9
    ) +
    scale_color_manual(values = c(
        "NCD" = "#2F4F6F",  
        "GAN" = "#C35A5A"   
    )) +
    labs(x = NULL, y = NULL) +
    theme_few(base_size = 11) +
    theme(
        axis.text.x = element_text(size = 11, face = "bold"),
        legend.position = "none",
        strip.text = element_text(size = 11, face = "bold"),
        panel.spacing = unit(1, "lines")
    )

ggsave("D:/MASH/output_data/select_gene/liver_TPM_withoutlabel1.png",  width = 4, height = 5, dpi = 300)


