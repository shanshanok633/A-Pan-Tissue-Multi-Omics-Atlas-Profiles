######Protomics analysis######
rm(list = ls())
######One. clean data######
library(tidyverse)
library(readxl)
library(dplyr)
pro_1=read.csv("D:\\MASH\\input_data\\Pro_1.xls",sep = "\t",header = TRUE,check.names = FALSE,stringsAsFactors = FALSE)
pro_1=pro_1%>%select(-Description)
write.csv(pro_1, "D:/MASH/output_data/PRO_CLEAN/Blood.csv", row.names = F, quote = FALSE)
pro_2=read.csv("D:\\MASH\\input_data\\Pro_2.xls",sep = "\t",header = TRUE,check.names = FALSE,stringsAsFactors = FALSE)
tissue <- c("Liver", "Cho", "WAT", "Muscle", "BAT", "Pancreas")

output_dir <- "D:/MASH/output_data/PRO_CLEAN"

basic_cols <- c("Protein", "Gene")

for (t in tissue) {

    matched_cols <- grep(paste0("^", t, "P_"), colnames(pro_2), value = TRUE)
    
    sub_df <- pro_2 %>%
        select(all_of(c(basic_cols, matched_cols)))
    
    write.csv(sub_df, file.path(output_dir, paste0(t, ".csv")), row.names = FALSE)
}

######Two.PCA######
library(ggplot2)
library(dplyr)
library(readr)
library(purrr)

input_dir <- "D:/MASH/output_data/PRO_CLEAN"
output_dir <- "D:/MASH/output_data/PRO_PCA"
if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)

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
tissue_display <- c(
    "Blood"  = "Blood",
    "Liver"  = "Liver",
    "WAT"    = "WAT",
    "BAT"    = "BAT",
    "Muscle" = "Muscle",
    "Cho"    = "Gallbladder",
    "Pancreas" = "Pancreas"
)

# PCA plot function

plot_pca <- function(expr_data, group, tissue, outdir, suffix = "") {
    expr_data <- expr_data[rowSums(expr_data) > 0, , drop = FALSE]
    expr_data <- expr_data[, apply(expr_data, 2, var) > 1e-6, drop = FALSE]
    
    if (ncol(expr_data) < 2) {
        message("filter ", tissue, " for low var ")
        return()
    }
    
    pca <- prcomp(t(expr_data), scale. = TRUE)
    pca_df <- data.frame(PC1 = pca$x[,1], PC2 = pca$x[,2], Group = group, Sample = rownames(pca$x))
    
    pca_var <- summary(pca)$importance[2, ]
    pc1_var <- round(pca_var[1]*100, 1)
    pc2_var <- round(pca_var[2]*100, 1)
    
    p <- ggplot(pca_df, aes(PC1, PC2, color = Group)) +
        geom_point(size = 4) +
        theme_bw(base_size = 14) +
        theme(plot.title = element_text(hjust = 0.5, face = "bold")) +
        scale_color_manual(values = c("NCD" = "#1F77B4", "GAN" = "#D62728")) +
        labs(
            title = tissue_display[tissue],
            x = paste0("PC1 (", pc1_var, "%)"),
            y = paste0("PC2 (", pc2_var, "%)")
        )
    
    ggsave(file.path(outdir, paste0(tissue, "_PCA", suffix, ".png")),
           plot = p, width = 4, height = 4, dpi = 300)
}

all_expr_list <- list()
all_group_list <- list()
all_tissue_list <- list()

for (tissue in tissues) {
    file_path <- file.path(input_dir, paste0(tissue, ".csv"))
    
    if (!file.exists(file_path)) {
        cat("No such file:", file_path, "\n")
        next
    }
    
    df <- read.csv(file_path, check.names = FALSE, stringsAsFactors = FALSE)
    
    expr_data <- df %>% select(-Protein, -Gene)
    rownames(expr_data) <- df$Protein
    
    group <- ifelse(grepl("_N", colnames(expr_data)), "NCD",
                    ifelse(grepl("_G", colnames(expr_data)), "GAN", "Unknown"))
    valid_idx <- group %in% c("NCD", "GAN")
    expr_data <- expr_data[, valid_idx]
    group <- droplevels(factor(group[valid_idx], levels = c("NCD", "GAN")))
    
    expr_data <- expr_data[rowSums(expr_data) > 0, ]
    
    plot_pca(expr_data, group, tissue, output_dir)
    
    expr_data$Protein <- rownames(expr_data)
    all_expr_list[[tissue]] <- expr_data
    all_group_list[[tissue]] <- group
    all_tissue_list[[tissue]] <- rep(tissue, length(group))
}

# ---------------------------
# Merge all data for combined PCA
# ---------------------------
merged_expr <- reduce(all_expr_list, full_join, by = "Protein")
rownames(merged_expr) <- merged_expr$Protein
merged_expr <- merged_expr %>% select(-Protein)
merged_expr[is.na(merged_expr)] <- 0

group_all <- unlist(all_group_list)
tissue_all <- unlist(all_tissue_list)

# ---------------------------
# PCA for all tissue in one plot
# ---------------------------
expr_all <- merged_expr[rowSums(merged_expr) > 0, ]
pca_all <- prcomp(t(expr_all), scale. = TRUE)

pca_var_all <- summary(pca_all)$importance[2, ]
pc1_var <- round(pca_var_all[1]*100, 1)
pc2_var <- round(pca_var_all[2]*100, 1)

pca_all_df <- data.frame(
    PC1 = pca_all$x[, 1],
    PC2 = pca_all$x[, 2],
    Tissue = tissue_all,
    Group = group_all
)

p_all <- ggplot(pca_all_df, aes(PC1, PC2, color = Tissue, shape = Group)) +
    geom_point(size = 4) +
    theme_bw(base_size = 14) +
    ggtitle("All Tissues") +
    theme(plot.title = element_text(hjust = 0.5, face = "bold")) +
    scale_shape_manual(values = c("NCD" = 16, "GAN" = 17)) +
    scale_color_manual(values = tissue_colors) +
    labs(
        x = paste0("PC1 (", pc1_var, "%)"),
        y = paste0("PC2 (", pc2_var, "%)")
    )

ggsave(filename = file.path(output_dir, "All_Tissues_Proteomics_PCA.png"),
       plot = p_all, width = 5, height = 5, dpi = 600)

######Three. Differential expression analysis######
library(DEP)
library(dplyr)
library(tibble)
library(readr)
library(dplyr)
library(tidyr)
library(SummarizedExperiment)


input_dir <- "D:/MASH/output_data/PRO_CLEAN"
output_dir <- "D:/MASH/output_data/PRO_Diff"
qc_plot_dir <- "D:/MASH/output_data/PRO_Diff/PRO_Diff_QC"

tissue_display <- c(
    "Blood"  = "Blood",
    "Liver"  = "Liver",
    "WAT"    = "WAT",
    "BAT"    = "BAT",
    "Muscle" = "Muscle",
    "Cho"    = "Gallbladder",
    "Pancreas" = "Pancreas"
)
if (!dir.exists(qc_plot_dir)) dir.create(qc_plot_dir, recursive = TRUE)

files <- list.files(input_dir, pattern = "\\.csv$", full.names = TRUE)

library(DEP)
library(ggplot2)
library(readr)
library(dplyr)

if (!dir.exists(qc_plot_dir)) dir.create(qc_plot_dir, recursive = TRUE)
if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)

files <- list.files(input_dir, pattern = "\\.csv$", full.names = TRUE)

summary_table <- data.frame(
    Tissue = character(),
    UP = integer(),
    DOWN = integer(),
    nosig = integer(),
    stringsAsFactors = FALSE
)

for (file in files) {
    tissue <- tools::file_path_sans_ext(basename(file))
    message("Processing: ", tissue)
    
    pdf(file = file.path(qc_plot_dir, paste0(tissue, "_DEP_QC.pdf")), width = 10, height = 8)
    
    df <- read_csv(file)
    colnames(df)[colnames(df) == "Gene"] <- "name"
    colnames(df)[colnames(df) == "Protein"] <- "ID"
    
    expr_df <- make_unique(df, names = "name", ids = "ID", delim = "_")
    expr_columns <- which(!colnames(expr_df) %in% c("name", "ID"))
    
    samples <- colnames(expr_df)[expr_columns]
    sample_info <- data.frame(
        label = samples,
        condition = ifelse(grepl("_N", samples), "Control", "Treatment"),
        replicate = gsub(".*_(N|G)(\\d+)$", "\\2", samples),
        ID = samples,
        stringsAsFactors = FALSE
    )
    sample_info$condition <- factor(sample_info$condition, levels = c("Treatment", "Control"))
    
    se <- make_se(expr_df, sample_info, columns = expr_columns)
    se_filt <- filter_missval(se, thr = 0)
    se_norm <- normalize_vsn(se_filt)
    se_imp <- impute(se_norm, fun = "MinProb", q = 0.01)
    
    dep <- test_diff(se_imp, type = "control", control = "Control")
    dep <- add_rejections(dep, alpha = 0.05, lfc = log2(1.5))
    
    p11 <- plot_volcano(dep, contrast = "Treatment_vs_Control", label_size = 4, add_names = TRUE)
    print(p11)
    dev.off()
    
    dep_res <- get_results(dep)
    write_csv(dep_res, file.path(output_dir, paste0(tissue, "_DEP_results.csv")))
    
    res_df <- dep_res %>%
        mutate(
            log2FoldChange = Treatment_vs_Control_ratio, # 或根据列名修改
            pvalue = Treatment_vs_Control_p.val,        # 或根据列名修改
            sig = case_when(
                pvalue < 0.05 & log2FoldChange > 0.585 ~ "UP",
                pvalue < 0.05 & log2FoldChange < -0.585 ~ "DOWN",
                TRUE ~ "nosig"
            )
        )
    
    sig_count <- table(factor(res_df$sig, levels = c("UP", "DOWN", "nosig")))
    summary_table <- rbind(
        summary_table,
        data.frame(
            Tissue = tissue,
            UP = sig_count["UP"],
            DOWN = sig_count["DOWN"],
            nosig = sig_count["nosig"],
            stringsAsFactors = FALSE
        )
    )
}
write_csv(summary_table, file.path(output_dir, "DEP_diff_summary.csv"))

library(tidyverse)
library(tools)

tissue_colors <- c(
    "Blood" = "#E41A1C",
    "Liver" = "#377EB8",
    "WAT" = "#984EA3",
    "BAT" = "#FFD700",
    "Muscle" = "#4DAF4A",
    "Cho" = "#FF7F00",
    "Pancreas" = "#A6761D"
)

tissue_display <- c(
    "Blood"  = "Blood",
    "Liver"  = "Liver",
    "WAT"    = "WAT",
    "BAT"    = "BAT",
    "Muscle" = "Muscle",
    "Cho"    = "Gallbladder",
    "Pancreas" = "Pancreas"
)

dep_dir <- "D:/MASH/output_data/PRO_Diff"   # 你存 DEP csv 的目录

files <- list.files(
    dep_dir,
    pattern = "_DEP_results\\.csv$",
    full.names = TRUE
)

for (file in files) {
    
    tissue <- sub("_DEP_results$", "", file_path_sans_ext(basename(file)))
    message("Processing: ", tissue)
    
    df <- read_csv(file, show_col_types = FALSE)

    res_df <- df %>%
        mutate(
            log2FoldChange = Treatment_vs_Control_ratio,
            pvalue = Treatment_vs_Control_p.val,
            sig = case_when(
                pvalue < 0.05 & log2FoldChange >  0.585 ~ "UP",
                pvalue < 0.05 & log2FoldChange < -0.585 ~ "DOWN",
                TRUE                                  ~ "nosig"
            )
        )
    
    sig_count <- table(factor(res_df$sig, levels = c("DOWN", "nosig", "UP")))
    
    legend_labels <- c(
        DOWN  = paste0("Down (", sig_count["DOWN"], ")"),
        nosig = paste0("No sig (", sig_count["nosig"], ")"),
        UP    = paste0("Up (", sig_count["UP"], ")")
    )
    
    # volcano plot
    p <- ggplot(res_df, aes(x = log2FoldChange, y = -log10(pvalue))) +
        geom_point(aes(color = sig), size = 1.6, alpha = 0.7) +
        scale_color_manual(
            values = c(
                "DOWN"  = "#286faf",
                "nosig" = "grey75",
                "UP"    = "#b52330"
            ),
            breaks = c("DOWN", "nosig", "UP"),
            labels = legend_labels,
            name = ""
        ) +
        geom_vline(xintercept = c(-0.585, 0.585),
                   linetype = "dashed", linewidth = 0.6) +
        geom_hline(yintercept = -log10(0.05),
                   linetype = "dashed", linewidth = 0.6) +
        labs(
            title = tissue_display[tissue],
            x = expression(Log[2]~"(Fold Change)"),
            y = expression(-Log[10]~"(p.value)")
        ) +
        theme_classic(base_size = 18) +
        theme(
            plot.title = element_text(hjust = 0.5, face = "bold"),
            axis.text = element_text(size = 16),
            axis.title = element_text(size = 18),
            legend.text = element_text(size = 14),
            legend.position = "right",
            legend.direction = "vertical"
        )
    
    ggsave(
        file.path(dep_dir, paste0(tissue, "_DEP_volcano.png")),
        plot = p,
        width = 6,
        height = 5,
        dpi = 600
    )
}
library(dplyr)
library(tidyr)
library(ggplot2)
summary_table = read.csv("D:/MASH/output_data/PRO_Diff/DEP_diff_summary.csv")

tissue_colors <- c(
    "Blood" = "#E41A1C",
    "Liver" = "#377EB8",
    "WAT" = "#984EA3",
    "BAT" = "#FFD700",
    "Muscle" = "#4DAF4A",
    "Cho" = "#FF7F00",
    "Pancreas" = "#A6761D"
)

plot_data <- summary_table %>%
    select(Tissue, UP, DOWN) %>%
    pivot_longer(cols = c("UP", "DOWN"),
                 names_to = "Direction",
                 values_to = "Count")%>%
    mutate(tissue_display = tissue_display[Tissue])

plot_data$Direction <- factor(
    plot_data$Direction,
    levels = c("DOWN", "UP"),
    labels = c("Down", "Up")
)
plot_data$tissue_display <- factor(
    plot_data$tissue_display,
    levels = tissue_display
)

# 
ggplot(plot_data, aes(x = tissue_display, y = Direction)) +
    geom_point(aes(size = Count, color = Tissue), alpha = 0.8) +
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
        axis.text.x = element_text(size = 0, angle = 45, hjust = 1),
        axis.text.y = element_text(size = 0),
        
        axis.title.x = element_text(size = 0, face = "bold"),
        axis.title.y = element_text(size = 0, face = "bold"),
        
        # legend.text  = element_text(size = 15),
        # legend.title = element_text(size = 16, face = "bold"),
        
        plot.title = element_text(size = 20, hjust = 0.5, face = "bold")
    ) +
    theme(legend.position = "none")+
    guides(size = "none")  

ggsave("D:/MASH/output_data/PRO_Diff/DEP_diff_summary_bubble_adjust.png",
       width = 5, height = 4, dpi = 300)

######Four. Venn diagram and Upset plot######  

library(UpSetR)
library(dplyr)
library(readr)
library(tools)
library(ggVennDiagram)

input_dir <- "D:/MASH/output_data/PRO_Diff"
output_upset <- "D:/MASH/output_data/PRO_UpSet"
if(!dir.exists(output_upset)) dir.create(output_upset, recursive = TRUE)

set_colors <- c(
    "Blood" = "#E41A1C",
    "Liver" = "#377EB8",
    "WAT" = "#984EA3",
    "BAT" = "#FFD700",
    "Muscle" = "#4DAF4A",
    "Cho" = "#FF7F00",
    "Pancreas" = "#A6761D"
)

tissues <- c("Blood", "Liver",  "WAT",  "BAT", "Muscle", "Cho", "Pancreas")
protein_list <- list(ALL=list(), UP=list(), DOWN=list())

for(tissue in tissues){
    file_path <- file.path(input_dir, paste0(tissue,"_DEP_results.csv"))
    df <- read.csv(file_path)
    
    res_df <- df %>% mutate(
        log2FoldChange = Treatment_vs_Control_ratio,
        pvalue = Treatment_vs_Control_p.val,
        sig = case_when(
            pvalue < 0.05 & log2FoldChange > 0.585 ~ "UP",
            pvalue < 0.05 & log2FoldChange < -0.585 ~ "DOWN",
            TRUE ~ "nosig"
        )
    )
    
    protein_list$ALL[[tissue]] <- res_df %>% filter(sig %in% c("UP","DOWN")) %>% pull(name) %>% na.omit() %>% unique()
    protein_list$UP[[tissue]]  <- res_df %>% filter(sig=="UP") %>% pull(name) %>% na.omit() %>% unique()
    protein_list$DOWN[[tissue]]<- res_df %>% filter(sig=="DOWN") %>% pull(name) %>% na.omit() %>% unique()
}

# --------------------------
# UP UpSet 
# --------------------------
up_sets <- protein_list$UP[sapply(protein_list$UP, length) > 0]
gene_counts <- sapply(up_sets, length)
sorted_tissues <- names(sort(gene_counts, decreasing = TRUE))
up_sets_sorted <- up_sets[sorted_tissues]
up_matrix <- fromList(up_sets_sorted)
colnames(up_matrix) <- tissue_display[colnames(up_matrix)]
colors_sorted <- set_colors[sorted_tissues]

png(file.path(output_upset, "UpSet_UP.png"), width=900, height=600)
upset(
    up_matrix,
    nsets = ncol(up_matrix),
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

# --------------------------
# DOWN UpSet
# --------------------------
down_sets <- protein_list$DOWN[sapply(protein_list$DOWN, length) > 0]
gene_counts <- sapply(down_sets, length)
sorted_tissues <- names(sort(gene_counts, decreasing = TRUE))
down_sets_sorted <- down_sets[sorted_tissues]
down_matrix <- fromList(down_sets_sorted)
colnames(down_matrix) <- tissue_display[colnames(down_matrix)]
colors_sorted <- set_colors[sorted_tissues]

png(file.path(output_upset, "UpSet_DOWN.png"), width=900, height=600)
upset(
    down_matrix,
    nsets = length(down_sets_sorted),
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

# --------------------------
# ALL UpSet 
# --------------------------
all_sets <- protein_list$ALL[sapply(protein_list$ALL, length) > 0]
gene_counts <- sapply(all_sets, length)
sorted_tissues <- names(sort(gene_counts, decreasing = TRUE))
all_sets_sorted <- all_sets[sorted_tissues]
all_matrix <- fromList(all_sets_sorted)
colnames(all_matrix) <- tissue_display[colnames(all_matrix)]
colors_sorted <- set_colors[sorted_tissues]
png(file.path(output_upset, "UpSet_ALL.png"), width=1400, height=900)
upset(
    all_matrix,
    nsets = length(all_sets_sorted),
    order.by = "freq",
    sets.bar.color = colors_sorted,
    main.bar.color = "#56B4E9",
    matrix.color = "#FF5733",
    text.scale = c(2, 3, 1.5, 1.5, 3, 2)
)
dev.off()

######Five. DEP across tissues######
library(dplyr)
library(ggplot2)
tissues <- c("Blood", "Liver", "Muscle", "WAT", "Cho", "BAT", "Pancreas")
input_dir  <- "D:/MASH/output_data/PRO_Diff"
output_dir <- "D:/MASH/output_data/PRO_acrosstissue_gene"
if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)

tissue_colors <-c(
    "Blood" = "#E41A1C",
    "Liver" = "#377EB8",
    "WAT" = "#984EA3",
    "BAT" = "#FFD700",
    "Muscle" = "#4DAF4A",
    "Cho" = "#FF7F00",
    "Pancreas" = "#A6761D"
)

pro_results <- list()

for (tissue in tissues) {
    file_path <- file.path(input_dir, paste0(tissue, "_DEP_results.csv"))
    if (!file.exists(file_path)) next
    
    df <- read.csv(file_path, stringsAsFactors = FALSE)
    
    df <- df %>% rename(
        gene_name = name,
        log2FoldChange = Treatment_vs_Control_ratio,
        pvalue = Treatment_vs_Control_p.val,
        padj = Treatment_vs_Control_p.adj
    )
    
    pro_results[[tissue]] <- df
}

protein_lists <- list(ALL = list(), UP = list(), DOWN = list())
pro_results_sig <- list()

for (tissue in tissues) {
    if (is.null(pro_results[[tissue]])) next
    
    df <- pro_results[[tissue]]
    
    df$sig <- "nosig"
    df$sig[df$pvalue < 0.05 & df$log2FoldChange >  0.585] <- "UP"
    df$sig[df$pvalue < 0.05 & df$log2FoldChange < -0.585] <- "DOWN"
    
    pro_results_sig[[tissue]] <- df %>% filter(sig %in% c("UP", "DOWN"))
    
    protein_lists$ALL[[tissue]]  <- df %>% filter(sig != "nosig") %>% pull(gene_name)
    protein_lists$UP[[tissue]]   <- df %>% filter(sig == "UP") %>% pull(gene_name)
    protein_lists$DOWN[[tissue]] <- df %>% filter(sig == "DOWN") %>% pull(gene_name)
}

count_genes_across_tissues <- function(list_per_tissue, pro_results_sig) {
    
    all_genes <- unlist(list_per_tissue)
    gene_freq <- table(all_genes)
    df <- as.data.frame(gene_freq, stringsAsFactors = FALSE)
    colnames(df) <- c("gene", "tissue_count")
    
    df$tissue <- sapply(df$gene, function(g){
        tissues_hit <- names(list_per_tissue)[sapply(list_per_tissue, function(x) g %in% x)]
        paste(tissues_hit, collapse = "/")
    })
    
    df$geo_log2FC <- sapply(df$gene, function(g){

        vals <- c()
        for (t in names(pro_results_sig)) {
            sig_df <- pro_results_sig[[t]]
            if (g %in% sig_df$gene_name) {
                vals <- c(vals, sig_df$log2FoldChange[sig_df$gene_name == g])
            }
        }
        mean(abs(vals))  # 使用绝对值平均
    })
    
    df <- df %>% arrange(desc(tissue_count), desc(abs(geo_log2FC)))
    
    return(df)
}

# 输出 ALL / UP / DOWN
for (type in c("ALL", "UP", "DOWN")) {
    freq_df <- count_genes_across_tissues(protein_lists[[type]], pro_results_sig)
    
    write.csv(freq_df,
              file.path(output_dir, paste0(type, "_gene_across_tissues.csv")),
              row.names = FALSE)
}

sig_gene_tables <- list(ALL = data.frame(), UP = data.frame(), DOWN = data.frame())

for (tissue in tissues) {
    if (is.null(pro_results_sig[[tissue]])) next
    
    df <- pro_results_sig[[tissue]]
    df$tissue <- tissue
    
    sig_gene_tables$ALL <- rbind(sig_gene_tables$ALL, df)
    sig_gene_tables$UP  <- rbind(sig_gene_tables$UP,  df %>% filter(sig == "UP"))
    sig_gene_tables$DOWN <- rbind(sig_gene_tables$DOWN, df %>% filter(sig == "DOWN"))
}

write.csv(sig_gene_tables$ALL,  file.path(output_dir, "ALL_sig_gene_info.csv"), row.names=FALSE)
write.csv(sig_gene_tables$UP,   file.path(output_dir, "UP_sig_gene_info.csv"),  row.names=FALSE)
write.csv(sig_gene_tables$DOWN, file.path(output_dir, "DOWN_sig_gene_info.csv"),row.names=FALSE)
#
info=read.csv("D:/MASH/output_data/PRO_acrosstissue_gene/ALL_sig_gene_info.csv")
all=read.csv("D:/MASH/output_data/PRO_acrosstissue_gene/ALL_gene_across_tissues.csv")

top20_genes <- all$gene[1:40]
library(dplyr)

plot_df <- info %>%
    filter(gene_name %in% top20_genes) %>%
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
tissue_order <- c("Blood", "Liver",  "WAT",  "BAT" ,"Muscle","Cho","Pancreas")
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
    scale_fill_manual(values = tissue_colors, labels = tissue_display) +  # <- 改这里
    scale_shape_manual(
        values = c(
            "Up"   = 24,  # ▲
            "Down" = 25   # ▼
        )
    ) +
    scale_size(range = c(1, 5)) +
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
            override.aes = list(shape = 24,fill = "grey70", alpha = 1)
        )
    ) +
    labs(
        title = "",
        x     = "",
        y     = "",
        fill  = "Tissue",
        shape = "GAN/NCD",
        size  = expression(-Log[10](pvalue))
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

p
ggsave("D:/MASH/output_data/Pro_acrosstissue_gene/BOTH_top40_bubble_enhanced.png",
       plot = p, width = 7, height = 8.8, dpi = 600)

######Six. GO and KEGG enrichment######
library(clusterProfiler)
library(org.Mm.eg.db)
library(AnnotationDbi)
library(dplyr)
library(readr)
library(tools)
library(ggplot2)
options(timeout = 300)


tissues <- c("Blood", "Liver", "WAT", "BAT", "Muscle", "Cho", "Pancreas")

input_dir <- "D:/MASH/output_data/PRO_Diff"
output_go <- "D:/MASH/output_data/PRO_GOenrichment"
output_kegg <- "D:/MASH/output_data/PRO_KEGGenrichment"

dirs <- c(output_go, output_kegg)
lapply(dirs, function(d) if(!dir.exists(d)) dir.create(d, recursive = TRUE))

go_results_list <- list()
kegg_results_list <- list()
diffprotein_stat_list <- list()

for (tissue in tissues) {
    file_path <- file.path(input_dir, paste0(tissue, "_DEP_results.csv"))
    if(!file.exists(file_path)) next
    df <- read_csv(file_path)

    # log2FoldChange and pvalue
    res_df <- df %>%
        mutate(
            log2FoldChange = Treatment_vs_Control_ratio,
            pvalue = Treatment_vs_Control_p.val,
            sig = case_when(
                pvalue < 0.05 & log2FoldChange > 0.585 ~ "UP",
                pvalue < 0.05 & log2FoldChange < -0.585 ~ "DOWN",
                TRUE ~ "nosig"
            )
        )

    sig_count <- table(factor(res_df$sig, levels = c("UP", "DOWN", "nosig")))
    diffprotein_stat_list[[tissue]] <- data.frame(
        tissue = tissue,
        UP = sig_count["UP"],
        DOWN = sig_count["DOWN"],
        nosig = sig_count["nosig"]
    )

    all_protein <- res_df %>% filter(sig %in% c("UP", "DOWN")) %>% pull(name) %>% na.omit() %>% unique()
    up_protein <- res_df %>% filter(sig == "UP") %>% pull(name) %>% na.omit() %>% unique()
    down_protein <- res_df %>% filter(sig == "DOWN") %>% pull(name) %>% na.omit() %>% unique()

    # GO 
    go_all <- enrichGO(gene = all_protein, OrgDb = org.Mm.eg.db,
                       keyType = "SYMBOL", ont = "BP",
                       pvalueCutoff = 1, qvalueCutoff = 1, readable = TRUE)
    go_up <- enrichGO(gene = up_protein, OrgDb = org.Mm.eg.db,
                      keyType = "SYMBOL", ont = "BP",
                      pvalueCutoff = 1, qvalueCutoff = 1, readable = TRUE)
    go_down <- enrichGO(gene = down_protein, OrgDb = org.Mm.eg.db,
                        keyType = "SYMBOL", ont = "BP",
                        pvalueCutoff = 1, qvalueCutoff = 1, readable = TRUE)

    process_go_df <- function(go_obj){
        df <- as.data.frame(go_obj@result) %>%
            filter(pvalue < 0.05 & qvalue < 0.1) %>%
            mutate(logp = -log10(qvalue),
                   Description = tools::toTitleCase(as.character(Description))) %>%
            arrange(desc(logp), desc(Count)) %>%
            mutate(Description = factor(Description, levels = rev(Description)))
        go_obj@result <- df
        return(go_obj)
    }
    go_all <- process_go_df(go_all)
    go_up <- process_go_df(go_up)
    go_down <- process_go_df(go_down)

    # KEGG 
    map_to_entrez <- function(symbols){
        mapIds(org.Mm.eg.db, keys = symbols, column = "ENTREZID", keytype = "SYMBOL", multiVals = "first") %>% na.omit() %>% unique()
    }
    kegg_all <- enrichKEGG(gene = map_to_entrez(all_protein), organism = "mmu", keyType = "kegg", pvalueCutoff = 1, qvalueCutoff = 1)
    kegg_up <- enrichKEGG(gene = map_to_entrez(up_protein), organism = "mmu", keyType = "kegg", pvalueCutoff = 1, qvalueCutoff = 1)
    kegg_down <- enrichKEGG(gene = map_to_entrez(down_protein), organism = "mmu", keyType = "kegg", pvalueCutoff = 1, qvalueCutoff = 1)

    kegg_all <- setReadable(kegg_all, OrgDb = org.Mm.eg.db, keyType = "ENTREZID")
    kegg_up <- setReadable(kegg_up, OrgDb = org.Mm.eg.db, keyType = "ENTREZID")
    kegg_down <- setReadable(kegg_down, OrgDb = org.Mm.eg.db, keyType = "ENTREZID")

    process_kegg_df <- function(kegg_obj){
        df <- as.data.frame(kegg_obj@result) %>%
            filter(pvalue < 0.05 & qvalue < 0.1) %>%
            mutate(logp = -log10(qvalue),
                   Description = tools::toTitleCase(as.character(Description))) %>%
            arrange(desc(logp), desc(Count))
        kegg_obj@result <- df
        return(kegg_obj)
    }
    kegg_all <- process_kegg_df(kegg_all)
    kegg_up <- process_kegg_df(kegg_up)
    kegg_down <- process_kegg_df(kegg_down)

    go_results_list[[tissue]] <- list(ALL=go_all, UP=go_up, DOWN=go_down)
    kegg_results_list[[tissue]] <- list(ALL=kegg_all, UP=kegg_up, DOWN=kegg_down)

    write.csv(as.data.frame(go_all), file.path(output_go, paste0(tissue,"_GO_ALL.csv")), row.names = FALSE)
    write.csv(as.data.frame(go_up), file.path(output_go, paste0(tissue,"_GO_UP.csv")), row.names = FALSE)
    write.csv(as.data.frame(go_down), file.path(output_go, paste0(tissue,"_GO_DOWN.csv")), row.names = FALSE)

    write.csv(as.data.frame(kegg_all), file.path(output_kegg, paste0(tissue,"_KEGG_ALL.csv")), row.names = FALSE)
    write.csv(as.data.frame(kegg_up), file.path(output_kegg, paste0(tissue,"_KEGG_UP.csv")), row.names = FALSE)
    write.csv(as.data.frame(kegg_down), file.path(output_kegg, paste0(tissue,"_KEGG_DOWN.csv")), row.names = FALSE)

    }

library(ggplot2)
library(dplyr)
library(tools)

tissues <- c("Blood", "Liver", "WAT", "BAT", "Muscle", "Cho", "Pancreas")
types <- c("ALL", "UP", "DOWN")

go_path <- "D:/MASH/output_data/PRO_GOenrichment"
kegg_path <- "D:/MASH/output_data/PRO_KEGGenrichment"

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

# function to plot bubble 
plot_bubble_from_csv <- function(csv_file, save_path, type, is_kegg=FALSE) {
    if(!file.exists(csv_file)) return(NULL)
    
    df <- read.csv(csv_file, stringsAsFactors = FALSE)
    if(nrow(df) == 0) return(NULL)
    
    df$logp <- -log10(df$qvalue)
    df <- df %>%
        arrange(desc(logp), desc(Count)) %>%
        mutate(Description = factor(tools::toTitleCase(as.character(Description)), levels=rev(tools::toTitleCase(as.character(Description)))))
    
    # TOP 10 pathways
    df_plot <- head(df, min(10, nrow(df)))
    
    size_col <- if("FoldEnrichment" %in% colnames(df_plot)) "FoldEnrichment" else "Count"
    
    cols <- if(is_kegg) get_kegg_colors(type) else get_go_colors(type)
    
    p <- ggplot(df_plot, aes(x=1, y=Description, size=.data[[size_col]], color=logp)) +
        geom_point(alpha=0.7) +
        scale_size(range=c(3,10)) +
        scale_color_gradient(low=cols$low, high=cols$high, name=expression(-Log[10](q.value))) +
        theme_classic() +
        guides(
            color = guide_colorbar(order = 1),
            size = guide_legend(order = 2)
        ) +
        theme(axis.text.x=element_blank(), axis.ticks.x=element_blank()) +
        labs(x="", y="", size=size_col)
    
    ggsave(save_path, plot=p, width=6, height=4)
}

# GO 
for(tissue in tissues) {
    for(type in types) {
        csv_file <- file.path(go_path, paste0(tissue, "_GO_", type, ".csv"))
        save_file <- file.path(go_path, paste0(tissue, "_GO_", type, "_bubble.png"))
        plot_bubble_from_csv(csv_file, save_file, type, is_kegg = FALSE)
        message("Saved GO bubble: ", save_file)
    }
}

# KEGG 
for(tissue in tissues) {
    for(type in types) {
        csv_file <- file.path(kegg_path, paste0(tissue, "_KEGG_", type, ".csv"))
        save_file <- file.path(kegg_path, paste0(tissue, "_KEGG_", type, "_bubble.png"))
        plot_bubble_from_csv(csv_file, save_file, type, is_kegg = TRUE)
        message("Saved KEGG bubble: ", save_file)
    }
}

######Seven. enrichment across tissues######
library(dplyr)
library(ggplot2)
library(tools)

go_dir <- "D:/MASH/output_data/PRO_GOenrichment"
kegg_dir <- "D:/MASH/output_data/PRO_KEGGenrichment"

tissues <- list.files(go_dir, pattern="_GO_", full.names=FALSE) %>% 
    gsub("_GO_.*\\.csv$","",.) %>% unique()

groups <- c("ALL","UP","DOWN")

read_pathway_csv <- function(path_dir, tissues, groups, type = c("GO","KEGG")){
    type <- match.arg(type)
    results_list <- list()
    
    for(tissue in tissues){
        results_list[[tissue]] <- list()
        for(group in groups){
            file_path <- file.path(path_dir, paste0(tissue,"_", type, "_", group, ".csv"))
            if(file.exists(file_path)){
                df <- read.csv(file_path, stringsAsFactors=FALSE)
                results_list[[tissue]][[group]] <- df
            } else {
                results_list[[tissue]][[group]] <- NULL
            }
        }
    }
    return(results_list)
}

go_results_list <- read_pathway_csv(go_dir, tissues, groups, type="GO")
kegg_results_list <- read_pathway_csv(kegg_dir, tissues, groups, type="KEGG")

extract_pathway_details_complete <- function(results_list, group = c("ALL","UP","DOWN")){
    group <- match.arg(group)
    all_tissues <- names(results_list)
    
    all_entries <- do.call(rbind, lapply(all_tissues, function(tissue){
        x <- results_list[[tissue]][[group]]
        if(!is.null(x) && nrow(x)>0){
            df <- x[, c("ID","Description","FoldEnrichment","qvalue")]
            df$tissue <- tissue
            return(df)
        }
        return(NULL)
    }))
    
    if(is.null(all_entries) || nrow(all_entries)==0) return(NULL)
    
    all_pathways <- unique(all_entries[,c("ID","Description")])
    colnames(all_pathways) <- c("Pathway_ID","Description")
    
    detail_df <- do.call(rbind, lapply(1:nrow(all_pathways), function(i){
        pid <- all_pathways$Pathway_ID[i]
        desc <- all_pathways$Description[i]
        
        do.call(rbind, lapply(all_tissues, function(tissue){
            res <- results_list[[tissue]][[group]]
            if(!is.null(res)){
                row <- res[res$ID==pid,]
                if(nrow(row)>0){
                    return(data.frame(Pathway_ID=pid, Description=desc, Tissue=tissue,
                                      FoldEnrichment=row$FoldEnrichment, qvalue=row$qvalue, stringsAsFactors=FALSE))
                }
            }
            return(data.frame(Pathway_ID=pid, Description=desc, Tissue=tissue,
                              FoldEnrichment=NA, qvalue=NA, stringsAsFactors=FALSE))
        }))
    }))
    
    summary_df <- detail_df %>%
        group_by(Pathway_ID, Description) %>%
        summarise(
            Enriched_Tissue_Count = sum(!is.na(qvalue)),
            Geometric_Mean_p = exp(mean(log(qvalue), na.rm = TRUE)),
            .groups="drop"
        ) %>%
        arrange(desc(Enriched_Tissue_Count), Geometric_Mean_p)
    
    return(list(detail=detail_df, summary=summary_df))
}
tissue_colors <- 
# -------------------------------
# function for plotting top20 pathways across tissues
# -------------------------------
plot_top20_pathways <- function(detail_df, summary_df, title="Pathway enrichment scatterplot"){
    top20_pathways <- summary_df %>%
        arrange(desc(Enriched_Tissue_Count), Geometric_Mean_p) %>%
        slice_head(n=20)
    
    plot_df <- detail_df %>%
        filter(Pathway_ID %in% top20_pathways$Pathway_ID)
    
    top20_descriptions <- rev(top20_pathways$Description)
    
    plot_df <- plot_df %>%
        mutate(log10_qvalue = -log10(qvalue),
               Tissue = factor(Tissue, levels = unique(Tissue)),
               Description = factor(Description, levels = top20_descriptions))
    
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
            size  = guide_legend(order = 2)
        )+
        theme_minimal() +
        scale_y_discrete(limits = rev) +
        theme(
            axis.text.x = element_text(angle = 45, hjust = 1),
            axis.text.y = element_text(size = 12),
            plot.title = element_text(hjust = 0.5)
        )
    return(p)
}

for(group in groups){
    # GO
    summary_obj <- extract_pathway_details_complete(go_results_list, group)
    if(!is.null(summary_obj)){
        outdir <- file.path(go_dir,"plots")
        if(!dir.exists(outdir)) dir.create(outdir)
        p <- plot_top20_pathways(summary_obj$detail, summary_obj$summary,
                                 paste0("Protein GO ", group, " Top20"))
        ggsave(file.path(outdir,paste0("PRO_GO_",group,"_top20.png")), p, width=10, height=8)
    }
    
    # KEGG
    summary_obj <- extract_pathway_details_complete(kegg_results_list, group)
    if(!is.null(summary_obj)){
        outdir <- file.path(kegg_dir,"plots")
        if(!dir.exists(outdir)) dir.create(outdir)
        p <- plot_top20_pathways(summary_obj$detail, summary_obj$summary,
                                 paste0("Protein KEGG ", group, " Top20"))
        ggsave(file.path(outdir,paste0("PRO_KEGG_",group,"_top20.png")), p, width=10, height=8)
    }
}

read_PRO_csv <- function(dir_path, type = c("GO", "KEGG")){
    type <- match.arg(type)
    files <- list.files(dir_path, pattern = paste0("_", type, "_"), full.names = TRUE)
    
    tissues <- unique(gsub(paste0("_", type, "_.*"), "", basename(files)))
    groups <- c("ALL", "UP", "DOWN")
    
    results_list <- list()
    
    for(tissue in tissues){
        results_list[[tissue]] <- list()
        
        for(gr in groups){
            file_path <- file.path(dir_path, paste0(tissue, "_", type, "_", gr, ".csv"))
            
            if(file.exists(file_path)){
                df <- read.csv(file_path, stringsAsFactors = FALSE)
                if(nrow(df) > 0){
                    df <- df[, c("ID", "Description", "FoldEnrichment", "qvalue")]
                    results_list[[tissue]][[gr]] <- df
                } else {
                    results_list[[tissue]][[gr]] <- NULL
                }
            } else {
                results_list[[tissue]][[gr]] <- NULL
            }
        }
    }
    return(results_list)
}
extract_pathway_details_complete_PRO <- function(results_list, group = c("ALL","UP","DOWN")){
    group <- match.arg(group)
    all_tissues <- names(results_list)
    
    # 
    all_entries <- do.call(rbind, lapply(all_tissues, function(tissue){
        x <- results_list[[tissue]][[group]]
        if(!is.null(x)){
            df <- x
            df$tissue <- tissue
            return(df)
        }
        return(NULL)
    }))
    
    if(is.null(all_entries) || nrow(all_entries) == 0) return(NULL)
    
    all_pathways <- unique(all_entries[, c("ID", "Description")])
    colnames(all_pathways) <- c("Pathway_ID", "Description")
    
    detail_df <- do.call(rbind, lapply(1:nrow(all_pathways), function(i){
        pid <- all_pathways$Pathway_ID[i]
        desc <- all_pathways$Description[i]
        
        do.call(rbind, lapply(all_tissues, function(tissue){
            res <- results_list[[tissue]][[group]]
            
            if(!is.null(res)){
                row <- res[res$ID == pid, ]
                if(nrow(row) > 0){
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
            GeomMean_log10p = exp(mean(log(-log10(qvalue)))),  # 与 TRANS 模板一致
            .groups = "drop"
        )
    
    return(list(detail = detail_df, summary = summary_df))
}
plot_top20_pathways_PRO <- function(detail_df, summary_df, title){
    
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
            size  = guide_legend(order = 2)
        )+
        theme_minimal() +
        theme(
            axis.text.x = element_text(angle = 45, hjust = 1),
            axis.text.y = element_text(size = 12),
            plot.title = element_text(hjust = 0.5)
        )
    
    return(p)
}

plot_top20_by_liver_PRO <- function(detail_df, title){
    
    liver_df <- detail_df %>%
        filter(Tissue == "Liver", !is.na(qvalue)) %>%
        arrange(qvalue)
    
    top_n <- min(20, nrow(liver_df))
    top20_pathways <- liver_df$Pathway_ID[1:top_n]
    top20_desc <- liver_df$Description[1:top_n]
    
    plot_df <- detail_df %>%
        filter(Pathway_ID %in% top20_pathways) %>%
        mutate(
            log10_qvalue = -log10(qvalue),
            Tissue = factor(Tissue, levels = names(tissue_colors)),
            Description = factor(Description, levels = rev(top20_desc))
        )
    
    p <- ggplot(plot_df, aes(x = Tissue, y = Description)) +
        geom_point(aes(size = log10_qvalue, color = Tissue), alpha = 0.8) +
        scale_color_manual(values = tissue_colors) +
        scale_size(range = c(2, 10)) +
        labs(
            title = title,
            x = "Tissue",
            y = "Pathway Description",
            color = "Tissue",
            size = expression(-log[10](qvalue))
        ) +
        theme_minimal() +
        guides(
            color = guide_legend(order = 1),
            size  = guide_legend(order = 2)
        )+
        theme(
            axis.text.x = element_text(angle = 45, hjust = 1),
            axis.text.y = element_text(size = 12),
            plot.title = element_text(hjust = 0.5)
        )
    
    return(p)
}

# 路径
go_dir <- "D:/MASH/output_data/PRO_GOenrichment"
kegg_dir <- "D:/MASH/output_data/PRO_KEGGenrichment"

go_results_list <- read_PRO_csv(go_dir, type = "GO")
kegg_results_list <- read_PRO_csv(kegg_dir, type = "KEGG")

groups <- c("ALL","UP","DOWN")

for(gr in groups){
    
    # ==== GO ====
    go_s <- extract_pathway_details_complete_PRO(go_results_list, gr)
    if(!is.null(go_s)){
        p1 <- plot_top20_pathways_PRO(go_s$detail, go_s$summary,
                                      paste0("PRO GO ", gr, " Top20"))
        ggsave(paste0(go_dir, "/PRO_GO_",gr,"_top20.png"), p1, width=10, height=8)
        
        p2 <- plot_top20_by_liver_PRO(go_s$detail,
                                      paste0("PRO GO ", gr, " Liver-sorted Top20"))
        ggsave(paste0(go_dir, "/PRO_GO_",gr,"_Liver_sorted.png"), p2, width=10, height=8)
    }
    
    # ==== KEGG ====
    kegg_s <- extract_pathway_details_complete_PRO(kegg_results_list, gr)
    if(!is.null(kegg_s)){
        p1 <- plot_top20_pathways_PRO(kegg_s$detail, kegg_s$summary,
                                      paste0("PRO KEGG ", gr, " Top20"))
        ggsave(paste0(kegg_dir, "/PRO_KEGG_",gr,"_top20.png"), p1, width=10, height=8)
        
        p2 <- plot_top20_by_liver_PRO(kegg_s$detail,
                                      paste0("PRO KEGG ", gr, " Liver-sorted Top20"))
        ggsave(paste0(kegg_dir, "/PRO_KEGG_",gr,"_Liver_sorted.png"), p2, width=10, height=8)
    }
}
######Eight. Merge UP/DOWN pathway and plot across tissues######
library(dplyr)
library(tidyr)
library(ggplot2)
library(readr)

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

geom_mean_safe_both <- function(x){
    x <- x[!is.na(x)]
    if(length(x) == 0) return(NA_real_)
    x[x <= 0] <- .Machine$double.xmin
    exp(mean(log(x)))
}

# ========================================
# up and down pathways
# ========================================
merge_UP_DOWN_to_BOTH <- function(up_file, down_file, tissue_name){
    
    read_safe <- function(file){
        if(!file.exists(file)) return(tibble())
        df <- read.csv(file, check.names = FALSE, stringsAsFactors = FALSE)
        if(nrow(df) == 0) return(tibble())
        df
    }
    
    df_up <- read_safe(up_file) %>%
        mutate(Direction="UP", Tissue=tissue_name)
    
    df_down <- read_safe(down_file) %>%
        mutate(Direction="DOWN", Tissue=tissue_name)
    
    bind_rows(df_up, df_down)
}

# ========================================
# function for summarising BOTH pathways
# ========================================
summarise_BOTH_pathways <- function(df_both){
    if(nrow(df_both) == 0) return(list(summary=tibble(), ranking=tibble()))
    
    df_both$qvalue <- as.numeric(df_both$qvalue)
    
    summary_df <- df_both %>%
        filter(!is.na(qvalue)) %>%
        group_by(Description) %>%
        summarise(Enriched_Tissue_Count = n(), .groups="drop")
    
    ranking_df <- df_both %>%
        filter(!is.na(qvalue)) %>%
        group_by(Description) %>%
        summarise(
            Enriched_Tissue_Count = n_distinct(Tissue),
            p_gmean = geom_mean_safe_both(qvalue),
            .groups="drop"
        ) %>%
        arrange(desc(Enriched_Tissue_Count), p_gmean)
    
    list(summary = summary_df, ranking = ranking_df)
}

# ========================================
# function for plotting top20 pathways across tissues
# ========================================
plot_BOTH_top20 <- function(
        both_detail_df,
        both_ranking_df,
        out_png,
        title_prefix = "GO",
        top_n = 20
){
    
    both_detail_df <- both_detail_df %>%
        mutate(neglog10p = -log10(ifelse(is.na(qvalue) | qvalue <= 0, .Machine$double.xmin, as.numeric(qvalue))))
    
    top_keys <- head(both_ranking_df$Description, top_n)
    ordered_desc <- both_ranking_df %>%
        filter(Description %in% top_keys) %>%
        pull(Description)
    
    plot_df <- both_detail_df %>%
        filter(Description %in% top_keys) %>%
        mutate(
            Description = factor(Description, levels = rev(unique(ordered_desc))),
            Tissue = factor(Tissue, levels = tissue_order),
            Direction = factor(Direction, levels = c("UP", "DOWN"), labels = c("Up", "Down"))
        )
    
    p <- ggplot(plot_df, aes(x = Tissue, y = Description)) +
        geom_point(
            aes(
                size = neglog10p,
                fill = Tissue,
                shape = Direction
            ),
            alpha = 0.3,
            stroke = 1
        ) +
        scale_fill_manual(values = tissue_colors) +
        scale_shape_manual(values = c("Up" = 24, "Down" = 25)) +
        scale_size(range = c(2, 10)) +
        guides(
            fill = guide_legend(
                order = 1,
                override.aes = list(
                    shape = 24, 
                    size = 5,
                    alpha = 0.3
                )
            ),
            shape = guide_legend(
                order = 2,
                title = "Direction",
                override.aes = list(
                    size = 5,
                    fill = "grey70",
                    alpha = 1
                )
            ),
            size = guide_legend(
                order = 3,
                title = expression(-Log[10](q.value)),
                override.aes = list(shape = 24, color = "black", fill = "grey70", alpha = 1)
            )
        ) +
        labs(
            title = paste0(title_prefix, " Top ", top_n, " Pathways"),
            x = "Tissue",
            y = "Pathway",
            size = expression(-Log[10](q.value)),
            fill = "Tissue",
            shape = "Direction"
        ) +
        theme_minimal()  +
        theme(
            axis.text.x = element_text(angle=45, hjust=1, size=10),   # X轴字体
            axis.text.y = element_text(size=10),                       # Y轴字体
            axis.title.x = element_text(size=10),                     # X轴标题
            axis.title.y = element_text(size=10)                     # Y轴标题
        ) +
        scale_x_discrete(labels = tissue_display)
    
    ggsave(out_png, p, width = 8, height = 10, dpi = 300)
    
    return(p)
}
# ========================================
# GO 
# ========================================
pro_go_dir <- "D:/MASH/output_data/PRO_GOenrichment"
pro_go_output <- "D:/MASH/output_data/PRO_Acrosstissues_GO"

both_detail_list <- lapply(tissues, function(tis){
    up_file <- file.path(pro_go_dir, paste0(tis, "_GO_UP.csv"))
    down_file <- file.path(pro_go_dir, paste0(tis, "_GO_DOWN.csv"))
    merge_UP_DOWN_to_BOTH(up_file, down_file, tis)
})

both_detail_df <- bind_rows(both_detail_list)
write.csv(both_detail_df, file.path(pro_go_output, "PRO_GO_BOTH_detail.csv"), row.names = FALSE)

both_stat <- summarise_BOTH_pathways(both_detail_df)
write.csv(both_stat$summary, file.path(pro_go_output, "PRO_GO_BOTH_summary.csv"), row.names = FALSE)
write.csv(both_stat$ranking, file.path(pro_go_output, "PRO_GO_BOTH_ranking.csv"), row.names = FALSE)

p <- plot_BOTH_top20(
    both_detail_df = both_detail_df,
    both_ranking_df = both_stat$ranking,
    out_png = file.path(pro_go_output, "GO_BOTH_Top20_bubble.png"),
    title_prefix = "GO"
)

# ========================================
# KEGG 
# ========================================
pro_kegg_dir <- "D:/MASH/output_data/PRO_KEGGenrichment"
pro_kegg_output <- "D:/MASH/output_data/PRO_Acrosstissues_KEGG"

both_detail_list <- lapply(tissues, function(tis){
    up_file <- file.path(pro_kegg_dir, paste0(tis, "_KEGG_UP.csv"))
    down_file <- file.path(pro_kegg_dir, paste0(tis, "_KEGG_DOWN.csv"))
    merge_UP_DOWN_to_BOTH(up_file, down_file, tis)
})

both_detail_df <- bind_rows(both_detail_list)
write.csv(both_detail_df, file.path(pro_kegg_output, "KEGG_BOTH_detail.csv"), row.names = FALSE)

both_stat <- summarise_BOTH_pathways(both_detail_df)
write.csv(both_stat$summary, file.path(pro_kegg_output, "KEGG_BOTH_summary.csv"), row.names = FALSE)
write.csv(both_stat$ranking, file.path(pro_kegg_output, "KEGG_BOTH_ranking.csv"), row.names = FALSE)

p <- plot_BOTH_top20(
    both_detail_df = both_detail_df,
    both_ranking_df = both_stat$ranking,
    out_png = file.path(pro_kegg_output, "KEGG_BOTH_Top20_bubble.png"),
    title_prefix = "KEGG"
)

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
