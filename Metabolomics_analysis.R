######Metabolomics analysis######
rm(list = ls())
######One. clead data######
library(readxl)
library(openxlsx)
library(dplyr)

meta_tissue <- c("Blood", "Liver", "WAT", "BAT")

input_dir <- "D:/MASH/input_data"
output_dir <- "D:/MASH/output_data/META_MetaboAnalyst2"

if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)

for (tissue in meta_tissue) {
    file_pos <- file.path(input_dir, paste0(tissue, "_pos.xlsx"))
    file_neg <- file.path(input_dir, paste0(tissue, "_neg.xlsx"))
    
    pos <- read_excel(file_pos)
    neg <- read_excel(file_neg)
    
    colnames(pos) <- gsub("pos_", "", colnames(pos))
    colnames(neg) <- gsub("neg_", "", colnames(neg))
    
    #compound_id as row names
    pos <- pos %>%
        select(Compound_ID, starts_with(paste0(tissue, "M_G")), starts_with(paste0(tissue, "M_N"))) %>%
        as.data.frame()
    rownames(pos) <- pos$Compound_ID
    pos <- pos[, -1]  
    pos <- t(pos) %>% as.data.frame()
    pos$group <- ifelse(grepl("_G", rownames(pos)), "treat",
                        ifelse(grepl("_N", rownames(pos)), "control", NA))
    pos <- pos[, c("group", setdiff(colnames(pos), "group"))]
    
    neg <- neg %>%
        select(Compound_ID, starts_with(paste0(tissue, "M_G")), starts_with(paste0(tissue, "M_N"))) %>%
        as.data.frame()
    rownames(neg) <- neg$Compound_ID
    neg <- neg[, -1]
    neg <- t(neg) %>% as.data.frame()
    neg$group <- ifelse(grepl("_G", rownames(neg)), "treat",
                        ifelse(grepl("_N", rownames(neg)), "control", NA))
    neg <- neg[, c("group", setdiff(colnames(neg), "group"))]
    
    write.csv(pos, file=file.path(output_dir, paste0(tissue, "_pos.csv")), row.names = TRUE)
    write.csv(neg, file=file.path(output_dir, paste0(tissue, "_neg.csv")), row.names = TRUE)
    
    cat(paste("Processed:", tissue, "\n"))
}


######Two. Merge positive and negative mode######
library(readxl)
library(openxlsx)
library(dplyr)

meta_tissue <- c("Blood", "Liver", "WAT", "BAT")

input_dir <- "D:/MASH/output_data/META_MetaboAnalyst2"
output_dir <- "D:/MASH/output_data/META_mergemode2"
if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)

for (tissue in meta_tissue) {
    file_pos <- file.path(input_dir, paste0(tissue, "_pos.csv"))
    file_neg <- file.path(input_dir, paste0(tissue, "_neg.csv"))
    
    if (!file.exists(file_pos) | !file.exists(file_neg)) {
        cat("no such file:", tissue, "\n")
        next
    }

    pos <- read.csv(file_pos, row.names = 1, check.names = FALSE)
    neg <- read.csv(file_neg, row.names = 1, check.names = FALSE)
    
    merged <- merge(pos, neg, by = "row.names", all = TRUE)
    rownames(merged) <- merged$Row.names
    merged$Row.names <- NULL

    merged[is.na(merged)] <- 0

    write.csv(merged,
              file = file.path(output_dir, paste0(tissue, "_merged.csv")),
              row.names = TRUE, quote = FALSE)
    
    cat("Processed:", tissue, "\n")
}

######Three.PCA######
library(ggplot2)
library(dplyr)

input_dir <- "D:/MASH/output_data/META_MetaboAnalyst2"
output_dir <- "D:/MASH/output_data/META_PCA2"
if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)

meta_tissue <- c("Blood", "Liver", "WAT", "BAT")
tissue_colors <- c(
    "Blood" = "#E41A1C",
    "Liver" = "#377EB8",
    "WAT" = "#984EA3",
    "BAT" = "#FFD700"
)


plot_pca <- function(expr_data, group, tissue, outdir) {
    expr_data <- expr_data[, apply(expr_data, 2, var) > 1e-6, drop = FALSE]
    if (ncol(expr_data) < 2) {
        message(" ", tissue, " low varriance")
        return()
    }
    pca <- prcomp(expr_data, scale. = TRUE)
    pca_df <- data.frame(pca$x, Group = group)
    pca_var <- summary(pca)$importance[2, ] * 100
    pc1_var <- round(pca_var[1], 1)
    pc2_var <- round(pca_var[2], 1)
    p <- ggplot(pca_df, aes(PC1, PC2, color = Group)) +
        geom_point(size = 4) +
        theme_bw(base_size = 14) +
        ggtitle(paste("", tissue)) +
        theme(plot.title = element_text(hjust = 0.5)) +
        scale_color_manual(values = c("NCD" = "#1F77B4", "GAN" = "#D62728")) +
        labs(
            x = paste0("PC1 (", pc1_var, "%)"),
            y = paste0("PC2 (", pc2_var, "%)")
        )
    ggsave(file.path(outdir, paste0(tissue, "_PCA.png")),
           plot = p, width = 3.8, height = 3.2, dpi = 600)
}


for (tissue in meta_tissue) {
    file_pos <- file.path(input_dir, paste0(tissue, "_pos.csv"))
    file_neg <- file.path(input_dir, paste0(tissue, "_neg.csv"))
    
    if (!file.exists(file_pos) | !file.exists(file_neg)) {
        cat("no such file:", tissue, "\n")
        next
    }
    
    pos <- read.csv(file_pos, row.names = 1, check.names = FALSE)
    neg <- read.csv(file_neg, row.names = 1, check.names = FALSE)
    
    pos <- pos %>% select(-matches("^group(\\.x|\\.y)?$"))
    neg <- neg %>% select(-matches("^group(\\.x|\\.y)?$"))
    
    merged <- cbind(pos, neg[setdiff(colnames(neg), colnames(pos))])
    
    group <- ifelse(grepl("_G", rownames(merged)), "GAN",
                    ifelse(grepl("_N", rownames(merged)), "NCD", NA))
    group <- factor(group, levels = c("NCD", "GAN"))
    
    plot_pca(merged, group, tissue, output_dir)
    cat("PCA done:", tissue, "\n")
}

all_expr <- list()
all_group <- list()
all_tissue <- list()

for (tissue in meta_tissue) {
    file_pos <- file.path(input_dir, paste0(tissue, "_pos.csv"))
    file_neg <- file.path(input_dir, paste0(tissue, "_neg.csv"))
    if (!file.exists(file_pos) | !file.exists(file_neg)) next
    
    pos <- read.csv(file_pos, row.names = 1, check.names = FALSE)
    neg <- read.csv(file_neg, row.names = 1, check.names = FALSE)
    
    pos <- pos %>% select(-matches("^group(\\.x|\\.y)?$"))
    neg <- neg %>% select(-matches("^group(\\.x|\\.y)?$"))
    
    merged <- cbind(pos, neg[setdiff(colnames(neg), colnames(pos))])
    
    group <- ifelse(grepl("_G", rownames(merged)), "GAN",
                    ifelse(grepl("_N", rownames(merged)), "NCD", NA))
    
    all_expr[[tissue]] <- merged
    all_group[[tissue]] <- group
    all_tissue[[tissue]] <- rep(tissue, length(group))
}

all_metabolites <- unique(unlist(lapply(all_expr, colnames)))
all_expr_aligned <- lapply(all_expr, function(df) {
    missing_cols <- setdiff(all_metabolites, colnames(df))
    if (length(missing_cols) > 0) df[missing_cols] <- 0
    df <- df[, all_metabolites, drop = FALSE]
    return(df)
})

expr_all <- do.call(rbind, all_expr_aligned)
group_all <- unlist(all_group)
tissue_all <- unlist(all_tissue)

expr_all <- expr_all[, apply(expr_all, 2, var) > 1e-6, drop = FALSE]

pca_all <- prcomp(expr_all, scale. = TRUE)
pca_df_all <- data.frame(pca_all$x, Group = group_all, Tissue = tissue_all)

pca_all_var <- summary(pca_all)$importance[2, ]
pc1_var <- round(pca_all_var[1]*100, 1)
pc2_var <- round(pca_all_var[2]*100, 1)

tissue_levels <- names(tissue_colors)
pca_df_all$Tissue <- factor(pca_df_all$Tissue, levels = tissue_levels)

p_all <- ggplot(pca_df_all, aes(PC1, PC2, color = Tissue, shape = Group)) +
    geom_point(size = 3) +
    theme_bw(base_size = 14) +
    ggtitle("") +
    theme(plot.title = element_text(hjust = 0.5)) +
    scale_color_manual(values = tissue_colors) +
    scale_shape_manual(values = c("NCD" = 16, "GAN" = 17)) +
    labs(
        x = paste0("PC1 (", pc1_var, "%)"),
        y = paste0("PC2 (", pc2_var, "%)")
    )

ggsave(file.path(output_dir, "All_Tissues_PCA.png"),
       plot = p_all, width = 6, height = 5, dpi = 600)

######Four.Differential metabolites analysis######

library(MetaboAnalystR)
library(dplyr)
tissue_colors <- c(
    "Blood" = "#E41A1C",
    "Liver" = "#377EB8",
    "WAT" = "#984EA3",
    "BAT" = "#FFD700"
)

input_dir <- "D:/MASH/output_data/META_mergemode2"
output_dir <- "D:/MASH/output_data/META_CLEAN2"
if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)


input_dir <- "D:/MASH/output_data/META_mergemode2"
output_dir <- "D:/MASH/output_data/META_CLEAN2"
if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)

meta_tissue <- c("Blood", "Liver", "WAT", "BAT")

for (tissue in meta_tissue) {
    
    cat("Processing:", tissue, "\n")
    
    file_path <- file.path(input_dir, paste0(tissue, "_merged.csv"))
    out_file <- file.path(output_dir, paste0(tissue, "_metabolites_summary.csv"))
    
    if (!file.exists(file_path)) {
        cat("no such file:", file_path, "\n")
        next
    }
    
    mSet <- InitDataObjects("pktable", "mva", FALSE)

    mSet <- Read.TextData(
        mSet,
        file = file_path,
        format = "rowu",  
        lbl.type = "disc"  
    )
    mSet <- SanityCheckData(mSet)
    mSet <- ReplaceMin(mSet)
    mSet <- PreparePrenormData(mSet)
    mSet <- Normalization(mSet, "NULL", "LogNorm", "MeanCenter", "S10T0", ratio=FALSE, ratioNum=20)
    
    mSet <- FC.Anal(mSet, 2.0, 0, FALSE)
    mSet <- Ttests.Anal(mSet, nonpar=FALSE, threshp=0.05, paired=FALSE, equal.var=TRUE)
    mSet <- PLSR.Anal(mSet, reg=TRUE)
    
    fc_log2 <- mSet$analSet$fc$fc.log %>% as.data.frame()
    tt_pval <- mSet$analSet$tt$p.value %>% as.data.frame()
    tt_fdr <- mSet$analSet$tt$fdr.p %>% as.data.frame()
    vip_vals <- mSet$analSet$pls$vip %>% as.data.frame()
    
    if (!all(rownames(fc_log2) == rownames(tt_pval)) | 
        !all(rownames(fc_log2) == rownames(tt_fdr))) {
        warning("rownames error")
    }
    
    result_df <- data.frame(
        Metabolite = rownames(fc_log2),
        FC_log2 = fc_log2[,1],
        Pvalue = tt_pval[,1],
        FDR = tt_fdr[,1],
        VIP = vip_vals[,1]
    )
    
    write.csv(result_df, out_file, row.names = FALSE, quote = FALSE)
    
    cat("Done:", tissue, "\n\n")
}

######Five. data clean######
library(dplyr)
library(readxl)

diff_dir <- "D:/MASH/output_data/META_CLEAN2"      # 差异分析结果
posneg_dir <- "D:/MASH/input_data"               # 原始 pos/neg 注释表
output_dir <- "D:/MASH/output_data/META_CLEAN2_ANNO"  # 合并输出
if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)
meta_tissue <- c("Blood", "Liver", "WAT", "BAT")

for (tissue in meta_tissue) {
    
    cat("Processing:", tissue, "\n")
    
    diff_file <- file.path(diff_dir, paste0(tissue, "_metabolites_summary.csv"))
    pos_file  <- file.path(posneg_dir, paste0(tissue, "_pos.xlsx"))
    neg_file  <- file.path(posneg_dir, paste0(tissue, "_neg.xlsx"))
    out_file  <- file.path(output_dir, paste0(tissue, "_diff_annotated.csv"))

    if (!file.exists(diff_file) | !file.exists(pos_file) | !file.exists(neg_file)) {
        cat("no such file", tissue, "\n")
        next
    }
    
    diff_df <- read.csv(diff_file, check.names = FALSE)
    pos_df  <- read_excel(pos_file)
    neg_df  <- read_excel(neg_file)
    
    annot_df <- bind_rows(pos_df, neg_df)
    
    if(anyDuplicated(annot_df$Compound_ID) > 0){
        warning(" 注释表中存在重复 Compound_ID")
    }

    merged_df <- diff_df %>%
        left_join(annot_df, by = c("Metabolite" = "Compound_ID"))
    
    write.csv(merged_df, out_file, row.names = FALSE,quote = T,fileEncoding = "GB18030")
    
    cat("Processed", tissue, "\n")
}
#bubble#
library(dplyr)
library(tidyr)
library(ggplot2)

diff_dir <- "D:/MASH/output_data/META_CLEAN2_ANNO"
output_plot <- "D:/MASH/output_data/META_CLEAN2_ANNO/Metabolite_diff_summary.png"

meta_tissue <- c("Blood", "Liver", "WAT", "BAT")

diff_list <- list()

for (tissue in meta_tissue) {
    file_path <- file.path(diff_dir, paste0(tissue, "_diff_annotated.csv"))
    if(!file.exists(file_path)){
        warning("no such file: ", file_path)
        next
    }
    
    df <- read.csv(file_path,fileEncoding = "GB18030", check.names = FALSE)
    
    #  pvalue < 0.05,|log2FC| > 0.262
    df_diff <- df %>%
        filter(Pvalue < 0.05 & VIP >= 0 & abs(FC_log2) > 0.262)
    
    up_num   <- sum(df_diff$FC_log2 > 0, na.rm = TRUE)
    down_num <- sum(df_diff$FC_log2 < 0, na.rm = TRUE)
    
    diff_list[[tissue]] <- data.frame(
        tissue = tissue,
        UP = up_num,
        DOWN = down_num
    )
}

diff_stat <- do.call(rbind, diff_list)

tissue_display <- c(
    "Blood" = "Blood",
    "Liver" = "Liver",
    "WAT" = "WAT",
    "BAT" = "BAT"
)


tissue_colors <- c(
    "Blood" = "#E41A1C",
    "Liver" = "#377EB8",
    "WAT" = "#984EA3",
    "BAT" = "#FFD700"
)

plot_data <- diff_stat %>%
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

p <- ggplot(plot_data, aes(x = tissue_display, y = Direction)) +
    geom_point(aes(size = Count, color = tissue), alpha = 0.8) +
    scale_color_manual(
        values = tissue_colors,
        breaks = names(tissue_colors),
        labels = tissue_display[names(tissue_colors)]
    ) +
    scale_size(range = c(5, 20)) +
    theme_classic(base_size = 14) +
    labs(title = "", x = "Tissue", y = "", color = "Tissue") +
    theme(
        axis.text.x = element_text(size = 16, angle = 45, hjust = 1),
        axis.text.y = element_text(size = 16),
        axis.title.x = element_text(size = 18, face = "bold"),
        axis.title.y = element_text(size = 18, face = "bold"),
        legend.text  = element_text(size = 15),
        legend.title = element_text(size = 16, face = "bold"),
        plot.title   = element_text(size = 20, hjust = 0.5, face = "bold")
    ) +
    guides(size = "none")

ggsave(output_plot, plot = p, width = 6, height = 5, dpi = 600)
write.csv(diff_stat, file.path(diff_dir, "Metabolite_diff_summary_data.csv"), row.names = FALSE,quote = T)

#summary differential metabolites info
library(dplyr)
library(readr)

diff_dir <- "D:/MASH/output_data/META_CLEAN2_ANNO"
output_file <- file.path(diff_dir, "Merged_diff_metabolites.csv")
meta_tissue <- c("Blood", "Liver", "WAT", "BAT")

anno_cols <- c("Name", "ClassI", "ClassII", "ClassIII", "HMDB_ID",
               "SuperClass(HMDB)", "Class(HMDB)", "SubClass(HMDB)",
               "KEGG_ID", "KEGG_MapID", "Lipidmaps_ID",
               "CATEGORY(Lipidmaps)", "MAIN_CLASS(Lipidmaps)",
               "SUB_CLASS(Lipidmaps)", "PubChemID")

df_list <- list()

for(tissue in meta_tissue){
    file_path <- file.path(diff_dir, paste0(tissue, "_diff_annotated.csv"))
    if(!file.exists(file_path)) next
    
    df <- read.csv(file_path, fileEncoding = "GB18030", check.names = FALSE)

    cols_to_keep <- c(anno_cols, "FC_log2", "Pvalue", "FDR", "VIP")
    df <- df %>% select(all_of(cols_to_keep))
    
    df <- df %>%
        rename(
            !!paste0(tissue, "_FC_log2") := FC_log2,
            !!paste0(tissue, "_Pvalue") := Pvalue,
            !!paste0(tissue, "_FDR") := FDR,
            !!paste0(tissue, "_VIP") := VIP
        )
    
    df_list[[tissue]] <- df
}

merged_df <- Reduce(function(x, y){
    full_join(x, y, by = anno_cols)
}, df_list)

write.csv(merged_df, output_file, row.names = FALSE, quote = T)


######Six.Upset######
library(dplyr)
library(readxl)
library(openxlsx)
library(UpSetR)

diff_dir <- "D:/MASH/output_data/META_CLEAN2_ANNO"
output_dir <- diff_dir
meta_tissue <- c("Blood", "Liver", "WAT", "BAT")

set_colors <- c(
    "Blood" = "#E41A1C",
    "Liver" = "#377EB8",
    "WAT"   = "#984EA3",
    "BAT"   = "#FFD700"
)

metabolite_list <- list(UP = list(), DOWN = list(), ALL = list())

for (tissue in meta_tissue) {
    file_path <- file.path(diff_dir, paste0(tissue, "_diff_annotated.csv"))
    if (!file.exists(file_path)) next
    
    df <- read.csv(file_path,fileEncoding = "GB18030", check.names = FALSE)
    
    df_diff <- df %>% 
        filter(Pvalue < 0.05, VIP >= 0, abs(FC_log2) > 0.262)
    
    up_met <- df_diff %>% filter(FC_log2 > 0) %>% pull(Name)
    down_met <- df_diff %>% filter(FC_log2 < 0) %>% pull(Name)
    
    metabolite_list$UP[[tissue]] <- up_met
    metabolite_list$DOWN[[tissue]] <- down_met
    metabolite_list$ALL[[tissue]] <- df_diff$Name
}

# ----------------------------
# UP Metabolites UpSet 
# ----------------------------
up_sets <- metabolite_list$UP[sapply(metabolite_list$UP, length) > 0]
up_counts <- sapply(up_sets, length)
sorted_tissues <- names(sort(up_counts, decreasing = TRUE))
up_sets_sorted <- up_sets[sorted_tissues]
upset_data <- fromList(up_sets_sorted)

png(file.path(output_dir, "UpSet_UP.png"), width = 800, height = 500)
upset(
    upset_data,
    nsets = length(up_sets_sorted),
    order.by = "freq",
    nintersects = 30,
    point.size = 5,
    line.size = 2,
    sets.bar.color = set_colors[sorted_tissues],
    main.bar.color = "#b52330",
    matrix.color = "black",
    text.scale = c(2, 3, 2, 2.5, 3, 3)
)
dev.off()

# ----------------------------
# DOWN Metabolites UpSet 
# ----------------------------
down_sets <- metabolite_list$DOWN[sapply(metabolite_list$DOWN, length) > 0]
down_counts <- sapply(down_sets, length)
sorted_tissues <- names(sort(down_counts, decreasing = TRUE))
down_sets_sorted <- down_sets[sorted_tissues]
upset_data <- fromList(down_sets_sorted)

png(file.path(output_dir, "UpSet_DOWN.png"), width = 800, height = 500)
upset(
    upset_data,
    nsets = length(down_sets_sorted),
    order.by = "freq",
    nintersects = 30,
    point.size = 5,
    line.size = 2,
    sets.bar.color = set_colors[sorted_tissues],
    main.bar.color = "#286faf",
    matrix.color = "black",
    text.scale = c(2, 3, 2, 2.5, 3, 3)
)
dev.off()

# ----------------------------
# ALL Metabolites UpSet 
# ----------------------------
all_sets <- metabolite_list$ALL[sapply(metabolite_list$ALL, length) > 0]
all_counts <- sapply(all_sets, length)
sorted_tissues <- names(sort(all_counts, decreasing = TRUE))
all_sets_sorted <- all_sets[sorted_tissues]
upset_data <- fromList(all_sets_sorted)

png(file.path(output_dir, "UpSet_ALL.png"), width = 1400, height = 900)
upset(
    upset_data,
    nsets = length(all_sets_sorted),
    order.by = "freq",
    sets.bar.color = set_colors[sorted_tissues],
    main.bar.color = "#56B4E9",
    matrix.color = "#FF5733",
    text.scale = c(2, 3, 1.5, 1.5, 3, 2)
)
dev.off()

######Seven.Differential metabolites across tissues######
library(dplyr)
library(matrixStats)
merged_df <- read.csv("D:/MASH/output_data/META_CLEAN2_ANNO/Merged_diff_metabolites.csv", fileEncoding = "GB18030", check.names = FALSE)
head(merged_df)
meta_tissue <- c("Blood", "Liver", "WAT", "BAT")
tissue_colors <- c(
    "Blood" = "#E41A1C",
    "Liver" = "#377EB8",
    "WAT" = "#984EA3",
    "BAT" = "#FFD700"
)

stat_df <- merged_df %>%
    rowwise() %>%
    mutate(
        sig_vec = list(
            sapply(meta_tissue, function(t) {
                fc  <- get(paste0(t, "_FC_log2"))
                pv  <- get(paste0(t, "_Pvalue"))
                vip <- get(paste0(t, "_VIP"))
                
                !is.na(fc) & !is.na(pv) & !is.na(vip) &
                    pv < 0.05 &
                    vip >= 0 &
                    abs(fc) > 0.262
            })
        ),
        
        n_tissue_sig = sum(unlist(sig_vec)),
        
        sig_tissue = {
            sig_names <- meta_tissue[unlist(sig_vec)]
            if (length(sig_names) > 0)
                paste(sig_names, collapse = "/")
            else
                NA_character_
        },
        
        mean_log2FC = {
            fc_vals <- sapply(meta_tissue, function(t) get(paste0(t, "_FC_log2")))
            sig_fc  <- fc_vals[unlist(sig_vec)]
            if (length(sig_fc) > 0) mean(abs(sig_fc)) else NA_real_
        },
        
        geo_mean_P = {
            p_vals <- sapply(meta_tissue, function(t) get(paste0(t, "_Pvalue")))
            sig_p  <- p_vals[unlist(sig_vec)]
            if (length(sig_p) > 0) exp(mean(log(sig_p))) else NA_real_
        }
    ) %>%
    ungroup() %>%
    select(-sig_vec)

stat_df_sorted <- stat_df %>%
    arrange(
        desc(n_tissue_sig),
        desc(abs(mean_log2FC)),
        geo_mean_P
    )

write.csv(
    stat_df_sorted,
    "D:/MASH/output_data/META_CLEAN2_ANNO/Merged_diff_metabolites_with_stats.csv",
    row.names = FALSE,
    quote = TRUE
)

head(stat_df_sorted)
top20_df <- stat_df_sorted[1:20, ]

# 
# select FC and P columns
plot_df <- top20_df %>%
    select(Name, ends_with("_FC_log2"), ends_with("_Pvalue")) %>%
    pivot_longer(
        cols = -Name,
        names_to = c("tissue", "metric"),
        names_pattern = "^(.*)_(FC_log2|Pvalue)$",
        values_drop_na = TRUE
    ) %>%
    pivot_wider(
        names_from = metric,
        values_from = value
    ) %>%
    mutate(
        Direction = ifelse(FC_log2 > 0, "Up", "Down"),
        neglog10p = -log10(Pvalue)
    )


plot_df$tissue <- factor(plot_df$tissue, levels = meta_tissue)
plot_df$Direction <- factor(plot_df$Direction, levels = c("Up", "Down"))

plot_df <- plot_df %>%
    mutate(
        Name = factor(Name, levels = rev(top20_df$Name))  # 这里 rev() 保证上到下按照 top20_df 顺序
    )
ggplot(plot_df, aes(x = tissue, y = Name)) +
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
    scale_fill_manual(values = tissue_colors) +
    scale_shape_manual(values = c("Up" = 24, "Down" = 25)) +
    scale_size(range = c(1, 6)) +
    guides(
        fill = guide_legend(order = 1, override.aes = list(shape = 24, size = 5, alpha = 1)),
        shape = guide_legend(order = 2, override.aes = list(size = 5, fill = "grey70", alpha = 1)),
        size = guide_legend(order = 3, title = expression(-Log[10](pvalue)), override.aes = list(shape = 24, fill = "grey70", alpha = 1))
    ) +
    labs(
        title = "",
        x = "",
        y = "",
        fill = "Tissue",
        shape = "Direction",
        size = expression(-Log[10](p.value))
    ) +
    theme_bw() +
    theme(
        axis.text.x = element_text(angle = 45, hjust = 1, size = 12),
        axis.text.y = element_text(size = 12),
        axis.title.x = element_text(size = 14, face = "bold"),
        axis.title.y = element_text(size = 14, face = "bold"),
        legend.title = element_text(size = 13, face = "bold"),
        legend.text = element_text(size = 11),
        plot.title = element_text(size = 16, face = "bold", hjust = 0.5)
    )
ggsave("D:/MASH/output_data/META_CLEAN2_ANNO/top20_metabolites_bubble.png",
       width = 8, height = 6, dpi = 300)

######Eight.enrichment and pathways across tissues######
library(MetaboAnalystR)
library(dplyr)

diff_dir <- "D:/MASH/output_data/META_CLEAN2_ANNO"
output_dir <- "D:/MASH/output_data/META_ORA2"
dir.create(output_dir, showWarnings = FALSE)

meta_tissue <- c("Blood", "Liver", "WAT", "BAT")

tissue_diff_metabolites <- list()

for (tissue in meta_tissue) {
    file_path <- file.path(diff_dir, paste0(tissue, "_diff_annotated.csv"))
    if (!file.exists(file_path)) next
    
    df <- read.csv(file_path, fileEncoding = "GB18030", check.names = FALSE)
    
    df_diff <- df %>% 
        filter(Pvalue < 0.05, VIP >= 0, abs(FC_log2) > 0.262)

    hmdb_ids <- df_diff %>% 
        filter(HMDB_ID != "-" & !is.na(HMDB_ID)) %>% #using HMDB_ID for enrichment
        pull(HMDB_ID)
    
    tissue_diff_metabolites[[tissue]] <- hmdb_ids
}

enrich_results <- list()

for (tiss in names(tissue_diff_metabolites)) {
    
    metab_vec <- tissue_diff_metabolites[[tiss]]
    if (length(metab_vec) == 0) {
        message(tiss, "no significant metabolites with HMDB_ID, skipping enrichment.)")
        next
    }
    
    mSet <- InitDataObjects("msetora", "pathora", FALSE)
    mSet <- Setup.MapData(mSet, metab_vec)
    mSet <- CrossReferencing(mSet, "hmdb")
    
    mSet <- CreateMappingResultTable(mSet)
    mSet <- GetCandidateList(mSet)
    mSet <- SetMetabolomeFilter(mSet, F)
    mSet <- SetCurrentMsetLib(mSet, "smpdb_pathway", 0)  
    mSet <- CalculateHyperScore(mSet)
    
    enrich_table <- mSet$analSet$ora.mat %>% as.data.frame()
    
    enrich_table$Match <- sapply(
        rownames(enrich_table),
        function(pw) {
            hits <- mSet$analSet$ora.hits[[pw]]
            if (is.null(hits) || length(hits) == 0) return("")
            paste(hits, collapse = "//")
        }
    )
    enrich_results[[tiss]] <- enrich_table
    
    write.csv(
        enrich_table,
        file = file.path(output_dir, paste0(tiss, "_enrichment_results.csv")),
        row.names = TRUE,
        quote = TRUE
    )
    
    message(paste(tiss, "completed"))
    
    rm(mSet)
}

library(dplyr)
library(tidyr)
library(ggplot2)

tiss <- c("Blood", "Liver", "WAT", "BAT")
tissue_colors <- c(
    "Blood" = "#E41A1C",
    "Liver" = "#377EB8",
    "WAT"   = "#984EA3",
    "BAT"   = "#FFD700"
)


base_path <- "D:/MASH/output_data/META_ORA2/"
files <- paste0(base_path, tiss, "_enrichment_results.csv")

# p < 0.1 as significant pathways

enrich_list <- lapply(seq_along(files), function(i) {
    df <- read.csv(files[i])
    df <- df %>%
        select(Pathway = 1, pvalue = `Raw.p`) %>%   # 根据富集结果列名匹配
        filter(pvalue < 0.1) %>%                    # 只保留显著
        mutate(Tissue = tiss[i])
    return(df)
})


all_data <- bind_rows(enrich_list)


df_wide <- all_data %>%
    pivot_wider(names_from = Tissue, values_from = pvalue)


df_wide <- df_wide %>%
    rowwise() %>%
    mutate(
        Enriched_Count = sum(!is.na(c_across(all_of(tiss)))),
        
        Mean_log10P = mean(
            -log10(
                c_across(all_of(tiss))[!is.na(c_across(all_of(tiss)))]
            )
        )
    ) %>%
    ungroup()

df_sorted <- df_wide %>%
    arrange(desc(Enriched_Count))

df_long <- df_sorted %>%
    pivot_longer(cols = all_of(tiss), names_to = "Tissue", values_to = "pvalue") %>%
    filter(!is.na(pvalue)) %>%                   
    mutate(
        Pathway = factor(Pathway, levels = df_sorted$Pathway),
        Tissue = factor(Tissue, levels = tiss)   
    )

df_long <- df_long %>%
    mutate(size_val = -log10(pvalue))
            
write.csv(df_sorted,"D:/MASH/output_data/META_ORA2/merged_entichmet_result.csv")

p <- ggplot(df_long, aes(x = Tissue, y = Pathway)) +
    geom_point(aes(size = size_val, color = Tissue), alpha = 0.7) +
    scale_color_manual(values = tissue_colors) +
    scale_size_continuous(name = expression(-Log[10](pvalue)), range = c(1, 8)) +
    scale_y_discrete(limits = rev(levels(df_long$Pathway))) +  # 翻转 y 轴
    theme_bw() +
    labs(
        title = "Pathway Enrichment Across Tissues",
        x = "Tissue",
        y = "Pathway"
    ) +
    theme(
        axis.text.y = element_text(size = 8),
        axis.text.x = element_text(angle = 45, hjust = 1),
        plot.title = element_text(hjust = 0.5)
    )

ggsave(
    filename = "D:/MASH/output_data/META_ORA2/pathway_enrichment_plot_sig.png",
    plot = p,
    width = 7,
    height = 6
)
