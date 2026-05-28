######Transcriptome and Protome Integration######
rm(list = ls())
######One.clean data######
library(dplyr)
rna_dir <- "D:/MASH/output_data/TRANS_DEG" 
pro_dir <- "D:/MASH/output_data/PRO_Diff" 
# 文件列表 
rna_files <- list.files(rna_dir, pattern="_deg.csv$", full.names = TRUE) 
pro_files <- list.files(pro_dir, pattern="_DEP_results.csv$", full.names = TRUE) 
tissues <- tools::file_path_sans_ext(basename(rna_files)) 
# RNA diff
get_rna_sig <- function(df){ 
    df$sig <- "nosig" 
    df$sig[df$pvalue < 0.05 & df$log2FoldChange > 0.585] <- "UP" 
    df$sig[df$pvalue < 0.05 & df$log2FoldChange < -0.585] <- "DOWN" 
    return(df) } 
# pro diff 
get_pro_sig <- function(df){ 
    df <- df %>% 
        mutate( log2FoldChange = Treatment_vs_Control_ratio, 
                pvalue = Treatment_vs_Control_p.val, 
                sig = case_when( pvalue < 0.05 & log2FoldChange > 0.585 ~ "UP", pvalue < 0.05 & log2FoldChange < -0.585 ~ "DOWN", TRUE ~ "nosig" ) ) 
    return(df) } 

merged_list <- list() 


for(i in seq_along(tissues)){ 
    tissue <- tissues[i] 
    message("Processing ", tissue, " ...") 

    rna <- read.csv(paste0("D:/MASH/output_data/TRANS_DEG/", tissue, ".csv"), row.names = 1, check.names = FALSE) 
    pro <- read.csv(paste0("D:/MASH/output_data/PRO_Diff/", gsub("_deg","",tissue), "_DEP_results.csv"), check.names = FALSE) 

    colnames(rna)[colnames(rna)=="gene_name"] <- "Gene" 
    colnames(pro)[colnames(pro)=="name"] <- "Gene" 

    rna <- get_rna_sig(rna) 
    pro <- get_pro_sig(pro) 

    merged <- full_join(rna, pro, by="Gene", suffix=c("_RNA","_PRO")) 

    merged$sig_RNA[is.na(merged$sig_RNA)] <- "nosig" 
    merged$sig_PRO[is.na(merged$sig_PRO)] <- "nosig" 
    merged_list[[tissue]] <- merged 
} 
######Two.Venn diagram######
library(VennDiagram)
library(grid)
library(pheatmap)


out_root <- "D:/MASH/output_data/INTEGRATION"
overlap_dir <- file.path(out_root, "overlap_gene_list")
heatmap_dir <- file.path(out_root, "heatmap")
dir.create(overlap_dir, showWarnings = FALSE, recursive = TRUE)
names(merged_list)=gsub("_deg","",tissues)
tissue_display <- c(
    Blood  = "Blood",
    Liver  = "Liver",
    WAT    = "WAT",
    BAT    = "BAT",
    Muscle = "Muscle",
    Cho    = "Gallbladder"
)
library(colourpicker)
for(tissue in names(merged_list)){
    display_tissue <- tissue_display[tissue]
    message("Processing counts and plots for ", tissue, " ...")
    
    merged <- merged_list[[tissue]]

    gene_overlap_counts <- data.frame(
        Category = c("RNA only", "Protein only", "Both"),
        Count = c(
            sum(!is.na(merged$log2FoldChange_RNA) & is.na(merged$log2FoldChange_PRO)),
            sum(is.na(merged$log2FoldChange_RNA) & !is.na(merged$log2FoldChange_PRO)),
            sum(!is.na(merged$log2FoldChange_RNA) & !is.na(merged$log2FoldChange_PRO))
        )
    )
    
    write.csv(
        gene_overlap_counts,
        file.path(overlap_dir, paste0(tissue, "_gene_overlap_counts.csv")),
        row.names = FALSE
    )
    
    rna_genes <- merged$Gene[!is.na(merged$log2FoldChange_RNA)] %>% unique()
    pro_genes <- merged$Gene[!is.na(merged$log2FoldChange_PRO)] %>% unique()
    
    venn_out <- file.path(overlap_dir, paste0(tissue, "_RNA_PRO_Venn.png"))
    
    png(venn_out, width = 1500, height = 1200, res = 300)
    venn.plot <- draw.pairwise.venn(
        area1 = length(rna_genes),
        area2 = length(pro_genes),
        cross.area = length(intersect(rna_genes, pro_genes)),
        # category = c("RNA-seq", "Proteomics"),
        fill = c("#B0E2FF", "#FFF8DC"),  
        lty = "solid", lwd = 3, alpha = 0.4,
        cat.cex = 2.2, cex = 2.5, cat.pos = c(0, 0), cat.dist = c(0.05, 0.05),
        scaled = FALSE
    )
    grid.draw(venn.plot)
    grid.text(label = display_tissue, x = 0.5, y = 0.95, gp = gpar(fontsize = 20, fontface = "bold"))
    dev.off()
    
    message("Finished ", tissue)
}

######Three.Upset######

library(UpSetR)
library(dplyr)
tissues <- c("Blood", "Liver", "WAT", "BAT", "Muscle", "Cho")
tissue_display <- c(
    Blood  = "Blood",
    Liver  = "Liver",
    WAT    = "WAT",
    BAT    = "BAT",
    Muscle = "Muscle",
    Cho    = "Gallbladder"
)
tissue_colors <-c(
    "Blood" = "#E41A1C",
    "Liver" = "#377EB8",
    "WAT" = "#984EA3",
    "BAT" = "#FFD700",
    "Muscle" = "#4DAF4A",
    "Cho" = "#FF7F00"
)
out_root <- "D:/MASH/output_data/INTEGRATION"
upset_dir <- file.path(out_root, "upset")
dir.create(upset_dir, showWarnings = FALSE, recursive = TRUE)


gene_list <- list(UP=list(), DOWN=list(), ALL=list())

for(tissue_raw in names(merged_list)){
    
    tissue <- gsub("_deg$", "", tissue_raw)
    
    merged <- merged_list[[tissue_raw]]
    
    both <- merged %>% 
        filter(!is.na(log2FoldChange_RNA),
               !is.na(log2FoldChange_PRO))
    
    # UP 
    up_genes <- both %>% 
        filter(sig_RNA == "UP" & sig_PRO == "UP") %>% 
        pull(Gene)
    
    # DOWN 
    down_genes <- both %>% 
        filter(sig_RNA == "DOWN" & sig_PRO == "DOWN") %>% 
        pull(Gene)
    
    # ALL 
    all_genes <- both %>% 
        filter(
            (sig_RNA == "UP"   & sig_PRO == "UP") |
                (sig_RNA == "DOWN" & sig_PRO == "DOWN")
        ) %>% 
        pull(Gene)
    
    gene_list$UP[[tissue]] <- unique(up_genes)
    gene_list$DOWN[[tissue]] <- unique(down_genes)
    gene_list$ALL[[tissue]] <- unique(all_genes)
}

set_colors <- c(
    "Blood" = "#E41A1C",
    "Liver" = "#377EB8",
    "WAT" = "#984EA3",
    "BAT" = "#FFD700",
    "Muscle" = "#4DAF4A",
    "Cho" = "#FF7F00"
)

make_upset_intersection_table <- function(gene_sets_sorted) {
    
    all_genes <- unique(unlist(gene_sets_sorted))
    
    res <- lapply(all_genes, function(g) {
        tissues <- names(gene_sets_sorted)[
            sapply(gene_sets_sorted, function(x) g %in% x)
        ]
        data.frame(
            Gene = g,
            Tissues = paste(tissues, collapse = "/"),
            n_tissues = length(tissues),
            stringsAsFactors = FALSE
        )
    })
    
    bind_rows(res) %>%
        arrange(desc(n_tissues), Tissues)
}

count_upset_intersections <- function(gene_sets_sorted) {
    
    all_genes <- unique(unlist(gene_sets_sorted))
    
    res <- lapply(all_genes, function(g) {
        tissues <- names(gene_sets_sorted)[
            sapply(gene_sets_sorted, function(x) g %in% x)
        ]
        data.frame(
            Tissues = paste(tissues, collapse = "/"),
            n_tissues = length(tissues),
            stringsAsFactors = FALSE
        )
    })
    
    bind_rows(res) %>%
        group_by(Tissues, n_tissues) %>%
        summarise(
            n_genes = n(),
            .groups = "drop"
        ) %>%
        arrange(desc(n_genes), desc(n_tissues))
}

# (1) UP UpSet  
gene_sets_up <- gene_list$UP[sapply(gene_list$UP, length) > 0]
gene_counts  <- sapply(gene_sets_up, length)
sorted_tissues <- names(sort(gene_counts, decreasing = TRUE))
gene_sets_up_sorted <- gene_sets_up[sorted_tissues]
upset_data <- fromList(gene_sets_up_sorted)
colnames(upset_data) <- tissue_display[colnames(upset_data)]
colors_sorted <- set_colors[sorted_tissues]
up_intersection_table <- make_upset_intersection_table(gene_sets_up_sorted)

write.csv(
    up_intersection_table,
    file.path(upset_dir, "UpSet_UP_intersection_table.csv"),
    row.names = FALSE
)

up_intersection_summary <- count_upset_intersections(gene_sets_up_sorted)

write.csv(
    up_intersection_summary,
    file.path(upset_dir, "UpSet_UP_intersection_summary.csv"),
    row.names = FALSE
)

png(file.path(upset_dir, "UpSet_UP.png"), width = 1000, height = 500)
upset(
    upset_data,
    nsets = length(gene_sets_sorted),
    order.by = "freq",
    nintersects = 18, 
    point.size = 5, 
    line.size = 2, 
    sets.bar.color = colors_sorted,
    main.bar.color = "#b52330",
    # main.bar.color = "#286faf",
    matrix.color = "black",
    text.scale = c(2, 3, 2, 2.5, 3, 3.5)
)
dev.off()


# (2) DOWN UpSet 
gene_sets_down <- gene_list$DOWN[sapply(gene_list$DOWN, length) > 0]
gene_counts    <- sapply(gene_sets_down, length)
sorted_tissues <- names(sort(gene_counts, decreasing = TRUE))
gene_sets_down_sorted <- gene_sets_down[sorted_tissues]
upset_data <- fromList(gene_sets_down_sorted)
colnames(upset_data) <- tissue_display[colnames(upset_data)]
colors_sorted <- set_colors[sorted_tissues]

down_intersection_table <- make_upset_intersection_table(gene_sets_down_sorted)

write.csv(
    down_intersection_table,
    file.path(upset_dir, "UpSet_DOWN_intersection_table.csv"),
    row.names = FALSE
)

down_intersection_summary <- count_upset_intersections(gene_sets_down_sorted)

write.csv(
    down_intersection_summary,
    file.path(upset_dir, "UpSet_DOWN_intersection_summary.csv"),
    row.names = FALSE
)
png(file.path(upset_dir, "UpSet_DOWN.png"), width = 1000, height = 500)
upset(
    upset_data,
    nsets = length(gene_sets_sorted),
    order.by = "freq",
    nintersects = 13, 
    point.size = 5, 
    line.size = 2, 
    sets.bar.color = colors_sorted,
    # main.bar.color = "#b52330",
    main.bar.color = "#286faf",
    matrix.color = "black",
    text.scale = c(2, 3, 2, 2.5, 3, 3.5)
)
dev.off()


# (3) ALL UpSet 
gene_sets <- gene_list$ALL
gene_sets <- gene_sets[sapply(gene_sets, length) > 0]

gene_counts <- sapply(gene_sets, length)
sorted_tissues <- names(sort(gene_counts, decreasing = TRUE))

gene_sets_sorted <- gene_sets[sorted_tissues]
upset_data <- fromList(gene_sets_sorted)
colors_sorted <- set_colors[sorted_tissues]

png(file.path(upset_dir, "UpSet_ALL.png"), width = 1400, height = 900)
upset(
    upset_data,
    nsets = length(gene_sets_sorted),
    order.by = "freq",
    sets.bar.color = colors_sorted,
    main.bar.color = "#56B4E9",
    matrix.color = "#FF5733",
    text.scale = c(2, 3, 1.5, 1.5, 3, 3)
)
dev.off()

######Four.Diff gene and diff protein summary######
library(dplyr)
library(tidyr)
library(ggplot2)
diffgene_num <- data.frame(
    tissue = names(merged_list),
    UP = 0,
    DOWN = 0
)

for(tissue in names(merged_list)){
    merged <- merged_list[[tissue]]
    
    both_genes <- merged %>% filter(!is.na(log2FoldChange_RNA) & !is.na(log2FoldChange_PRO))
    
    common_up <- both_genes %>% filter(sig_RNA == "UP" & sig_PRO == "UP") %>% nrow()
    common_down <- both_genes %>% filter(sig_RNA == "DOWN" & sig_PRO == "DOWN") %>% nrow()
    
    diffgene_num[diffgene_num$tissue == tissue, "UP"] <- common_up
    diffgene_num[diffgene_num$tissue == tissue, "DOWN"] <- common_down
}


plot_data <- diffgene_num %>%
    pivot_longer(
        cols = c("UP", "DOWN"),
        names_to = "Direction",
        values_to = "Count"
    ) %>%
    mutate(

        tissue = gsub("_deg", "", tissue),
        

        tissue = factor(tissue, levels = tissues),
        
        Direction = factor(
            Direction,
            levels = c("UP", "DOWN"),
            labels = c("Up", "Down")
        )
    )

p <- ggplot(plot_data, aes(x = tissue, y = Direction)) +
    geom_point(aes(size = Count, color = tissue), alpha = 0.8) +
    scale_color_manual(
        values = tissue_colors,
        labels = tissue_display   ）
    ) +
    scale_x_discrete(
        limits = tissues,
        labels = tissue_display   
    ) +
    scale_y_discrete(limits = rev) +
    scale_size(range = c(2, 12)) +
    theme_classic(base_size = 14) +
    labs(
        title = "",
        x = "Tissue",
        y = "",
        color = "Tissue"
    ) +
    theme(
        axis.text.x = element_text(angle = 45, hjust = 1),
        plot.title  = element_text(hjust = 0.5, face = "bold")
    ) +
    guides(size = "none")
p

ggsave("D:/MASH/output_data/INTEGRATION/diffgene_num_bubbleplot.png",
       plot = p, width = 5, height = 2.5, dpi = 600)
write.csv(diffgene_num,
          "D:/MASH/output_data/INTEGRATION/diffgene_num_summary.csv",
          row.names = FALSE)

library(dplyr)
library(tidyr)
library(ggplot2)

out_root <- "D:/MASH/output_data/INTEGRATION"
bubble_dir <- file.path(out_root, "bubble_top20_RNA_PRO")
dir.create(bubble_dir, recursive = TRUE, showWarnings = FALSE)

for(tissue in names(merged_list)){
    message("Processing bubble plot for ", tissue, " ...")
    merged <- merged_list[[tissue]]
    
    both <- merged %>% 
        filter(!is.na(log2FoldChange_RNA), !is.na(log2FoldChange_PRO))
    
    common_all <- both %>% 
        filter(
            (sig_RNA == "UP" & sig_PRO == "UP") |
                (sig_RNA == "DOWN" & sig_PRO == "DOWN")
        ) %>%
        mutate(
            log2FC_geom = sqrt(abs(log2FoldChange_RNA * log2FoldChange_PRO)),
            p_geom = sqrt(pvalue_RNA * pvalue_PRO)
        ) %>%
        arrange(desc(log2FC_geom))
    
    if(nrow(common_all) == 0){ next }
    

    write.csv(common_all,
              file.path(bubble_dir, paste0(tissue, "_common_DEG_raw.csv")),
              row.names = FALSE)
    
    top20 <- common_all %>% slice(1:20)
    if(nrow(top20) == 0) next
    
    top20$Gene <- factor(top20$Gene, levels = top20$Gene)

    top20_long <- top20 %>%
        select(
            Gene,
            RNA_log2FC = log2FoldChange_RNA,
            RNA_p = pvalue_RNA,
            PRO_log2FC = log2FoldChange_PRO,
            PRO_p = pvalue_PRO
        ) %>%
        pivot_longer(
            cols = c(RNA_log2FC, RNA_p, PRO_log2FC, PRO_p),
            names_to = c("Layer", ".value"),
            names_pattern = "(RNA|PRO)_(.*)"
        ) %>%
        mutate(
            Tissue = tissue,
            neglog10p = -log10(p)
        )
    
    top20_long$Layer <- factor(top20_long$Layer, levels = c("RNA", "PRO"))
    
    write.csv(top20_long,
              file.path(bubble_dir, paste0(tissue, "_TOP20_long_for_plot.csv")),
              row.names = FALSE)
    
    p <- ggplot(top20_long,
                aes(
                    x = Layer,
                    y = Gene,   
                    size = neglog10p,
                    color = log2FC
                )) +
        geom_point(alpha = 0.85) +
        scale_size(range = c(3, 10)) +
        scale_color_gradient2(low = "blue", mid = "white", high = "red", midpoint = 0) +
        guides(
            color = guide_colorbar(order = 1),
            size = guide_legend(order = 2)
        ) +
        scale_y_discrete(limits = rev) +
        theme_bw(base_size = 12) +
        labs(
            title = paste0(tissue, " - RNA vs PRO (Top 20 Common DEGs)"),
            x = "",
            y = "Gene",
            size = "-log10(p)",
            color = "log2FC"
        ) +
        theme(
            axis.text.x = element_text(angle = 0, hjust = 0.5),
            plot.title = element_text(hjust = 0.5, face = "bold")
        )
    
    ggsave(
        file.path(bubble_dir, paste0(tissue, "_TOP20_RNA_PRO_bubble.png")),
        p,
        width = 6, height = 7, dpi = 300
    )
    
    message("Finished ", tissue)
}

######Six.Diff gene and protein across tissues######

library(dplyr)
library(tidyr)
library(ggplot2)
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
tissues_order <- c("Blood", "Liver", "WAT", "BAT", "Muscle", "Cho")
out_root <- "D:/MASH/output_data/INTEGRATION"
integrate_dir <- file.path(out_root, "acrosstissue_gene")
dir.create(integrate_dir, recursive = TRUE, showWarnings = FALSE)

both_sig_list <- list()

for(tissue in names(merged_list)){
    m <- merged_list[[tissue]]

    both <- m %>%
        filter(!is.na(log2FoldChange_RNA) & !is.na(log2FoldChange_PRO)) %>%
        mutate(
            sig_both = (sig_RNA == "UP" & sig_PRO == "UP") | (sig_RNA == "DOWN" & sig_PRO == "DOWN"),
            Tissue = tissue
        ) %>%
        select(Gene, Tissue,
               log2FC_RNA = log2FoldChange_RNA, p_RNA = pvalue_RNA,
               log2FC_PRO = log2FoldChange_PRO, p_PRO = pvalue_PRO,
               sig_RNA, sig_PRO, sig_both)
    
    both_sig_list[[tissue]] <- both
}

both_sig_all <- bind_rows(both_sig_list)

write.csv(both_sig_all, file.path(integrate_dir, "All_Tissue_Gene_with_sig_flag.csv"), row.names = FALSE)


both_sig_pairs <- both_sig_all %>% filter(sig_both == TRUE)
gene_counts <- both_sig_pairs %>%
    group_by(Gene) %>%
    summarise(n_tissue_sig = n_distinct(Tissue)) %>%
    ungroup()

geom_mean_signed <- function(x){
    x <- x[!is.na(x)]
    if(length(x) == 0) return(NA_real_)
    # 保持符号：用 mean 的符号作为总体方向，然后对绝对值取几何均值
    s <- sign(mean(x))
    gm <- exp(mean(log(abs(x))))
    return(s * gm)
}

geom_mean_p <- function(x){
    x <- x[!is.na(x)]
    if(length(x) == 0) return(NA_real_)
    return(exp(mean(log(x))))
}

gene_geom <- both_sig_pairs %>%
    group_by(Gene, Tissue) %>%
    summarise(
        mean_log2FC_per_tissue = mean(c(log2FC_RNA, log2FC_PRO), na.rm = TRUE)
    ) %>%
    ungroup() %>%
    group_by(Gene) %>%
    summarise(
        n_tissue_sig = n_distinct(Tissue),
        log2FC_geom = mean(abs(mean_log2FC_per_tissue), na.rm = TRUE)  # 跨组织绝对值平均
    ) %>%
    ungroup()

gene_ranking2 <- gene_geom %>%
    arrange(desc(n_tissue_sig), desc(log2FC_geom))

write.csv(gene_ranking2, file.path(integrate_dir, "Gene_Ranking_by_count_then_geomFC.csv"), row.names = FALSE)

# 6) top40
top40_genes_global <- gene_ranking2 %>% slice(1:40) %>% pull(Gene)
plot_all2 <- both_sig_all %>%
    filter(Gene %in% top40_genes_global) %>%
    pivot_longer(
        cols = c(log2FC_RNA, p_RNA, log2FC_PRO, p_PRO),
        names_to = c(".value", "Layer"),
        names_pattern = "(.*)_(RNA|PRO)"
    ) %>%
    mutate(
        neglog10p = -log10(p),
        # Direction：只在 sig_both 时定义
        Direction = case_when(
            sig_both & sig_RNA == "UP" & sig_PRO == "UP" ~ "UP",
            sig_both & sig_RNA == "DOWN" & sig_PRO == "DOWN" ~ "DOWN",
            TRUE ~ NA_character_
        ),
        plot_size = ifelse(sig_both, neglog10p, 0.5)
    )
plot_all2 <- plot_all2 %>%
    mutate(
        Tissue = gsub("_deg$", "", Tissue),
        Tissue = gsub("_RNA$", "", Tissue),
        Tissue = gsub("_PRO$", "", Tissue),
        Tissue = factor(Tissue, levels = names(tissue_colors))
    )

plot_all2$Gene <- factor(
    plot_all2$Gene,
    levels = gene_ranking2$Gene[gene_ranking2$Gene %in% top40_genes_global]
)
plot_all2 <- plot_all2 %>%
    mutate(
        Tissue = factor(Tissue, levels = names(tissue_colors)),
        Layer  = factor(Layer, levels = c("RNA", "PRO"))
    )

plot_all2 <- plot_all2 %>%
    mutate(
        Direction = factor(
            Direction,
            levels = c("UP", "DOWN"),
            labels = c("Up", "Down")
        ),
        Tissue = factor(Tissue, levels = tissues_order),
        Tissue_id = as.numeric(Tissue),
        x_pos = Tissue_id +
            ifelse(Layer == "RNA", -0.18, 0.18)
    )

p_all2 <- ggplot(
    plot_all2 %>% filter(!is.na(Direction)),
    aes(
        x = x_pos,
        y = Gene
    )
) +
    geom_point(
        aes(
            size  = plot_size,
            shape = Direction,
            color = Tissue,
            fill  = Layer
        ),
        stroke = 0.4
    ) +
    scale_x_continuous(
        breaks = seq_along(names(tissue_colors)),
        labels = names(tissue_colors)
    ) +
    scale_color_manual(values = tissue_colors, drop = FALSE) +
    scale_fill_manual(
        values = c("RNA" = "white", "PRO" = "grey70"),
        name   = "Omics layer",
        labels = c(
            "RNA" = "Transcriptome",
            "PRO" = "Proteome"
        )
    ) +
    scale_shape_manual(
        values = c("Up" = 24, "Down" = 25)
    ) +
    scale_size_continuous(range = c(2, 8)) +
    scale_y_discrete(limits = rev) +
    guides(
        fill = guide_legend(
            title = "Layer",
            override.aes = list(
                shape = 24,          
                size  = 4,
                color = "black"
            ),
            order = 3
        ),
        shape = guide_legend(order = 3),
        color = guide_legend(
            order = 1,
            override.aes = list(
                shape = 24,   
                size  = 4
            )
        ),
        size  = guide_legend(
            order = 4,
            override.aes = list(
                shape = 24,
                fill = "grey70",
                color = "black"
            )
        )
    )+
    theme_bw(base_size = 12) +
    labs(
        title = "Integrated Top40 Genes Across Tissues",
        x = "Tissue",
        y = "Gene",
        size = expression(-Log[10](p.value)),
        shape = "Direction",
        color = "Tissue",
        fill = ""
    ) +
    theme(
        axis.text.x = element_text(size = 13, angle = 45, hjust = 1),
        axis.text.y = element_text(size = 13),
        axis.title.x = element_text(size = 14),
        axis.title.y = element_text(size = 14),
        plot.title   = element_text(size = 16, hjust = 0.5, face = "bold"),
        legend.text  = element_text(size = 12),
        legend.title = element_text(size = 13),
        panel.grid.major.x = element_blank(),
        panel.grid.minor = element_blank()
    )+scale_x_continuous(
        breaks = seq_along(tissues_order),
        labels = tissue_display[tissues_order]
    )

ggsave(
    file.path(integrate_dir, "Integrated_TOP40_RNA_PRO_Bubble_clean.png"),
    p_all2,
    width = 12,
    height = 10,
    dpi = 600
)

#横版图
top40_genes_global <- gene_ranking2 %>%
    slice(1:40) %>%
    pull(Gene)
plot_all2 <- both_sig_all %>%
    filter(Gene %in% top40_genes_global) %>%
    pivot_longer(
        cols = c(log2FC_RNA, p_RNA, log2FC_PRO, p_PRO),
        names_to = c(".value", "Layer"),
        names_pattern = "(.*)_(RNA|PRO)"
    ) %>%
    mutate(
        neglog10p = -log10(p),
        Direction = case_when(
            sig_both & sig_RNA == "UP" & sig_PRO == "UP"   ~ "Up",
            sig_both & sig_RNA == "DOWN" & sig_PRO == "DOWN" ~ "Down",
            TRUE ~ NA_character_
        ),
        plot_size = ifelse(sig_both, neglog10p, 0.5)
    )
plot_all2 <- plot_all2 %>%
    mutate(
        Tissue = gsub("_deg$", "", Tissue),
        Tissue = gsub("_RNA$", "", Tissue),
        Tissue = gsub("_PRO$", "", Tissue),
        Tissue = factor(Tissue, levels = tissues_order),
        Layer  = factor(Layer, levels = c("RNA", "PRO"))
    )

plot_all2$Gene <- factor(
    plot_all2$Gene,
    levels = gene_ranking2$Gene[gene_ranking2$Gene %in% top40_genes_global]
)
plot_all2 <- plot_all2 %>%
    mutate(
        Tissue_id = as.numeric(factor(Tissue, levels = tissues_order)),
        y_pos = Tissue_id +
            ifelse(Layer == "RNA", -0.18, 0.18)
    )

ggplot(
    plot_all2 %>% filter(!is.na(Direction)),
    aes(
        x = Gene,
        y = y_pos
    )
) +
    geom_point(
        aes(
            size  = plot_size,
            shape = Direction,
            color = Tissue,
            fill  = Layer
        ),
        stroke = 0.4
    ) +
    scale_x_discrete(
        limits = levels(plot_all2$Gene)
    ) +
    scale_y_continuous(
        breaks = seq_along(tissues_order),
        labels = tissue_display[tissues_order]
    ) +
    scale_color_manual(
        values = tissue_colors,
        breaks = tissues_order,
        labels = tissue_display[tissues_order],
        drop = FALSE
    ) +
    scale_fill_manual(
        values = c("RNA" = "white", "PRO" = "grey70"),
        labels = c(
            "RNA" = "Transcriptome",
            "PRO" = "Proteome"
        ),
        name = "Layer"
    ) +
    scale_shape_manual(
        values = c("Up" = 24, "Down" = 25)
    ) +
    scale_size_continuous(range = c(5, 12)) +
    guides(
        color = guide_legend(
            title = "Tissue",
            order = 1,
            override.aes = list(shape = 24, size = 4)
        ),
        fill  = guide_legend(
            order = 2,
            override.aes = list(shape = 24, size = 4, color = "black")
        ),
        shape = guide_legend(order = 3),
        size  = guide_legend(
            order = 4,
            override.aes = list(
                shape = 24,
                fill = "grey70",
                color = "black"
            )
        )
    ) +
    labs(
        title = "Integrated Top40 Genes Across Tissues",
        x = "Gene",
        y = "Tissue",
        size = expression(-Log[10](p.value)),
        shape = "Direction"
    ) +
    theme_bw(base_size = 12) +
    theme(
        axis.text.x = element_text(
            angle = 45,
            hjust = 1,
            vjust = 1,
            size = 18
        ),
        axis.text.y = element_text(size = 18),
        axis.title.x = element_text(size = 0),
        axis.title.y = element_text(size = 0),
        plot.title   = element_text(size = 16, hjust = 0.5, face = "bold"),
        legend.text  = element_text(size = 10),
        legend.title = element_text(size = 10),
        panel.grid.major.x = element_blank(),
        panel.grid.minor = element_blank()
    )+scale_y_reverse(
        breaks = seq_along(tissues_order),
        labels = tissue_display[tissues_order]
    )
ggsave(
    file.path(integrate_dir, "Integrated_TOP40_RNA_PRO_Bubble_horizontal.png"),
    width = 16,
    height = 7,
    dpi = 600
)

######Seven.enrichment######
library(clusterProfiler)
library(org.Mm.eg.db)
library(dplyr)
library(ggplot2)
library(stringr)
library(readr)
library(tools)

enrich_dir <- "D:/MASH/output_data/INTEGRATION/enrichment"
dir.create(enrich_dir, showWarnings = FALSE, recursive = TRUE)

go_results_list <- list()
kegg_results_list <- list()
options(timeout = 300)
for(tissue in names(merged_list)){
    merged <- merged_list[[tissue]]

    both_genes <- merged %>% filter(!is.na(log2FoldChange_RNA) & !is.na(log2FoldChange_PRO))
    all_genes_symbol <- both_genes$Gene
    up_genes_symbol <- both_genes %>% filter(sig_RNA=="UP" & sig_PRO=="UP") %>% pull(Gene)
    down_genes_symbol <- both_genes %>% filter(sig_RNA=="DOWN" & sig_PRO=="DOWN") %>% pull(Gene)
    
    go_all <- enrichGO(all_genes_symbol, OrgDb=org.Mm.eg.db, keyType="SYMBOL", ont="BP",
                       pvalueCutoff=1, qvalueCutoff=1, readable=TRUE)
    go_up  <- enrichGO(up_genes_symbol,  OrgDb=org.Mm.eg.db, keyType="SYMBOL", ont="BP",
                       pvalueCutoff=1, qvalueCutoff=1, readable=TRUE)
    go_down<- enrichGO(down_genes_symbol,OrgDb=org.Mm.eg.db, keyType="SYMBOL", ont="BP",
                       pvalueCutoff=1, qvalueCutoff=1, readable=TRUE)
    
    process_go_df <- function(go_obj){
        df <- as.data.frame(go_obj@result) %>%
            filter(pvalue < 0.05 & qvalue < 0.1) %>%
            mutate(logp = -log10(qvalue),
                   Description = toTitleCase(as.character(Description))) %>%
            arrange(desc(logp), desc(Count)) %>%
            mutate(Description = factor(Description, levels = rev(Description)))
        go_obj@result <- df
        return(go_obj)
    }
    
    go_all  <- process_go_df(go_all)
    go_up   <- process_go_df(go_up)
    go_down <- process_go_df(go_down)
    
    # KEGG 富集
    all_genes_entrez  <- mapIds(org.Mm.eg.db, keys=all_genes_symbol, column="ENTREZID",
                                keytype="SYMBOL", multiVals="first") %>% na.omit() %>% unique()
    up_genes_entrez   <- mapIds(org.Mm.eg.db, keys=up_genes_symbol, column="ENTREZID",
                                keytype="SYMBOL", multiVals="first") %>% na.omit() %>% unique()
    down_genes_entrez <- mapIds(org.Mm.eg.db, keys=down_genes_symbol, column="ENTREZID",
                                keytype="SYMBOL", multiVals="first") %>% na.omit() %>% unique()
    
    kegg_all  <- enrichKEGG(all_genes_entrez,  organism="mmu", keyType="kegg", pvalueCutoff=1, qvalueCutoff=1)
    kegg_up   <- enrichKEGG(up_genes_entrez,   organism="mmu", keyType="kegg", pvalueCutoff=1, qvalueCutoff=1)
    kegg_down <- enrichKEGG(down_genes_entrez, organism="mmu", keyType="kegg", pvalueCutoff=1, qvalueCutoff=1)
    
    kegg_all  <- setReadable(kegg_all, OrgDb=org.Mm.eg.db, keyType="ENTREZID")
    kegg_up   <- setReadable(kegg_up,  OrgDb=org.Mm.eg.db, keyType="ENTREZID")
    kegg_down <- setReadable(kegg_down,OrgDb=org.Mm.eg.db, keyType="ENTREZID")
    
    process_kegg_df <- function(kegg_obj){
        df <- as.data.frame(kegg_obj@result) %>%
            filter(pvalue < 0.05 & qvalue < 0.1) %>%
            mutate(logp = -log10(qvalue),
                   Description = toTitleCase(as.character(Description))) %>%
            arrange(desc(logp), desc(Count)) %>%
            mutate(Description = factor(Description, levels = rev(Description)))
        kegg_obj@result <- df
        return(kegg_obj)
        
    }
    
    kegg_all  <- process_kegg_df(kegg_all)
    kegg_up   <- process_kegg_df(kegg_up)
    kegg_down <- process_kegg_df(kegg_down)
    
    go_results_list[[tissue]]   <- list(ALL=go_all, UP=go_up, DOWN=go_down)
    kegg_results_list[[tissue]] <- list(ALL=kegg_all, UP=kegg_up, DOWN=kegg_down)
    
    write.csv(as.data.frame(go_all),  file.path(enrich_dir, paste0(tissue, "_GO_ALL.csv")), row.names=FALSE)
    write.csv(as.data.frame(go_up),   file.path(enrich_dir, paste0(tissue, "_GO_UP.csv")),  row.names=FALSE)
    write.csv(as.data.frame(go_down), file.path(enrich_dir, paste0(tissue, "_GO_DOWN.csv")),row.names=FALSE)
    
    write.csv(as.data.frame(kegg_all),  file.path(enrich_dir, paste0(tissue, "_KEGG_ALL.csv")), row.names=FALSE)
    write.csv(as.data.frame(kegg_up),   file.path(enrich_dir, paste0(tissue, "_KEGG_UP.csv")),  row.names=FALSE)
    write.csv(as.data.frame(kegg_down), file.path(enrich_dir, paste0(tissue, "_KEGG_DOWN.csv")),row.names=FALSE)

    plot_go_bubble <- function(go_obj, prefix, low_col, high_col){
        if(nrow(go_obj@result) > 0){
            df_plot <- head(go_obj@result, 10)
            p <- ggplot(df_plot, aes(x=1, y=Description, size=Count, color=logp)) +
                geom_point(alpha=0.7) +
                scale_size(range=c(3,10)) +
                scale_color_gradient(low=low_col, high=high_col) +
                guides(
                    color = guide_colorbar(order = 1),
                    size = guide_legend(order = 2)
                ) +
                theme_classic() +
                theme(axis.text.x=element_blank(), axis.ticks.x=element_blank()) +
                labs(x="", y="", color="-log10(qvalue)", size="Count")
            ggsave(file.path(enrich_dir, paste0(prefix, "_bubble.png")), plot=p, width=6, height=4)
        }
    }
    
    plot_go_bubble(go_all,  paste0(tissue, "_GO_ALL"),  "#fee8c8","#e34a33")
    plot_go_bubble(go_up,   paste0(tissue, "_GO_UP"),   "#f3e3d6","#b52330")
    plot_go_bubble(go_down, paste0(tissue, "_GO_DOWN"), "#e7f0f2","#286faf")
    
    plot_kegg_bubble <- function(kegg_obj, prefix, low_col, high_col){
        if(nrow(kegg_obj@result) > 0){
            df_plot <- head(kegg_obj@result, 10)
            size_col <- if("FoldEnrichment" %in% colnames(df_plot)) "FoldEnrichment" else "Count"
            
            p <- ggplot(df_plot, aes(x=1, y=Description, size=.data[[size_col]], color=logp)) +
                geom_point(alpha=0.7) +
                scale_size(range=c(3,10)) +
                scale_color_gradient(low=low_col, high=high_col) +
                guides(
                    color = guide_colorbar(order = 1),
                    size = guide_legend(order = 2)
                ) +
                theme_classic() +
                theme(axis.text.x=element_blank(), axis.ticks.x=element_blank()) +
                labs(x="", y="", color="-log10(qvalue)", size=size_col)
            
            ggsave(file.path(enrich_dir, paste0(prefix, "_bubble.png")), plot=p, width=6, height=4)
        }
    }
    
    plot_kegg_bubble(kegg_all,  paste0(tissue, "_KEGG_ALL"),  "#fee8c8","#e34a33")
    plot_kegg_bubble(kegg_up,   paste0(tissue, "_KEGG_UP"),   "#f3e3d6","#b52330")
    plot_kegg_bubble(kegg_down, paste0(tissue, "_KEGG_DOWN"), "#e7f0f2","#286faf")
}

######Eight.Pathway summary across tissues######
library(dplyr)
library(readr)

tissues <- c("Blood", "Liver", "WAT", "BAT", "Muscle", "Cho")

enrich_dir <- "D:/MASH/output_data/INTEGRATION/enrichment"

go_out_dir   <- "D:/MASH/output_data/INTEGRATION/AcrossTissues_GO"
kegg_out_dir <- "D:/MASH/output_data/INTEGRATION/AcrossTissues_KEGG"
dir.create(go_out_dir, showWarnings = FALSE)
dir.create(kegg_out_dir, showWarnings = FALSE)

read_enrich_csv <- function(dir, tissues, group = c("ALL", "UP", "DOWN"), type = c("GO", "KEGG")) {
    group <- match.arg(group)
    type  <- match.arg(type)
    
    res_list <- list()
    
    for (t in tissues) {
        file <- file.path(dir, paste0(t, "_", type, "_", group, ".csv"))
        
        if (!file.exists(file)) {
            message("Missing file: ", file)
            next
        }
        
        df <- read.csv(file, stringsAsFactors = FALSE)
        
        needed <- c("ID", "Description", "FoldEnrichment", "qvalue")
        if (!all(needed %in% colnames(df))) {
            message("Skipping ", file, " — missing required columns")
            next
        }
        
        res_list[[t]][[group]] <- list(result = df)
    }
    
    return(res_list)
}

# Pathways across tissue:detail,summary and ranking

extract_pathway_details_complete <- function(results_list, group = c("ALL","UP","DOWN")) {
    group <- match.arg(group)
    tissues <- names(results_list)
    
    # 收集所有非空的 pathway
    all_entries <- do.call(rbind, lapply(tissues, function(t) {
        x <- results_list[[t]][[group]]
        
        if (is.null(x) || is.null(x$result) || nrow(x$result) == 0) {
            return(NULL)
        }
        
        df <- x$result
        df$tissue <- t
        df[, c("ID","Description","FoldEnrichment","qvalue","tissue")]
    }))
    
    if (is.null(all_entries)) {
        return(list(
            detail = data.frame(),
            summary = data.frame()
        ))
    }

    all_pathways <- unique(all_entries[, c("ID","Description")])
    colnames(all_pathways) <- c("Pathway_ID","Description")
    
    detail_list <- list()
    
    for (i in 1:nrow(all_pathways)) {
        pid  <- all_pathways$Pathway_ID[i]
        desc <- all_pathways$Description[i]
        
        for (t in tissues) {
            x <- results_list[[t]][[group]]
            
            if (is.null(x) || is.null(x$result) || nrow(x$result) == 0) {
                detail_list[[length(detail_list)+1]] <- data.frame(
                    Pathway_ID = pid,
                    Description = desc,
                    Tissue = t,
                    FoldEnrichment = NA,
                    qvalue = NA
                )
                next
            }
            
            df <- x$result[x$result$ID == pid, ]
        
            if (nrow(df) == 0) {
                detail_list[[length(detail_list)+1]] <- data.frame(
                    Pathway_ID = pid,
                    Description = desc,
                    Tissue = t,
                    FoldEnrichment = NA,
                    qvalue = NA
                )
            } else {
                detail_list[[length(detail_list)+1]] <- data.frame(
                    Pathway_ID = pid,
                    Description = desc,
                    Tissue = t,
                    FoldEnrichment = df$FoldEnrichment,
                    qvalue = df$qvalue
                )
            }
        }
    }
    
    detail_df <- do.call(rbind, detail_list)
    
    summary_df <- detail_df %>%
        filter(!is.na(qvalue)) %>%
        group_by(Pathway_ID, Description) %>%
        summarise(Enriched_Tissue_Count = n(), .groups = "drop")
    
    return(list(detail = detail_df, summary = summary_df))
}
#GO
for (grp in c("ALL", "UP", "DOWN")) {
    
    message("\n===== GO ", grp, " =====")
    
    res_list <- read_enrich_csv(enrich_dir, tissues, grp, type = "GO")
    obj <- extract_pathway_details_complete(res_list, grp)
    if (is.null(obj)) next
    
    write.csv(obj$detail,
              file.path(go_out_dir, paste0("GO_", grp, "_detail.csv")),
              row.names = FALSE)
    
    write.csv(obj$summary,
              file.path(go_out_dir, paste0("GO_", grp, "_summary.csv")),
              row.names = FALSE)
    
    ranking <- obj$summary %>% arrange(desc(Enriched_Tissue_Count))
    write.csv(ranking,
              file.path(go_out_dir, paste0("GO_", grp, "_ranking.csv")),
              row.names = FALSE)
}

#KEGG
for (grp in c("ALL", "UP", "DOWN")) {
    
    message("\n===== KEGG ", grp, " =====")
    
    res_list <- read_enrich_csv(enrich_dir, tissues, grp, type = "KEGG")
    obj <- extract_pathway_details_complete(res_list, grp)
    if (is.null(obj)) next
    
    write.csv(obj$detail,
              file.path(kegg_out_dir, paste0("KEGG_", grp, "_detail.csv")),
              row.names = FALSE)
    
    write.csv(obj$summary,
              file.path(kegg_out_dir, paste0("KEGG_", grp, "_summary.csv")),
              row.names = FALSE)
    
    ranking <- obj$summary %>% arrange(desc(Enriched_Tissue_Count))
    write.csv(ranking,
              file.path(kegg_out_dir, paste0("KEGG_", grp, "_ranking.csv")),
              row.names = FALSE)
}

#######Nine.UP Down pathways######
library(dplyr)
library(tidyr)
library(ggplot2)
library(readr)

go_dir <- "D:/MASH/output_data/INTEGRATION/AcrossTissues_GO"

tissue_colors <- c(
    "Blood" = "#D62728",
    "Liver" = "#FF7F0E",
    "WAT" = "#FFD700",
    "BAT" = "#8B4513",
    "Muscle" = "#1F77B4",
    "Cho" = "#9467BD",
    "Pancreas" = "#2CA02C"
)

geom_mean_safe <- function(x){
    x <- x[!is.na(x)]
    if(length(x) == 0) return(NA_real_)
    x[x <= 0] <- .Machine$double.xmin
    exp(mean(log(x)))
}

plot_GO_top20 <- function(detail_file, summary_file, out_prefix, top_n=20){
    
    message("Processing: ", out_prefix)
    
    df_detail <- read.csv(detail_file, check.names = FALSE)
    df_summary <- read.csv(summary_file, check.names = FALSE)

    df_detail <- df_detail %>%
        mutate(PW_key = paste0(Description, "||", Pathway_ID))
    
    df_summary <- df_summary %>%
        mutate(PW_key = paste0(Description, "||", Pathway_ID))

    p_gmean_df <- df_detail %>%
        group_by(PW_key) %>%
        summarize(p_gmean = geom_mean_safe(qvalue), .groups = "drop")
    
    rank_df <- df_summary %>%
        left_join(p_gmean_df, by = "PW_key") %>%
        arrange(desc(Enriched_Tissue_Count), p_gmean)
    
    write.csv(rank_df, file.path(go_dir, paste0(out_prefix, "_ranking.csv")), row.names = FALSE)

    top20_keys <- head(rank_df$PW_key, top_n)
    top20_info <- rank_df %>% filter(PW_key %in% top20_keys)

    plot_df <- df_detail %>%
        mutate(PW_key = paste0(Description, "||", Pathway_ID)) %>%
        filter(PW_key %in% top20_keys) %>%
        mutate(
            neglog10p = -log10(ifelse(qvalue <= 0, .Machine$double.xmin, qvalue))
        )

    ordered_desc <- top20_info$Description
    plot_df$Description <- factor(plot_df$Description, levels = rev(ordered_desc))
    
    p <- ggplot(plot_df, aes(x = Tissue, y = Description)) +
        geom_point(aes(size = neglog10p, color = Tissue), alpha = 0.8) +
        scale_color_manual(values = tissue_colors) +
        scale_size(range = c(2, 10)) +
        labs(
            title = paste0(out_prefix, " Top 20 Pathways"),
            x = "Tissue",
            y = "Pathway",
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
            plot.title = element_text(hjust = 0.5)
        )
    
    out_png <- file.path(go_dir, paste0(out_prefix, "_Top20_bubble.png"))
    ggsave(out_png, p, width = 10, height = 8, dpi = 300)
    
    message("Saved: ", out_png)
    return(list(rank_df = rank_df, top20_info = top20_info))
}

plot_GO_top20(
    detail_file  = file.path(go_dir, "GO_ALL_detail.csv"),
    summary_file = file.path(go_dir, "GO_ALL_summary.csv"),
    out_prefix   = "GO_Common_ALL"
)

plot_GO_top20(
    detail_file  = file.path(go_dir, "GO_UP_detail.csv"),
    summary_file = file.path(go_dir, "GO_UP_summary.csv"),
    out_prefix   = "GO_Common_UP"
)

plot_GO_top20(
    detail_file  = file.path(go_dir, "GO_DOWN_detail.csv"),
    summary_file = file.path(go_dir, "GO_DOWN_summary.csv"),
    out_prefix   = "GO_Common_DOWN"
)

kegg_dir <- "D:/MASH/output_data/INTEGRATION/AcrossTissues_KEGG"

plot_KEGG_top20 <- function(detail_file, summary_file, out_prefix, top_n=20){
    
    message("Processing: ", out_prefix)
    
    df_detail <- read.csv(detail_file, check.names = FALSE)
    df_summary <- read.csv(summary_file, check.names = FALSE)

    df_detail <- df_detail %>%
        mutate(PW_key = paste0(Description, "||", Pathway_ID))
    
    df_summary <- df_summary %>%
        mutate(PW_key = paste0(Description, "||", Pathway_ID))

    p_gmean_df <- df_detail %>%
        group_by(PW_key) %>%
        summarize(p_gmean = geom_mean_safe(qvalue), .groups = "drop")

    rank_df <- df_summary %>%
        left_join(p_gmean_df, by = "PW_key") %>%
        arrange(desc(Enriched_Tissue_Count), p_gmean)

    write.csv(rank_df, file.path(kegg_dir, paste0(out_prefix, "_ranking.csv")), row.names = FALSE)

    top20_keys <- head(rank_df$PW_key, top_n)
    top20_info <- rank_df %>% filter(PW_key %in% top20_keys)
    
    plot_df <- df_detail %>%
        mutate(PW_key = paste0(Description, "||", Pathway_ID)) %>%
        filter(PW_key %in% top20_keys) %>%
        mutate(
            neglog10p = -log10(ifelse(qvalue <= 0, .Machine$double.xmin, qvalue))
        )
    
    ordered_desc <- top20_info$Description
    plot_df$Description <- factor(plot_df$Description, levels = rev(ordered_desc))
    
    p <- ggplot(plot_df, aes(x = Tissue, y = Description)) +
        geom_point(aes(size = neglog10p, color = Tissue), alpha = 0.8) +
        scale_color_manual(values = tissue_colors) +
        scale_size(range = c(2, 10)) +
        labs(
            title = paste0(out_prefix, " Top 20 Pathways"),
            x = "Tissue",
            y = "Pathway",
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
            plot.title = element_text(hjust = 0.5)
        )
    
    out_png <- file.path(kegg_dir, paste0(out_prefix, "_Top20_bubble.png"))
    ggsave(out_png, p, width = 10, height = 8, dpi = 300)
    
    message("Saved: ", out_png)
    return(list(rank_df = rank_df, top20_info = top20_info))
}

plot_KEGG_top20(
    detail_file  = file.path(kegg_dir, "KEGG_ALL_detail.csv"),
    summary_file = file.path(kegg_dir, "KEGG_ALL_summary.csv"),
    out_prefix   = "KEGG_Common_ALL"
)
plot_KEGG_top20(
    detail_file  = file.path(kegg_dir, "KEGG_UP_detail.csv"),
    summary_file = file.path(kegg_dir, "KEGG_UP_summary.csv"),
    out_prefix   = "KEGG_Common_UP"
)
plot_KEGG_top20(
    detail_file  = file.path(kegg_dir, "KEGG_DOWN_detail.csv"),
    summary_file = file.path(kegg_dir, "KEGG_DOWN_summary.csv"),
    out_prefix   = "KEGG_Common_DOWN"
)

###BOTH###
library(dplyr)
library(readr)

merge_UP_DOWN_to_BOTH <- function(
        up_detail_file,
        down_detail_file
){
    df_up <- read.csv(up_detail_file, check.names = FALSE) %>%
        mutate(Direction = "UP")
    
    df_down <- read.csv(down_detail_file, check.names = FALSE) %>%
        mutate(Direction = "DOWN")
    
    df_both <- full_join(
        df_up, df_down,
        by = c("Pathway_ID", "Description", "Tissue"),
        suffix = c("_UP", "_DOWN")
    ) %>%
        mutate(
            Direction = case_when(
                !is.na(qvalue_UP) & !is.na(qvalue_DOWN) ~ "BOTH",
                !is.na(qvalue_UP) ~ "UP",
                !is.na(qvalue_DOWN) ~ "DOWN",
                TRUE ~ NA_character_
            ),
            qvalue = pmin(qvalue_UP, qvalue_DOWN, na.rm = TRUE),
            FoldEnrichment = pmax(
                FoldEnrichment_UP,
                FoldEnrichment_DOWN,
                na.rm = TRUE
            )
        ) %>%
        dplyr::select(
            Pathway_ID,
            Description,
            Tissue,
            FoldEnrichment,
            qvalue,
            Direction
        )
    
    return(df_both)
}
summarise_BOTH_pathways <- function(df_both){
    
    summary_df <- df_both %>%
        filter(!is.na(qvalue)) %>%
        group_by(Pathway_ID, Description) %>%
        summarise(
            Enriched_Tissue_Count = n(),
            .groups = "drop"
        )

    geom_mean_safe <- function(x){
        x <- x[!is.na(x)]
        if(length(x) == 0) return(NA_real_)
        x[x <= 0] <- .Machine$double.xmin
        exp(mean(log(x)))
    }
    
    ranking_df <- df_both %>%
        filter(!is.na(qvalue)) %>%
        group_by(Pathway_ID, Description) %>%
        summarise(
            Enriched_Tissue_Count = n(),
            p_gmean = geom_mean_safe(qvalue),
            .groups = "drop"
        ) %>%
        arrange(desc(Enriched_Tissue_Count), p_gmean)
    
    return(list(
        summary = summary_df,
        ranking = ranking_df
    ))
}
go_dir <- "D:/MASH/output_data/INTEGRATION/AcrossTissues_GO"

go_both_detail <- merge_UP_DOWN_to_BOTH(
    up_detail_file   = file.path(go_dir, "GO_UP_detail.csv"),
    down_detail_file = file.path(go_dir, "GO_DOWN_detail.csv")
)

write.csv(
    go_both_detail,
    file.path(go_dir, "GO_BOTH_detail.csv"),
    row.names = FALSE
)

go_both_stat <- summarise_BOTH_pathways(go_both_detail)

write.csv(
    go_both_stat$summary,
    file.path(go_dir, "GO_BOTH_summary.csv"),
    row.names = FALSE
)

write.csv(
    go_both_stat$ranking,
    file.path(go_dir, "GO_BOTH_ranking.csv"),
    row.names = FALSE
)
kegg_dir <- "D:/MASH/output_data/INTEGRATION/AcrossTissues_KEGG"

kegg_both_detail <- merge_UP_DOWN_to_BOTH(
    up_detail_file   = file.path(kegg_dir, "KEGG_UP_detail.csv"),
    down_detail_file = file.path(kegg_dir, "KEGG_DOWN_detail.csv")
)

write.csv(
    kegg_both_detail,
    file.path(kegg_dir, "KEGG_BOTH_detail.csv"),
    row.names = FALSE
)

kegg_both_stat <- summarise_BOTH_pathways(kegg_both_detail)

write.csv(
    kegg_both_stat$summary,
    file.path(kegg_dir, "KEGG_BOTH_summary.csv"),
    row.names = FALSE
)

write.csv(
    kegg_both_stat$ranking,
    file.path(kegg_dir, "KEGG_BOTH_ranking.csv"),
    row.names = FALSE
)

#both summary and bubble plot
library(dplyr)
library(tidyr)
library(ggplot2)
library(readr)

tissue_colors <- c(
    "Blood" = "#E41A1C",
    "Liver" = "#377EB8",
    "WAT" = "#984EA3",
    "BAT" = "#FFD700",
    "Muscle" = "#4DAF4A",
    "Cho" = "#FF7F00"
)
tissue_order <- c("Blood", "Liver",  "WAT",  "BAT" ,"Muscle","Cho")
tissue_display <- c(
    "Blood"  = "Blood",
    "Liver"  = "Liver",
    "WAT"    = "WAT",
    "BAT"    = "BAT",
    "Muscle" = "Muscle",
    "Cho"    = "Gallbladder"
)
geom_mean_safe_both <- function(x){
    x <- x[!is.na(x)]
    if(length(x) == 0) return(NA_real_)
    x[x <= 0] <- .Machine$double.xmin
    exp(mean(log(x)))
}
build_BOTH_detail <- function(up_detail_file, down_detail_file){
    
    up_df <- read.csv(up_detail_file, check.names = FALSE) %>%
        mutate(Direction = "UP")
    
    down_df <- read.csv(down_detail_file, check.names = FALSE) %>%
        mutate(Direction = "DOWN")

    up_long <- up_df %>%
        dplyr::select(
            Pathway_ID,
            Description,
            Tissue,
            FoldEnrichment = FoldEnrichment,
            qvalue,
            Direction
        )
    
    down_long <- down_df %>%
        dplyr::select(
            Pathway_ID,
            Description,
            Tissue,
            FoldEnrichment = FoldEnrichment,
            qvalue,
            Direction
        )
    
    both_df <- bind_rows(up_long, down_long)
    
    return(both_df)
}
summarise_BOTH <- function(both_detail_df){
    
    summary_df <- both_detail_df %>%
        filter(!is.na(qvalue)) %>%
        group_by(Pathway_ID, Description) %>%
        summarise(
            Enriched_Tissue_Count = n(),
            .groups = "drop"
        )
    
    ranking_df <- both_detail_df %>%
        filter(!is.na(qvalue)) %>%
        group_by(Pathway_ID, Description) %>%
        summarise(
            Enriched_Tissue_Count = n_distinct(Tissue),
            p_gmean = geom_mean_safe_both(qvalue),
            .groups = "drop"
        ) %>%
        arrange(desc(Enriched_Tissue_Count), p_gmean)
    
    return(list(
        detail = both_detail_df,
        summary = summary_df,
        ranking = ranking_df
    ))
}
plot_BOTH_top20 <- function(
        both_detail_df,
        both_ranking_df,
        out_png,
        title_prefix,
        top_n = 20
){
    
    both_detail_df <- both_detail_df %>%
        mutate(
            PW_key = paste0(Description, "||", Pathway_ID),
            neglog10p = -log10(ifelse(qvalue <= 0,
                                      .Machine$double.xmin,
                                      qvalue))
        )
    
    both_ranking_df <- both_ranking_df %>%
        mutate(PW_key = paste0(Description, "||", Pathway_ID))
    
    top_keys <- head(both_ranking_df$PW_key, top_n)
    ordered_desc <- both_ranking_df %>%
        filter(PW_key %in% top_keys) %>%
        pull(Description)
    
    plot_df <- both_detail_df %>%
        filter(PW_key %in% top_keys)
    
    plot_df$Description <- factor(
        plot_df$Description,
        levels = rev(unique(ordered_desc))
    )
    plot_df <- plot_df %>%
        mutate(
            Direction = factor(
                Direction,
                levels = c("UP", "DOWN"),
                labels = c("Up", "Down")
            ),
            Tissue = factor(Tissue, levels = tissue_order)
        )
    
    p <- ggplot(plot_df, aes(x = Tissue, y = Description)) +
        geom_point(
            aes(
                size = neglog10p,
                # color = Tissue,
                fill  = Tissue,   
                shape = Direction
            ),
            alpha = 0.3,
            stroke = 1
        ) +
        scale_fill_manual(values = tissue_colors) +
        scale_shape_manual(
            values = c(
                "Up" = 24 ,   # ▲
                "Down" = 25   # ▼
            )
        )+
        scale_size(range = c(1, 6)) +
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
                title = "GAN/NCD",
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
        )+
        labs(
            title = paste0(title_prefix, " Top 20 Pathways"),
            x = "Tissue",
            y = "Pathway",
            size = expression(-log[10](qvalue)),
            fill = "Tissue",
            shape = "Direction"
        ) +
        theme_minimal() +
        theme(
            axis.text.x = element_text(angle = 45, hjust = 1),
            axis.text = element_text(size=12),
            axis.title = element_text(size=12),
            plot.title = element_text(hjust = 0.5)
        )+scale_x_discrete(labels = tissue_display)
    
    ggsave(out_png, p, width = 10, height = 6, dpi = 300)
}
go_dir <- "D:/MASH/output_data/INTEGRATION/AcrossTissues_GO"

go_both_detail <- build_BOTH_detail(
    file.path(go_dir, "GO_UP_detail.csv"),
    file.path(go_dir, "GO_DOWN_detail.csv")
)

go_both_obj <- summarise_BOTH(go_both_detail)

write.csv(go_both_obj$detail,
          file.path(go_dir, "GO_BOTH_detail.csv"),
          row.names = FALSE)

write.csv(go_both_obj$summary,
          file.path(go_dir, "GO_BOTH_summary.csv"),
          row.names = FALSE)

write.csv(go_both_obj$ranking,
          file.path(go_dir, "GO_BOTH_ranking.csv"),
          row.names = FALSE)

plot_BOTH_top20(
    both_detail_df  = go_both_obj$detail,
    both_ranking_df = go_both_obj$ranking,
    out_png         = file.path(go_dir, "GO_BOTH_Top20_bubble_withoutlabel.png"),
    title_prefix    = "GO BOTH"
)

kegg_dir <- "D:/MASH/output_data/INTEGRATION/AcrossTissues_KEGG"

kegg_both_detail <- build_BOTH_detail(
    file.path(kegg_dir, "KEGG_UP_detail.csv"),
    file.path(kegg_dir, "KEGG_DOWN_detail.csv")
)

kegg_both_obj <- summarise_BOTH(kegg_both_detail)

write.csv(kegg_both_obj$detail,
          file.path(kegg_dir, "KEGG_BOTH_detail.csv"),
          row.names = FALSE)

write.csv(kegg_both_obj$summary,
          file.path(kegg_dir, "KEGG_BOTH_summary.csv"),
          row.names = FALSE)

write.csv(kegg_both_obj$ranking,
          file.path(kegg_dir, "KEGG_BOTH_ranking.csv"),
          row.names = FALSE)

plot_BOTH_top20(
    both_detail_df  = kegg_both_obj$detail,
    both_ranking_df = kegg_both_obj$ranking,
    out_png         = file.path(kegg_dir, "KEGG_BOTH_Top20_bubble.png"),
    title_prefix    = "KEGG BOTH"
)