######GESA enrichment analysis######

######One. RNA-seq######

library(geneset)
library(clusterProfiler)
library(msigdbr)
library(fgsea)
library(dplyr)
library(tidyr)
library(ggplot2)

genelist_df = msigdbr(species ="Mus musculus", collection = "H")
genelist = genelist_df %>% split(x = .$gene_symbol, f = .$gs_name)

# 你需要绘制的 14 条通路
target_pathways <- c(
    "HALLMARK_BILE_ACID_METABOLISM",
    "HALLMARK_CHOLESTEROL_HOMEOSTASIS",
    "HALLMARK_FATTY_ACID_METABOLISM",
    "HALLMARK_GLYCOLYSIS",
    "HALLMARK_HYPOXIA",
    "HALLMARK_IL2_STAT5_SIGNALING",
    "HALLMARK_IL6_JAK_STAT3_SIGNALING",
    "HALLMARK_INFLAMMATORY_RESPONSE",
    "HALLMARK_INTERFERON_ALPHA_RESPONSE",
    "HALLMARK_INTERFERON_GAMMA_RESPONSE",
    "HALLMARK_OXIDATIVE_PHOSPHORYLATION",
    "HALLMARK_REACTIVE_OXYGEN_SPECIES_PATHWAY",
    "HALLMARK_TGF_BETA_SIGNALING",
    "HALLMARK_TNFA_SIGNALING_VIA_NFKB",
    "HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION"
)

tissue_display <- c(
    "Blood"  = "Blood",
    "Liver"  = "Liver",
    "WAT"    = "WAT",
    "BAT"    = "BAT",
    "Muscle" = "Muscle",
    "Cho"    = "Gallbladder"
)

tissues <- c("Blood", "Liver",  "WAT", "BAT","Muscle", "Cho")
deg_path="D:/MASH/output_data/TRANS_DEG"

hallmark_gsea_list <- list()

for (tissue in tissues) {
    
    message("Processing tissue: ", tissue)
    
    deg = read.csv(
        paste0(deg_path, "/", tissue, "_deg.csv"),
        header = TRUE,
        row.names = 1,
        check.names = FALSE
    )

    deg = deg %>% arrange(desc(log2FoldChange))
    
    FCgenelist <- deg$log2FoldChange
    names(FCgenelist) <- deg$gene_name
    
    FCgenelist <- tapply(FCgenelist, names(FCgenelist), max)
    FCgenelist <- sort(unlist(FCgenelist), decreasing = TRUE)
    
    fgsea_res <- fgsea(pathways = genelist, stats = FCgenelist)
    fgsea_res <- as.data.frame(fgsea_res)
    fgsea_res$leadingEdge <- sapply(fgsea_res$leadingEdge, function(x) paste(x, collapse = ", "))
    
    hallmark_gsea_list[[tissue]] <- fgsea_res

    output_dir = paste0("D:/MASH/output_data/TRANS_GSEA/HALLMARK/", tissue, "/")
    dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
    
    write.csv(
        fgsea_res,
        paste0(output_dir, "HALLMARK.csv"),
        row.names = FALSE
    )
    
    plot_dir = paste0(output_dir, "plots/")
    dir.create(plot_dir, showWarnings = FALSE)
    
    for (pw in target_pathways) {
        
        if (!(pw %in% fgsea_res$pathway)) {
            message("  Pathway not found in ", tissue, ": ", pw)
            next
        }
        
        nes = fgsea_res[fgsea_res$pathway == pw, "NES"]
        pvalue = fgsea_res[fgsea_res$pathway == pw, "pval"]
        
        p = plotEnrichment(genelist[[pw]], FCgenelist) +
            ggtitle(
                pw,
                subtitle = paste(
                    "NES =", round(nes, 3),
                    "  p =", signif(pvalue, 3)
                )
            ) +
            theme_classic(base_size = 11) +
            theme(
                plot.title = element_text(
                    hjust = 0.5,
                    face = "bold",
                    size = 14
                ),
                plot.subtitle = element_text(
                    hjust = 0.5,
                    size = 12
                ),
                axis.title.x = element_text(size = 14),
                axis.title.y = element_text(size = 12),
                axis.text.x  = element_text(size = 12),
                axis.text.y  = element_text(size = 12)
            )
        
        ggsave(
            filename = paste0(plot_dir, pw, ".png"),
            plot = p,
            width = 6,
            height = 4.5,
            dpi = 300
        )
    }
    
    message("Finished tissue: ", tissue)
}

gsea_long <- bind_rows(
    lapply(names(hallmark_gsea_list), function(tissue) {
        df <- hallmark_gsea_list[[tissue]]
        data.frame(
            tissue = tissue,
            pathway = df$pathway,
            pval = df$pval,
            NES = df$NES
        )
    })
)

gsea_long <- gsea_long %>% mutate(logP = -log10(pval))
gsea_sig <- gsea_long %>% filter(pval < 0.05)

p_bubble <- ggplot(gsea_sig, aes(x = tissue, y = pathway, color = NES, size = logP)) +
    geom_point(alpha = 0.8) +
    scale_color_gradient2(
        low = "blue", mid = "white", high = "red",
        midpoint = 0, name = "NES"
    ) +
    scale_size_continuous(name = "-log10(pval)", range = c(2, 8)) +
    theme_minimal() +
    theme(
        axis.text.x = element_text(angle = 0, hjust = 1, size = 10),
        axis.text.y = element_text(size = 8),
        plot.title = element_text(hjust = 0.5, size = 12, face = "bold")
    ) +
    labs(
        title = "Significant HALLMARK Pathways (p < 0.05)",
        x = "Tissue",
        y = "Pathway"
    )

ggsave(
    "D:/MASH/output_data/TRANS_GSEA/HALLMARK/hallmark_plot.png",
    p_bubble,
    width = 8,
    height = 10,
    dpi = 600
)

gsea_target <- bind_rows(
    lapply(names(hallmark_gsea_list), function(tissue) {
        df <- hallmark_gsea_list[[tissue]]
        df <- df[df$pathway %in% target_pathways, ] 
        data.frame(
            tissue = tissue,
            pathway = df$pathway,
            pval = df$pval,
            NES = df$NES
        )
    })
)

gsea_target <- gsea_target %>% mutate(logP = -log10(pval))

gsea_target$pathway <- factor(gsea_target$pathway, levels = target_pathways)

gsea_target$tissue <- factor(gsea_target$tissue, levels = tissues)

p_target_bubble <- ggplot(gsea_target, aes(
    x = tissue, y = pathway,
    color = NES, size = logP
)) +
    geom_point(alpha = 0.9) +
    scale_color_gradient2(
        low = "#286faf", mid = "white", high = "#b52330",
        midpoint = 0,
        name = "NES"
    ) +
    scale_size_continuous(
        name = expression(-Log[10](pvalue)),
        range = c(2, 9)
    ) +
    guides(
        color = guide_colorbar(order = 1),  
        size  = guide_legend(order = 2)     
    ) +
    scale_x_discrete(labels = tissue_display) + 
    scale_y_discrete(limits = rev)+
    theme_minimal() +
    theme(
        axis.text.x = element_text(size = 12, angle = 45, hjust = 1),
        axis.text.y = element_text(size = 10),
        plot.title = element_text(hjust = 0.5, face = "bold", size = 14)
    ) +
    guides(
        color = guide_colorbar(order = 1),  
        size  = guide_legend(order = 2)     
    ) +
    labs(
        title = "",
        x = "Tissue",
        y = ""
    )

ggsave(
    "D:/MASH/output_data/TRANS_GSEA/HALLMARK/target_hallmark_bubble.png",
    p_target_bubble,
    width = 8,
    height = 7.2,
    dpi = 600
)


library(dplyr)
library(stringr)
library(tibble)
library(ComplexHeatmap)
library(circlize)
library(dplyr)
library(tidyr)
library(stringr)
library(purrr)
library(ggplot2)

tissues <- c("Blood", "Liver", "WAT", "BAT", "Muscle", "Cho")
rna_deg_dir <- "D:/MASH/output_data/TRANS_DEG/"
pro_deg_dir <- "D:/MASH/output_data/PRO_Diff/"
outdir <- "D:/MASH/output_data/INTEGRATION/GSEA/Pathway_Heatmaps/"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

# ==========================================
# RNA  log2FC
# ==========================================
read_rna_fc <- function(tissue){
    file <- paste0(rna_deg_dir, tissue, "_deg.csv")
    if(!file.exists(file)) return(NULL)
    
    df <- read.csv(file, row.names = 1, stringsAsFactors = FALSE)
    df %>%
        select(gene_name, log2FoldChange) %>%
        distinct(gene_name, .keep_all = TRUE) %>%
        rename(
            gene = gene_name,
            !!tissue := log2FoldChange
        )
}


rna_fc_mat <- tissues %>%
    lapply(read_rna_fc) %>%
    Reduce(function(x, y) dplyr::full_join(x, y, by = "gene"), .) %>%
    tibble::column_to_rownames("gene") %>%
    as.matrix()

plot_pathway_heatmap_rna <- function(pathway_name,
                                     pathway_table,
                                     rna_mat,
                                     tissues,
                                     outdir,
                                     max_genes = 10) {
    
    ## 1. leading edge genes
    genes <- pathway_table %>%
        filter(pathway == pathway_name) %>%
        pull(overall_leadingEdge) %>%
        str_split(",\\s*") %>%
        unlist() %>%
        unique()
    
    if (length(genes) < 2) {
        message("Skip ", pathway_name, ": too few genes")
        return(NULL)
    }
    
    ## 2. max_genes
    if (length(genes) > max_genes) {
        genes <- genes[1:max_genes]
    }
    
    ## 3. RNA log2FC matrix
    genes_use <- intersect(genes, rownames(rna_mat))
    
    if (length(genes_use) < 2) {
        message("Skip ", pathway_name, ": genes not found in RNA matrix")
        return(NULL)
    }
    
    mat <- rna_mat[genes_use, tissues, drop = FALSE]
    
    if (all(is.na(mat))) {
        message("All NA for ", pathway_name)
        return(NULL)
    }
    
    ## 4. color
    lim <- max(abs(mat), na.rm = TRUE)
    col_fun <- colorRamp2(
        c(-lim, 0, lim),
        c("#286faf", "white", "#b52330")
    )
    
    ## 5. annotation
    ha <- HeatmapAnnotation(
        Tissue = tissues,
        col = list(
            Tissue = c(
                "Blood"  = "#E41A1C",
                "Liver"  = "#377EB8",
                "WAT"    = "#984EA3",
                "BAT"    = "#FFD700",
                "Muscle" = "#4DAF4A",
                "Cho"    = "#FF7F00"
            )
        ),
        annotation_name_gp = gpar(fontsize = 10, fontface = "bold")
    )
    
    ## 6. Heatmap
    ht <- Heatmap(
        mat,
        name = "RNA log2FC",
        col = col_fun,
        cluster_rows = FALSE,
        cluster_columns = FALSE,
        show_row_names = TRUE,
        show_column_names = TRUE,
        row_names_gp = gpar(fontsize = 9),
        column_names_gp = gpar(fontsize = 10, fontface = "bold"),
        top_annotation = ha,
        na_col = "grey90",
        column_title = paste0(pathway_name, " (RNA GSEA)")
    )
    
    ## 7. Save
    pdf(
        file = paste0(outdir, "/", pathway_name, "_RNA_GSEA_heatmap.pdf"),
        width  = max(4, 0.8 * length(tissues)),
        height = max(6, 0.4 * length(genes_use))
    )
    draw(ht)
    dev.off()
    
    message("Saved RNA-only heatmap: ", pathway_name)
}
for (pw in pathway_table$pathway) {
    message("Plotting RNA-only heatmap for ", pw)
    
    plot_pathway_heatmap_rna(
        pathway_name = pw,
        pathway_table = pathway_table,
        rna_mat = rna_fc_mat,
        tissues = tissues,
        outdir = outdir,
        max_genes = 10
    )
}
###Two. Proteomics###
library(msigdbr)
library(fgsea)
library(dplyr)
library(ggplot2)
library(tidyr)

genelist_df = msigdbr(species = "Mus musculus", collection = "H")
genelist = genelist_df %>% split(x = .$gene_symbol, f = .$gs_name)


target_pathways <- c(
    "HALLMARK_BILE_ACID_METABOLISM",
    "HALLMARK_CHOLESTEROL_HOMEOSTASIS",
    "HALLMARK_FATTY_ACID_METABOLISM",
    "HALLMARK_GLYCOLYSIS",
    "HALLMARK_HYPOXIA",
    "HALLMARK_IL2_STAT5_SIGNALING",
    "HALLMARK_IL6_JAK_STAT3_SIGNALING",
    "HALLMARK_INFLAMMATORY_RESPONSE",
    "HALLMARK_INTERFERON_ALPHA_RESPONSE",
    "HALLMARK_INTERFERON_GAMMA_RESPONSE",
    "HALLMARK_OXIDATIVE_PHOSPHORYLATION",
    "HALLMARK_REACTIVE_OXYGEN_SPECIES_PATHWAY",
    "HALLMARK_TGF_BETA_SIGNALING",
    "HALLMARK_TNFA_SIGNALING_VIA_NFKB"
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

pro_diff_path = "D:/MASH/output_data/PRO_Diff/"
files = list.files(pro_diff_path, pattern = "_DEP_results\\.csv$", full.names = TRUE)

# 输出目录
pro_gsea_dir = "D:/MASH/output_data/PRO_GSEA/HALLMARK/"
dir.create(pro_gsea_dir, recursive = TRUE, showWarnings = FALSE)

hallmark_gsea_list_pro <- list()

for (file in files) {
    
    tissue <- tools::file_path_sans_ext(basename(file))
    tissue <- gsub("_DEP_results", "", tissue)
    
    message(">>> Processing PRO GSEA for: ", tissue)
    
    df <- read.csv(file)
    if (!("Treatment_vs_Control_ratio" %in% colnames(df))) {
        stop("no log2FC colume")
    }
    

    df2 <- df %>%
        filter(!is.na(Treatment_vs_Control_ratio)) %>%
        mutate(gene = name,
               log2FoldChange = Treatment_vs_Control_ratio) %>%
        arrange(desc(log2FoldChange))
    
    FCgenelist <- df2$log2FoldChange
    names(FCgenelist) <- df2$gene
    
    FCgenelist <- tapply(FCgenelist, names(FCgenelist), max)
    FCgenelist <- sort(unlist(FCgenelist), decreasing = TRUE)
    
    fgsea_res <- fgsea(pathways = genelist, stats = FCgenelist)
    fgsea_res <- as.data.frame(fgsea_res)
    fgsea_res$leadingEdge <- sapply(fgsea_res$leadingEdge, function(x) paste(x, collapse = ", "))
    
    hallmark_gsea_list_pro[[tissue]] <- fgsea_res
    
    tissue_dir = paste0(pro_gsea_dir, tissue, "/")
    dir.create(tissue_dir, recursive = TRUE, showWarnings = FALSE)
    
    write.csv(fgsea_res, paste0(tissue_dir, "PRO_HALLMARK.csv"), row.names = FALSE)
    
    plot_dir = paste0(tissue_dir, "plots/")
    dir.create(plot_dir, showWarnings = FALSE)
    
    for (pw in target_pathways) {
        
        if (!(pw %in% fgsea_res$pathway)) next
        
        nes <- fgsea_res[fgsea_res$pathway == pw, "NES"]
        pval <- fgsea_res[fgsea_res$pathway == pw, "pval"]
        
        p <- plotEnrichment(genelist[[pw]], FCgenelist) +
            ggtitle(pw,
                    subtitle = paste("NES =", round(nes, 3),
                                     " p =", signif(pval, 3))) +
            theme_classic() +
            theme(
                plot.title = element_text(hjust = 0.5, face = "bold"),
                plot.subtitle = element_text(hjust = 0.5)
            )
        
        ggsave(
            filename = paste0(plot_dir, pw, ".png"),
            plot = p,
            width = 6, height = 4, dpi = 300
        )
    }
    
}

gsea_target_pro <- bind_rows(
    lapply(names(hallmark_gsea_list_pro), function(tissue) {
        df <- hallmark_gsea_list_pro[[tissue]]
        df <- df[df$pathway %in% target_pathways, ]
        data.frame(
            tissue = tissue,
            pathway = df$pathway,
            pval = df$pval,
            NES = df$NES
        )
    })
)

gsea_target_pro <- gsea_target_pro %>%
    mutate(logP = -log10(pval))

# 排序
gsea_target_pro$pathway <- factor(gsea_target_pro$pathway, levels = target_pathways)

tissues <- c("Blood", "Liver", "WAT", "BAT","Muscle", "Cho","Pancreas")
p_bubble_pro <- ggplot(gsea_target_pro,
                       aes(x = tissue, y = pathway, color = NES, size = logP)) +
    geom_point(alpha = 0.9) +
    scale_color_gradient2(
        low = "#286faf", mid = "white", high = "#b52330",
        midpoint = 0, name = "NES"
    ) +
    scale_x_discrete(limits = tissues, labels = tissue_display)+
    scale_y_discrete(limits = rev)+
    scale_size_continuous(name = expression(-Log[10](pvalue)), range = c(3, 10)) +
    theme_minimal() +
    guides(
        color = guide_colorbar(order = 1),  
        size  = guide_legend(order = 2)     
    ) +
    theme(
        axis.text.x = element_text(size = 12, angle = 45, hjust = 1),
        axis.text.y = element_text(size = 10),
        plot.title = element_text(hjust = 0.5, size = 14, face = "bold")
    ) +
    labs(
        title = "",
        x = "Tissue",
        y = ""
    )

ggsave(
    paste0(pro_gsea_dir, "PRO_target_hallmark_bubble.png"),
    p_bubble_pro, width = 8, height = 6.4, dpi = 600
)
