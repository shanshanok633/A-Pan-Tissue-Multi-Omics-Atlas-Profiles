######Public data analysis######
######GSE230639######
rm(list = ls())
library(GEOquery)
library(TxDb.Mmusculus.UCSC.mm10.knownGene)
library(GenomicFeatures)
library(dplyr)
library(org.Mm.eg.db)
library(ggpubr)
library(tidyr)
file <- "D:/MASH/PUBLIC_DATA/GSE230639_RAW/GSM7230192_L211220MM01_01.read.counts.txt.gz"

counts <- read.table(
    gzfile(file),
    header = TRUE,        
    sep = "\t",           
    stringsAsFactors = FALSE,
    check.names = FALSE,
    row.names = 1         
)
sample_info= read.csv("D:/MASH/PUBLIC_DATA/GSE230639_RAW/GSE230639_readme.csv",
                      check.names = F, row.names = 1)
sample_info_sub <- sample_info[
    sample_info$`additional treatment` %in% c(
        "none",
        "weekly CCl4 injection"
    ),
]
sample_info_sub[, c("title", "additional treatment")]

keep_samples <- sample_info_sub$title
keep_samples <- intersect(keep_samples, colnames(counts))
counts_sub <- counts[, keep_samples, drop = FALSE]

gene_ensembl <- rownames(counts_sub)

id_map <- AnnotationDbi::select(
    org.Mm.eg.db,
    keys = gene_ensembl,
    keytype = "ENSEMBL",
    columns = c("ENSEMBL", "ENTREZID")
)

id_map <- id_map[!duplicated(id_map$ENSEMBL), ]

id_map <- id_map[!is.na(id_map$ENTREZID), ]

txdb <- TxDb.Mmusculus.UCSC.mm10.knownGene
exons <- exonsBy(txdb, by = "gene")
exons <- exons[names(exons) %in% id_map$ENTREZID]
gene_length <- sum(width(reduce(exons)))

gene_length_df <- data.frame(
    ENTREZID = names(gene_length),
    length_bp = as.numeric(gene_length),
    stringsAsFactors = FALSE
)
gene_length_df <- merge(
    id_map,
    gene_length_df,
    by = "ENTREZID"
)

gene_length_df <- gene_length_df[
    match(rownames(counts_sub), gene_length_df$ENSEMBL),
]

keep <- !is.na(gene_length_df$length_bp)

counts_tpm <- counts_sub[keep, ]
gene_length_df <- gene_length_df[keep, ]

stopifnot(all(rownames(counts_tpm) == gene_length_df$ENSEMBL))
gene_length_kb <- gene_length_df$length_bp / 1000

count_mat <- as.matrix(counts_tpm)

# RPK
rpk <- count_mat / gene_length_kb

# scaling factor
scale_factor <- colSums(rpk)

# TPM
tpm <- sweep(rpk, 2, scale_factor, "/") * 1e6

sample_info_sub$group <- ifelse(
    sample_info_sub$`additional treatment` == "none",
    "Control",
    "NASH"
)

sample_info_sub$group <- factor(
    sample_info_sub$group,
    levels = c("Control", "NASH")
)

sample_info_sub <- sample_info_sub[
    match(colnames(tpm), sample_info_sub$title),
]

stopifnot(all(sample_info_sub$title == colnames(tpm)))

tpm_log <- log2(tpm + 1)
genes_to_plot <-c("Lcn2","Acly","Tkt","Sod3","Elovl6","Fasn",
                  "Cd5l","Mpeg1","Lrg1","Lgals3","Me1","Capg","Gcat")
genes_df <- data.frame(
    symbol = genes_to_plot,
    stringsAsFactors = FALSE
)

genes_df$ensembl <- mapIds(
    org.Mm.eg.db,
    keys     = genes_df$symbol,
    column   = "ENSEMBL",
    keytype  = "SYMBOL",
    multiVals = "first"
)

expr_long <- as.data.frame(tpm_log) |>
    tibble::rownames_to_column("ensembl") |>
    pivot_longer(
        cols = -ensembl,
        names_to = "sample",
        values_to = "log2TPM"
    )

expr_long <- expr_long |>
    left_join(
        sample_info_sub[, c("title", "group")],
        by = c("sample" = "title")
    )

expr_plot <- expr_long |>
    inner_join(genes_df, by = "ensembl")

summary_table <- expr_plot |>
    group_by(symbol, group) |>
    summarise(
        n = n(),
        mean = mean(log2TPM, na.rm = TRUE),
        median = median(log2TPM, na.rm = TRUE),
        sd = sd(log2TPM, na.rm = TRUE),

        shapiro_p = if (n() >= 3) {
            shapiro.test(log2TPM)$p.value
        } else {
            NA_real_
        },
        .groups = "drop"
    )
summary_table <- summary_table |>
    mutate(
        normality = case_when(
            is.na(shapiro_p)        ~ "Too few samples",
            shapiro_p >= 0.05       ~ "Normal",
            shapiro_p <  0.05       ~ "Non-normal"
        )
    )

expr_plot$symbol <- factor(
    expr_plot$symbol,
    levels = genes_to_plot
)
ggplot(expr_plot, aes(x = symbol, y = log2TPM, color = group)) +
    geom_point(
        position = position_dodge(width = 0.6),
        size = 3,
        alpha = 0.5
    ) +
    stat_compare_means(
        aes(group = group),
        method = "wilcox.test",     
        label = "p.signif",
        show.legend = FALSE,
        label.y = max(expr_plot$log2TPM, na.rm = TRUE) * 1.02
    ) +
    scale_color_manual(
        values = c("Control" = "#2F4F6F", "NASH" = "#C35A5A")
    ) +
    theme_bw(base_size = 16) +
    theme(
        axis.text.x  = element_text(angle = 45, hjust = 1, size = 14),
        axis.text.y  = element_text(size = 14),
        axis.title.x = element_text(size = 16, face = "bold"),
        axis.title.y = element_text(size = 16, face = "bold"),
        panel.grid   = element_blank(),
        legend.title = element_blank(),
        legend.text  = element_text(size = 14)
    ) +
    theme(plot.title = element_text(hjust = 0.5)) +
    guides(
        color = guide_legend(override.aes = list(shape = 16, size = 4))
    ) +
    labs(
        title = "GSE230639(M-W)",
        x = "Gene",
        y = expression(Log[2](TPM + 1))
    )
output.dir ="D:/MASH/output_data/Public_data/GSE230639"
ggsave(
    filename = paste0(output.dir,"/GSE230639_genes_plot.png"),
    width = 8,
    height = 6
)

######1.GSE35961######

#PLATFORM:Affymetrix Mouse Genome 430 2.0 Array
#GROUP: 1.NORMAL 2.NASH 3.NASH+METFORMIN

rm(list = ls())
library(oligo)
library(reshape2)
library(ggplot2)
library(ggpubr)
file = list.celfiles(
    'D:/MASH/PUBLIC_DATA/GSE35961_RAW/',
    listGzipped = TRUE,
    full.names = TRUE
)

eset = read.celfiles(file)
eset_rma = rma(eset)
exprSet = exprs(eset_rma)

exprSet[1:4, 1:4]

colnames(exprSet) = gsub('.CEL.gz', '', colnames(exprSet))

boxplot(
    exprSet,
    main = 'robust multichip average (RMA)',
    las = 2,
    col = "#4d97cd"
)

ref = read.table(
    "D:/MASH/PUBLIC_DATA/GPL1261-56135.txt",
    sep = '\t',
    quote = "",
    fill = TRUE,
    comment.char = "#",
    header = TRUE,
    stringsAsFactors = FALSE
)

annot <- ref[, c("ID", "Gene.Symbol")]
colnames(annot) <- c("ProbeID", "GeneSymbol")

annot$GeneSymbol[annot$GeneSymbol == "" | annot$GeneSymbol == "---"] <- NA
annot <- annot[!is.na(annot$GeneSymbol), ]

annot$GeneSymbol <- sapply(
    strsplit(annot$GeneSymbol, "///"),
    `[`,
    1
)
annot$GeneSymbol <- trimws(annot$GeneSymbol)


expr_df <- data.frame(
    ProbeID = rownames(exprSet),
    exprSet,
    stringsAsFactors = FALSE
)

merged <- merge(annot, expr_df, by = "ProbeID")


expr_mat <- as.matrix(merged[, -(1:2)])
rownames(expr_mat) <- merged$GeneSymbol

expr_mat_gene <- do.call(
    rbind,
    lapply(
        split(seq_len(nrow(expr_mat)), rownames(expr_mat)),
        function(idx) {
            apply(expr_mat[idx, , drop = FALSE], 2, median)
        }
    )
)

dim(expr_mat_gene)
expr_mat_gene[1:4, 1:4]
# group info
group_list <- c(
    rep("Control", 4),
    rep("NASH", 4),
    rep("Nash_metformin", 4)
)

names(group_list) <- colnames(expr_mat_gene)
group_list
alias_map <- ref[, c("ID", "Gene.Symbol")]
alias_map <- alias_map[
    alias_map$Gene.Symbol != "" & alias_map$Gene.Symbol != "---",
]

alias_df <- do.call(
    rbind,
    lapply(seq_len(nrow(alias_map)), function(i) {
        syms <- trimws(unlist(strsplit(alias_map$Gene.Symbol[i], "///")))
        data.frame(
            Alias = syms,
            MainSymbol = syms[1],
            stringsAsFactors = FALSE
        )
    })
)

alias_df <- unique(alias_df)
head(alias_df)

genes_to_plot <- c(
    "Lcn2","Acly","Tkt","Sod3","Elovl6","Fasn",
    "Cd5l","Mpeg1","Lrg1","Lgals3","Me1","Capg","Gcat"
)

genes_to_plot_fixed <- unique(
    ifelse(
        genes_to_plot %in% alias_df$Alias,
        alias_df$MainSymbol[match(genes_to_plot, alias_df$Alias)],
        genes_to_plot
    )
)

genes_to_plot_fixed <- genes_to_plot_fixed[
    genes_to_plot_fixed %in% rownames(expr_mat_gene)
]

genes_to_plot_fixed

plot_data <- t(expr_mat_gene[genes_to_plot_fixed, , drop = FALSE])
plot_data <- as.data.frame(plot_data)
plot_data$group <- group_list

plot_long <- melt(plot_data, id.vars = "group", 
                  variable.name = "Gene", 
                  value.name = "Expression")
plot_long$group <- factor(plot_long$group, 
                          levels = c("Control", "NASH", "Nash_metformin"))

expr_gene <- merged %>%
    group_by(GeneSymbol) %>%
    summarise(across(where(is.numeric), median))

expr_mat <- as.matrix(expr_gene[, -1])
rownames(expr_mat) <- expr_gene$GeneSymbol
plot_long <- plot_long %>%
    dplyr::filter(group != "Nash_metformin")

group_colors <- c(
    "Control" = "#2F4F6F",
    "NASH"   = "#C35A5A"
)
ggplot(plot_long, aes(x = Gene, y = Expression, color = group)) +
    geom_point(position = position_dodge(width = 0.6), size = 3,alpha = 0.5) +
    stat_compare_means(aes(group = group), method = "wilcox.test", label = "p.signif", show.legend = FALSE,label.y = max(plot_long$Expression) * 1.02) +
    scale_color_manual(values = c("Control" = "#2F4F6F", "NASH" = "#C35A5A")) +
    theme_bw(base_size = 16) +
    theme(
        axis.text.x = element_text(angle = 45, hjust = 1, size = 14),
        axis.text.y = element_text(size = 14),
        axis.title.x = element_text(size = 16, face = "bold"),
        axis.title.y = element_text(size = 16, face = "bold"),
        panel.grid = element_blank(),
        legend.title = element_blank(),
        legend.text = element_text(size = 14)
    ) +
    theme(plot.title = element_text(hjust = 0.5)) +
    guides(color = guide_legend(override.aes = list(shape = 16, size = 4))) +
    labs(x = "Gene", y = expression(Log[2]~normalized~expression),title = "GSE35961(M-W)")
output.dir ="D:/MASH/output_data/Public_data/GSE35961"
ggsave(filename = paste0(output.dir,"/GSE35961_genes_plot.png"),
       width = 8, height = 6)

######GSE33814######
rm(list = ls())

library(GEOquery)
library(dplyr)
library(tidyr)
library(ggplot2)
library(ggpubr)
gse <- getGEO("GSE33814", GSEMatrix = TRUE)
pheno <- pData(gse[[1]])
expr <- exprs(gse[[1]])
fdata <- fData(gse[[1]])

genes_to_plot <- c("LCN2","ACLY","TKT","SOD3","ELOVL6","FASN",
                   "CD5L","MPEG1","LRG1","LGALS3","ME1","CAPG","GCAT")

pheno_sub <- pheno %>%
    filter(`diagnosis:ch1` %in% c("normal", "steatohepatitis"))

table(pheno$`diagnosis:ch1`)
samples_keep <- pheno_sub$geo_accession
expr_sub <- expr[, samples_keep]

expr_df <- as.data.frame(expr_sub)
expr_df$ProbeID <- rownames(expr_df)

expr_anno <- fdata[, c("ID", "Symbol")]

expr_merge <- merge(
    expr_df,
    expr_anno,
    by.x = "ProbeID",
    by.y = "ID"
)

expr_merge <- expr_merge %>%
    filter(!is.na(Symbol) & Symbol != "")
expr_gene <- expr_merge %>%
    group_by(Symbol) %>%
    summarise(across(all_of(samples_keep), mean))

genes_to_plot <- c("LCN2","ACLY","TKT","SOD3","ELOVL6","FASN",
                   "CD5L","MPEG1","LRG1","LGALS3","ME1","CAPG","GCAT")
# genes_to_plot <-c("Lcn2","Acly","Tkt","Sod3","Elovl6","Fasn",
#                   "Cd5l","Mpeg1","Lrg1","Lgals3","Me1","Capg","Gcat")

expr_plot <- expr_gene %>%
    filter(Symbol %in% genes_to_plot)

expr_long <- expr_plot %>%
    pivot_longer(
        cols = -Symbol,
        names_to = "Sample",
        values_to = "Expression"
    ) %>%
    left_join(
        pheno_sub %>%
            dplyr::select(geo_accession, `diagnosis:ch1`),
        by = c("Sample" = "geo_accession")
    )

expr_long$Symbol <- factor(
    expr_long$Symbol,
    levels = genes_to_plot
)
ggplot(expr_long, aes(x = Symbol, y = Expression, color = `diagnosis:ch1`)) +
    geom_point(
        position = position_dodge(width = 0.6),
        size = 3,
        alpha = 0.5
    ) +
    stat_compare_means(
        aes(group = `diagnosis:ch1`),
        method = "wilcox.test",
        label = "p.signif",
        show.legend = FALSE,
        label.y = max(expr_long$Expression, na.rm = TRUE) * 1.02
    ) +
    scale_color_manual(
        values = c(
            "normal" = "#2F4F6F",
            "steatohepatitis" = "#C35A5A"
        )
    ) +
    theme_bw(base_size = 16) +
    theme(
        axis.text.x = element_text(angle = 45, hjust = 1, size = 14),
        axis.text.y = element_text(size = 14),
        axis.title.x = element_text(size = 16, face = "bold"),
        axis.title.y = element_text(size = 16, face = "bold"),
        panel.grid = element_blank(),
        legend.title = element_blank(),
        legend.text = element_text(size = 14)
    ) +
    theme(plot.title = element_text(hjust = 0.5)) +
    guides(
        color = guide_legend(
            override.aes = list(shape = 16, size = 4)
        )
    ) +
    labs(
        title = "GSE33814 (M-W)",
        x = "",
        y = expression(Log[2]~normalized~expression)
    )

output.dir ="D:/MASH/output_data/Public_data/GSE33814"
ggsave(
    filename = paste0(output.dir,"/GSE33814_genes_plot.png"),
    width = 8,
    height = 6
)

######
######GSE130970######
rm(list = ls())

expr <- read.csv("D:/MASH/PUBLIC_DATA/GSE130970_all_sample_salmon_tximport_TPM_entrez_gene_ID.csv.gz", header = TRUE, row.names = 1, check.names = FALSE)
library(GEOquery)
library(org.Hs.eg.db) 
library(dplyr)
library(tidyr)
library(ggplot2)
library(ggpubr)
library(tibble)  

gse <- getGEO("GSE130970", GSEMatrix = TRUE)
pheno <- pData(gse[[1]])
head(pheno)
expr_log <- log2(expr + 1)

genes_to_plot <- c("LCN2","ACLY","TKT","SOD3","ELOVL6","FASN",
                   "CD5L","MPEG1","LRG1","LGALS3","ME1","CAPG","GCAT")
pheno <- pheno %>%
    mutate(group = case_when(
        `MASH activity score:ch1` == 0 ~ "Normal",
        `MASH activity score:ch1` >= 1 & `MASH activity score:ch1` <= 3 ~ "MASH",
        `MASH activity score:ch1` >= 4 & `MASH activity score:ch1` <= 8 ~ "NASH"
    ))

pheno %>%
    group_by(group) %>%
    summarise(SampleCount = n())

gene_ids <- mapIds(org.Hs.eg.db,
                   keys = genes_to_plot,
                   column = "ENTREZID",
                   keytype = "SYMBOL",
                   multiVals = "first")

expr_sub <- expr_log[rownames(expr_log) %in% gene_ids, ]
output.dir <- "D:/MASH/output_data/Public_data/GSE130970"
if(!dir.exists(output.dir)) dir.create(output.dir, recursive = TRUE)

selected_samples <- pheno %>% filter(group %in% c("Normal", "NASH")) %>% pull(title)
expr_filtered <- expr_sub[, selected_samples]

plot_long <- expr_filtered %>%
    as.data.frame() %>%
    mutate(EntrezID = rownames(.)) %>%
    pivot_longer(cols = -EntrezID, names_to = "Sample", values_to = "Expression") %>%
    left_join(pheno %>% dplyr::select(title, group), by = c("Sample" = "title")) %>%
    mutate(Gene = mapIds(org.Hs.eg.db,
                         keys = EntrezID,
                         column = "SYMBOL",
                         keytype = "ENTREZID",
                         multiVals = "first"),

           Gene = factor(Gene, levels = genes_to_plot),
           group = factor(group, levels = c("Normal", "NASH")))

ggplot(plot_long, aes(x = Gene, y = Expression, color = group)) +
    geom_point(position = position_dodge(width = 0.6), size = 3, alpha = 0.5) +
    stat_compare_means(
        aes(group = group),
        method = "wilcox.test",
        label = "p.signif",
        show.legend = FALSE,
        label.y = max(plot_long$Expression, na.rm = TRUE) * 1.02
    ) +
    scale_color_manual(values = c("Normal" = "#2F4F6F", "NASH" = "#C35A5A")) +
    theme_bw(base_size = 16) +
    theme(
        axis.text.x = element_text(angle = 45, hjust = 1, size = 14),
        axis.text.y = element_text(size = 14),
        axis.title.x = element_text(size = 16, face = "bold"),
        axis.title.y = element_text(size = 16, face = "bold"),
        panel.grid = element_blank(),
        legend.title = element_blank(),
        legend.text = element_text(size = 14)
    ) +
    theme(plot.title = element_text(hjust = 0.5)) +
    guides(color = guide_legend(override.aes = list(shape = 16, size = 4))) +
    labs(x = "Gene", y = expression(Log[2]~TPM + 1), title = "GSE130970(M-W)")

output.dir ="D:/MASH/output_data/Public_data/GSE130970"
ggsave(filename = paste0(output.dir,"/GSE130970_genes_plot.png"),
       width = 8, height = 6)
