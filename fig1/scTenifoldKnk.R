# install.packages("remotes")
# remotes::install_github('cailab-tamu/scTenifoldKnk')
# install.packages("Seurat")
# install.packages("ggplot2")
# install.packages("dplyr")
# install.packages("ggrepel")
# 引用包
library(scTenifoldKnk)
library(Seurat)
library(ggplot2)
library(dplyr)
library(igraph)
library(ggrepel)
#set.seed(123)


# 2026-12-01: parameters and simultaneous triple KO confirmed by the author.
# Adapted from scTenifoldKnk(1).R; not rerun or matched against published results.
# Run from the fig7 directory; point input_file to your existing Seurat object.
input_file <- file.path("input_data", "seurat.Rdata")
output_root <- "results_confirmed"
target_sets <- list(MMP7 = "MMP7", ODC1 = "ODC1", SAE1 = "SAE1",
                    combined = c("MMP7", "ODC1", "SAE1"))

# Keep the original legacy interface; do not silently upgrade the method.
knk_run <- scTenifoldKnk::scTenifoldKnk
if (as.character(packageVersion("scTenifoldKnk")) != "1.0.2" ||
    !all(c("qc_mtThreshold", "qc_minLSize") %in% names(formals(knk_run)))) {
  stop("This script targets the manuscript's scTenifoldKnk 1.0.2 legacy interface.")
}
# Legacy scalar membership checks reject vector gKO. Adapt ONLY these checks
# in a local function copy; retain KO[gKO, ] <- 0 and package statistics.
# All three rows are zeroed in ONE KO network, not merged from single KO results.
fn_text <- paste(deparse(body(knk_run)), collapse = "\n")
old_check <- "if (!gKO %in% rownames(countMatrix))"
if (!grepl(old_check, fn_text, fixed = TRUE)) {
  stop("Legacy membership check differs; inspect the installed function before running.")
}
fn_text <- gsub(old_check, "if (!all(gKO %in% rownames(countMatrix)))",
                fn_text, fixed = TRUE)
body(knk_run) <- parse(text = fn_text)[[1]]
if (!file.exists(input_file)) stop("Set input_file to the existing seurat.Rdata.")
if (dir.exists(output_root)) stop("Output folder exists; choose a new output_root.")
dir.create(output_root, recursive = TRUE)
writeLines(capture.output(sessionInfo()), file.path(output_root, "sessionInfo.txt"))
writeLines(deparse(knk_run), file.path(output_root, "knk_function_used.R"))


# 加载Seurat的对象
load(input_file)
# 去除对照组的样品,只保留疾病组的样品
pbmc <- subset(pbmc, subset = Type == "Disease")

#提取表达矩阵
countMat = GetAssayData(pbmc, layer = "counts")
#提取高可变基因
pbmc <- FindVariableFeatures(object=pbmc, selection.method="vst", nfeatures=5000)
hvgs <- VariableFeatures(pbmc)
# Keep per-task target + the original 5000 HVGs.
for (task in names(target_sets)) {
target_gene <- target_sets[[task]]
if (!all(target_gene %in% rownames(countMat))) {
  stop("Target gene missing from count matrix: ", paste(target_gene, collapse = ", "))
}
data=as.matrix(countMat[unique(c(target_gene,hvgs)), , drop=FALSE])
run_dir <- file.path(output_root, task)
dir.create(run_dir)
writeLines(c(paste("gKO:", paste(target_gene, collapse = ", ")),
             "qc_mtThreshold: 0.1", "qc_minLSize: 100000",
             "nc_nNet: 1000", "nc_nCells: 50000",
             "Random seed: no new seed introduced; original set.seed remains commented."),
           file.path(run_dir, "parameters.txt"))

#执行虚拟敲除
result <- knk_run(countMatrix = data, 
                        gKO = target_gene,          #需要敲除的基因
                        qc_mtThreshold = 0.1,       #线粒体含量的阈值
                        qc_minLSize = 100000,         #最小文库大小阈值（保留确认值）
                        nc_nNet = 1000,                #子网络数量
                        nc_nCells = 50000             #每个网络中随机抽取的细胞数
                        )

#输出差异分析的结果
df=result$diffRegulation
df <- df[!df$gene %in% target_gene, ]
write.table(df, file=file.path(run_dir, "allDiff.txt"), sep="\t", quote=F, row.names=F)
outTab=df[df$p.adj<0.05,]
write.table(outTab, file=file.path(run_dir, "sigDiff.txt"), sep="\t", quote=F, row.names=F)


###########################柱状图###########################
#绘制柱状图
top_genes <- head(df[order(-df$FC), ], 20)
p1=ggplot(top_genes, aes(x=reorder(gene, FC), y=FC)) +
  geom_bar(stat='identity', fill='#5A9BD4') +
  coord_flip() + 
  labs(title="Top 20 Differentially Regulated Genes", x="Gene", y="FC") +
  theme_minimal() + theme(plot.title = element_text(hjust = 0.5))
#输出图形
pdf(file=file.path(run_dir, "barplot.pdf"), width=6, height=5)
print(p1)
dev.off()


###########################火山图###########################
#准备火山图的数据
df$log_p.adj <- -log10(df$p.adj)
df$significant <- ifelse(df$p.adj < 0.05, "Significant", "Not significant")
label_genes <- subset(df, p.adj < 0.05)

# 绘制火山图
y_upper <- quantile(df$log_p.adj, 0.999, na.rm = TRUE)
p2=ggplot(df, aes(x=Z, y=log_p.adj, color=significant)) +
  geom_point(alpha=0.7, size=1) +  # 设置点的透明度和大小
  # 定义图形的颜色
  scale_color_manual(values = c("Significant" = "red", "Not significant" = "gray50")) +
  geom_hline(yintercept=-log10(0.05), linetype="dashed", color="red") +
  #在图形中标注显著差异基因的名称
  geom_text_repel(data=label_genes, aes(label=gene), size=3, max.overlaps=50) +
  labs(title="", x="Z-score", y="-log10(p.adj)") +
  theme_classic() + 
  # 设置纵坐标范围
  coord_cartesian(ylim = c(0, y_upper)) + theme(legend.position = "none")
#输出图形
pdf(file=file.path(run_dir, "vol.pdf"), width=6, height=5)
print(p2)
dev.off()


###########################饼图###########################
#准备饼图数据
sig_count <- table(df$significant)
sig_df <- as.data.frame(sig_count)
colnames(sig_df) <- c("category", "count")
sig_df$percentage <- paste0(round(sig_df$count / sum(sig_df$count) * 100, 1), "%")
# 绘制饼图
p3 <- ggplot(sig_df, aes(x="", y=count, fill=category)) +
  geom_bar(stat="identity", width=1) +
  geom_text(aes(label=percentage), position=position_stack(vjust=0.5), size=4) + 
  coord_polar("y", start=0) + 
  scale_fill_manual(values=c("Significant"="red", "Not significant"="lightgray")) + 
  labs(title="Proportion of Significant Genes", fill="") +
  theme_minimal() + 
  theme(axis.title.x = element_blank(), axis.title.y = element_blank(), axis.text = element_blank(),
    panel.grid = element_blank(), legend.position = "right", plot.title = element_text(hjust = 0.5))
# 输出饼图
pdf(file=file.path(run_dir, "pie.pdf"), width=6, height=5)
print(p3)
dev.off()
rm(data, result); gc()
} # end task loop
