#install.packages("dplyr")
#install.packages("ggplot2")
#install.packages("ggsci")
#install.packages('devtools')
#devtools::install_github("sajuukLyu/ggunchull", type = "source")
#devtools::install_github('junjunlab/scRNAtoolVis')


#引用包
library(dplyr)
library(ggplot2)
library(Seurat)
library(ggunchull)
library(scRNAtoolVis)

logFCfilter=1           #logFC的过滤条件
adjPvalFilter=0.05     #矫正后的pvalue的过滤条件

#设置工作目录
workDir="C:\\Users\\Administrator\\Desktop\\Paraptosis\\14.scRNAtoolVis"
setwd(workDir)

#导入单细胞的数据
load("Seurat.Rdata")

#绘制细胞注释的图形
pdf(file="01.cellType.pdf", width=8, height=6)
clusterCornerAxes(object = pbmc,
                  reduction = 'tsne',      #降维的方法
                  clusterCol = "cellType",      #根据细胞类型定义细胞的颜色
                  noSplit = T, cellLabel = T,    #是否展示细胞的标签
			    addCircle = T, cicDelta = 0.2, cicAlpha=0.2, cicLineSize=1.5,cicLineColor="grey50",
				themebg = 'bwCorner',nbin=200,
                  cellLabelSize = 5,
                  show.legend = F)
dev.off()

#绘制细胞比例的柱状图
pdf(file="02.barplot.pdf", width=6, height=6)
cellRatioPlot(
  object = pbmc,
  sample.name = "Sample",
  celltype.name = "cellType",
  col.width = 0.7
)
dev.off()

#绘制marker基因的火山图
pdf(file="03.markerVolcano.pdf", width=10, height=6)
markerVolcano(markers = allGroupMarkers, topn = 5, labelCol = ggsci::pal_npg()(9), log2FC=logFCfilter)
dev.off()

#绘制火山图1
pdf(file="04.jjVolcano1.pdf", width=12, height=6)
jjVolcano(diffData = allGroupMarkers, legend.position=c(0.08,0.95), log2FC.cutoff=logFCfilter)+labs(x = "Cell type")
dev.off()

#绘制转置的火山图2
pdf(file="04.jjVolcano2.pdf", width=9, height=7)
jjVolcano(diffData = allGroupMarkers, legend.position=c(0.05,0.95), flip = T, log2FC.cutoff=logFCfilter)+labs(x = "Cell type")
dev.off()

#绘制环形的火山图3
pdf(file="04.jjVolcano3.pdf", width=8, height=7)
jjVolcano(diffData = allGroupMarkers, legend.position=c(0.1,0.85), polar = T, size=3,fontface='italic', log2FC.cutoff=logFCfilter)+labs(x = "Cell type")
dev.off()