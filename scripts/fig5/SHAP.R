#install.packages("caret")
#install.packages("DALEX")
#install.packages("ggplot2")
#install.packages("randomForest")
#install.packages("kernlab")
#install.packages("kernelshap")
#install.packages("pROC")
#install.packages("shapviz")
#install.packages("xgboost")
#install.packages("klaR")


#???冒?
library(caret)
library(DALEX)
library(ggplot2)
library(randomForest)
library(kernlab)
library(kernelshap)
library(pROC)
library(shapviz)
library(xgboost)
library(klaR)
#names(getModelInfo())

#set.seed(12345)      #????????

bestMethod="Stepglm[backward]+RF"     #????学习????
shapMethod="rf"                           #SHAP????????
inputFile="merge.normalize.txt"        #?????????募?
geneFile="model.genes.txt"              #模?突??????募?
# Run from the working directory containing the input files below.

#??取?????????募?
data=read.table(inputFile, header=T, sep="\t", check.names=F, row.names=1)

#??取?????斜??募?,??取模?突????谋???量
geneRT=read.table(geneFile, header=T, sep="\t", check.names=F)
geneRT=geneRT[geneRT$algorithm==bestMethod,]
data=data[as.vector(geneRT[,1]),]
row.names(data)=gsub("-", "_", row.names(data))

#??取??品??????息(????????实????)
data=t(data)
group=gsub("(.*)\\_(.*)\\_(.*)", "\\3", row.names(data))
data=as.data.frame(data)
data$Type=group

#????学习??模??
control=trainControl(method="repeatedcv", number=5, savePredictions=TRUE)
data$Type=ifelse(data$Type=="Control", 0, 1)
model=train(Type ~., data = data, method = shapMethod, trControl=control)

#????SHAP值
fit=permshap(model, data[,-ncol(data)])          #?????冉??俚?时????????????
#fit=kernelshap(model, data[,-ncol(data)])     #?????冉隙???时????????????
shp <- shapviz(fit, X_pred = data[,-ncol(data)], X=data[,-ncol(data)], interactions=T)
#???莨??壮潭榷曰???????????
important=sort(colMeans(abs(shp$S)), decreasing=T)
showVars=names(important)
write.table(important[1:5], file="important.genes.txt", sep="\t", quote=F, col.names=F)

#??????状图
pdf(file="barplot.pdf", width=6, height=6)
sv_importance(shp, kind="bar", show_numbers=TRUE)+theme_bw()
dev.off()

#???品?群图
pdf(file="bee.pdf", width=7, height=6)
sv_importance(shp, kind = "bee", show_numbers=TRUE)+theme_bw()
dev.off()

#散??图(??赖图)
pdf(file="dependence.pdf", width=9, height=6)
sv_dependence(shp, v = showVars)+theme_bw()
dev.off()

#?俨?图
pdf(file="waterfall.pdf", width=7, height=5)
sv_waterfall(shp, row_id = 10)
dev.off()

#????品力图
pdf(file="force.pdf", width=9, height=5)
sv_force(shp, row_id = 10)
dev.off()
