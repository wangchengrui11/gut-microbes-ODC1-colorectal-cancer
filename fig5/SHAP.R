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


#???ð?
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

bestMethod="Stepglm[backward]+RF"     #????ѧϰ????
shapMethod="rf"                           #SHAP????????
inputFile="merge.normalize.txt"        #?????????ļ?
geneFile="model.genes.txt"              #ģ?ͻ??????ļ?
setwd("C:\\Users\\Administrator\\Desktop\\toxicityML\\23.SHAP")      #???ù???Ŀ¼

#??ȡ?????????ļ?
data=read.table(inputFile, header=T, sep="\t", check.names=F, row.names=1)

#??ȡ?????б??ļ?,??ȡģ?ͻ????ı???��
geneRT=read.table(geneFile, header=T, sep="\t", check.names=F)
geneRT=geneRT[geneRT$algorithm==bestMethod,]
data=data[as.vector(geneRT[,1]),]
row.names(data)=gsub("-", "_", row.names(data))

#??ȡ??Ʒ??????Ϣ(????????ʵ????)
data=t(data)
group=gsub("(.*)\\_(.*)\\_(.*)", "\\3", row.names(data))
data=as.data.frame(data)
data$Type=group

#????ѧϰ??ģ??
control=trainControl(method="repeatedcv", number=5, savePredictions=TRUE)
data$Type=ifelse(data$Type=="Control", 0, 1)
model=train(Type ~., data = data, method = shapMethod, trControl=control)

#????SHAPֵ
fit=permshap(model, data[,-ncol(data)])          #?????Ƚ??ٵ?ʱ????????????
#fit=kernelshap(model, data[,-ncol(data)])     #?????Ƚ϶???ʱ????????????
shp <- shapviz(fit, X_pred = data[,-ncol(data)], X=data[,-ncol(data)], interactions=T)
#???ݹ??׳̶ȶԻ???????????
important=sort(colMeans(abs(shp$S)), decreasing=T)
showVars=names(important)
write.table(important[1:5], file="important.genes.txt", sep="\t", quote=F, col.names=F)

#??????״ͼ
pdf(file="barplot.pdf", width=6, height=6)
sv_importance(shp, kind="bar", show_numbers=TRUE)+theme_bw()
dev.off()

#???Ʒ?Ⱥͼ
pdf(file="bee.pdf", width=7, height=6)
sv_importance(shp, kind = "bee", show_numbers=TRUE)+theme_bw()
dev.off()

#ɢ??ͼ(??��ͼ)
pdf(file="dependence.pdf", width=9, height=6)
sv_dependence(shp, v = showVars)+theme_bw()
dev.off()

#?ٲ?ͼ
pdf(file="waterfall.pdf", width=7, height=5)
sv_waterfall(shp, row_id = 10)
dev.off()

#????Ʒ��ͼ
pdf(file="force.pdf", width=9, height=5)
sv_force(shp, row_id = 10)
dev.off()
