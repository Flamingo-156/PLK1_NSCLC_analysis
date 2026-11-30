#引用包
library(reshape2)
library(ggpubr)
cellFile="CIBERSORT-Results.txt"     #免疫细胞输入文件
scoreFile="scores.txt"               #肿瘤微环境
clusterFile="ICIcluster.txt"         #聚类结果文件
setwd("G:/免疫分型/ICIimmDiff")     #设置工作目录

#读取输入文件
cell=read.table(cellFile, header=T, sep="\t", check.names=F, row.names=1)
score=read.table(scoreFile, header=T, sep="\t", check.names=F, row.names=1)
cluster=read.table(clusterFile, header=F, sep="\t", check.names=F, row.names=1)

#合并免疫相关的文件
sameSample=intersect(row.names(cell), row.names(score))
cell=cell[sameSample,]
score=score[sameSample,]
immData=cbind(cell, score[,1:2], ICIcluster=cluster[sameSample,])
letter=c("A","B","C","D","E","F","G")
uniqClu=levels(factor(immData$ICIcluster))
immData$ICIcluster=letter[match(immData$ICIcluster, uniqClu)]
immData[,-ncol(immData)]=scale(immData[,-ncol(immData)])

#把数据转换成ggplot2输入文件
data=melt(immData, id.vars=c("ICIcluster"))
colnames(data)=c("ICIcluster", "Immune", "Fraction")
data$Fraction[data$Fraction>12]=12

#绘制箱线图
bioCol=c("#0066FF","#FF9900","#FF0000","#6E568C","#7CC767","#223D6C","#D20A13","#FFD121","#088247","#11AA4D")
bioCol=bioCol[1:length(levels(factor(immData[,"ICIcluster"])))]
p=ggboxplot(data, x="Immune", y="Fraction", color="ICIcluster", 
            ylab="Scale of fraction",
            xlab="",
            legend.title="ICI cluster",
            palette=bioCol)
p=p+rotate_x_text(50)
pdf(file="boxplot.pdf", width=8, height=6.5)                          #输出图片文件
p+stat_compare_means(aes(group=ICIcluster),symnum.args=list(cutpoints = c(0, 0.001, 0.01, 0.05, 1), symbols = c("***", "**", "*", "ns")),label = "p.signif")
dev.off()
