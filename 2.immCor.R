library(corrplot)        #引用包
cellFile="CIBERSORT-Results.txt"     #免疫细胞输入文件
scoreFile="scores.txt"               #肿瘤微环境
setwd("G:/immun/immCor")     #设置工作目录

#读取输入文件
cell=read.table(cellFile, header=T, sep="\t", check.names=F, row.names=1)
score=read.table(scoreFile, header=T, sep="\t", check.names=F, row.names=1)
#交集样品
sameSample=intersect(row.names(cell), row.names(score))
cell=cell[sameSample,]
score=score[sameSample,]
data=t(cbind(cell, score[,1:2]))

data=t(data)     #数据转置
M=cor(data)      #相关性矩阵
res1=cor.mtest(data, conf.level = 0.95)

#绘制相关性图形
pdf(file="immCor.pdf", width=8, height=8)
corrplot(M,
         order="original",
         method = "pie",
         type = "upper",
         tl.cex=0.8, pch=T,
         p.mat = res1$p,
         insig = "blank",
         sig.level=0.05,
         col=colorRampPalette(c("blue", "white", "red"))(50),
         tl.col="black")
dev.off()

