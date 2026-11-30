
library(estimate)         #引用包
inputFile="merge.txt"     #输入文件名称
setwd("G:/immun/estimate")     #设置工作目录

#获取交集基因
filterCommonGenes(input.f=inputFile, 
                  output.f="commonGenes.gct", 
                  id="GeneSymbol")

#计算免疫得分
estimateScore(input.ds = "commonGenes.gct",
              output.ds="estimateScore.gct")

#输出每个样品的打分
scores=read.table("estimateScore.gct", skip=2, header=T, check.names=F)
rownames(scores)=scores[,1]
scores=t(scores[,3:ncol(scores)])
rownames(scores)=gsub("\\.","\\-",rownames(scores))
scores=scores[,1:3]
out=rbind(ID=colnames(scores), scores)
write.table(out, file="scores.txt", sep="\t", quote=F, col.names=F)
#将行名中的-变为.以便之后取交集
scoreFile="scores.txt"               #肿瘤微环境
score=read.table(scoreFile, header=T, sep="\t", check.names=F, row.names=1)

rownames(score) <- gsub( "-",".", rownames(score))

write.table(score, file="scores.txt", sep="\t", quote=F)
