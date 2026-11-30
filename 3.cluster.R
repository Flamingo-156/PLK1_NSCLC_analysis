#引用包
library(limma)
library(ConsensusClusterPlus)
expFile="merge.txt"              #表达输入文件
diffFile="allDiffGenes.txt"      #差异基因文件
workDir="D:\\biowolf\\ICI\\geneCluster"     #工作目录
setwd(workDir)       #设置工作目录

#读取输入文件，并对输入文件整理
rt=read.table(expFile, header=T, sep="\t", check.names=F)
rt=as.matrix(rt)
rownames(rt)=rt[,1]
exp=rt[,2:ncol(rt)]
dimnames=list(rownames(exp),colnames(exp))
data=matrix(as.numeric(as.matrix(exp)),nrow=nrow(exp),dimnames=dimnames)
data=avereps(data)
data=data[rowMeans(data)>0,]

#获取差异基因列表
diffRT=read.table(diffFile, header=F, sep="\t", check.names=F)
diffGenes=as.vector(diffRT[,1])

#聚类
sameGene=intersect(diffGenes, row.names(data))
data=data[sameGene,]
#group=gsub("(.*?)\\_.*", "\\1", colnames(data))
#data=data[,group=="TCGA"]
maxK=9
results=ConsensusClusterPlus(data,
                             maxK=maxK,
                             reps=50,
                             pItem=0.8,
                             pFeature=1,
                             title=workDir,
                             clusterAlg="km",
                             distance="euclidean",
                             seed=123456,
                             plot="png")


#输出结果
clusterNum=2        #分几类，根据判断标准判断
cluster=results[[clusterNum]][["consensusClass"]]
write.table(cluster,file="geneCluster.txt",sep="\t",quote=F,col.names=F)

#输出聚类基因表达文件
geneA=c()
geneB=c()
x=as.numeric(cluster)
for(i in row.names(data)){
  y=as.numeric(data[i,])
  cor=cor.test(x, y)
  if(cor$estimate>0){
    geneA=c(geneA, i)
  }else{
    geneB=c(geneB, i)
  }
}
dataA=data[geneA,]
dataB=data[geneB,]
row.names(dataA)=paste0(row.names(dataA),"|A")
row.names(dataB)=paste0(row.names(dataB),"|B")
outTab=rbind(dataA, dataB)
outTab=rbind(gene=colnames(outTab), outTab)
write.table(outTab, file="geneCluster.exp.txt", sep="\t", quote=F, col.names=F)

