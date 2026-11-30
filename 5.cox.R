library(survival)
library(caret)
library(glmnet)
library(survminer)
library(survivalROC)
library(tidyverse)
library(tidyr)

#生存分析过滤p值
pFilter=0.05
library(httr)
library(rjson)
library(dplyr)
library(stringr)
library(XML)
library(tidyr)
library(rtracklayer)

options(stringsAsFactors = FALSE)

setwd("K:/免疫分型/cox")      #设置工作目录
express=read.table("merge.txt", header=T, sep="\t", check.names=F)
diffgenes=read.table("allDiffGenes.txt", header=F, sep="\t", check.names=F)

names(diffgenes)[1] <- "geneNames"
merged<- merge( diffgenes,express,by = "geneNames")
cli=read.table("time.txt", header=T, sep="\t", check.names=F, row.names=1)
colnames(cli)=c("futime", "fustat")
cli$futime=cli$futime/365

merge<-t(merged)
new_colnames <- merge[1, ]
merge <- merge[-1, ]
colnames(merge) <- new_colnames
merge <- as.data.frame(merge)

rownames(merge)=gsub("(.*?)\\_(.*?)", "\\2", rownames(merge))
sameSample=intersect(row.names(merge), row.names(cli))
rt=cbind(cli[sameSample,], merge[sameSample,])

rm(cli)

rm(merge)

rm(diffgenes)
rm(merged)
rm(express)
write.table(rt, file="rt.txt", sep="\t", quote=F, col.names=T)

