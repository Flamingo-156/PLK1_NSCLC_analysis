# 加载必要的包
library(tidyverse)
setwd("G:/免疫分型2/pregsea")     

# 读取基因表达量文件（merge.txt）
# 假设第一列是基因名，后续列是样本的表达量
expr_data <- read.table("merge.txt", header = TRUE, row.names = 1, sep = "\t")

# 读取样本分组文件
# 假设样本分组文件是两列，第一列是样本名，第二列是分组信息
sample_groups <- read.table("ICIscore.group.txt", header = FALSE, sep = "\t", 
                            col.names = c("Sample", "Group"))

colnames(expr_data)=gsub("(.*?)\\_(.*?)", "\\2", colnames(expr_data))

sameSample=intersect(colnames(expr_data), sample_groups$Sample)
expr_data=expr_data[,sameSample]
# 确保表达矩阵中的样本顺序与样本分组文件一致
expr_data <- expr_data[, sample_groups$Sample]

# 1. 生成 .cls 文件
# 获取样本数量和分组数量
n_samples <- ncol(expr_data)
group_levels <- unique(sample_groups$Group)
n_groups <- length(group_levels)

# 定义新的分组标签映射
group_mapping <- c("High" = "H", "Low" = "L")
# 对分组水平进行映射
new_group_levels <- group_mapping[group_levels]

# 第一行：样本数、分组数、固定值 1
cls_line1 <- paste(n_samples, n_groups, 1)

# 第二行：分组名称（使用新的标签）
cls_line2 <- paste(new_group_levels, collapse = " ")

# 第三行：每个样本对应的分组标签（用 0 开始的整数表示）
group_labels <- as.numeric(factor(sample_groups$Group, levels = group_levels)) - 1
# 将整数标签转换为新的字符标签
new_group_labels <- new_group_levels[group_labels + 1]
cls_line3 <- paste(new_group_labels, collapse = " ")

# 组合三行并保存为 .cls 文件
cls_content <- c(cls_line1, cls_line2, cls_line3)
writeLines(cls_content, "samples.cls")

# 2. 生成 .gct 文件
# 第一行：文件版本
gct_line1 <- "#1.2"

# 第二行：基因数量和样本数量
n_genes <- nrow(expr_data)
gct_line2 <- paste(n_genes, n_samples)

# 第三行：列名，包括 Name、Description 和样本名
gct_line3 <- paste("Name", "Description", colnames(expr_data), collapse = "\t")

# 后续行：基因名、描述（这里用 - 填充）和表达量
gene_expr <- expr_data %>% 
  rownames_to_column(var = "Name") %>% 
  mutate(Description = "-") %>% 
  select(Name, Description, everything())

gct_lines <- apply(gene_expr, 1, function(x) paste(x, collapse = "\t"))
gct_content <- c(gct_line1, gct_line2, gct_line3, gct_lines)

# 保存为 .gct 文件
writeLines(gct_content, "expression.gct")
