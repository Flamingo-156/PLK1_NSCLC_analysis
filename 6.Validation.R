# 加载必要的包
library(survival)
library(survminer)
library(pROC)

# 读入数据
risk <- read.table("riskAll.txt", header = TRUE, sep = "\t",
                   stringsAsFactors = FALSE, check.names = FALSE)

# ===================================================================
# 7:3 随机拆分生成训练集与验证集
# ===================================================================
set.seed(3067) # 固定随机种子
n <- nrow(risk)
train_idx <- sample(1:n, size = round(0.7 * n), replace = FALSE)

train_data <- risk[train_idx, ]   # 70% 训练集
test_data  <- risk[-train_idx, ]  # 30% 验证集

cat(sprintf("总样本数: %d, 训练集: %d, 验证集: %d\n", n, nrow(train_data), nrow(test_data)))

# ===================================================================
# 1. 验证集常规 ROC 曲线
# ===================================================================
roc_test <- roc(response = test_data$fustat, predictor = test_data$riskScore, quiet = TRUE)

pdf("Validation_ROC.pdf", width = 6, height = 6)
plot(roc_test, 
     col = "red", 
     legacy.axes = TRUE, 
     xlab = "False positive rate", 
     ylab = "True positive rate", 
     main = sprintf("ROC curve ( AUC = %.3f )", auc(roc_test)), 
     lwd = 2, 
     print.auc = FALSE)
dev.off()
cat(sprintf("-> 验证集 ROC 已保存为 Validation_ROC.pdf (AUC = %.3f)\n", auc(roc_test)))


# ===================================================================

# ===================================================================
# 用训练集的中位数作为切点，划分验证集的高/低风险
train_median <- median(train_data$riskScore)
test_data$risk <- ifelse(test_data$riskScore > train_median, "high", "low")
test_data$risk <- factor(test_data$risk, levels = c("low", "high"))

# 拟合验证集生存曲线
fit_test <- survfit(Surv(futime, fustat) ~ risk, data = test_data)

# 计算 P 值
pval <- surv_pvalue(fit_test)$pval
pval_text <- ifelse(pval < 0.001, "P < 0.001", sprintf("P = %.3f", pval))

# 提取中位生存时间
median_surv <- summary(fit_test)$table[, "median"]
low_med <- median_surv["risk=low"]
high_med <- median_surv["risk=high"]

low_text <- ifelse(is.na(low_med), "Not reached", paste(round(low_med, 1), "years"))
high_text <- ifelse(is.na(high_med), "Not reached", paste(round(high_med, 1), "years"))

# 开始画图
pdf("Validation_KM_Fixed.pdf", width = 6, height = 6)
par(mar = c(5, 5, 7, 2) + 0.1) 

plot(fit_test, 
     col = c("#4DBBD5", "#E64B35"), 
     lty = c(2, 1), 
     lwd = 2, 
     mark.time = TRUE, 
     xlab = "Time (years)", 
     ylab = "Survival probability",
     xlim = c(0, 20), 
     ylim = c(0, 1),
     xaxt = "n", yaxt = "n", 
     bty = "l")

axis(1, at = seq(0, 20, by = 5), cex.axis = 1.1)
axis(2, at = seq(0, 1, by = 0.2), las = 1, cex.axis = 1.1)

mtext("Validation Set Survival Curves", side = 3, line = 3.5, cex = 1.2, font = 2)
mtext(pval_text, side = 3, line = 1.5, cex = 1.1, font = 2)


legend(x = 8, y = 0.95, 
       title = "Median Survival:",
       legend = c(paste0("Low Risk = ", low_text), 
                  paste0("High Risk = ", high_text)), 
       col = c("#4DBBD5", "#E64B35"), 
       lty = c(2, 1), 
       lwd = 2, 
       bty = "n", 
       cex = 0.9, 
       y.intersp = 1.4,  
       seg.len = 2.5)    

dev.off()
cat("-> 验证集 KM 曲线已保存为 Validation_KM_Fixed.pdf\n")