rm(list = ls())
setwd("/data2//project/18.KXF2025021402/")
if (!dir.exists("04_SMR")) {dir.create("04_SMR")}
setwd("04_SMR")

# if (!dir.exists("besd_eqtl")) {dir.create("besd_eqtl")}
# if (!dir.exists("besd_mqtl")) {dir.create("besd_mqtl")}
# if (!dir.exists("results_eqtl")) {dir.create("results_eqtl")}
# if (!dir.exists("results_mqtl")) {dir.create("results_mqtl")}
# if (!dir.exists("plot")) {dir.create("plot")}

#eqtl结果处理----------
smr <- read.table("../04_SMR/results_eqtl/multiple.smr",header = T,sep = "\t")
gene_transform <- bitr(smr$probeID,
                       fromType = "ENSEMBL",
                       toType = c('SYMBOL'),
                       OrgDb = "org.Hs.eg.db")
colnames(gene_transform)
results <- merge(gene_transform,smr,by.x = 'ENSEMBL',by.y = 'probeID')
colnames(results)[1] <- 'probeID'

results$or_SMR <- exp(results$b_SMR)
results$lci_SMR <- exp(results$b_SMR - 1.96*results$se_SMR)
results$uci_SMR <- exp(results$b_SMR + 1.96*results$se_SMR)

# pvalue <- results[,"p_SMR"]
# fdr=p.adjust(pvalue, method="fdr")
# results <- cbind(results, fdr)
write.csv(results,'../04_SMR/results_eqtl/results_eqtl.csv',row.names = F)


#eqtl显著结果-------------
outTab <- results[((results$p_SMR<0.05)  & (results$p_HEIDI>0.05) ),]#& (results$fdr < 0.05) 
outTab <- outTab[order(outTab$p_SMR),]
outTab<- rstatix::filter(outTab,!duplicated(outTab$probeID))
write.csv(outTab, file="../04_SMR/results_eqtl/SMR_eqtl.csv", row.names=F)

#森林图绘制
outTab <- read.csv('../04_SMR/results_eqtl/SMR_eqtl.csv')

out_multi <- outTab[c(1:20),]
out_multi <- out_multi[order(out_multi$or_SMR,decreasing = F),]
write.csv(out_multi,'../04_SMR/results_eqtl/out_multi_plot.csv')

#group <- group[order(group$group),]
# out_multi[,2:ncol(out_multi)] <- as.numeric(unlist(out_multi[,2:ncol(out_multi)]))
hz <- paste(round(out_multi$or_SMR,5),
            "(",round(out_multi$lci_SMR,5),
            "-",round(out_multi$uci_SMR,5),")",sep = "")


tabletext <- cbind(c(NA,"eQTL",out_multi$SYMBOL),
                   #c(NA,"P value",round(out_multi$pval,5)),
                   c(NA,"P value",ifelse(out_multi$p_SMR<0.001,
                                         "< 0.001",
                                         round(out_multi$p_SMR,5))),
                   c(NA,"Odd Ratio(95% CI)",hz))
tabletext2 <- data.frame(tabletext)
write.csv(tabletext2,'../04_SMR/results_eqtl/tabletext.csv')

library(forestplot)

pdf(file = "../04_SMR/results_eqtl/01.forest.pdf", height = 10, width =10, onefile = F,family='Times')
forestplot(labeltext=tabletext,
           graph.pos=4,  #为Pvalue箱线图所在的位置
           is.summary = c(TRUE, TRUE,rep(FALSE, 57)),
           col=fpColors(box="darkred", lines="darkblue", zero = "gray50"),
           mean=c(NA,NA,out_multi$or_SMR),
           lower=c(NA,NA,out_multi$lci_SMR), #95%置信区间下限
           upper=c(NA,NA,out_multi$uci_SMR), #95%置信区间上限
           boxsize=0.2,lwd.ci=3,   #箱子大小，线的宽度
           ci.vertices.height = 0.08,ci.vertices=TRUE, #置信区间用线宽、高、型
           zero=1,lwd.zero=0.5,    #zero线宽 基准线的位置
           colgap=unit(5,"mm"),    #列间隙
           xticks = c(0.94,0.96,0.98,1,1.02,1.04,1.06,1.08), #横坐标刻度
           lwd.xaxis=2,            #X轴线宽
           lineheight = unit(0.7,"cm"), #固定行高
           graphwidth = unit(.5,"npc"), #图在表中的宽度比例
           cex=0.9, fn.ci_norm = fpDrawCircleCI, #误差条显示方式
           hrzl_lines = list("3" = gpar(col = "black", lty = 1, lwd = 2)),
           # hrzl_lines=list("2" = gpar(lwd=2, col="black"),
           #                 "3" = gpar(lwd=2, col="black"), #第三行顶部加黑线，引号内数字标记行位置
           #                 "59" = gpar(lwd=2, col="black")),#最后一行底部加黑线,"16"中数字为nrow(tabletext)+1
           # mar=unit(rep(0.01, times = 4), "cm"),#图形页边距
           #fpTxtGp函数中的cex参数设置各个组件的大小
           txt_gp=fpTxtGp(label=gpar(cex=1),
                          ticks=gpar(cex=0.8, fontface = "bold"),
                          xlab=gpar(cex = 1, fontface = "bold"),
                          title=gpar(cex = 1.25, fontface = "bold")),
           xlab="Odd Ratio",
           grid = T,
           clip = c(0,2)) # 垂直于x轴的网格线，对应每个刻度
dev.off()


png(file = "../04_SMR/results_eqtl/01.forest.png", height = 10, width = 10, units='in',res=600,family='Times')
forestplot(labeltext=tabletext,
           graph.pos=4,  #为Pvalue箱线图所在的位置
           is.summary = c(TRUE, TRUE,rep(FALSE, 57)),
           col=fpColors(box="darkred", lines="darkblue", zero = "gray50"),
           mean=c(NA,NA,out_multi$or_SMR),
           lower=c(NA,NA,out_multi$lci_SMR), #95%置信区间下限
           upper=c(NA,NA,out_multi$uci_SMR), #95%置信区间上限
           boxsize=0.2,lwd.ci=3,   #箱子大小，线的宽度
           ci.vertices.height = 0.08,ci.vertices=TRUE, #置信区间用线宽、高、型
           zero=1,lwd.zero=0.5,    #zero线宽 基准线的位置
           colgap=unit(5,"mm"),    #列间隙
           xticks = c(0.94,0.96,0.98,1,1.02,1.04,1.06,1.08), #横坐标刻度
           lwd.xaxis=2,            #X轴线宽
           lineheight = unit(0.7,"cm"), #固定行高
           graphwidth = unit(.5,"npc"), #图在表中的宽度比例
           cex=0.9, fn.ci_norm = fpDrawCircleCI, #误差条显示方式
           hrzl_lines = list("3" = gpar(col = "black", lty = 1, lwd = 2)),
           # hrzl_lines=list("2" = gpar(lwd=2, col="black"),
           #                 "3" = gpar(lwd=2, col="black"), #第三行顶部加黑线，引号内数字标记行位置
           #                 "59" = gpar(lwd=2, col="black")),#最后一行底部加黑线,"16"中数字为nrow(tabletext)+1
           # mar=unit(rep(0.01, times = 4), "cm"),#图形页边距
           #fpTxtGp函数中的cex参数设置各个组件的大小
           txt_gp=fpTxtGp(label=gpar(cex=1),
                          ticks=gpar(cex=0.8, fontface = "bold"),
                          xlab=gpar(cex = 1, fontface = "bold"),
                          title=gpar(cex = 1.25, fontface = "bold")),
           xlab="Odd Ratio",
           grid = T,
           clip = c(0,2)) # 垂直于x轴的网格线，对应每个刻度
dev.off()


#mqtl结果处理----------
rm(list = ls())
results <- read.table("../04_SMR/results_mqtl/multiple.smr",header = T,sep = "\t")
results <- na.omit(results)
results$or_SMR <- exp(results$b_SMR)
results$lci_SMR <- exp(results$b_SMR - 1.96*results$se_SMR)
results$uci_SMR <- exp(results$b_SMR + 1.96*results$se_SMR)

# pvalue <- results[,"p_SMR"]
# fdr=p.adjust(pvalue, method="fdr")
# results <- cbind(results, fdr)
write.csv(results,'../04_SMR/results_mqtl/results_mqtl.csv',row.names = F)


#mqtl显著结果-------------
outTab <- results[((results$p_SMR<0.05)  & (results$p_HEIDI>0.05)),]#& (results$fdr < 0.05)
outTab <- outTab[order(outTab$p_SMR),]
write.csv(outTab, file="../04_SMR/results_mqtl/SMR_mqtl.csv", row.names=F)


#森林图绘制
out_multi <- read.csv('../04_SMR/results_mqtl/SMR_mqtl.csv')
library(stringr)
out_multi <- out_multi %>% separate_rows(Gene, sep = ";")
out_multi <- out_multi %>% distinct(probeID, Gene, .keep_all = TRUE)
gene <- read.csv('../03_intersect/02.genes.csv')
out_multi <- subset(out_multi,Gene %in% gene$x)
out_multi <- out_multi[order(out_multi$Gene), ]
#out_multi$Gene[c(2,3,4,10,11,12,14,15,16)] <- ''
out_multi <- out_multi[c(1:20),]
write.csv(out_multi,'../04_SMR/results_mqtl/out_multi_plot.csv')
hz <- paste(round(out_multi$or_SMR,5),
            "(",round(out_multi$lci_SMR,5),
            "-",round(out_multi$uci_SMR,5),")",sep = "")


tabletext <- cbind(c(NA,"eQTL",out_multi$Gene),
                   c(NA,"mQTL",out_multi$probeID),
                   c(NA,"P value",ifelse(out_multi$p_SMR<0.001,
                                         "< 0.001",
                                         round(out_multi$p_SMR,5))),
                   c(NA,"Odd Ratio(95% CI)",hz))

tabletext2 <- data.frame(tabletext)
write.csv(tabletext2,'../04_SMR/results_mqtl/tabletext.csv')

library(forestplot)
pdf(file = "../04_SMR/results_mqtl/01.forest.pdf", height = 10, width =10, onefile = F,family='Times')
forestplot(labeltext=tabletext,
           graph.pos=5,  #为Pvalue箱线图所在的位置
           is.summary = c(TRUE, TRUE,rep(FALSE, 57)),
           col=fpColors(box="darkred", lines="darkblue", zero = "gray50"),
           mean=c(NA,NA,out_multi$or_SMR),
           lower=c(NA,NA,out_multi$lci_SMR), #95%置信区间下限
           upper=c(NA,NA,out_multi$uci_SMR), #95%置信区间上限
           boxsize=0.2,lwd.ci=3,   #箱子大小，线的宽度
           ci.vertices.height = 0.08,ci.vertices=TRUE, #置信区间用线宽、高、型
           zero=1,lwd.zero=0.5,    #zero线宽 基准线的位置
           colgap=unit(5,"mm"),    #列间隙
           xticks = c(0.98,0.99,1,1.01,1.02), #横坐标刻度
           lwd.xaxis=2,            #X轴线宽
           lineheight = unit(0.9,"cm"), #固定行高
           graphwidth = unit(.5,"npc"), #图在表中的宽度比例
           cex=0.9, fn.ci_norm = fpDrawCircleCI, #误差条显示方式
           hrzl_lines = list("3" = gpar(col = "black", lty = 1, lwd = 2)),
           # hrzl_lines=list("2" = gpar(lwd=2, col="black"),
           #                 "3" = gpar(lwd=2, col="black"), #第三行顶部加黑线，引号内数字标记行位置
           #                 "59" = gpar(lwd=2, col="black")),#最后一行底部加黑线,"16"中数字为nrow(tabletext)+1
           # mar=unit(rep(0.01, times = 4), "cm"),#图形页边距
           #fpTxtGp函数中的cex参数设置各个组件的大小
           txt_gp=fpTxtGp(label=gpar(cex=1),
                          ticks=gpar(cex=0.8, fontface = "bold"),
                          xlab=gpar(cex = 1, fontface = "bold"),
                          title=gpar(cex = 1.25, fontface = "bold")),
           xlab="Odd Ratio",
           grid = T,
           clip = c(0,2)) # 垂直于x轴的网格线，对应每个刻度
dev.off()


png(file = "../04_SMR/results_mqtl/01.forest.png", height = 10, width = 10, units='in',res=600,family='Times')
forestplot(labeltext=tabletext,
           graph.pos=5,  #为Pvalue箱线图所在的位置
           is.summary = c(TRUE, TRUE,rep(FALSE, 57)),
           col=fpColors(box="darkred", lines="darkblue", zero = "gray50"),
           mean=c(NA,NA,out_multi$or_SMR),
           lower=c(NA,NA,out_multi$lci_SMR), #95%置信区间下限
           upper=c(NA,NA,out_multi$uci_SMR), #95%置信区间上限
           boxsize=0.2,lwd.ci=3,   #箱子大小，线的宽度
           ci.vertices.height = 0.08,ci.vertices=TRUE, #置信区间用线宽、高、型
           zero=1,lwd.zero=0.5,    #zero线宽 基准线的位置
           colgap=unit(5,"mm"),    #列间隙
           xticks = c(0.98,0.99,1,1.01,1.02), #横坐标刻度
           lwd.xaxis=2,            #X轴线宽
           lineheight = unit(0.9,"cm"), #固定行高
           graphwidth = unit(.5,"npc"), #图在表中的宽度比例
           cex=0.9, fn.ci_norm = fpDrawCircleCI, #误差条显示方式
           hrzl_lines = list("3" = gpar(col = "black", lty = 1, lwd = 2)),
           # hrzl_lines=list("2" = gpar(lwd=2, col="black"),
           #                 "3" = gpar(lwd=2, col="black"), #第三行顶部加黑线，引号内数字标记行位置
           #                 "59" = gpar(lwd=2, col="black")),#最后一行底部加黑线,"16"中数字为nrow(tabletext)+1
           # mar=unit(rep(0.01, times = 4), "cm"),#图形页边距
           #fpTxtGp函数中的cex参数设置各个组件的大小
           txt_gp=fpTxtGp(label=gpar(cex=1),
                          ticks=gpar(cex=0.8, fontface = "bold"),
                          xlab=gpar(cex = 1, fontface = "bold"),
                          title=gpar(cex = 1.25, fontface = "bold")),
           xlab="Odd Ratio",
           grid = T,
           clip = c(0,2)) # 垂直于x轴的网格线，对应每个刻度
dev.off()

