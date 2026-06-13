rm(list = ls())
setwd("/data2//project/18.KXF2025021402//")
if (!dir.exists("05_plot")) {dir.create("05_plot")}
setwd("05_plot")


#install.packages("/data2//pipeline/package/CMplot_4.5.1.tar.gz", repos = NULL, type = "source")
library(dplyr)
library(tidyr)
library(CMplot)


#eqtl-----
if (!dir.exists("eqtl")) {dir.create("eqtl")}
setwd("eqtl")

rt=read.csv('../../04_SMR/results_eqtl/results_eqtl.csv')
rt=na.omit(rt)
rt=rt[rt$p_HEIDI>0.05,]


geneRT=read.csv('../../04_SMR/results_eqtl/SMR_eqtl.csv', header=T, sep=",", check.names=F)
geneName=as.vector(geneRT[,"SYMBOL"])


data=rt[,c("SYMBOL","ProbeChr","Probe_bp","p_SMR")]
colnames(data)=c("Gene","chr","bp","pvalue")

#曼哈顿图--
CMplot(data,  plot.type="m",
       LOG10=TRUE, threshold=max(geneRT$p_SMR), chr.den.col=NULL,
       highlight=geneName, highlight.text=geneName, highlight.cex=1.2, highlight.text.cex=1,
       file="pdf", file.output=TRUE, width=15, height=8.5, verbose=TRUE)

CMplot(data,  plot.type="m",
       LOG10=TRUE, threshold=max(geneRT$p_SMR), chr.den.col=NULL,
       highlight=geneName, highlight.text=geneName, highlight.cex=1.2, highlight.text.cex=1,
       file="png", file.output=TRUE, width=15, height=8.5, verbose=TRUE)

#环形--
CMplot(data,  plot.type="c",
       LOG10=TRUE, threshold=max(geneRT$p_SMR), chr.den.col=NULL,
       highlight=geneName, highlight.text=geneName, highlight.cex=1.2, highlight.text.cex=1,
       file="pdf", file.output=TRUE, width=7, height=7, verbose=TRUE)

CMplot(data,  plot.type="c",
       LOG10=TRUE, threshold=max(geneRT$p_SMR), chr.den.col=NULL,
       highlight=geneName, highlight.text=geneName, highlight.cex=1.2, highlight.text.cex=1,
       file="png", file.output=TRUE, width=7, height=7, verbose=TRUE)








#mqtl-----
rm(list = ls())
setwd("/data2//project/18.KXF2025021402/05_plot")

if (!dir.exists("mqtl")) {dir.create("mqtl")}
setwd("mqtl")

rt=read.csv('../../04_SMR/results_mqtl/results_mqtl.csv')
rt=na.omit(rt)
rt=rt[rt$p_HEIDI>0.05,]


geneRT=read.csv('../../04_SMR/results_mqtl/SMR_mqtl.csv', header=T, sep=",", check.names=F)
geneName=as.vector(geneRT[,"probeID"])

data=rt[,c("probeID","ProbeChr","Probe_bp","p_SMR")]
colnames(data)=c("Gene","chr","bp","pvalue")

#曼哈顿图--
CMplot(data,  plot.type="m",
       LOG10=TRUE, threshold=max(geneRT$p_SMR), chr.den.col=NULL,
       highlight=geneName, highlight.text=geneName, highlight.cex=1.2, highlight.text.cex=1,
       file="pdf", file.output=TRUE, width=15, height=8.5, verbose=TRUE)

CMplot(data,  plot.type="m",
       LOG10=TRUE, threshold=max(geneRT$p_SMR), chr.den.col=NULL,
       highlight=geneName, highlight.text=geneName, highlight.cex=1.2, highlight.text.cex=1,
       file="png", file.output=TRUE, width=15, height=8.5, verbose=TRUE)

#环形--
CMplot(data,  plot.type="c",
       LOG10=TRUE, threshold=max(geneRT$p_SMR), chr.den.col=NULL,
       highlight=geneName, highlight.text=geneName, highlight.cex=1.2, highlight.text.cex=1,
       file="pdf", file.output=TRUE, width=7, height=7, verbose=TRUE)

CMplot(data,  plot.type="c",
       LOG10=TRUE, threshold=max(geneRT$p_SMR), chr.den.col=NULL,
       highlight=geneName, highlight.text=geneName, highlight.cex=1.2, highlight.text.cex=1,
       file="png", file.output=TRUE, width=7, height=7, verbose=TRUE)

