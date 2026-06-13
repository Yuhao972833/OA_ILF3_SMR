rm(list = ls())
setwd('/data2//project/18.KXF2025021402/')
if (! dir.exists("./02_WGCNA")){
  dir.create("./02_WGCNA")
}
setwd("./02_WGCNA")

#训练集ssGSEA-------------------------------------------------------------------------------------------------
library(tidyverse)
library(edgeR)
library(GSVA)
library(ggpubr)

geneset <- read.csv('../00_rawdata/JAK-STAT.csv')
dat<-read.csv('../00_rawdata/dat(GSE51588).csv',row.names = 1)
sig <- read.csv('../01_DEG_GSE51588/02.DEG_sig.csv')
gene_list <- data.frame(symbol=intersect(geneset$gene,sig$X))
write.csv(gene_list,'01.genelist.csv')
group<-read.csv("../00_rawdata/group(GSE51588).csv",row.names = 1)


dat2 <- as.matrix(dat)
gsvapar <- ssgseaParam(dat2,
                       gene_list)
score <- gsva(gsvapar)
score <- t(score)%>%as.data.frame()
a<-cbind(score,group)
colnames(a)<-c("score","condition")
write.csv(a,file = "02.all_score.csv",quote = F)

srg<-read.csv('02.all_score.csv',row.names = 1)
exp<-dat
train_group<-group
table(train_group$group)
exp <- na.omit(exp)
ciber.res <- t(exp)
violin_dat <-data.frame(srg)
violin_dat$id <- rownames(violin_dat)
violin_dat <- reshape2::melt(violin_dat,id = c("id","condition"))
violin_dat$value <-as.numeric(violin_dat$value)
colnames(violin_dat)<-c('id','group','variable','value')
violin_dat$group<- factor(violin_dat$group,levels = c('OA','Control'))
colnames(violin_dat)
library(tidyr)
library(ggplot2)
library(ggpubr)
library(Ipaper)
p1 <- ggplot(violin_dat, aes(x=group,y=value, fill=group))+
  geom_violin() + #绘制小提琴图
  stat_boxplot(geom="errorbar",
               width=0.1,
               position = position_dodge(0.9)) +
  geom_boxplot(width=0.2,
               position=position_dodge(0.9),
               outlier.shape = NA,
               fill=c("#FF6347","#6495ED"))+ #绘制箱线图，此处width=0.1控制小提琴图中箱线图的宽窄
  geom_point(aes(fill = group),
             size = 0.5,
             position = position_dodge(0.9))+
  scale_fill_manual(values = c("#FF6347","#6495ED"), name = "group") + 
  stat_compare_means(aes(group = group),method = 'wilcox.test')+ 
  theme_bw()+ #背景变为白色
  ylim(-0.35,0.6) +
  theme(panel.background = element_rect(colour = 'black', size = 1, fill = 'white'), # fill = 'white'
        panel.grid = element_blank()) + 
  theme(axis.text.x=element_text(family="Times",size=12,face="bold"), #设置x轴刻度标签的字体显示倾斜角度为15度，并向下调整1(hjust = 1)，字体簇为Times大小为20
        axis.text.y=element_text(family="Times",size=12,face="bold"), #设置y轴刻度标签的字体簇，字体大小，字体样式为plain
        axis.title.y=element_text(family="Times",size = 15,face="bold"), #设置y轴标题的字体属性
        axis.title.x=element_text(family="Times",size = 10,face="bold"),
        plot.title = element_text(hjust = 0.5,family="Times",size = 15,face="bold"),
        legend.text = element_text(face = "bold"),
        legend.title = element_text(face = "bold"))+
  labs(title="Score", x="", y="ssGSEA Score")
p1

pdf("03.Violin_wilcox.pdf", width = 6, height = 5,family = "Times")
p1
dev.off()
png("03.Violin_wilcox.png", width = 6, height = 5,res = 600,units = 'in',family = "Times")
p1
dev.off()



#WGCNA--------------------------------------------------------------------------
rm(list = ls())
df<-read.csv('../00_rawdata/dat(GSE51588).csv',row.names = 1)
df.group<-read.csv("02.all_score.csv",row.names = 1)

library(WGCNA)
library(reshape2)
library(stringr)
expr<-df
eset<-expr
datExprOri=as.data.frame(t(eset))    #转置并转换成数据框
nGenes0 = ncol(datExprOri)           #返回指定矩阵的列数
nSamples0 = nrow(datExprOri)         #返回指定矩阵的行数
nGenes0 ;nSamples0  #34

## 过滤缺失基因数目多于10%的样本
library(WGCNA)
##检验数据质量
gsg = goodSamplesGenes(datExprOri , verbose = 3)   #检测缺失值
gsg$allOK                            #返回TRUE不用删除基因依靠循环检验
if (!gsg$allOK){
  # Optionally, print the gene and sample names that were removed:
  if (sum(!gsg$goodGenes)>0) 
    printFlush(paste("Removing genes:", 
                     paste(names(datExprOri)[!gsg$goodGenes], collapse = ",")));
  if (sum(!gsg$goodSamples)>0) 
    printFlush(paste("Removing samples:",
                     paste(rownames(datExprOri)[!gsg$goodSamples], collapse = ",")));
  # Remove the offending genes and samples from the data:
  datExprOri = datExprOri[gsg$goodSamples, gsg$goodGenes]
  
}      ##输出的datExprOri已经过滤基因
datExpr1<-datExprOri   
nGenes1<-ncol(datExpr1)            #返回指定矩阵的列数：基因数目
nSamples1 <- nrow(datExpr1)        #返回指定矩阵的列数：样品名称变量
nGenes1 ;nSamples1                 #若进行了数据删除则可与nGenes0、nSample0进行对比

# #筛选方差前75%的基因
# #https://zhuanlan.zhihu.com/p/498684272
# datExpr1 <- t(datExpr1) %>% as.data.frame()
# m.mad <- apply(datExpr1,1,mad)
# datExpr1 <- datExpr1[which(m.mad >
#                              max(quantile(m.mad, probs=seq(0, 1, 0.25))[2],0.001)),]
# datExpr1 <- t(datExpr1) %>% as.data.frame()
# nGenes1<-ncol(datExpr1)      #基因数目
# nSamples1 <- nrow(datExpr1) #样品名称变量
# nGenes1 ;nSamples1

# 根据层次聚类绘制样本
# 观察是否有离群样品需要剔除 若离群明显则需要进行剔除
tree=hclust(dist(datExpr1),method ='complete')   ##观察是否有离群样本
pdf(file='04.sampleClustering.pdf',w=10,h=7)    
par(pin = c(4,4), mar = c(6,6,6,1),family='serif')
plot(tree,xlab="", sub="", main="Sample Clustering",
     #labels=F,
     cex=1,        ##label大小
     font=2,
     cex.axis=1.6,   ##坐标轴刻度文字的缩放倍数。类似cex。
     cex.lab=1.8,    ##坐标轴刻度文字的缩放倍数。类似cex。
     cex.main=1.8,   ##标题的缩放倍数。
     font.axis = 2,  ##坐标轴刻度文字的字体样式
     font.lab = 2,   ##坐标轴标签的字体样式
     font.main = 2,  ##标题的字体样式
     font.sub =2)    ##副标题的字体样式
#abline(h =175, col = 'red')      #绘制纵坐标为260的线 以此删除相应数据
#while (!is.null(dev.list()))  
dev.off()

png(file='04.sampleClustering.png',w=10,h=7,units='in',res=600,bg='white')
par(pin = c(4,4), mar = c(6,6,6,1),family='serif')
plot(tree,xlab="", sub="", main="Sample Clustering",
     #labels=F,
     cex=1,  ##label大小
     font=2,
     cex.axis=1.6,   ##坐标轴刻度文字的缩放倍数。类似cex。
     cex.lab=1.8,    ##坐标轴刻度文字的缩放倍数。类似cex。
     cex.main=1.8,   ##标题的缩放倍数。
     font.axis = 2,
     font.lab = 2,
     font.main = 2,
     font.sub =2)
#abline(h =175 ,col = 'red')
dev.off()

## 从上图可以看出，疑似异样，考虑去除。
#clust = cutreeStatic(tree, cutHeight =175, minSize = 10)
#table(clust)  ###无离群样本
## 去除异常样品后的表达矩阵
#datExpr = datExpr1[clust == 1, ]   #根据高度为265剔除数据

datExpr  = datExpr1
nGenes = ncol(datExpr)        #基因数目
nSample =nrow(datExpr)        #样品名称变量
nGenes ;nSample               #32
SampleName<-rownames(datExpr )

df.group$sample <- rownames(df.group)
df.group2<-df.group[which(df.group$sample%in%rownames(datExpr)),]
## 表型数据
# df.group2$OA<-ifelse(df.group2$group=='OA',1,0)        #给df.group加一列命名为HF 将HF赋值给1 否则为0
# df.group2$control<-ifelse(df.group2$group=='control',1,0)   #给df.group加一列命名为control 将control赋值给1 否则为0
# rownames(df.group2)<-df.group2[,1]
df.group2<-df.group2[,-c(2,3)]    %>% as.data.frame()
colnames(df.group2) <- 'ssGSEA'
rownames(df.group2) <- df.group$sample
datTraits<-df.group2
#rownames(datTraits)=NULL                             #删掉行名       
datExpr[1:4,1:4]                                     #显示四行四列

traitColors = numbers2colors(datTraits, signed = FALSE)  #为给定的数字输入创建颜色表示
tree2=hclust(dist(datExpr),method ='complete')           #观察是否有离群样本 
traitRows <- match(rownames(datExpr), rownames(df.group2)) # 确保表达量数据和表型数据一致
#datTraits <- df.group2[traitRows, ]
colnames(datTraits)


pdf(file='05.sampleClustering2.pdf',w=10,h=7)
par(pin = c(4,4), mar = c(5,4,4,2),family='serif')
plotDendroAndColors(tree2,
                    traitColors,
                    #dendroLabels = F,
                    hang = 0.03,
                    cex.dendroLabels = 1,
                    # addGuide = TRUE,   ##添加网格线
                    font=2,
                    guideHang = 0.05,
                    cex.axis=1.4,  ##坐标轴刻度文字的缩放倍数。类似cex。
                    cex.lab=1.6,   ##坐标轴刻度文字的缩放倍数。类似cex。
                    cex.main=1.6,   ##标题的缩放倍数。
                    font.axis = 2,
                    font.lab = 2,
                    font.main = 2,
                    font.sub =2,
                    cex.colorLabels=1,
                    groupLabels = colnames(datTraits),
                    main = "Sample Clustering and trait heatmap")
dev.off()


png(file='05.sampleClustering2.png',w=10,h=7,units='in',res=600,bg='white')
par(pin = c(4,4), mar = c(5,4,4,2),family='serif')
plotDendroAndColors(tree2,
                    traitColors,
                    #dendroLabels = F,
                    hang = 0.03,
                    cex.dendroLabels = 1,
                    # addGuide = TRUE,   ##添加网格线
                    font=2,
                    guideHang = 0.05,
                    cex.axis=1.4,  ##坐标轴刻度文字的缩放倍数。类似cex。
                    cex.lab=1.6,   ##坐标轴刻度文字的缩放倍数。类似cex。
                    cex.main=1.6,   ##标题的缩放倍数。
                    font.axis = 2,
                    font.lab = 2,
                    font.main = 2,
                    font.sub =2,
                    cex.colorLabels=1,
                    groupLabels = colnames(datTraits),
                    main = "Sample Clustering and trait heatmap")
dev.off()

# 一步构建共表达网络和划分模块 
##设置网络构建参数选择范围，计算beta值（为了计算power）
powers <- c(seq(1, 20, by=1)) #设置beta值的取值范围, seq(12, 20, by=2)
#rsquare.cut=0.85  #设置r2阈值为0.85，一般选择0.85或0.9

#开启多线程，加快运行速度
enableWGCNAThreads()
#disbleWGCNAThreads()     #如果运行pickSoftThreshold报call()相关的错误，需要运行禁用多线程
sft = pickSoftThreshold(datExpr, powerVector = powers, verbose = 5) #多软阈值功率无标度拓扑分析
#软阈值选择绘图
#横轴是Soft threshold (power) 纵轴是无标度网络的评估参数
#数值越高 网络越符合无标度特征(non-scale)
#左图为每个候选beta对应的R2值：纵坐标是R平方 阈值线画在0.85 若没有超过线 则没找到软阈值 sft$powerEstimate为空
#从左图上看软阈值为12的时候 R平方第一次有了突破 此时网络已经符合无尺度分布
#右图为每个候选beta对应的平均连接度

#Fig A：软阈值的确定
pdf('06.softThreshold.pdf',w=12,h=8)
par(mfrow = c(1,2),pin = c(4,4), mar = c(6,6,6,1),family='serif') 
cex1=1.5
plot(sft$fitIndices[,1], -sign(sft$fitIndices[,3])*sft$fitIndices[,2],xlab="Soft Threshold (power)",ylab="Scale Free Topology Model Fit,signed R^2",type="n",
     cex.axis=1.6,   ##坐标轴刻度文字的缩放倍数。类似cex。
     cex.lab=1.8,    ##坐标轴刻度文字的缩放倍数。类似cex。
     cex.main=1.8,   ##标题的缩放倍数。
     font.axis = 2, 
     font.lab = 2, 
     font.main = 2, 
     font.sub =2,
     main = paste("Scale independence"));
text(sft$fitIndices[,1], -sign(sft$fitIndices[,3])*sft$fitIndices[,2],labels=powers,cex=cex1,col="blue");
abline(h=0.8,col="red")
plot(sft$fitIndices[,1], sft$fitIndices[,5],xlab="Soft Threshold (power)",ylab="Mean Connectivity", type="n",main = paste("Mean connectivity"),
     cex.axis=1.6,   ##坐标轴刻度文字的缩放倍数。类似cex。
     cex.lab=1.8,    ##坐标轴刻度文字的缩放倍数。类似cex。
     cex.main=1.8,   ##标题的缩放倍数。
     font.axis = 2, 
     font.lab = 2, 
     font.main = 2, 
     font.sub =2)
text(sft$fitIndices[,1], sft$fitIndices[,5], labels=powers, cex=cex1,col="blue")
dev.off()

png('06.softThreshold.png',w=12,h=8,units='in',res=600,bg='white')
par(mfrow = c(1,2),pin = c(4,4), mar = c(6,6,6,1),family='serif') 
cex1=1.5
plot(sft$fitIndices[,1], -sign(sft$fitIndices[,3])*sft$fitIndices[,2],xlab="Soft Threshold (power)",ylab="Scale Free Topology Model Fit,signed R^2",type="n",
     cex.axis=1.6,   ##坐标轴刻度文字的缩放倍数。类似cex。
     cex.lab=1.8,    ##坐标轴刻度文字的缩放倍数。类似cex。
     cex.main=1.8,   ##标题的缩放倍数。
     font.axis = 2, 
     font.lab = 2, 
     font.main = 2, 
     font.sub =2,
     main = paste("Scale independence"));
text(sft$fitIndices[,1], -sign(sft$fitIndices[,3])*sft$fitIndices[,2],labels=powers,cex=cex1,col="blue");
abline(h=0.8,col="red")
plot(sft$fitIndices[,1], sft$fitIndices[,5],xlab="Soft Threshold (power)",ylab="Mean Connectivity", type="n",main = paste("Mean connectivity"),
     cex.axis=1.6,   ##坐标轴刻度文字的缩放倍数。类似cex。
     cex.lab=1.8,    ##坐标轴刻度文字的缩放倍数。类似cex。
     cex.main=1.8,   ##标题的缩放倍数。
     font.axis = 2, 
     font.lab = 2, 
     font.main = 2, 
     font.sub =2)
text(sft$fitIndices[,1], sft$fitIndices[,5], labels=powers, cex=cex1,col="blue")
dev.off()

#14   0.8020

#自动构建WGCNA模型
#表达矩阵转换成邻接矩阵，然后再将邻接矩阵转换成拓扑矩阵,识别模块
cor <- WGCNA::cor  #实现了更快的（加权）皮尔逊相关计算
net = blockwiseModules(
  datExpr,
  power = 14,                             #网络建设的软阈值能力
  minModuleSize =100,                    #每个模块最少的基因数
  deepSplit = 4,                         #剪切树参数，一般设置为2，取值0-4（最灵敏）
  mergeCutHeight = 0.2,                 #模块合并参数，越大模块越少，默认0.25
  numericLabels = TRUE,                  #T返回数字，F返回颜色
  networkType  = "signed",               #网络类型，一般不需要修改
  maxBlockSize = ncol(datExpr),          #给出模块检测的最大块大小的整数
  pamRespectsDendro = FALSE,
  saveTOMs = TRUE,
  saveTOMFileBase = "FPKM-TOM",
  loadTOMs = TRUE,
  verbose = 3
)

cor<-stats::cor
table(net$colors)
# 0    1    2    3    4    5    6    7    8    9   10   11   12   13   14   15   16   17   18   19 
# 273 5111 1308 1232 1175  934  885  838  733  673  645  618  615  598  555  504  480  404  362  307 
# 20   21   22   23   24   25   26   27   28   29   30   31   32   33 
# 307  293  226  220  205  204  177  173  152  148  141  135  119  113 

#模块重新排序
#获取模块颜色
moduleColors = labels2colors(net$colors)
#获取每个模块的特征值
MEs0 = moduleEigengenes(datExpr, moduleColors)$eigengenes
MEs = orderMEs(MEs0);                    #重新排序，相似颜色的挨在一起
useMEs=subset(MEs, select = -c(MEgrey))  #去掉未分组的基因(灰色模块）
#输出每个基因所在的模块 以及与该模块的KME值：模块的MEs能够代表模块本身去跟性状进行计算相关性）
if(file.exists('03.All_Gene_KME.csv')) file.remove('03.All_Gene_KME.csv')
for(module in substring(colnames(useMEs),3)){
  ME=as.data.frame(useMEs[,paste("ME",module,sep="")])
  colnames(ME)=module
  datModExpr=datExpr[,moduleColors==module]
  datKME = signedKME(datModExpr, ME)
  datKME=cbind(datKME,rep(module,length(datKME)))
  write.csv(datKME,quote = F,row.names = T,append = T,file = "03.All_Gene_KME.csv",col.names = F)
}


#Fig B：不同模块之间相关性的热图：显示模块间相关系数
MEList = moduleEigengenes (datExpr, colors = moduleColors) #按照模块计算每个module的ME（也就是该模块的第一主成分）
MEs = MEList$eigengenes
MEDiss = 1-cor(MEs); # 计算根据模块特征向量基因计算模块相异度
METree = hclust(as.dist(MEDiss), method = "average"); #对不同的模块进行聚类
#模块之间的相关性 pdf("04.Inter-module dependencies.pdf")
# plotEigengeneNetworks(MEs, 
#                       "Eigengene adjacency heatmap",
#                       marHeatmap = c(3,4,2,2),   #长度为4的向量 表示热图图的边距设置
#                       plotDendrograms = FALSE,
#                       xLabelsAngle = 90)
# dev.off()
# 
# png('04.Inter-module dependencies.png',w=12,h=8,units='in',res=600,bg='white')
# plotEigengeneNetworks(MEs, 
#                       "Eigengene adjacency heatmap",
#                       marHeatmap = c(3,4,2,2),
#                       plotDendrograms = FALSE,   #长度为4的向量 表示热图图的边距设置
#                       xLabelsAngle = 90)
# dev.off()

#Fig C：聚类树:模块绘图
#上半部分是基因的层次聚类树状图 下半部分是基因模块 也就是网络模块
#上下对应 可以看到距离较近的基因（聚类到同一条分支）被划分到了同一模块。
mergedColors = labels2colors(net$colors)
mergedColors[net$blockGenes[[1]]]
pdf("07.Cluster tree.pdf",height = 7,width = 9)
par(mfrow = c(1,2),pin = c(4,4), mar = c(6,6,6,1),family='serif') 
plotDendroAndColors(net$dendrograms[[1]], mergedColors[net$blockGenes[[1]]],"Module colors",
                    dendroLabels = FALSE, hang = 0.03,addGuide = TRUE, guideHang = 0.05,
                    cex.axis=1.6,   ##坐 标轴刻度文字的缩放倍数。类似cex。
                    cex.lab=1.8,    ##坐标轴刻度文字的缩放倍数。类似cex。
                    cex.main=1.8,   ##标题的缩放倍数。
                    font.axis = 2, 
                    font.lab = 2, 
                    font.main = 2, 
                    cex.colorLabels=1,
                    font.sub =2)
dev.off()

png("07.Cluster tree.png",height = 7,width = 9,units='in',res=600)
par(mfrow = c(1,2),pin = c(4,4), mar = c(6,6,6,1),family='serif') 
plotDendroAndColors(net$dendrograms[[1]], mergedColors[net$blockGenes[[1]]],"Module colors",
                    dendroLabels = FALSE, hang = 0.03,addGuide = TRUE, guideHang = 0.05,
                    cex.axis=1.6,   ##坐标轴刻度文字的缩放倍数。类似cex。
                    cex.lab=1.8,    ##坐标轴刻度文字的缩放倍数。类似cex。
                    cex.main=1.8,   ##标题的缩放倍数。
                    font.axis = 2, 
                    font.lab = 2, 
                    font.main = 2, 
                    cex.colorLabels=1,
                    font.sub =2)
dev.off()

# 将结果保存成cytoscape的输入文件格式
#读入构建时保存的TOM矩阵
load('FPKM-TOM-block.1.RData')
TOM=as.matrix(TOM)
save(file="WGCNA.RData",datExpr,SampleName,useMEs)
##模块与表型的关联分析
#load('WGCNA.RData')
#表型
# if (corType=="pearson") {
#   modTraitCor = cor(useMEs, datTraits, use = "p")
#   modTraitP = corPvalueStudent(moduleTraitCor, nrow(datExpr)) %>% signif(3)
#   modTraitPadj = p.adjust(modTraitP, method = "BH")
# } else {
#   modTraitCorP = bicorAndPvalue(useMEs, datTraits, robustY=robustY)
#   modTraitCor = modTraitCorP$bicor
#   modTraitP   = modTraitCorP$p
#   modTraitPadj = p.adjust(modTraitP, method = "BH")
# }


score <- read.csv('02.all_score.csv',row.names = 1)
score2<-score[which(rownames(score)%in%rownames(datExpr)),]
score3<-score2[,-2]%>%as.data.frame()
rownames(score3)<-rownames(score2)
colnames(score3)<-"ssGSEA score"

datTraits2<-score3

moduleTraitCor = cor(useMEs, datTraits2,use="p")                        # use=p代表去掉缺失计算
moduleTraitPvalue = corPvalueStudent(moduleTraitCor, length(SampleName))  #计算给定相关性的学生渐近p值
#整理要显示在图中的数字,第一行为相关系数，第二行为p值
textMatrix =  paste(signif(moduleTraitCor, 2), "\n(",
                    signif(moduleTraitPvalue, 1), ")", sep = "");   #signif()四舍五入到指定的有效数字位数
dim(textMatrix) = dim(moduleTraitCor)


#Fig D：模块与表型之间的相关性热图:绘制关联热图
pdf("08.Module-trait.heatmap.pdf", width = 8, height =18,family = 'Times')
par(mar = c(14, 12, 3, 1.5),family = 'Times')  ##下左上右   ##par(pin = c(4,4), mar = c(6,6,6,1),family='serif') 
labeledHeatmap(Matrix = moduleTraitCor,   #相关系数
               xLabels = colnames(datTraits2), #x轴为表型
               yLabels = names(useMEs),#y轴为模块
               ySymbols = names(useMEs),
               colorLabels = FALSE, 
               colors =  blueWhiteRed(50),
               textMatrix = textMatrix, #每个单元格的内容
               setStdMargins = FALSE,
               xLabelsAngle = 0,
               xLabelsAdj = 0.5,
               cex.text =1.1,cex.lab.y = 1.5,cex.legendLabel =1.5,cex.lab.x=1.5,
               zlim = c(-1,1),
               main = "Module-trait relationships",
               cex.lab = 1.2, 
               font.lab.x = 2, font.lab.y = 2 )
dev.off()


png("08.Module-trait.heatmap.png", width = 8, height = 18,unit='in',res=600,bg='white',family = 'Times' )
par(mar = c(14, 12, 3, 1.5))  ##下左上右   ##par(pin = c(4,4), mar = c(6,6,6,1),family='serif') 
labeledHeatmap(Matrix = moduleTraitCor,   #相关系数
               xLabels = colnames(datTraits2), #x轴为表型
               yLabels = names(useMEs),#y轴为模块
               ySymbols = names(useMEs),
               colorLabels = FALSE, 
               colors =  blueWhiteRed(50),
               textMatrix = textMatrix, #每个单元格的内容
               setStdMargins = FALSE,
               xLabelsAngle = 0,
               xLabelsAdj = 0.5,
               cex.text =1.1,cex.lab.y = 1.5,cex.legendLabel =1.5,cex.lab.x=1.5,
               zlim = c(-1,1),
               main = "Module-trait relationships",
               cex.lab = 1.2, 
               font.lab.x = 2, font.lab.y = 2 )
dev.off()

##基因共表达网络热图
dissTOM = 1-TOM
kME=signedKME(datExpr, useMEs, outputColumnName = "kME", corFnc = "cor", corOptions = "use = 'p'")
write.csv(kME,"09.kME.csv",quote = F)
if (dim(datExpr)[2]>=1500) nSelect=1500 else nSelect=dim(datExpr)[2]
set.seed(1)   #For reproducibility, we set the random seed
select = sample(nGenes, size = nSelect)
selectTOM = dissTOM[select, select]

# There’s no simple way of restricting a clustering tree to a subset of genes, so we must re-cluster.
# 重新画聚类图
selectTree = hclust(as.dist(selectTOM),method ='complete')
selectColors = moduleColors[select]

#不同模块的基因显著性图
geneTraitSignificance  = as.data.frame(cor(datExpr, datTraits2, use = "p"))
write.csv(geneTraitSignificance,"07.GS.csv",quote = F,row.names = T)
GSPvalue = as.data.frame(corPvalueStudent(as.matrix(geneTraitSignificance), 70))
names(geneTraitSignificance) = paste("GS.", colnames(datTraits2), sep="")
names(GSPvalue) = paste("GS.", colnames(sample), sep="")
modNames = substring(names(MEs), 3)  

save.image(file='temp.rda')
#load('temp.rda')

#Fig E：散点图展示模块成员与基因的显著性分析；
modNames<-c('darkturquoise','turquoise')
for (module in modNames){
  if(module== "grey"){ next }
  column = match(module, modNames); # col number of interesting modules
  pdf(paste("08.GS_MM.", module, ".pdf", sep=""),height = 6,width = 7,family='Times')
  moduleGenes = moduleColors==module;
  par(mfrow = c(1,1))
  verboseScatterplot(abs(kME[moduleGenes, column]),
                     abs(geneTraitSignificance[moduleGenes, 1]),
                     xlab = paste("Module Membership in", module, "module"),
                     ylab = "Gene significance",
                     main = paste("Module membership vs gene significance

"),cex.main = 1.2, cex.lab = 1.2, pch=19,cex.axis = 1.2, col = module,font.lab=2)
  #abline(v=0.8,lwd=2,col="red")
  #abline(h=0.2,lwd=2,col="red")
  dev.off()
}

for (module in modNames){
  if(module== "grey"){ next }
  column = match(module, modNames); # col number of interesting modules
  png(paste("08.GS_MM.", module, ".png", sep=""),height = 6,width = 7,family='Times',units='in',res=600)
  moduleGenes = moduleColors==module;
  par(mfrow = c(1,1))
  verboseScatterplot(abs(kME[moduleGenes, column]),
                     abs(geneTraitSignificance[moduleGenes, 1]),
                     xlab = paste("Module Membership in", module, "module"),
                     ylab = "Gene significance",
                     main = paste("Module membership vs gene significance"),
                     cex.main = 1.2, cex.lab = 1.2, 
                     pch=19,cex.axis = 1.2, col = module,font.lab=2)
  #abline(v=0.8,lwd=2,col="red")
  #abline(h=0.2,lwd=2,col="red")
  dev.off()
}

#模块基因
##darkturquoise
column = match("darkturquoise", modNames);
moduleGenes = moduleColors=="darkturquoise";
#darkturquoise_keep = abs(kME[moduleGenes, column])>0.8&abs(geneTraitSignificance[moduleGenes, 1]>0.2) >0.2
darkturquoise_kme<-kME[moduleGenes, ]
#darkturquoise_gene<-rownames(darkturquoise_kme[darkturquoise_keep,])
write.table(rownames(darkturquoise_kme),file = "09.darkturquoise_all.csv",sep = "\t",quote = F,row.names = F,col.names=F)
#write.table(darkturquoise_gene,file = "08.darkturquoise_hub.csv",sep = "\t",quote = F,row.names = F,col.names=F)

##turquoise
column = match("turquoise", modNames);
moduleGenes = moduleColors=="turquoise";
#turquoise_keep = abs(kME[moduleGenes, column])>0.8&abs(geneTraitSignificance[moduleGenes, 1]>0.2) >0.2
turquoise_kme<-kME[moduleGenes, ]
#turquoise_gene<-rownames(turquoise_kme[turquoise_keep,])
write.table(rownames(turquoise_kme),file = "09.turquoise_all.csv",sep = "\t",quote = F,row.names = F,col.names=F)
#write.table(turquoise_gene,file = "08.turquoise_hub.csv",sep = "\t",quote = F,row.names = F,col.names=F)

darkturquoise_gene1 <- rownames(darkturquoise_kme) %>% as.data.frame()  #220
turquoise_gene1 <- rownames(turquoise_kme) %>% as.data.frame()   #5111
model<-rbind(darkturquoise_gene1,turquoise_gene1)
colnames(model)<-'gene'
write.csv(model,file = "10.model.csv",quote = F,row.names = F)  #5331


##darkgrey
column = match("darkgrey", modNames);
moduleGenes = moduleColors=="darkgrey";
#darkgrey_keep = abs(kME[moduleGenes, column])>0.8&abs(geneTraitSignificance[moduleGenes, 1]>0.2) >0.2
darkgrey_kme<-kME[moduleGenes, ]
#darkgrey_gene<-rownames(darkgrey_kme[darkgrey_keep,])
write.table(rownames(darkgrey_kme),file = "09.darkgrey_all.csv",sep = "\t",quote = F,row.names = F,col.names=F)
#write.table(darkgrey_gene,file = "08.darkgrey_hub.csv",sep = "\t",quote = F,row.names = F,col.names=F)
darkgrey_gene1 <- rownames(darkgrey_kme) %>% as.data.frame()   #5111

##brown
column = match("brown", modNames);
moduleGenes = moduleColors=="brown";
#brown_keep = abs(kME[moduleGenes, column])>0.8&abs(geneTraitSignificance[moduleGenes, 1]>0.2) >0.2
brown_kme<-kME[moduleGenes, ]
#brown_gene<-rownames(brown_kme[brown_keep,])
write.table(rownames(brown_kme),file = "09.brown_all.csv",sep = "\t",quote = F,row.names = F,col.names=F)
#write.table(brown_gene,file = "08.brown_hub.csv",sep = "\t",quote = F,row.names = F,col.names=F)
brown_gene1 <- rownames(brown_kme) %>% as.data.frame()   #5111

##darkred
column = match("darkred", modNames);
moduleGenes = moduleColors=="darkred";
#darkred_keep = abs(kME[moduleGenes, column])>0.8&abs(geneTraitSignificance[moduleGenes, 1]>0.2) >0.2
darkred_kme<-kME[moduleGenes, ]
#darkred_gene<-rownames(darkred_kme[darkred_keep,])
write.table(rownames(darkred_kme),file = "09.darkred_all.csv",sep = "\t",quote = F,row.names = F,col.names=F)
#write.table(darkred_gene,file = "08.darkred_hub.csv",sep = "\t",quote = F,row.names = F,col.names=F)
darkred_gene1 <- rownames(darkred_kme) %>% as.data.frame()   #5111

##green
column = match("green", modNames);
moduleGenes = moduleColors=="green";
#green_keep = abs(kME[moduleGenes, column])>0.8&abs(geneTraitSignificance[moduleGenes, 1]>0.2) >0.2
green_kme<-kME[moduleGenes, ]
#green_gene<-rownames(green_kme[green_keep,])
write.table(rownames(green_kme),file = "09.green_all.csv",sep = "\t",quote = F,row.names = F,col.names=F)
#write.table(green_gene,file = "08.green_hub.csv",sep = "\t",quote = F,row.names = F,col.names=F)
green_gene1 <- rownames(green_kme) %>% as.data.frame()   #5111

##orange
column = match("orange", modNames);
moduleGenes = moduleColors=="orange";
#orange_keep = abs(kME[moduleGenes, column])>0.8&abs(geneTraitSignificance[moduleGenes, 1]>0.2) >0.2
orange_kme<-kME[moduleGenes, ]
#orange_gene<-rownames(orange_kme[orange_keep,])
write.table(rownames(orange_kme),file = "09.orange_all.csv",sep = "\t",quote = F,row.names = F,col.names=F)
#write.table(orange_gene,file = "08.orange_hub.csv",sep = "\t",quote = F,row.names = F,col.names=F)
orange_gene1 <- rownames(orange_kme) %>% as.data.frame()   #5111

##purple
column = match("purple", modNames);
moduleGenes = moduleColors=="purple";
#purple_keep = abs(kME[moduleGenes, column])>0.8&abs(geneTraitSignificance[moduleGenes, 1]>0.2) >0.2
purple_kme<-kME[moduleGenes, ]
#purple_gene<-rownames(purple_kme[purple_keep,])
write.table(rownames(purple_kme),file = "09.purple_all.csv",sep = "\t",quote = F,row.names = F,col.names=F)
#write.table(purple_gene,file = "08.purple_hub.csv",sep = "\t",quote = F,row.names = F,col.names=F)
purple_gene1 <- rownames(purple_kme) %>% as.data.frame()   #5111

##saddlebrown
column = match("saddlebrown", modNames);
moduleGenes = moduleColors=="saddlebrown";
#saddlebrown_keep = abs(kME[moduleGenes, column])>0.8&abs(geneTraitSignificance[moduleGenes, 1]>0.2) >0.2
saddlebrown_kme<-kME[moduleGenes, ]
#saddlebrown_gene<-rownames(saddlebrown_kme[saddlebrown_keep,])
write.table(rownames(saddlebrown_kme),file = "09.saddlebrown_all.csv",sep = "\t",quote = F,row.names = F,col.names=F)
#write.table(saddlebrown_gene,file = "08.saddlebrown_hub.csv",sep = "\t",quote = F,row.names = F,col.names=F)
saddlebrown_gene1 <- rownames(saddlebrown_kme) %>% as.data.frame()   #5111

##midnightblue
column = match("midnightblue", modNames);
moduleGenes = moduleColors=="midnightblue";
#midnightblue_keep = abs(kME[moduleGenes, column])>0.8&abs(geneTraitSignificance[moduleGenes, 1]>0.2) >0.2
midnightblue_kme<-kME[moduleGenes, ]
#midnightblue_gene<-rownames(midnightblue_kme[midnightblue_keep,])
write.table(rownames(midnightblue_kme),file = "09.midnightblue_all.csv",sep = "\t",quote = F,row.names = F,col.names=F)
#write.table(midnightblue_gene,file = "08.midnightblue_hub.csv",sep = "\t",quote = F,row.names = F,col.names=F)
midnightblue_gene1 <- rownames(midnightblue_kme) %>% as.data.frame()   #5111

##pink
column = match("pink", modNames);
moduleGenes = moduleColors=="pink";
#pink_keep = abs(kME[moduleGenes, column])>0.8&abs(geneTraitSignificance[moduleGenes, 1]>0.2) >0.2
pink_kme<-kME[moduleGenes, ]
#pink_gene<-rownames(pink_kme[pink_keep,])
write.table(rownames(pink_kme),file = "09.pink_all.csv",sep = "\t",quote = F,row.names = F,col.names=F)
#write.table(pink_gene,file = "08.pink_hub.csv",sep = "\t",quote = F,row.names = F,col.names=F)
pink_gene1 <- rownames(pink_kme) %>% as.data.frame()   #5111

##paleturquoise
column = match("paleturquoise", modNames);
moduleGenes = moduleColors=="paleturquoise";
#paleturquoise_keep = abs(kME[moduleGenes, column])>0.8&abs(geneTraitSignificance[moduleGenes, 1]>0.2) >0.2
paleturquoise_kme<-kME[moduleGenes, ]
#paleturquoise_gene<-rownames(paleturquoise_kme[paleturquoise_keep,])
write.table(rownames(paleturquoise_kme),file = "09.paleturquoise_all.csv",sep = "\t",quote = F,row.names = F,col.names=F)
#write.table(paleturquoise_gene,file = "08.paleturquoise_hub.csv",sep = "\t",quote = F,row.names = F,col.names=F)
paleturquoise_gene1 <- rownames(paleturquoise_kme) %>% as.data.frame()   #5111

##red
column = match("red", modNames);
moduleGenes = moduleColors=="red";
#red_keep = abs(kME[moduleGenes, column])>0.8&abs(geneTraitSignificance[moduleGenes, 1]>0.2) >0.2
red_kme<-kME[moduleGenes, ]
#red_gene<-rownames(red_kme[red_keep,])
write.table(rownames(red_kme),file = "09.red_all.csv",sep = "\t",quote = F,row.names = F,col.names=F)
#write.table(red_gene,file = "08.red_hub.csv",sep = "\t",quote = F,row.names = F,col.names=F)
red_gene1 <- rownames(red_kme) %>% as.data.frame()   #5111

##magenta
column = match("magenta", modNames);
moduleGenes = moduleColors=="magenta";
#magenta_keep = abs(kME[moduleGenes, column])>0.8&abs(geneTraitSignificance[moduleGenes, 1]>0.2) >0.2
magenta_kme<-kME[moduleGenes, ]
#magenta_gene<-rownames(magenta_kme[magenta_keep,])
write.table(rownames(magenta_kme),file = "09.magenta_all.csv",sep = "\t",quote = F,row.names = F,col.names=F)
#write.table(magenta_gene,file = "08.magenta_hub.csv",sep = "\t",quote = F,row.names = F,col.names=F)
magenta_gene1 <- rownames(magenta_kme) %>% as.data.frame()   #5111

##blue
column = match("blue", modNames);
moduleGenes = moduleColors=="blue";
#blue_keep = abs(kME[moduleGenes, column])>0.8&abs(geneTraitSignificance[moduleGenes, 1]>0.2) >0.2
blue_kme<-kME[moduleGenes, ]
#blue_gene<-rownames(blue_kme[blue_keep,])
write.table(rownames(blue_kme),file = "09.blue_all.csv",sep = "\t",quote = F,row.names = F,col.names=F)
#write.table(blue_gene,file = "08.blue_hub.csv",sep = "\t",quote = F,row.names = F,col.names=F)
blue_gene1 <- rownames(blue_kme) %>% as.data.frame()   #5111



# model1<-rbind(darkturquoise_gene1,turquoise_gene1,darkgrey_gene1,brown_gene1,darkred_gene1,
#              green_gene1,orange_gene1,purple_gene1,saddlebrown_gene1,midnightblue_gene1,
#              pink_gene1,paleturquoise_gene1,red_gene1,magenta_gene1,blue_gene1)
# colnames(model1)<-'gene'
# write.csv(model1,file = "10.model1.csv",quote = F,row.names = F)  #13230

model1<-rbind(darkgrey_gene1,darkturquoise_gene1,orange_gene1,
              turquoise_gene1,saddlebrown_gene1,pink_gene1)
colnames(model1)<-'gene'
write.csv(model1,file = "10.model1.csv",quote = F,row.names = F)  #6621


save.image('all-wgcna.Rdata')
#load('all-wgcna.Rdata')
