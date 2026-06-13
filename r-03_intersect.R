rm(list = ls())
setwd('/data2//project/18.KXF2025021402/')
if (! dir.exists("./03_intersect")){
  dir.create("./03_intersect")
}
setwd("./03_intersect")

gene1 <- read.csv('../01_DEG_GSE51588/02.DEG_sig.csv')
gene2 <- read.csv("../02_WGCNA/10.model1.csv")
#gene3 <- read.csv('../00_rawdata/JAK-STAT.csv')

library(VennDiagram)
venn_list<-list(gene1=gene1$X,
                gene2=gene2$gene
)
venn.plot <-venn.diagram(venn_list,  filename = NULL ,
                         force.unique = T,     #去重
                         print.mode = c("percent", "raw"),
                         fill = c('#99CC33','#FF7F00'), alpha = 0.6,
                         col = FALSE,
                         cex = 1.2,                                        #数字大小
                         cat.fontface = "bold",                            #标签字体加粗
                         cat.col = c('#99CC33','#FF7F00'),     #根据相应颜色改变标签颜色
                         category.names = c('DEGs','Models'),     #标签名字
                         #fontfamily = 'serif',
                         cat.pos = c(20,-20),
                         cat.cex = 1.3,                                    ##标签字体大小
                         #cat.fontfamily = 'serif',
                         margin = 0.1,
                         scaled =FALSE
)

inter <- get.venn.partitions(venn_list)
#将venn.plot通过grid.draw画到pdf文件中
pdf("01.genes.pdf")
grid.draw(venn.plot)
dev.off()

venn.diagram(venn_list, filename = '01.genes.png', imagetype = 'png',
             fill = c('#99CC33','#FF7F00'), alpha = 0.6,
             col = FALSE,
             cat.fontface = "bold",
             cex = 1,
             force.unique = T,
             cat.col = c('#99CC33','#FF7F00'),
             category.names = c('DEGs','Models'),#标签名字
             print.mode = c("percent", "raw"),
             #fontfamily = 'serif',
             cat.pos = c(20,-20),
             cat.cex = 1,
             #cat.fontfamily = 'serif',
             margin = 0.1,
             scaled =FALSE)
inter <- get.venn.partitions(venn_list)
for (i in 1:nrow(inter)) inter[i,'values'] <- paste(inter[[i,'..values..']], collapse = ', ')
#paste函数将向量转化为字符串；collapse设置分隔向量元素的符号
Candidate_genes<-inter[1,]$..values.. $`1`
write.csv(Candidate_genes,'02.genes.csv',quote = F,row.names = F)

library(clusterProfiler)
gene_transform <- bitr(Candidate_genes,
                       fromType = "SYMBOL",
                       toType = c("ENTREZID",'ENSEMBL'),
                       OrgDb = "org.Hs.eg.db")
gene_transform <- na.omit(gene_transform)
write.csv(gene_transform,'03.gene_transform.csv',quote = F,row.names = F)





# gene1 <- read.csv('../01_DEG_GSE51588/02.DEG_sig.csv')
# #gene2 <- read.csv("../02_WGCNA/10.model.csv")
# gene3 <- read.csv('../00_rawdata/JAK-STAT.csv')
# 
# library(VennDiagram)
# venn_list<-list(gene1=gene1$X,
#                 gene3=gene3$gene
# )
# venn.plot <-venn.diagram(venn_list,  filename = NULL ,
#                          force.unique = T,     #去重
#                          print.mode = c("percent", "raw"),
#                          fill = c('#99CC33','#FF7F00'), alpha = 0.6,
#                          col = FALSE,
#                          cex = 1.2,                                        #数字大小
#                          cat.fontface = "bold",                            #标签字体加粗
#                          cat.col = c('#99CC33','#FF7F00'),     #根据相应颜色改变标签颜色
#                          category.names = c('DEGs','JAK-STATs'),     #标签名字
#                          #fontfamily = 'serif',
#                          cat.pos = c(-20,20),
#                          cat.cex = 1.3,                                    ##标签字体大小
#                          #cat.fontfamily = 'serif',
#                          margin = 0.1,
#                          scaled =FALSE
# )
# 
# inter <- get.venn.partitions(venn_list)
# #将venn.plot通过grid.draw画到pdf文件中
# pdf("04.genes.pdf")
# grid.draw(venn.plot)
# dev.off()
# 
# venn.diagram(venn_list, filename = '04.genes.png', imagetype = 'png',
#              fill = c('#99CC33','#FF7F00'), alpha = 0.6,
#              col = FALSE,
#              cat.fontface = "bold",
#              cex = 1,
#              force.unique = T,
#              cat.col = c('#99CC33','#FF7F00'),
#              category.names = c('DEGs','JAK-STATs'),#标签名字
#              print.mode = c("percent", "raw"),
#              #fontfamily = 'serif',
#              #cat.pos = c(20,-20),
#              cat.cex = 1,
#              #cat.fontfamily = 'serif',
#              margin = 0.1,
#              scaled =FALSE)
# inter <- get.venn.partitions(venn_list)
# for (i in 1:nrow(inter)) inter[i,'values'] <- paste(inter[[i,'..values..']], collapse = ', ')
# #paste函数将向量转化为字符串；collapse设置分隔向量元素的符号
# Candidate_genes<-inter[1,]$..values.. $`1`
# write.csv(Candidate_genes,'05.genes.csv',quote = F,row.names = F)
# 
# library(clusterProfiler)
# gene_transform <- bitr(Candidate_genes,
#                        fromType = "SYMBOL",
#                        toType = c("ENTREZID",'ENSEMBL'),
#                        OrgDb = "org.Hs.eg.db")
# gene_transform <- na.omit(gene_transform)
# write.csv(gene_transform,'06.gene_transform.csv',quote = F,row.names = F)
# 
# 
