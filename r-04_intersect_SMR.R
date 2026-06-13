rm(list = ls())
setwd("/data2//project/18.KXF2025021402/")
if (! dir.exists("./04_intersect_SMR")){
  dir.create("./04_intersect_SMR")
}
setwd("./04_intersect_SMR")

gene1 <- read.csv('../04_SMR/results_eqtl/SMR_eqtl.csv')
gene3 <- read.csv('../04_SMR/results_mqtl/SMR_mqtl.csv')
gene3 <- gene3 %>% separate_rows(Gene, sep = ";")
gene <- read.csv('../03_intersect/02.genes.csv')
gene3 <- subset(gene3,Gene %in% gene$x)
length(unique(gene3$Gene))  #94

library(VennDiagram)
venn_list<-list(gene1=gene1$SYMBOL,
                gene3=gene3$Gene
)
venn.plot <-venn.diagram(venn_list,  filename = NULL ,
                         force.unique = T,     #去重
                         print.mode = c("percent", "raw"),
                         fill = c("#ea9c9d","#abddff"), alpha = 0.6,#,"#ffe788"
                         col = FALSE,
                         cex = 1.2,                                        #数字大小
                         cat.fontface = "bold",                            #标签字体加粗
                         cat.col = c("#ea9c9d","#005496"),     #根据相应颜色改变标签颜色,"#D55E00"
                         category.names = c('eQTL','mQTL'),     #标签名字'pQTL',
                         #fontfamily = 'serif',
                         cat.pos = c(20,-20),
                         cat.cex = 1.3,                                    ##标签字体大小
                         cat.fontfamily = 'serif',
                         margin = 0.1,
                         scaled =FALSE
)

inter <- get.venn.partitions(venn_list)
#将venn.plot通过grid.draw画到pdf文件中
pdf("01.Shared_genes.pdf")
grid.draw(venn.plot)
dev.off()

venn.diagram(venn_list, filename = '01.Shared_genes.png', imagetype = 'png',
             fill = c("#ea9c9d","#abddff"), alpha = 0.6,#,"#ffe788"
             col = FALSE,
             cat.fontface = "bold",
             cex = 1.2,
             force.unique = T,
             cat.col = c("#ea9c9d","#005496"),#,"#D55E00"
             category.names = c('eQTL','mQTL'),#标签名字'pQTL',
             print.mode = c("percent", "raw"),
             fontfamily = 'serif',
             cat.pos = c(20,-20),
             cat.cex = 1.3,
             #cat.fontfamily = 'serif',
             margin = 0.1,
             scaled =FALSE)
inter <- get.venn.partitions(venn_list)
for (i in 1:nrow(inter)) inter[i,'values'] <- paste(inter[[i,'..values..']], collapse = ', ')
#paste函数将向量转化为字符串；collapse设置分隔向量元素的符号
Candidate_genes<-inter[1,]$..values.. $`1`
write.csv(Candidate_genes,'02.Shared_genes.csv',quote = F,row.names = F)
