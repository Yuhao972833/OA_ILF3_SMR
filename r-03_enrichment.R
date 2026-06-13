rm(list = ls())
setwd('/data2//project/18.KXF2025021402/')
if (!dir.exists("03_enrichment")) {dir.create("03_enrichment")}
setwd("03_enrichment")

library(clusterProfiler)
library(org.Hs.eg.db)
library(enrichplot)
library(ggplot2)
library(GOplot)
library(Rgraphviz)
library(ggnewscale)
library(DOSE)
library(dplyr)
library(tidyverse)
library(data.table)
library(ggraph)
library(tidygraph)
library(stringr)
library(ComplexHeatmap)

# charset -----------------------------------------------------------------
go.circ = 1
kegg.circ = 1
kegg.buble = 1
kegg.chord = 1
# load('../00_rawdat/00_temp/enrich.Rdata')

# dat prepare -------------------------------------------------------------
enrich_ID <- read.csv("../03_intersect/02.genes.csv")
# enrich_ID <- readRDS("../00_rawdat/00_temp/rsult.sig1.rds")[[20]]
select_DERNA <- read.csv("../01_DEG_GSE51588/02.DEG_sig.csv",row.names = 1)#  
# grep('',colnames(select_DERNA))
if(str_detect(colnames(select_DERNA)[1],'logFC')){
  colnames(select_DERNA)[1] <- 'log2FoldChange'
}
gene_symbol <- clusterProfiler::bitr(
  geneID = enrich_ID$x,
  fromType = "SYMBOL",
  toType = "ENTREZID",
  OrgDb = "org.Hs.eg.db")
library(clusterProfiler)

enrich_go <- enrichGO(gene = gene_symbol[,2],
                      OrgDb = org.Hs.eg.db,
                      keyType = "ENTREZID",
                      ont = "ALL",
                      pAdjustMethod = "fdr",
                      pvalueCutoff = 1,
                      qvalueCutoff = 1,
                      readable = TRUE)
GO_ALL <- enrich_go@result
GO_ALL <- mutate(GO_ALL, richFactor = Count / as.numeric(sub("/\\d+", "", BgRatio)))
if(median(GO_ALL$richFactor) < 0.1){GO_ALL$richFactor<- GO_ALL$richFactor*10}

GO_ALL <- GO_ALL[GO_ALL$pvalue < 0.05,]
BP <- GO_ALL[GO_ALL$ONTOLOGY=='BP', ]
BP <- BP[order(BP$pvalue,decreasing = F),]
CC <- GO_ALL[GO_ALL$ONTOLOGY=='CC', ]
CC <- CC[order(CC$pvalue,decreasing = F),]
MF <- GO_ALL[GO_ALL$ONTOLOGY=='MF', ]
MF <- MF[order(MF$pvalue,decreasing = F),]
paste0("得到",dim(GO_ALL)[[1]],"个结果，其中",dim(BP)[[1]],"个生物学过程，",dim(CC)[[1]],"个细胞组分，",dim(MF)[[1]],"个分子功能")
write.csv(GO_ALL,file = "00.go_ALL.csv",row.names = F)
write.csv(as.data.frame(BP), '00.GO_BP.csv', row.names = FALSE)
write.csv(as.data.frame(CC), '00.GO_CC.csv', row.names = FALSE)
write.csv(as.data.frame(MF), '00.GO_MF.csv', row.names = FALSE)

display_number = c(5, 5, 5)
ego_result_BP <- as.data.frame(BP)[1:display_number[1], ]
ego_result_CC <- as.data.frame(CC)[1:display_number[2], ]
ego_result_MF <- as.data.frame(MF)[1:display_number[3], ]
paste0(ego_result_BP$Description,collapse = "（）；")
paste0(ego_result_CC$Description,collapse = "（）；")
paste0(ego_result_MF$Description,collapse = "（）；")
# col1 <- c("#8DA0CB","#A6D854","#FFD92F","#E5C494","#E78AC3","#8DD3C7")
# col2 <- c("#CCEBC5","#FFED6F","#BC80BD","#1B9E77","#7570B3","#D95F02")
# col3 <- c("#e5ce81","#ea9c9d","#f47720","#606f8a","#459943","#bdc3d2")

col1 <- c(
  "#F0E68C","#D2B48C","#8B4513","#6A5ACD","#4B0082","#00008B","#1E90FF",
  "#4169E1","#6495ED","#ADD8E6","#87CEEB","#AFEEEE","#E6E6FA","#D8BFD8",
  "#DDA0DD","#BA55D3","#9370DB","#8A2BE2","#9400D3","#FF69B4","#FFC0CB","#DA70D6",
  "#FFB6C1","#FFD700","#FFA500","#FF8C00","#FF4500","#CD5C5C"
)
col2 <- c(
  "#E51C23","#F44336","#FFC107","#FF9800","#9C27B0","#3F51B5","#2196F3","#4CAF50",
  "#FFEB3B","#FF5722","#795548","#9E9E9E","#FFCDD2","#D32F2F",
  "#F57C00","#E91E63","#673AB7","#03A9F4","#00BCD4","#8BC34A","#CDDC39","#FF9800",
  "#FF5722","#795548","#9E9E9E","#FFCDD2"
)
col3 <- c("#FF4500","#FF6347","#FFA07A","#FFD700","#D2691E","#F0E68C",
             "#FFE4B5","#CD5C5C","#8B4513","#A0522D","#DAA520","#FFC0CB","#800080",
             "#9370DB","#DDA0DD", "#7FFFD4","#00CED1","#AFEEEE",
             "#E0FFFF","#F0F8FF","#ADD8E6","#6495ED","#4169E1","#0000FF",
             "#00008B","#008000")

Col1 <- sample(col1,1)
Col2 <- sample(col2,1)
Col3 <- sample(col3,1)
#GO柱状图-合并
if(T){
  go_enrich_df <- data.frame(
    ID=c(ego_result_BP$ID, ego_result_CC$ID, ego_result_MF$ID),
    Description=c(ego_result_BP$Description,ego_result_CC$Description,ego_result_MF$Description),
    GeneNumber=c(ego_result_BP$Count, ego_result_CC$Count, ego_result_MF$Count),
    type=factor(c(rep("BP:biological process", display_number[1]), 
                  rep("CC:cellular component", display_number[2]),
                  rep("MF:molecular function", display_number[3])), 
                levels=c("BP:biological process", "CC:cellular component","MF:molecular function" )))
  go_enrich_df$type_order=factor(rev(as.integer(rownames(go_enrich_df))),labels=rev(go_enrich_df$Description))
  COLS <- c(Col1, Col2,Col3)
  
  p <- ggplot(data=go_enrich_df, aes(x=type_order,y=GeneNumber, fill=type)) + #横纵轴取值
    geom_bar(stat="identity", width=0.8) + #柱状图的宽度，可以自己设置
    scale_fill_manual(values = COLS) + ###颜色
    coord_flip() + ##这一步是让柱状图横过来，不加的话柱状图是竖着的
    xlab("GO term") + 
    ylab("Gene Number") + 
    labs(title = "GO Terms")+
    theme_bw()+theme(
      legend.background = element_rect(fill = "white", color = "black", size = 0.2),
      legend.text = element_text(face="bold",color="black",family = "Times",size=12),
      plot.title = element_text(hjust = 0.5, face = "bold",color = "black",family = "Times",size = 18),
      axis.text.x = element_text(face = "bold",color = "black",size = 14),
      axis.text.y = element_text(face = "bold",color = "black",size = 14),
      axis.title.x = element_text(face = "bold",color = "black",family = "Times",size = 18),
      axis.title.y = element_text(face = "bold",color = "black",family = "Times",size = 18),
      plot.subtitle = element_text(hjust = 0.5,family = "Times", size = 14, face = "italic", colour = "black")
    )+scale_x_discrete(labels=function(x) str_wrap(x, width=40))
  pdf("01.go_barplot.pdf", width = 12, height = 8,family = "Times")
  print(p)
  dev.off()
  png("01.go_barplot.png", width = 12, height = 8,res = 600,units = 'in',family = "Times")
  print(p)
  dev.off()
} 
# circ
if(go.circ == 1){
  go_tem <- rbind(ego_result_BP,ego_result_CC,ego_result_MF)
  go <-  data.frame(Category = go_tem[,'ONTOLOGY'],ID = go_tem[,'ID'],Term = go_tem[,'Description'], 
                    Genes = gsub("/", ", ", go_tem[,'geneID']), adj_pval = go_tem[,'pvalue'])
  genelist <- data.frame(ID = rownames(select_DERNA), logFC = select_DERNA$log2FoldChange)
  row.names(genelist)=genelist[,1]
  library(GOplot)
  circ <- circle_dat(go, genelist)
  go_tem$pvalue <- -log10(go_tem$pvalue)
  go_enrich_df <- data.frame(
    category=go_tem$ONTOLOGY, 
    gene_num.min = 0,
    gene_num.max = max(go_tem$Count),
    gene_num.rich=go_tem$Count,
    "-log10.p" = go_tem$pvalue,
    up.regulated = 0,
    down.regulated = 0,
    rich.factor = go_tem$richFactor,
    Description=go_tem$ID)
  circ$sig <- ifelse(circ$logFC > 0,"up","down")
  tem1 <- go_enrich_df$Description
  i =1
  for(i in 1:15){
    x = tem1[i]
    circ1 <- circ[grep(x,circ$ID),]
    num1 <- nrow(circ1)
    tem2 <- as.data.frame(table(circ1$sig))
    if(nrow(tem2) == 2){
      go_enrich_df[match(x,go_enrich_df$Description),7] = table(circ1$sig)[[1]]
      go_enrich_df[match(x,go_enrich_df$Description),6] = table(circ1$sig)[[2]]
    }else if(tem2[1,1] == "up"){
      go_enrich_df[match(x,go_enrich_df$Description),6] = table(circ1$sig)[[1]]
    }else{go_enrich_df[match(x,go_enrich_df$Description),7] = table(circ1$sig)[[1]]}
  }
  
  go_enrich_df$Description <- factor(go_enrich_df$Description, levels = go_enrich_df$Description)
  rownames(go_enrich_df) <- go_enrich_df$Description
  pdf(file = paste0("02.GOcirclize_plot.pdf"),width = 12,height = 6,family = "Times")
  a <- dev.cur()   
  png(file = paste0("02.GOcirclize_plot.png"),width= 12, height= 6, units="in", res=300,family = "Times")
  dev.control("enable")
  par(mar = c(2,2,2,2),cex=1,family="Times")
  circle_size = unit(1, 'snpc')
  #加载 circlize 包
  library(circlize)
  ##整体布局
  circos.par(gap.degree = 2, start.degree = 90)
  ##第一圈，绘制 ko
  plot_data <- go_enrich_df[c('Description', 'gene_num.min', 'gene_num.max')]  #选择作图数据集，定义了 ko 区块的基因总数量范围
  ko_color <- c(rep(Col1, 5), rep(Col2, 5), rep(Col3, 5))  #定义分组颜色
  circos.genomicInitialize(plot_data, plotType = NULL, major.by = 1)  #一个总布局
  circos.track(
    ylim = c(0, 1), track.height = 0.05, bg.border = NA, bg.col = ko_color,  #圈图的高度、颜色等设置
    panel.fun = function(x, y) {
      ylim = get.cell.meta.data('ycenter')  #ylim、xlim 用于指定 ko id 文字标签添加的合适坐标
      xlim = get.cell.meta.data('xcenter')
      sector.name = get.cell.meta.data('sector.index')  #sector.name 用于提取 ko id 名称
      circos.axis(h = 'top', labels.cex = 0.4, major.tick.percentage = 0.4, labels.niceFacing = FALSE)  #绘制外周的刻度线
      circos.text(xlim, ylim, sector.name, cex = 0.4, niceFacing = FALSE)  #将 ko id 文字标签添加在图中指定位置处
    } )
  colnames(go_enrich_df)[5] <- c("-log10(pvalue)")
  ##第二圈，绘制富集的基因和富集 p 值
  plot_data <- go_enrich_df[c('Description', 'gene_num.min', 'gene_num.rich', '-log10(pvalue)')]
  label_data <- go_enrich_df['gene_num.rich'] 
  p_max <- round(max(go_enrich_df$`-log10(pvalue)`)) + 1 
  colorsChoice <- colorRampPalette(c('white','#4393C3'))
  color_assign <- colorRamp2(breaks = 0:p_max, col = colorsChoice(p_max + 1))
  circos.genomicTrackPlotRegion(
    plot_data, track.height = 0.08, bg.border = NA, stack = TRUE,  #圈图的高度、颜色等设置
    panel.fun = function(region, value, ...) {
      circos.genomicRect(region, value, col = color_assign(value[[1]]), border = NA, ...)  #区块的长度反映了富集基因的数量，颜色与 p 值有关
      ylim = get.cell.meta.data('ycenter')  #同上文，ylim、xlim、sector.name 等用于指定文字标签（富集基因数量）添加的合适坐标
      xlim = label_data[get.cell.meta.data('sector.index'),1] / 2
      sector.name = label_data[get.cell.meta.data('sector.index'),1]
      circos.text(xlim, ylim, sector.name, cex = 0.3, niceFacing = FALSE)  #将文字标签添（富集基因数量）加在图中指定位置处
    } )
  
  go_enrich_df$all.regulated <- go_enrich_df$up.regulated + go_enrich_df$down.regulated
  go_enrich_df$up.proportion <- go_enrich_df$up.regulated / go_enrich_df$all.regulated
  go_enrich_df$down.proportion <- go_enrich_df$down.regulated / go_enrich_df$all.regulated
  go_enrich_df$up <- go_enrich_df$up.proportion * go_enrich_df$gene_num.max
  plot_data_up <- go_enrich_df[c('Description', 'gene_num.min', 'up')]
  names(plot_data_up) <- c('Description', 'start', 'end')
  plot_data_up$type <- 1  
  go_enrich_df$down <- go_enrich_df$down.proportion * go_enrich_df$gene_num.max + go_enrich_df$up
  plot_data_down <- go_enrich_df[c('Description', 'up', 'down')]
  names(plot_data_down) <- c('Description', 'start', 'end')
  plot_data_down$type <- 2  
  
  plot_data <- rbind(plot_data_up, plot_data_down)
  label_data <- go_enrich_df[c('up', 'down', 'up.regulated', 'down.regulated')]
  color_assign <- colorRamp2(breaks = c(1, 2), col = c('#FDDBC7', '#9ACD32'))
  circos.genomicTrackPlotRegion(
    plot_data, track.height = 0.08, bg.border = NA, stack = TRUE,  #圈图的高度、颜色等设置
    panel.fun = function(region, value, ...) {
      circos.genomicRect(region, value, col = color_assign(value[[1]]), border = NA, ...)  #这里紫色代表上调基因，蓝色代表下调基因，区块的长度反映了上下调基因的相对占比
      ylim = get.cell.meta.data('cell.bottom.radius') - 0.5  #同上文，ylim、xlim、sector.name 等用于指定文字标签（上调基因数量）添加的合适坐标
      xlim = label_data[get.cell.meta.data('sector.index'),1] / 2
      sector.name = label_data[get.cell.meta.data('sector.index'),3]
      circos.text(xlim, ylim, sector.name, cex = 0.4, niceFacing = FALSE)  #将文字标签（上调基因数量）添加在图中指定位置处
      xlim = (label_data[get.cell.meta.data('sector.index'),2]+label_data[get.cell.meta.data('sector.index'),1]) / 2
      sector.name = label_data[get.cell.meta.data('sector.index'),4]
      circos.text(xlim, ylim, sector.name, cex = 0.4, niceFacing = FALSE)  #类似的操作，将下调基因数量的标签也添加在图中
    } )
  plot_data <- go_enrich_df[c('Description', 'gene_num.min', 'gene_num.max', 'rich.factor')]
  label_data <- go_enrich_df['category']
  color_assign <- c('BP' = Col1, 'CC' = Col2, 'MF' = Col3)
  circos.genomicTrack(
    plot_data, ylim = c(0, max(plot_data$rich.factor)), track.height = 0.3, bg.col = 'gray95', bg.border = NA,  #圈图的高度、颜色等设置
    panel.fun = function(region, value, ...) {
      sector.name = get.cell.meta.data('sector.index')
      circos.genomicRect(region, value, col = color_assign[label_data[sector.name,1]], border = NA, ytop.column = 1, ybottom = 0, ...)  #绘制矩形区块，高度代表富集得分，颜色代表 ko 的分类
      circos.lines(c(0, max(region)), c(0.05, 0.05), col = 'gray', lwd = 0.3) 
    } )
  circos.clear()
  category_legend <- Legend(
    labels = c("BP:biological process", "CC:cellular component","MF:molecular function" ),
    type = 'points', pch = NA, background = c(Col1,Col2,Col3), 
    labels_gp = gpar(fontsize = 8), grid_height = unit(0.5, 'cm'), grid_width = unit(0.5, 'cm'))
  updown_legend <- Legend(
    labels = c('Up-regulated', 'Down-regulated'), 
    type = 'points', pch = NA, background = c('#FDDBC7', '#9ACD32'), 
    labels_gp = gpar(fontsize = 8), grid_height = unit(0.5, 'cm'), grid_width = unit(0.5, 'cm'))
  pvalue_legend <- Legend(
    col_fun = colorRamp2(round(seq(0, p_max, length.out = 6), 0), 
                         colorRampPalette(c('white','#4393C3'))(6)),
    legend_height = unit(3, 'cm'), labels_gp = gpar(fontsize = 8), 
    title_gp = gpar(fontsize = 9), title_position = 'topleft', title = '-Log10(pvalue)')
  
  lgd_list_vertical <- packLegend(updown_legend, pvalue_legend)
  pushViewport(viewport(x = 0.85, y = 0.5))
  grid.draw(lgd_list_vertical)
  upViewport()
  lgd_list_vertical <- packLegend(category_legend)
  pushViewport(viewport(x = 0.5, y = 0.5))
  grid.draw(lgd_list_vertical)
  upViewport()
  dev.copy(which = a) 
  dev.off()
  dev.off()
}

# go_tem <- rbind(ego_result_BP,ego_result_CC,ego_result_MF)
# library(tidyverse)
# df <- go_tem[,c('ONTOLOGY','Description','geneID','Count','pvalue')] %>% 
#   filter(ONTOLOGY %in% c("BP","CC","MF")) %>%
#   mutate(`-log10(pvalue)`=-log10(pvalue)) %>%
#   arrange(ONTOLOGY,desc(`-log10(pvalue)`))
# 
# df1 <- df
# new_df <- data.frame()
# columns <- names(df1)
# 
# for (i in 1:nrow(df1)) {
#   current_row <- df1[i, ]
#   new_row <- as.data.frame(matrix(NA, nrow = 1, ncol = length(columns)))
#   colnames(new_row) <- columns
#   new_df <- rbind(new_df, current_row, new_row)
# }
# 
# new_df <- new_df %>% 
#   mutate(id=as.character(row_number()),
#          col=case_when(ONTOLOGY=="BP" ~ "#7294D4",
#                        ONTOLOGY=="CC" ~ "#00A08A",
#                        ONTOLOGY=="MF" ~ "#F98400",
#                        TRUE ~ "white"))
# 
# new_df$id <- factor(new_df$id,levels = new_df$id %>% rev())
# col_mapping <- new_df[,c('id','col')] %>% deframe()
# 
# replace_fifth_slash <- function(text) {
#   parts <- str_split(text, "/")[[1]]
#   if (length(parts) > 13) {
#     parts[14] <- paste0("\n", parts[14])
#   }
#   return(paste(parts, collapse = "/"))
# }
# 
# new_df <- new_df %>%
#   mutate(geneID = sapply(geneID, replace_fifth_slash))
# colnames(new_df)
# p <- ggplot(new_df,aes(`-log10(pvalue)`,id))+
#   geom_bar(stat = "identity",aes(fill=ONTOLOGY),
#            show.legend = F)+
#   geom_text(data=new_df %>% drop_na(),
#             aes(label=Count),vjust=0.5,hjust=0,size=3)+
#   geom_text(data=new_df %>% drop_na() %>% filter(Count <= 13),
#             aes(x=0.01,label=geneID,color=ONTOLOGY),
#             vjust=0.5,hjust=0,size=3,nudge_y =-1,show.legend = F)+
#   geom_text(data=new_df %>% drop_na() %>% filter(Count > 13),
#             aes(x=0.01,label=geneID,color=ONTOLOGY),
#             vjust=0.5,hjust=0,size=3,nudge_y =-1.5
#             ,show.legend = F)+
#   scale_x_continuous(expand= expansion(mult = c(0,0.05)))+
#   scale_y_discrete(label=new_df$Description %>% rev())+
#   scale_fill_manual(values = c("#7294D4","#00A08A","#F98400"),
#                     na.translate = FALSE)+
#   scale_color_manual(values = c("#7294D4","#00A08A","#F98400"))+
#   labs(y=NULL)+
#   coord_cartesian(clip = "off")+
#   theme(axis.text.y=element_text(color=rev(col_mapping)),
#         axis.ticks.y=element_blank(),
#         panel.background = element_blank(),
#         axis.line.x=element_line(color="black"),
#         plot.margin=unit(c(0.5,0.5,0.5,0.5),unit="cm"))+
#   annotate(geom="rect",xmin=-0.12,xmax=-0.01,ymin=0.2,ymax=11,
#            fill="#F98400",alpha=0.6)+
#   annotate(geom="rect",xmin=-0.12,xmax=-0.01,ymin=11,ymax=21,
#            fill="#00A08A",alpha=0.6)+
#   annotate(geom="rect",xmin=-0.12,xmax=-0.01,ymin=21,ymax=31,
#            fill="#7294D4",alpha=0.6)+
#   annotate(geom="text",x=-0.065,y=25.5,label="BP",size=3,color="black",
#            angle=90,fontface="bold")+
#   annotate(geom="text",x=-0.065,y=15.5,label="CC",size=3,color="black",
#            angle=90,fontface="bold")+
#   annotate(geom="text",x=-0.065,y=5.5,label="MF",size=3,color="black",
#            angle=90,fontface="bold")
# pdf("06.go_barplot.pdf", width = 10, height = 6,family = "Times")
# p
# dev.off()
# png("06.go_barplot.png", width = 10, height = 6,res = 600,units = 'in',family = "Times")
# p
# dev.off()

# _KEGG
library(clusterProfiler)
library(stringr)
library(ComplexHeatmap)
options(stringsAsFactors = F)
gene_symbol <- clusterProfiler::bitr(
  geneID = enrich_ID$x,
  fromType = "SYMBOL",
  toType = "ENTREZID",
  OrgDb = "org.Hs.eg.db")
KEGG <- enrichKEGG( gene = gene_symbol$ENTREZID,#基因列表
                    organism = "hsa",  #物种
                    keyType = "kegg",  #
                    minGSSize = 1,
                    maxGSSize = 500,
                    pvalueCutoff = 1,
                    pAdjustMethod = "BH",
                    qvalueCutoff = 0.9
)
KEGG <- setReadable(KEGG, OrgDb = org.Hs.eg.db, keyType="ENTREZID")
kegg_result <- KEGG@result
kegg_result <- mutate(kegg_result, richFactor = Count / as.numeric(sub("/\\d+", "", BgRatio)))

if(median(kegg_result$richFactor) < 0.1){kegg_result$richFactor<- kegg_result$richFactor*10}
hh <- as.data.frame(kegg_result)
rownames(hh) <- 1:nrow(hh)
hh <- hh[hh$pvalue <= 0.05,]
dim(hh)#10
hh <- hh[order(hh$pvalue,decreasing = F),]
write.csv(hh, file = "00.KEGG.csv")

rownames(hh) <- 1:nrow(hh)
hh$order=factor(rev(as.integer(rownames(hh))),labels = rev(hh$Description))
kk <- hh[c(1:10),] 
paste0(kk$Description,collapse = "（）；")
if(kegg.circ == 1){
  go <-  data.frame(Category = "KEGG",ID = kk[,'ID'],Term = kk[,'Description'], 
                    Genes = gsub("/", ", ", kk[,'geneID']), adj_pval = kk[,'pvalue'])
  
  genelist <- data.frame(ID = rownames(select_DERNA), logFC = select_DERNA$log2FoldChange)
  row.names(genelist)=genelist[,1]
  library(GOplot)
  circ <- circle_dat(go, genelist)
  kk$pvalue <- -log10(kk$pvalue)
  go_enrich_df <- data.frame(
    category="KEGG", 
    gene_num.min = 0,
    gene_num.max = max(kegg_result$Count),
    gene_num.rich=kk$Count,
    "-log10.p" = kk$pvalue,
    up.regulated = 0,
    down.regulated = 0,
    rich.factor = kk$richFactor,
    Description=kk$ID)
  circ$sig <- ifelse(circ$logFC > 0,"up","down")
  tem1 <- go_enrich_df$Description
  for(i in 1:10){
    x = tem1[i]
    circ1 <- circ[grep(x,circ$ID),]
    num1 <- nrow(circ1)
    tem2 <- as.data.frame(table(circ1$sig))
    if(nrow(tem2) == 2){
      go_enrich_df[match(x,go_enrich_df$Description),7] = table(circ1$sig)[[1]]
      go_enrich_df[match(x,go_enrich_df$Description),6] = table(circ1$sig)[[2]]
    }else if(tem2[1,1] == "up"){
      go_enrich_df[match(x,go_enrich_df$Description),6] = table(circ1$sig)[[1]]
    }else{
      go_enrich_df[match(x,go_enrich_df$Description),7] = table(circ1$sig)[[1]]}
  }
  
  go_enrich_df$Description <- factor(go_enrich_df$Description, levels = go_enrich_df$Description)
  rownames(go_enrich_df) <- go_enrich_df$Description
  library(ggplot2)
  pdf(file = paste0("06.KEGG_cic.pdf"),width = 13,height = 6,family = "Times")
  a <- dev.cur()   
  png(file = paste0("06.KEGG_cic.png"),width= 13, height= 6, units="in", res=300,family = "Times")
  dev.control("enable")
  par(family="Times")
  circle_size = unit(1, 'snpc')
  library(circlize)
  kegg.color <- sample(col1,1)
  circos.par(gap.degree = 2, start.degree = 90)
  plot_data <- go_enrich_df[c('Description', 'gene_num.min', 'gene_num.max')]  #选择作图数据集，定义了 ko 区块的基因总数量范围
  ko_color <- c(rep(kegg.color, 15))  #定义分组颜色
  circos.genomicInitialize(plot_data, plotType = NULL, major.by = 1)  #一个总布局
  circos.track(
    ylim = c(0, 1), track.height = 0.05, bg.border = NA, bg.col = ko_color,  #圈图的高度、颜色等设置
    panel.fun = function(x, y) {
      ylim = get.cell.meta.data('ycenter')  #ylim、xlim 用于指定 ko id 文字标签添加的合适坐标
      xlim = get.cell.meta.data('xcenter')
      sector.name = get.cell.meta.data('sector.index')  #sector.name 用于提取 ko id 名称
      circos.axis(h = 'top', labels.cex = 0.6, major.tick.percentage = 0.4, labels.niceFacing = FALSE)  #绘制外周的刻度线
      circos.text(xlim, ylim, sector.name, cex = 0.6, niceFacing = FALSE)  #将 ko id 文字标签添加在图中指定位置处
    } )
  colnames(go_enrich_df)[5] <- c("-log10(pvalue)")
  plot_data <- go_enrich_df[c('Description', 'gene_num.min', 'gene_num.rich', '-log10(pvalue)')]  #选择作图数据集，包括富集基因数量以及 p 值等信息
  label_data <- go_enrich_df['gene_num.rich']  #标签数据集，仅便于作图时添加相应的文字标识用
  p_max <- round(max(go_enrich_df$`-log10(pvalue)`)) + 1  #定义一个 p 值的极值，以方便后续作图
  colorsChoice <- colorRampPalette(c('white','#4393C3'))  #这两句用于定义 p 值的渐变颜色
  color_assign <- colorRamp2(breaks = 0:p_max, col = colorsChoice(p_max + 1))
  
  circos.genomicTrackPlotRegion(
    plot_data, track.height = 0.08, bg.border = NA, stack = TRUE,  #圈图的高度、颜色等设置
    panel.fun = function(region, value, ...) {
      circos.genomicRect(region, value, col = color_assign(value[[1]]), border = NA, ...)  #区块的长度反映了富集基因的数量，颜色与 p 值有关
      ylim = get.cell.meta.data('ycenter')  #同上文，ylim、xlim、sector.name 等用于指定文字标签（富集基因数量）添加的合适坐标
      xlim = label_data[get.cell.meta.data('sector.index'),1] / 2
      sector.name = label_data[get.cell.meta.data('sector.index'),1]
      circos.text(xlim, ylim, sector.name, cex = 0.6, niceFacing = FALSE)  #将文字标签添（富集基因数量）加在图中指定位置处
    } )
  go_enrich_df$all.regulated <- go_enrich_df$up.regulated + go_enrich_df$down.regulated
  go_enrich_df$up.proportion <- go_enrich_df$up.regulated / go_enrich_df$all.regulated
  go_enrich_df$down.proportion <- go_enrich_df$down.regulated / go_enrich_df$all.regulated
  
  go_enrich_df$up <- go_enrich_df$up.proportion * go_enrich_df$gene_num.max
  plot_data_up <- go_enrich_df[c('Description', 'gene_num.min', 'up')]
  names(plot_data_up) <- c('Description', 'start', 'end')
  plot_data_up$type <- 1  #分配 1 指代上调基因
  
  go_enrich_df$down <- go_enrich_df$down.proportion * go_enrich_df$gene_num.max + go_enrich_df$up
  plot_data_down <- go_enrich_df[c('Description', 'up', 'down')]
  names(plot_data_down) <- c('Description', 'start', 'end')
  plot_data_down$type <- 2  #分配 2 指代下调基因
  
  plot_data <- rbind(plot_data_up, plot_data_down)
  label_data <- go_enrich_df[c('up', 'down', 'up.regulated', 'down.regulated')]
  color_assign <- colorRamp2(breaks = c(1, 2), col = c('#FDDBC7', '#9ACD32'))
  circos.genomicTrackPlotRegion(
    plot_data, track.height = 0.08, bg.border = NA, stack = TRUE,  #圈图的高度、颜色等设置
    panel.fun = function(region, value, ...) {
      circos.genomicRect(region, value, col = color_assign(value[[1]]), border = NA, ...)  #这里紫色代表上调基因，蓝色代表下调基因，区块的长度反映了上下调基因的相对占比
      ylim = get.cell.meta.data('cell.bottom.radius') - 0.5  #同上文，ylim、xlim、sector.name 等用于指定文字标签（上调基因数量）添加的合适坐标
      xlim = label_data[get.cell.meta.data('sector.index'),1] / 2
      sector.name = label_data[get.cell.meta.data('sector.index'),3]
      circos.text(xlim, ylim, sector.name, cex = 0.6, niceFacing = FALSE)  #将文字标签（上调基因数量）添加在图中指定位置处
      xlim = (label_data[get.cell.meta.data('sector.index'),2]+label_data[get.cell.meta.data('sector.index'),1]) / 2
      sector.name = label_data[get.cell.meta.data('sector.index'),4]
      circos.text(xlim, ylim, sector.name, cex = 0.6, niceFacing = FALSE)  #类似的操作，将下调基因数量的标签也添加在图中
    } )
  plot_data <- go_enrich_df[c('Description', 'gene_num.min', 'gene_num.max', 'rich.factor')]  #选择作图数据集，标准化后的富集得分
  label_data <- go_enrich_df['category']  #将通路的分类信息提取出，和下一句一起，便于作图时按分组分配颜色
  color_assign <- c('KEGG' = kegg.color)
  circos.genomicTrack(
    plot_data, ylim = c(0, max(plot_data$rich.factor)), track.height = 0.3, bg.col = 'gray95', bg.border = NA,  #圈图的高度、颜色等设置
    panel.fun = function(region, value, ...) {
      sector.name = get.cell.meta.data('sector.index')  #sector.name 用于提取 ko id 名称，并添加在下一句中匹配 ko 对应的高级分类，以分配颜色
      circos.genomicRect(region, value,col = color_assign[label_data[sector.name,1]], border = NA, ytop.column = 1, ybottom = 0, ...)  #绘制矩形区块，高度代表富集得分，颜色代表 ko 的分类
      circos.lines(c(0, max(region)), c(0.05, 0.05), col = 'gray', lwd = 0.3)  #可选在富集得分等于 0.5 的位置处添加一个灰线
    })
  circos.clear()
  category_legend <- Legend(
    labels = c("KEGG Pathway"),
    type = 'points', pch = NA, background = c(kegg.color), 
    labels_gp = gpar(fontsize = 8), grid_height = unit(0.5, 'cm'), grid_width = unit(0.5, 'cm'))
  updown_legend <- Legend(
    labels = c('Up-regulated', 'Down-regulated'), 
    type = 'points', pch = NA, background =c('#FDDBC7', '#9ACD32'), 
    labels_gp = gpar(fontsize = 8), grid_height = unit(0.5, 'cm'), grid_width = unit(0.5, 'cm'))
  pvalue_legend <- Legend(
    col_fun = colorRamp2(round(seq(0, p_max, length.out = 6), 0), 
                         colorRampPalette(c('white','#4393C3'))(6)),
    legend_height = unit(3, 'cm'), labels_gp = gpar(fontsize = 8), 
    title_gp = gpar(fontsize = 9), title_position = 'topleft', title = '-Log10(pvalue)')
  
  lgd_list_vertical <- packLegend(updown_legend, pvalue_legend)
  pushViewport(viewport(x = 0.85, y = 0.5))
  grid.draw(lgd_list_vertical)
  upViewport()
  lgd_list_vertical <- packLegend(category_legend)
  pushViewport(viewport(x = 0.5, y = 0.5))
  grid.draw(lgd_list_vertical)
  upViewport()
  dev.copy(which = a) 
  dev.off()
  dev.off()
}


if(kegg.buble == 1){
  kk <- hh[c(1:10),] 
  p2 <-  ggplot(kk,aes(y=order,x=Count))+
    geom_point(aes(size=Count,color= pvalue))+# 修改点的大小
    scale_x_continuous(breaks = seq(min(kk$Count), max(kk$Count), by = 1), # 设置x轴刻度为整数  
                       limits = c(min(kk$Count) - 0.5, max(kk$Count) + 0.5))+  #调整x轴范围
    scale_color_gradient(high="#EE0000B2",low = "#008B45B2")+
    labs(color=expression(pvalue,size="Count"), 
         x="Gene Number",y="Pathways",title="KEGG Enrichment")+
    theme_bw()+
    theme(
      legend.background = element_rect(fill = "white", color = "black", size = 0.2),
      legend.text = element_text(face="bold",color="black",family = "Times",size=14),
      plot.title = element_text(hjust = 0.5, face = "bold",color = "black",family = "Times",size = 18),
      axis.text.x = element_text(face = "bold",color = "black",size = 14),
      axis.text.y = element_text(face = "bold",color = "black",size = 14),
      axis.title.x = element_text(face = "bold",color = "black",family = "Times",size = 18),
      axis.title.y = element_text(face = "bold",color = "black",family = "Times",size = 18),
      plot.subtitle = element_text(hjust = 0.5,family = "Times", size = 14, face = "bold", colour = "black")
    )+scale_y_discrete(labels=function(x) str_wrap(x, width=40))
  pdf("04.KEGG_dot.pdf", width = 9, height = 8,family = "Times")
  print(p2)
  dev.off()
  png("04.KEGG_dot.png", width = 9, height = 8,res = 600,units = 'in',family = "Times")
  print(p2)
  dev.off()
}

save.image('enrich.Rdata')


# important segment -------------------------------------------------------
load('enrich.Rdata')
paste0("得到",dim(GO_ALL)[[1]],"个结果，其中",dim(BP)[[1]],"个生物学过程，",dim(CC)[[1]],"个细胞组分，",dim(MF)[[1]],"个分子功能")
paste0(ego_result_BP$Description,collapse = "（）、")
paste0(ego_result_CC$Description,collapse = "（）、")
paste0(ego_result_MF$Description,collapse = "（）、")
hh2 <- subset(hh,pvalue<0.05)
dim(hh2)
paste0(hh$Description[1:10],collapse = "（）、")


# [1] "得到508个结果，其中406个生物学过程，31个细胞组分，71个分子功能"
# > paste0(ego_result_BP$Description,collapse = "（）、")
# [1] "regulation of monoatomic ion transport（）、homophilic cell adhesion via plasma membrane adhesion molecules（）、acute-phase response（）、regulation of Wnt signaling pathway（）、regulation of neurogenesis"
# > paste0(ego_result_CC$Description,collapse = "（）、")
# [1] "tertiary granule membrane（）、cholinergic synapse（）、main axon（）、cell leading edge（）、apical part of cell"
# > paste0(ego_result_MF$Description,collapse = "（）、")
# [1] "hydrolase activity, acting on carbon-nitrogen (but not peptide) bonds, in cyclic amides（）、lipopeptide binding（）、complement receptor activity（）、carbohydrate binding（）、actin binding"
# > hh2 <- subset(hh,pvalue<0.05)
# > dim(hh2)
# [1] 10 16
# > paste0(hh$Description[1:10],collapse = "（）、")
# [1] "Taste transduction（）、Calcium signaling pathway（）、Malaria（）、Amoebiasis（）、Axon guidance（）、Mucin type O-glycan biosynthesis（）、Insulin signaling pathway（）、Ras signaling pathway（）、Cytokine-cytokine receptor interaction（）、Citrate cycle (TCA cycle)"

