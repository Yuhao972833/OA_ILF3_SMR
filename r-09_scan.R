rm(list = ls())
setwd("/data2//project/18.KXF2025021402/")
if (! dir.exists("./09_scan")){
  dir.create("./09_scan")
}
setwd("./09_scan")

library(clusterProfiler)
library(plinkbinr)
library(VariantAnnotation)
library(gwasglue)
library(data.table)
library(tidyr)
library(dplyr)
library(TwoSampleMR)
library(ieugwasr)
library(org.Hs.eg.db)

Sys.setenv(OPENGWAS_JWT="eyJhbGciOiJSUzI1NiIsImtpZCI6ImFwaS1qd3QiLCJ0eXAiOiJKV1QifQ.eyJpc3MiOiJhcGkub3Blbmd3YXMuaW8iLCJhdWQiOiJhcGkub3Blbmd3YXMuaW8iLCJzdWIiOiIxMTE1ODQxNjgyQHFxLmNvbSIsImlhdCI6MTc0NDcxMTgyMCwiZXhwIjoxNzQ1OTIxNDIwfQ.aEroAPxInBxNECzpNwvtJTFH4xus9Pc3hm4uazL7T0QrJaXadflCWaK7qrkjylgPEnzdeetR_5VP4TFWpe66Nf-9952RHCqu4n8mHg1DM29pyhKhy2FlHPI7bioLJF_0anxMYfv_HsWD4hcyBAbjeM-vjZbwTPNLRbx40PdkCG-Oiz3ly8bjopTDCT-YfbO3SNNKpCgnGeR7Co6ynOmVgUYA2HxXZfQ03rpPDkIPTEkPVnjQCy4yzGKQ7_Rv4D7Vu8ZcPGxVDOczb9DMypvmxuuqoUW7vIWRe4hXCkuBv9ZqZXInlMJ-nWzwnRZ2nvmjCs7aNExK4fi6nSJmVFXORA")
#options(ieugwasr_api = 'gwas-api.mrcieu.ac.uk/')
ieugwasr::get_opengwas_jwt()
ieugwasr::api_status()

#ILF3-----------------
gwas <- read.csv('GWAS.csv')
gwas <- subset(gwas,GWAS!= '')
write.csv(gwas,'GWAS_ILF3.csv')
colnames(gwas) <-c('disease','GWAS') 

gene <- 'ILF3'
id<-bitr(gene,fromType = "SYMBOL",
         toType = c("ENSEMBL" ),
         OrgDb = 'org.Hs.eg.db')
id$ENSEMBL<-paste('eqtl','a',id$ENSEMBL,sep='-')
ids <- id$ENSEMBL

info <- data.frame(disease = '',expo_id = "",res_pval = '',or = '',or_lci95 = '',or_uci95 = '',
                   ple_pval = '')
info <- info[-1,]
i=1
for (i in 1:length(gwas$GWAS)) {
  tryCatch({
    setwd("/data2//project/18.KXF2025021402/09_scan/")
    exposure <- extract_instruments(outcomes = ids,p1 = 5e-06,r2 = 0.001,clump = T,kb=10)
    clumped_exposure <- exposure
    outcome <-  extract_outcome_data(snps = clumped_exposure$SNP,outcomes = gwas$GWAS[i],proxies = TRUE)
    dat <- harmonise_data(exposure_dat = clumped_exposure,outcome_dat = outcome)
    result <- generate_odds_ratios(mr_res = mr(dat,method_list = c("mr_egger_regression","mr_weighted_median","mr_ivw","mr_simple_mode","mr_weighted_mode")))
    result2 <- subset(result,method == 'Inverse variance weighted')
    ple <- mr_pleiotropy_test(dat)
    
    info <- rbind(info,data.frame(disease = gwas$disease[i],expo_id = gwas$GWAS[i],res_pval = result2$pval,
                                  or = result2$or,or_lci95 = result2$or_lci95,or_uci95 = result2$or_uci95,ple_pval = ple$pval))
    
    dir.create(paste(gwas$disease[i],gwas$GWAS[i],sep='_'))
    setwd(paste(gwas$disease[i],gwas$GWAS[i],sep='_'))
    system.time(save(dat, file = "MR.Rdata"))
    
    write.csv(dat,file = '01.dat.csv',row.names=F)
    write.csv(result,file = '02.result.csv')
    write.csv(ple,file = '03.pleiotropy.csv',row.names=F)
    
    het <- mr_heterogeneity(dat)
    het
    write.csv(het,file = '04.heterogeneity.csv',row.names=F)
    # F统计量
    clumping = mutate(dat,R=get_r_from_bsen(dat$beta.exposure, dat$se.exposure, dat$samplesize.exposure))
    clumping = mutate(clumping,F=(samplesize.exposure-2)*((R*R)/(1-R*R)))
    write.csv(clumping,file = '05.clumping.csv',row.names=F)
    # 反向因果
    steiger_sl2<-directionality_test(dat)
    write.csv(steiger_sl2,file = '06.steiger.csv',row.names=F)
  }, error = function(e){
    print('error')
  },finally = {
    print(gwas$GWAS[i])
  })
}

setwd("/data2//project/18.KXF2025021402/09_scan/")
write.csv(info,'all_results.csv',row.names = F)

info2 <- subset(info,res_pval < 0.05 & ple_pval > 0.05)
info2$gene <- 'ILF3' 
write.csv(info2,'hub_results.csv',row.names = F)


results <- read.csv('hub_results.csv')
out_multi <- results
hz <- paste(round(out_multi$or,5),
            "(",round(out_multi$or_lci95,5),
            "-",round(out_multi$or_uci95,5),")",sep = "")
tabletext <- cbind(c(NA,"Gene",out_multi$gene),
                   c(NA,"Outcomes",out_multi$disease),
                   c(NA,"P value",ifelse(out_multi$res_pval<0.001,
                                         "< 0.001",
                                         round(out_multi$res_pval,5))),
                   c(NA,"Odd Ratio(95% CI)",hz))
tabletext2 <- data.frame(tabletext)
write.csv(tabletext2,'tabletext.csv')

library(forestplot)
pdf(file = "01.forest.pdf", height = 6, width =12, onefile = F,family='Times')
forestplot(labeltext=tabletext,
           graph.pos=5,  #为Pvalue箱线图所在的位置
           is.summary = c(TRUE, TRUE,rep(FALSE, 57)),
           col=fpColors(box="darkred", lines="darkblue", zero = "gray50"),
           mean=c(NA,NA,out_multi$or),
           lower=c(NA,NA,out_multi$or_lci95), #95%置信区间下限
           upper=c(NA,NA,out_multi$or_uci95), #95%置信区间上限
           boxsize=0.15,lwd.ci=3,   #箱子大小，线的宽度
           ci.vertices.height = 0.08,ci.vertices=TRUE, #置信区间用线宽、高、型
           zero=1,lwd.zero=0.5,    #zero线宽 基准线的位置
           colgap=unit(5,"mm"),    #列间隙
           xticks = c(0,0.2,0.4,0.6,0.8,1), #横坐标刻度
           lwd.xaxis=2,            #X轴线宽
           lineheight = unit(2.5,"cm"), #固定行高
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
           clip = c(0,3)) # 垂直于x轴的网格线，对应每个刻度
dev.off()


png(file = "01.forest.png", height = 6, width = 12, units='in',res=600,family='Times')
forestplot(labeltext=tabletext,
           graph.pos=5,  #为Pvalue箱线图所在的位置
           is.summary = c(TRUE, TRUE,rep(FALSE, 57)),
           col=fpColors(box="darkred", lines="darkblue", zero = "gray50"),
           mean=c(NA,NA,out_multi$or),
           lower=c(NA,NA,out_multi$or_lci95), #95%置信区间下限
           upper=c(NA,NA,out_multi$or_uci95), #95%置信区间上限
           boxsize=0.15,lwd.ci=3,   #箱子大小，线的宽度
           ci.vertices.height = 0.08,ci.vertices=TRUE, #置信区间用线宽、高、型
           zero=1,lwd.zero=0.5,    #zero线宽 基准线的位置
           colgap=unit(5,"mm"),    #列间隙
           xticks = c(0,0.2,0.4,0.6,0.8,1), #横坐标刻度
           lwd.xaxis=2,            #X轴线宽
           lineheight = unit(2.5,"cm"), #固定行高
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
           clip = c(0,3)) # 垂直于x轴的网格线，对应每个刻度
dev.off()
