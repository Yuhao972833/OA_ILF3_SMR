rm(list = ls())
setwd("/data2//project/18.KXF2025021402/")
if(!dir.exists("06_Locater_eqtl")){dir.create("06_Locater_eqtl")}
setwd("06_Locater_eqtl")

library(plyr)
library(dplyr)
library(stringr)
library(data.table)
library(tidyr)
library(VariantAnnotation)
library(gwasglue)
library(S4Vectors)
library(coloc)
# library(remotes)
# install_github("chr1swallace/coloc",build_vignettes=TRUE)
library(locuscomparer)
# devtools::install_github("boxiangliu/locuscomparer")

load('../00_rawdata/outcome_all.Rdata')
head(outcome_all)
GWAS <- outcome_all

hub <- read.csv('../04_intersect_SMR/02.Shared_genes.csv')
hub2 <- read.csv('../04_SMR/results_eqtl/SMR_eqtl.csv')
hub2 <- subset(hub2,SYMBOL %in% hub$x)


info <- hub2
eqtlID<-info$probeID
GWASID<-'Osteoarthritis'      #把疾病名填这
colnames(outcome_all)
outcome_all=484598    #样本总数---1
outcome_case=39515  #疾病样本数
result<-data.frame()
for (i in c(1:length(eqtlID))) {
  vcf <- VariantAnnotation::readVcf(paste0('/data2//pipeline/MR/eQTL_vcf/eqtl-a-',eqtlID[i],'.vcf.gz'), "hg19")
  eqtl <- gwasvcf_to_TwoSampleMR(vcf)
  eqtl$maf<-ifelse(eqtl$eaf.exposure < 0.5, 
                   eqtl$eaf.exposure,
                   1 - eqtl$eaf.exposure)
  eqtl<-eqtl %>% filter(chr.exposure==info$ProbeChr[i], abs(pos.exposure-info$Probe_bp[i])<1000000)
  input <- merge(eqtl, GWAS, by.x="SNP", by.y="SNP", all=FALSE, suffixes=c("_eqtl","_GWAS"))
  input <- input %>% filter(SNP != ""& !duplicated(SNP) & SNP != ".")
  colnames(input)
  input <- subset(input, beta.outcome!= 'NA')
  input <- subset(input,effect_allele.outcome!= 'NA')
  
  input <- subset(input, maf!= 'NA')
  
  input <- subset(input,SNP == hub2$topSNP[i])
  
  input$VAR.exposure = input$se.exposure^2
  input$VAR.outcome = input$se.outcome^2
  
  TEST1 <- try(res <- coloc.abf(dataset1=list(snp=input$SNP, 
                                              pvalues=input$pval.exposure, 
                                              type="quant", 
                                              beta=input$beta.exposure, 
                                              varbeta=input$VAR.exposure,
                                              N=input$samplesize.exposure, 
                                              MAF=input$maf),
                                
                                dataset2=list(snp=input$SNP, 
                                              pvalues=input$pval.outcome, 
                                              type="cc", 
                                              beta=input$beta.outcome, 
                                              varbeta=input$VAR.outcome,
                                              s=outcome_case/outcome_all),
                                p1=1e-4,p2=1e-4,p12=1e-5))
  if ('try-error' %in% class(TEST1)){
    next
  }
  
  res_coloc<-data.frame(nsnp=res[["summary"]][["nsnps"]],
                        PPH0=res[["summary"]][["PP.H0.abf"]],
                        PPH1=res[["summary"]][["PP.H1.abf"]],
                        PPH2=res[["summary"]][["PP.H2.abf"]],
                        PPH3=res[["summary"]][["PP.H3.abf"]],
                        PPH4=res[["summary"]][["PP.H4.abf"]],
                        eqtl=eqtlID[i],
                        GWAS=GWASID)
  result<-rbind(res_coloc,result)
  
  gwas_fn <- input[,c('SNP','pval.outcome')] 
  colnames(gwas_fn)<-c('rsid','pval') 
  
  eqtl_fn <-input[c('SNP','pval.exposure')] 
  colnames(eqtl_fn)<-c('rsid','pval') 
  
  if(res[["summary"]][["PP.H4.abf"]] >= 0.5) {
    
    pdf(paste0(eqtlID[i],'-',GWASID,'.pdf'), width=10, height=6,family = "Times") 
    TEST2<-try(print(locuscompare(in_fn1= gwas_fn, in_fn2= eqtl_fn, title1= GWASID, title2 =eqtlID[i])))
    if('try-error'%in% class(TEST2)) {
      dev.off()
      next}
    dev.off() 
    
    png(paste0(eqtlID[i],'-',GWASID,'.png'), width=10, height=6,res = 600,units = 'in',family = "Times") 
    TEST2<-try(print(locuscompare(in_fn1= gwas_fn, in_fn2= eqtl_fn, title1= GWASID, title2 =eqtlID[i])))
    if('try-error'%in% class(TEST2)) {
      dev.off()
      next}
    dev.off() 
    
    next}
  
  print(paste0("------已经做完 ", i, " 个------"))
}

write.csv(result, file="coloc.csv",row.names=FALSE)

result2 <- subset(result,PPH4 >= 0.5)

id <- read.csv('../03_intersect/03.gene_transform.csv')
result2 <- merge(result2,id,by.x = 'eqtl',by.y = 'ENSEMBL')
write.csv(result2, file="coloc_positive.csv",row.names=FALSE)

# #提取数据----
# library(plyr)
# library(dplyr)
# library(stringr)
# library(data.table)
# library(tidyr)
# library(VariantAnnotation)
# library(gwasglue)
# library(S4Vectors)
# library(coloc)
# # library(remotes)
# # install_github("chr1swallace/coloc",build_vignettes=TRUE)
# library(locuscomparer)
# # devtools::install_github("boxiangliu/locuscomparer")
# 
# load('../00_rawdata/outcome_all.Rdata')
# head(outcome_all)
# GWAS <- outcome_all
# 
# hub <- read.csv('../04_SMR/results_mqtl/SMR_mqtl.csv')
# hub$Gene <- str_split_fixed(hub$Gene,pattern = ";",2)[,1]
# hub2 <- read.csv('../04_SMR/results_eqtl/SMR_eqtl.csv')
# hub2 <- subset(hub2,SYMBOL %in% hub$Gene)
# 
# 
# 
# all_dfd <- fread("../04_SMR/results_eqtl/all_eqtl.txt")
# head(all_dfd)
# 
# cglist1 <- as.vector(hub2[,1])
# 
# foreach(i=cglist1, .errorhandling = "pass") %do%{
#   mycg=all_dfd[all_dfd$Probe==i,]
#   fwrite(mycg,file = paste0(i,".txt"),sep = "\t",quote = F)
# }
# 
# 
# info <- hub2
# eqtlID<-info$probeID
# GWASID<-'Ovarian cancer'      #把疾病名填这
# colnames(outcome_all)
# outcome_all=307977    #样本总数---1
# outcome_case=2431  #疾病样本数
# result<-data.frame()
# i=1
# for (i in c(1:length(eqtlID))) {
#   eqtl <- read.table(paste0(eqtlID[i],'.txt'),sep = "\t",header = T)
#   colnames(eqtl) <- c('SNP',"Chr","BP","A1","A2","freq_a1","Probe","Probe_Chr","Probe_bp",
#                       "Gene","Orientation","beta_a1","se","pval")
#   
#   eqtl$maf<-ifelse(eqtl$freq_a1 < 0.5, 
#                    eqtl$freq_a1,
#                    1 - eqtl$freq_a1)
#   #eqtl<-eqtl %>% filter(chr.exposure==info$ProbeChr[i], abs(pos.exposure-info$Probe_bp[i])<1000000)
#   input <- merge(eqtl, GWAS, by.x="SNP", by.y="SNP", all=FALSE, suffixes=c("_eqtl","_GWAS"))
#   input <- input %>% filter(SNP != ""& !duplicated(SNP) & SNP != ".")
#   colnames(input)
#   input <- subset(input, beta.outcome!= 'NA')
#   input <- subset(input,effect_allele.outcome!= 'NA')
#   
#   input <- subset(input, maf!= 'NA')
#   
#   input <- subset(input,SNP == hub2$topSNP[i])
#   
#   input$VAR.exposure = input$se^2
#   input$VAR.outcome = input$se.outcome^2
#   
#   TEST1 <- try(res <- coloc.abf(dataset1=list(snp=input$SNP, 
#                                               pvalues=input$pval, 
#                                               type="quant", 
#                                               beta=input$beta_a1, 
#                                               varbeta=input$VAR.exposure,
#                                               N=input$samplesize, 
#                                               MAF=input$maf),
#                                 
#                                 dataset2=list(snp=input$SNP, 
#                                               pvalues=input$pval.outcome, 
#                                               type="cc", 
#                                               beta=input$beta.outcome, 
#                                               varbeta=input$VAR.outcome,
#                                               s=outcome_case/outcome_all),
#                                 p1=1e-4,p2=1e-4,p12=1e-5))
#   if ('try-error' %in% class(TEST1)){
#     next
#   }
#   
#   res_coloc<-data.frame(nsnp=res[["summary"]][["nsnps"]],
#                         PPH0=res[["summary"]][["PP.H0.abf"]],
#                         PPH1=res[["summary"]][["PP.H1.abf"]],
#                         PPH2=res[["summary"]][["PP.H2.abf"]],
#                         PPH3=res[["summary"]][["PP.H3.abf"]],
#                         PPH4=res[["summary"]][["PP.H4.abf"]],
#                         eqtl=eqtlID[i],
#                         GWAS=GWASID)
#   result<-rbind(res_coloc,result)
#   
#   gwas_fn <- input[,c('SNP','pval.outcome')] 
#   colnames(gwas_fn)<-c('rsid','pval') 
#   
#   eqtl_fn <-input[c('SNP','pval')] 
#   colnames(eqtl_fn)<-c('rsid','pval') 
#   
#   pdf(paste0(eqtlID[i],'-',GWASID,'.pdf'), width=10, height=6,family = "Times") 
#   TEST2<-try(print(locuscompare(in_fn1= gwas_fn, in_fn2= eqtl_fn, title1= GWASID, title2 =eqtlID[i])))
#   if('try-error'%in% class(TEST2)) {
#     dev.off()
#     next}
#   dev.off() 
#   
#   png(paste0(eqtlID[i],'-',GWASID,'.png'), width=10, height=6,res = 600,units = 'in',family = "Times") 
#   TEST2<-try(print(locuscompare(in_fn1= gwas_fn, in_fn2= eqtl_fn, title1= GWASID, title2 =eqtlID[i])))
#   if('try-error'%in% class(TEST2)) {
#     dev.off()
#     next}
#   dev.off() 
#   
#   print(paste0("------已经做完 ", i, " 个------"))
# }
# 
# write.csv(result, file="coloc.csv",row.names=FALSE)
# 

