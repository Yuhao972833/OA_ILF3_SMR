rm(list = ls())
setwd("/data2//project/18.KXF2025021402/")
if(!dir.exists("06_Locater_mqtl")){dir.create("06_Locater_mqtl")}
setwd("06_Locater_mqtl")

# BiocManager::install("GEOquery")
# BiocManager::install("minfi")
# BiocManager::install("IlluminaHumanMethylation450kanno.ilmn12.hg19")
library(data.table)
library(foreach)


all_dfd <- fread("/data2//pipeline/SMR/all_mqtl.txt")
head(all_dfd)

hub <- read.csv('../04_SMR/results_mqtl/SMR_mqtl.csv')
hub$Gene <- str_split_fixed(hub$Gene,pattern = ";",2)[,1]
a <- read.csv('../06_Locater_eqtl/coloc_positive.csv')
hub <- subset(hub,Gene %in% a$SYMBOL) #仅提取了基因共定位阳性结果

cglist1 <- as.vector(hub[,1])
foreach(i=cglist1, .errorhandling = "pass") %do%{
  mycg=all_dfd[all_dfd$Probe==i,]
  fwrite(mycg,file = paste0(i,".txt"),sep = "\t",quote = F)
}

library(plyr)
library(dplyr)
library(stringr)
library(data.table)
library(tidyr)
library(VariantAnnotation)
library(gwasglue)
library(S4Vectors)
library(coloc)
library(locuscomparer)

load('../00_rawdata/outcome_all.Rdata')
head(outcome_all)
GWAS <- outcome_all

info <- hub
mqtlID<-info$probeID
GWASID<-'Osteoarthritis'      #把疾病名填这
outcome_all=484598    #样本总数---1
outcome_case=39515  #疾病样本数
result<-data.frame()
i=1
for (i in c(1:length(mqtlID))) {
  mqtl <- read.table(paste0(mqtlID[i],'.txt'),sep = "\t",header = T)
  colnames(mqtl) <- c('SNP',"Chr","BP","A1","A2","freq_a1","Probe","Probe_Chr","Probe_bp",
                      "Gene","Orientation","beta_a1","se","pval")
  
  mqtl$maf<-ifelse(mqtl$freq_a1 < 0.5, 
                   mqtl$freq_a1,
                   1 - mqtl$freq_a1)
  #eqtl<-eqtl %>% filter(chr.exposure==info$ProbeChr[i], abs(pos.exposure-info$Probe_bp[i])<1000000)
  input <- merge(mqtl, GWAS, by.x="SNP", by.y="SNP", all=FALSE)
  input <- input %>% filter(SNP != ""& !duplicated(SNP) & SNP != ".")
  colnames(input)
  input <- subset(input, beta.outcome!= 'NA')
  input <- subset(input,effect_allele.outcome!= 'NA')
  input <- subset(input, maf!= 'NA')
  input <- subset(input,SNP == hub$topSNP[i])
  
  input$VAR.exposure = input$se^2
  input$VAR.outcome = input$se.outcome^2
  
  TEST1 <- try(res <- coloc.abf(dataset1=list(snp=input$SNP, 
                                              pvalues=input$pval, 
                                              type="quant", 
                                              beta=input$beta_a1, 
                                              varbeta=input$VAR.exposure,
                                              N=input$samplesize, 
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
                        mqtl=mqtlID[i],
                        GWAS=GWASID)
  result<-rbind(res_coloc,result)
  
  gwas_fn <- input[,c('SNP','pval.outcome')] 
  colnames(gwas_fn)<-c('rsid','pval') 
  
  mqtl_fn <-input[c('SNP','pval')] 
  colnames(mqtl_fn)<-c('rsid','pval')
  mqtl_fn$pval <- 1e-99
  
  coloc_plot <- locuscompare(in_fn1 = mqtl_fn, in_fn2 = gwas_fn, title = 'GWAS', title2 = 'eQTL')
  coloc_plot
  
  if(res[["summary"]][["PP.H4.abf"]] >= 0.5) {
    pdf(paste0(mqtlID[i],'-',GWASID,'.pdf'), width=10, height=6,family = "Times") 
    TEST2<-try(print(locuscompare(in_fn1= gwas_fn, in_fn2= mqtl_fn, title1= GWASID, title2 =mqtlID[i])))
    if('try-error'%in% class(TEST2)) {
      dev.off()
      next}
    dev.off() 
    
    png(paste0(mqtlID[i],'-',GWASID,'.png'), width=10, height=6,res = 600,units = 'in',family = "Times") 
    TEST2<-try(print(locuscompare(in_fn1= gwas_fn, in_fn2= mqtl_fn, title1= GWASID, title2 =mqtlID[i])))
    if('try-error'%in% class(TEST2)) {
      dev.off()
      next}
    dev.off()
    next}

  print(paste0("------已经做完 ", i, " 个------"))
}

write.csv(result, file="coloc.csv",row.names=FALSE)

result2 <- subset(result,PPH4 >= 0.5)
id <- hub[,c("probeID","Gene")]
result2 <- merge(result2,id,by.x = 'mqtl',by.y = 'probeID')
write.csv(result2, file="coloc_positive.csv",row.names=FALSE)

