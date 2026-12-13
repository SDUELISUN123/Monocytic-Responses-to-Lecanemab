# Two-sample Mendelian randomisation workflow.
# Instrument extraction
library(TwoSampleMR)

inputFile="exposureID.txt"

rt=read.table(inputFile, header=T, sep="\t", check.names=F)

outTab=data.frame()
for(id in rt$ID) {
  expoData=extract_instruments(id,
                               p1 = 5e-08, p2 = 5e-08,
                               clump = T,
                               kb = 10000, r2 = 0.001)
  outTab=rbind(outTab, expoData)
}
write.csv(outTab, file="exposure_data.csv", row.names=F)

# Weak-instrument filtering by F statistic
inputFile="exposure_data.csv"

dat=read.csv(inputFile, header=T, sep=",", check.names=F)

dat$R2<-(2*dat$beta.exposure*dat$beta.exposure*dat$eaf.exposure*(1-dat$eaf.exposure)/(2*dat$beta.exposure*dat$beta.exposure*dat$eaf.exposure*(1-dat$eaf.exposure)+2*dat$se.exposure*dat$se.exposure*dat$samplesize.exposure*dat$eaf.exposure*(1-dat$eaf.exposure)))
dat$F<-dat$R2*(dat$samplesize.exposure-2)/(1-dat$R2)

outTab=dat[as.numeric(dat$F)>10,]
write.csv(outTab, file="exposure.F.csv", row.names=F)

library(VariantAnnotation)
library(gwasglue)

# Harmonisation and MR analysis
exposureFile="exposure.F.csv"
outcomeID="ebi-a-GCST90027158"
outcomeName="Alzheimer disease"

exposure_dat=read_exposure_data(filename=exposureFile,
                                sep = ",",
                                snp_col = "SNP",
                                beta_col = "beta.exposure",
                                se_col = "se.exposure",
                                pval_col = "pval.exposure",
                                effect_allele_col="effect_allele.exposure",
                                other_allele_col = "other_allele.exposure",
                                eaf_col = "eaf.exposure",
                                phenotype_col = "exposure",
                                id_col = "id.exposure",
                                samplesize_col = "samplesize.exposure",
                                chr_col="chr.exposure", pos_col = "pos.exposure",
                                clump=FALSE)

outcomeData=extract_outcome_data(snps=exposure_dat$SNP, outcomes=outcomeID)
write.csv(outcomeData, file="outcome.csv", row.names=F)

outcomeData$outcome=outcomeName
dat=harmonise_data(exposure_dat, outcomeData)

outTab=dat[dat$mr_keep=="TRUE",]
write.csv(outTab, file="table.SNP.csv", row.names=F)

mrResult=mr(dat)

mrTab=generate_odds_ratios(mrResult)
write.csv(mrTab, file="table.MRresult.csv", row.names=F)

heterTab=mr_heterogeneity(dat)
write.csv(heterTab, file="table.heterogeneity.csv", row.names=F)

pleioTab=mr_pleiotropy_test(dat)
write.csv(pleioTab, file="table.pleiotropy.csv", row.names=F)

pdf(file="pic.scatter_plot.pdf", width=7.5, height=7)
mr_scatter_plot(mrResult, dat)
dev.off()

res_single=mr_singlesnp(dat)
pdf(file="pic.forest.pdf", width=7, height=5.5)
mr_forest_plot(res_single)
dev.off()

pdf(file="pic.funnel_plot.pdf", width=7, height=6.5)
mr_funnel_plot(singlesnp_results = res_single)
dev.off()

pdf(file="pic.leaveoneout.pdf", width=7, height=5.5)
mr_leaveoneout_plot(leaveoneout_results = mr_leaveoneout(dat))
dev.off()

# IVW-based filtering
mrFile="table.MRresult.csv"
pleFile="table.pleiotropy.csv"

rt=read.csv(mrFile, header=T, sep=",", check.names=F)

ivw=data.frame()
for(geneName in unique(rt$exposure)){
  geneData=rt[rt$exposure==geneName,]

  if(nrow(geneData)==5){
    if(geneData[geneData$method=="Inverse variance weighted","pval"]<0.05){
      if(sum(geneData$or>1)==nrow(geneData) | sum(geneData$or<1)==nrow(geneData)){
        ivw=rbind(ivw, geneData)
      }
    }
  }
}

pleRT=read.csv(pleFile, header=T, sep=",", check.names=F)

pleRT=pleRT[pleRT$pval>0.05,]
immuneLists=as.vector(pleRT$exposure)
outTab=ivw[ivw$exposure %in% immuneLists,]
write.csv(outTab, file="IVW.filter.csv", row.names=F)
