###########################################################################################
### ELS - microbiome              ###### Functional enrichment contextual risk in Dutch ###
###########################################################################################


################
###Load packages
################
library(rlang)
library(vegan)
library(foreach)
library(zCompositions)
library(olsrr)
library(lm.beta)
library(dplyr)
library(ggrepel)
library(miceadds)   
library(parallel)     
library(foreign)

########################
###Set working directory
########################
setwd("")



############
###Load data
############
load(file="els_microbiome_pheno_imputed_230315.RData")   # pheno_subvars_imp

metacyc_filtered_vars <- c("TRPSYN.PWY","PWY.7234","P125.PWY")
metacyc_recode        <- readRDS(file = "metacyc_recode_230112.Rda")
metacyc               <- readRDS(file = "metacyc_2_230112.Rda")

load(file="elsmicrobiome_pheno_selected_230315.RData")   #pheno_sel


#########################
###Select and add metacyc
#########################

# merge
pheno_imp.list <- datlist_create(pheno_subvars_imp)

#improve data
pheno_imp.list <- lapply(pheno_imp.list, function(x){
  x <- x[x$elsmicrobiome_present=="yes",]
  x <- merge(x, metacyc, by="IDC", all.x=TRUE)
  x
})

#put it back
pheno_subvars_imp_sel <- datlist2mids(pheno_imp.list)

#select to check
imp30_sel     <- complete(pheno_subvars_imp_sel,30)   #get the 30th imputation

nrow(imp30_sel)
length(which(is.na(imp30_sel$X3.HYDROXYPHENYLACETATE.DEGRADATION.PWY)))


###Select for Dutch 
general       <- read.spss("CHILD-ALLGENERALDATA_12112020.sav", use.value.labels = TRUE,  to.data.frame=TRUE)
general$ethn  <- ifelse(general$ETHNINFv2=="Dutch",0, 
                        ifelse(general$ETHNINFv2=="Indonesian" | general$ETHNINFv2=="American,western" | general$ETHNINFv2=="Asian, western" | 
                                 general$ETHNINFv2=="European"| general$ETHNINFv2=="Oceanie",1,2))

general$ethnLab_orig <- factor(general$ethn, levels=c(0,1,2), labels=c('Dutch', 'Other Western', 'Non-Western'))


pheno_imp.list.dutch <- datlist_create(pheno_subvars_imp_sel)

#improve data
pheno_imp.list.dutch <- lapply(pheno_imp.list.dutch, function(x){
  x <- merge(x, general[,c("IDC","ethnLab_orig")], by="IDC", all.x=TRUE)
  x <- x[x$ethnLab_orig=="Dutch" & !is.na(x$ethnLab_orig),]
  x
})

#put it back
pheno_subvars_imp_sel.dutch <- datlist2mids(pheno_imp.list.dutch)

#select to check
imp30_sel.dutch     <- complete(pheno_subvars_imp_sel.dutch,30)   #get the 30th imputation

nrow(imp30_sel.dutch)



#################################
###Functional enrichment analysis
#################################

names(metacyc_filtered_vars) <- metacyc_filtered_vars  
  
mc_func <- function(mc){
  
  ###take list apart to rename mc
  pheno_imp.list <- datlist_create(pheno_subvars_imp_sel.dutch)
  
  #improve data
  pheno_imp.list <- lapply(pheno_imp.list, function(x){
    x$pathway <- x[,mc]
    x
  })
  
  #put it back
  pheno_subvars_imp_sel2 <- datlist2mids(pheno_imp.list)   #misleading, this is actually not a list
  
  
  ###select model
  lmSingle <- summary(pool(with(pheno_subvars_imp_sel2, lm(pathway ~ scale(post_contextual_risk) + scale(post_parental_risk) + scale(post_interpersonal_risk) + 
                                                            scale(post_direct_victimization) + scale(post_life_events) + 
                                                            sex_boy + AgeCollect + 
                                                            C1 + C2 + C3 + C4 + C5 + 
                                                            TimeInMail + DNAIsolationBatch + SeqBatch_2cat + Season_Production + Number_of_Reads))))
  
  lmSingle
  
}


###Run the function
mc_list <- mclapply(metacyc_filtered_vars, mc_func, mc.cores=4)

  
###Save   
filename <- "/func_enrichment_fit_list_M1_perstressor_sc_sens_dutch_230316.Rda"
saveRDS(mc_list, file = filename)


  
####################################################################### INTERPRET

mc_list <- readRDS("func_enrichment_fit_list_M1_perstressor_sc_sens_dutch_230316.Rda")


mcs   <- names(mc_list)
#pheno <- " scale(postnatal_stress_min50)"

resultPool <- NULL

for(i in 1:length(mc_list)){

  mc.result <- mc_list[[i]]

  tablerow <- data.frame(
    mc         = mcs[i],

    mc.est.CR      = mc.result[mc.result$term=="scale(post_contextual_risk)","estimate"],
    mc.se.CR       = mc.result[mc.result$term=="scale(post_contextual_risk)","std.error"],
    mc.ci.95.1.CR  = mc.result[mc.result$term=="scale(post_contextual_risk)","estimate"] - (1.96*mc.result[mc.result$term=="scale(post_contextual_risk)","std.error"]),
    mc.ci.95.2.CR  = mc.result[mc.result$term=="scale(post_contextual_risk)","estimate"] + (1.96*mc.result[mc.result$term=="scale(post_contextual_risk)","std.error"]),
    mc.stat.CR     = mc.result[mc.result$term=="scale(post_contextual_risk)","statistic"],
    mc.df.CR       = mc.result[mc.result$term=="scale(post_contextual_risk)","df"],
    mc.p.CR        = mc.result[mc.result$term=="scale(post_contextual_risk)","p.value"],

    mc.est.PR     = mc.result[mc.result$term=="scale(post_parental_risk)","estimate"],
    mc.se.PR      = mc.result[mc.result$term=="scale(post_parental_risk)","std.error"],
    mc.ci.95.1.PR = mc.result[mc.result$term=="scale(post_parental_risk)","estimate"] - (1.96*mc.result[mc.result$term=="scale(post_parental_risk)","std.error"]),
    mc.ci.95.2.PR = mc.result[mc.result$term=="scale(post_parental_risk)","estimate"] + (1.96*mc.result[mc.result$term=="scale(post_parental_risk)","std.error"]),
    mc.stat.PR    = mc.result[mc.result$term=="scale(post_parental_risk)","statistic"],
    mc.df.PR      = mc.result[mc.result$term=="scale(post_parental_risk)","df"],
    mc.p.PR       = mc.result[mc.result$term=="scale(post_parental_risk)","p.value"],

    mc.est.IR     = mc.result[mc.result$term=="scale(post_interpersonal_risk)","estimate"],
    mc.se.IR      = mc.result[mc.result$term=="scale(post_interpersonal_risk)","std.error"],
    mc.ci.95.1.IR = mc.result[mc.result$term=="scale(post_interpersonal_risk)","estimate"] - (1.96*mc.result[mc.result$term=="scale(post_interpersonal_risk)","std.error"]),
    mc.ci.95.2.IR = mc.result[mc.result$term=="scale(post_interpersonal_risk)","estimate"] + (1.96*mc.result[mc.result$term=="scale(post_interpersonal_risk)","std.error"]),
    mc.stat.IR    = mc.result[mc.result$term=="scale(post_interpersonal_risk)","statistic"],
    mc.df.IR      = mc.result[mc.result$term=="scale(post_interpersonal_risk)","df"],
    mc.p.IR       = mc.result[mc.result$term=="scale(post_interpersonal_risk)","p.value"],

    mc.est.DV     = mc.result[mc.result$term=="scale(post_direct_victimization)","estimate"],
    mc.se.DV      = mc.result[mc.result$term=="scale(post_direct_victimization)","std.error"],
    mc.ci.95.1.DV = mc.result[mc.result$term=="scale(post_direct_victimization)","estimate"] - (1.96*mc.result[mc.result$term=="scale(post_direct_victimization)","std.error"]),
    mc.ci.95.2.DV = mc.result[mc.result$term=="scale(post_direct_victimization)","estimate"] + (1.96*mc.result[mc.result$term=="scale(post_direct_victimization)","std.error"]),
    mc.stat.DV    = mc.result[mc.result$term=="scale(post_direct_victimization)","statistic"],
    mc.df.DV      = mc.result[mc.result$term=="scale(post_direct_victimization)","df"],
    mc.p.DV       = mc.result[mc.result$term=="scale(post_direct_victimization)","p.value"],

    mc.est.LE     = mc.result[mc.result$term=="scale(post_life_events)","estimate"],
    mc.se.LE      = mc.result[mc.result$term=="scale(post_life_events)","std.error"],
    mc.ci.95.1.LE = mc.result[mc.result$term=="scale(post_life_events)","estimate"] - (1.96*mc.result[mc.result$term=="scale(post_life_events)","std.error"]),
    mc.ci.95.2.LE = mc.result[mc.result$term=="scale(post_life_events)","estimate"] + (1.96*mc.result[mc.result$term=="scale(post_life_events)","std.error"]),
    mc.stat.LE    = mc.result[mc.result$term=="scale(post_life_events)","statistic"],
    mc.df.LE      = mc.result[mc.result$term=="scale(post_life_events)","df"],
    mc.p.LE       = mc.result[mc.result$term=="scale(post_life_events)","p.value"],
    stringsAsFactors = FALSE)

  resultPool <- rbind(resultPool, tablerow)

}




write.table(resultPool, file="func_enrichment_fit_table_M1_sens_timeinmail_230316.txt", col.names = TRUE, row.names = FALSE, sep = "\t", quote = F)

resultPool_metaCyc <- resultPool

save(resultPool_metaCyc, file="func_enrichment_fit_table_M1_sens_timeinmail_230316.RData")

resultPool          <- resultPool[order(resultPool$mc.p.CR),]
resultPool[,c("mc","mc.est.CR","mc.se.CR","mc.ci.95.1.CR","mc.ci.95.2.CR","mc.stat.CR","mc.df.CR","mc.p.CR")]















