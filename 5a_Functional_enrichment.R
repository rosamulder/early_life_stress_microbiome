##################################################################
### ELS - microbiome              ###### Functional enrichment ###
##################################################################


#######################
###Prepare MetaCyc data
#######################
# pathways and filtering
metacyc <- read.table("GENR_MetaCyc_path_abundance.txt", header = T, sep = "\t", check.names = F, fill = T)
# 
dim(metacyc)
metacyc[1:4,1:10]

metacyc_recode        <- metacyc[,1:2]
rownames(metacyc)     <- metacyc$pathway
metacyc$pathway       <- NULL
metacyc$description   <- NULL
metacyc               <- data.frame(t(metacyc))
metacyc               <- metacyc/rowSums(metacyc)
metacyc_vars          <- colnames(metacyc)
metacyc_filtered_vars <- metacyc_vars[colSums(metacyc == 0)/dim(metacyc)[1] < 0.9]
metacyc$IDC           <- rownames(metacyc)
metacyc_recode$ID     <- metacyc_vars
saveRDS(metacyc_recode, "metacyc_recode_230112.Rda")
saveRDS(metacyc_filtered_vars, "metacyc_filtered_vars_230112.Rda")

saveRDS(metacyc, "metacyc_2_230112.Rda")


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


########################
###Set working directory
########################
setwd("")



############
###Load data
############
load(file="els_microbiome_pheno_imputed_230315.RData")   # pheno_subvars_imp

metacyc_filtered_vars <- readRDS(file = "metacyc_filtered_vars_230112.Rda")
metacyc_recode        <- readRDS(file = "metacyc_recode_230112.Rda")
metacyc               <- readRDS(file = "metacyc_2_230112.Rda")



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


#################################
###Functional enrichment analysis
#################################
names(metacyc_filtered_vars) <- metacyc_filtered_vars  
  
mc_func <- function(mc){
  
  ###take list apart to rename mc
  pheno_imp.list <- datlist_create(pheno_subvars_imp_sel)
  
  #improve data
  pheno_imp.list <- lapply(pheno_imp.list, function(x){
    x$pathway <- x[,mc]
    x
  })
  
  #put it back
  pheno_subvars_imp_sel2 <- datlist2mids(pheno_imp.list)  
  
  
  ###select model
  lmSingle <- summary(pool(with(pheno_subvars_imp_sel2, lm(pathway ~ scale(postnatal_stress_min50) + sex_boy + AgeCollect + 
                                                            C1 + C2 + C3 + C4 + C5 + 
                                                            TimeInMail + DNAIsolationBatch + SeqBatch_2cat + Season_Production + Number_of_Reads))))
  
  lmSingle
  
}


###Run the function
mc_list <- mclapply(metacyc_filtered_vars, mc_func, mc.cores=4)

  
###Save   
filename <- "func_enrichment_fit_list_M1_230316.Rda"
saveRDS(mc_list, file = filename)


  
####################################################################### INTERPRET

mc_list <- readRDS("func_enrichment_fit_list_M1_230316.Rda")
mc_abun <- read.table("GENR_MetaCyc_path_abundance.txt")


###Make it a table
mcs   <- names(mc_list)
pheno <- " scale(postnatal_stress_min50)"

resultPool <- NULL

for(i in 1:length(mc_list)){

  mc.result <- mc_list[[i]]

  tablerow <- data.frame(
    mc         = mcs[i],
    mc.est     = mc.result[mc.result$term=="scale(postnatal_stress_min50)","estimate"],
    mc.se      = mc.result[mc.result$term=="scale(postnatal_stress_min50)","std.error"],
    mc.ci.95.1 = mc.result[mc.result$term=="scale(postnatal_stress_min50)","estimate"] - (1.96*mc.result[mc.result$term=="scale(postnatal_stress_min50)","std.error"]),
    mc.ci.95.2 = mc.result[mc.result$term=="scale(postnatal_stress_min50)","estimate"] + (1.96*mc.result[mc.result$term=="scale(postnatal_stress_min50)","std.error"]),
    mc.stat    = mc.result[mc.result$term=="scale(postnatal_stress_min50)","statistic"],
    mc.df      = mc.result[mc.result$term=="scale(postnatal_stress_min50)","df"],
    mc.p       = mc.result[mc.result$term=="scale(postnatal_stress_min50)","p.value"],
    stringsAsFactors = FALSE)

  resultPool <- rbind(resultPool, tablerow)

}


resultPool$p.fdr <- p.adjust(resultPool$mc.p, method = "fdr")
resultPool       <- resultPool[order(resultPool$mc.p),]


###Add description to pathways
#replace dashes for dots to make naming the same
resultPool$mc <- gsub("\\.","-", resultPool$mc)                                                                          # the dashes version is how metacyc has it 
resultPool[resultPool$mc=="X1CMET2-PWY","mc"] <- "1CMET2-PWY"                                                            # apparently Xs were added to pathways starting with a number
resultPool[resultPool$mc=="X3-HYDROXYPHENYLACETATE-DEGRADATION-PWY","mc"] <- "3-HYDROXYPHENYLACETATE-DEGRADATION-PWY"    # apparently Xs were added to pathways starting with a number
resultPool[resultPool$mc=="ARG-POLYAMINE-SYN","mc"] <- "ARG+POLYAMINE-SYN"
#check
dim(resultPool) #309
dim(mc_abun)    #355
all(resultPool$mc %in% mc_abun$pathway)  #TRUE
#merge
resultPool <- merge(resultPool, mc_abun[,c("pathway","description")], by.x="mc", by.y="pathway", all.x=TRUE)


###Save
write.table(resultPool, file="func_enrichment_fit_table_M1_230316.txt", col.names = TRUE, row.names = FALSE, sep = "\t", quote = F)

resultPool_metaCyc <- resultPool

save(resultPool_metaCyc, file="func_enrichment_fit_table_M1_230316.RData")



resultPool[1:10,]




