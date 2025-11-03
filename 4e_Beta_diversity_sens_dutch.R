##########################################################################################
### ELS - microbiome              ###### Beta diversity per stressor selected on Dutch ###
##########################################################################################

################
###Set directory
################
setwd("")


################
###Load packages
################
library(rlang)
library(vegan)
library(foreach)
library(zCompositions)
library(microbiome)
library(mice)
library(miceadds)   
library(parallel)    
library(foreign)


############
###Load data
############
load(file="els_microbiome_pheno_imputed_230315.RData")   # pheno_subvars_imp

#genera
load(file="micro_genera_clr_230105.RData")               # micro_genera.clr 


load(file="elsmicrobiome_pheno_selected_230315.RData")   #pheno_sel



########################
###Select and match data
########################
# merge
pheno_imp.list <- datlist_create(pheno_subvars_imp)

#improve data
pheno_imp.list <- lapply(pheno_imp.list, function(x){
  x <- x[x$elsmicrobiome_present=="yes",]
  x <- merge(x, micro_genera.clr, by.x="IDC", by.y="row.names", all.x=TRUE)
  x
})

#put it back
pheno_subvars_imp_sel <- datlist2mids(pheno_imp.list)   

#select to check
imp30_sel     <- complete(pheno_subvars_imp_sel,30)   #get the 30th imputation

nrow(imp30_sel)



###Select for max 3 days in mail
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





micro_genera.clr <- micro_genera.clr[rownames(micro_genera.clr)%in%imp30_sel.dutch$IDC,]

#check
dim(micro_genera.clr)

# should be the number of participants in selected pheno set
identical(rownames(micro_genera.clr), imp30_sel.dutch$IDC)

#order
micro_genera.clr <- micro_genera.clr[match(imp30_sel.dutch$IDC, rownames(micro_genera.clr)),]

#check again
identical(rownames(micro_genera.clr), imp30_sel.dutch$IDC)


# The species that remained after filtering were put in a variable for looping through the columns
species_filtered_vars <- colnames(micro_genera.clr)


###############################################################
### CHOOSE TABLE                                            ###
### different analyses and tables are manually chosen here  ###
###############################################################


### MODEL 1
# SPECIES LEVEL
analysis_label <- "species" # to be used in filename
OTUtable.clr <- data.frame(pheno_imp.list.dutch[[1]][,species_filtered_vars]) 



###Set the function
adonis_onimputed_M1_CR <- function(x){
  
  listx       <- complete(pheno_subvars_imp_sel.dutch, x)

  TEMP_OTU <- OTUtable.clr
  
  # select and run model
  fit <- adonis2(TEMP_OTU ~ sex_boy + AgeCollect + 
                   C1 + C2 + C3 + C4 + C5 + 
                   TimeInMail + DNAIsolationBatch + SeqBatch_2cat + Season_Production + 
                   scale(post_parental_risk) + scale(post_interpersonal_risk) + scale(post_direct_victimization) + 
                   scale(post_life_events) + scale(post_contextual_risk),            # phenotype of interest is  LAST
                 data = listx,
                 permutations = 999, method = "euclidean")
  
  # collect fits in list
  fit
}




###Run the function - CR
FIT_LIST_M1_CR.dutch <- mclapply(1:length(pheno_imp.list), adonis_onimputed_M1_CR, mc.cores=5)

#Save  - CR 
filename_CR <- "beta_fit_list_genera_M1_CR_sc_sens_dutch_nornreads_230927.Rda"
saveRDS(FIT_LIST_M1_CR.dutch, file = filename_CR)

rm(FIT_LIST_M1_CR.dutch)







####################################################################### INTERPRET

FIT_LIST_M1_CR <- readRDS("beta_fit_list_genera_M1_CR_sc_sens_dutch_nornreads_230927.Rda")



variablenames <- c("scale(post_contextual_risk)")

modellen <- list(FIT_LIST_M1_CR)

resultPool <- NULL



for(x in 1:length(modellen)){

  model <- modellen[[x]]

  variablename <- variablenames[x]


  F   <- sapply(model, function(dat){na.omit(dat$F[rownames(dat)%in%variablename])})    
  R2  <- sapply(model, function(dat){na.omit(dat$R2[rownames(dat)%in%variablename])})
  p   <- sapply(model, function(dat){na.omit(dat[,"Pr(>F)"][rownames(dat)%in%variablename])})

  tablerow <- data.frame(
    model = variablename,
    n_imp = length(FIT_LIST_M1_CR),
    F_med = median(F),
    F_q1 = summary(F)[2][[1]],
    F_q3 = summary(F)[5][[1]],
    R2_med = median(R2),
    R2_q1 = summary(R2)[2][[1]],
    R2_q3 = summary(R2)[5][[1]],
    p_med = median(p),
    p_q1 = summary(p)[2][[1]],
    p_q3 = summary(p)[5][[1]],
    stringsAsFactors = FALSE)


  resultPool <- rbind(resultPool, tablerow)

}

write.table(resultPool, file = "Beta_div_median_pool_adonis_sens_dutch_nornreads_230927.txt", col.names = TRUE, row.names = FALSE, sep = "\t", quote = FALSE)


resultPool








