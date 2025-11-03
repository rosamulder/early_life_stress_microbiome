##############################################################################################
### ELS - microbiome              ###### Functional enrichment contextual risk - mediation ###
##############################################################################################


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





##selectie vars eraf gevallen, voeg toe:
load(file="elsmicrobiome_pheno_selected_230315.RData")   #pheno_sel

pheno_imp.list <- datlist_create(pheno_subvars_imp_sel)

#improve data
pheno_imp.list <- lapply(pheno_imp.list, function(x){
  x <- merge(x, pheno_sel[,c("IDC","sdsbmiforage9childF","bmi_present","diet_present")])
  x
})

#put it back
pheno_subvars_imp_sel <- datlist2mids(pheno_imp.list)

#select to check
imp30_sel     <- complete(pheno_subvars_imp_sel,30)   #get the 30th imputation

nrow(imp30_sel)


###For BMI
pheno_imp.list.bmi <- datlist_create(pheno_subvars_imp_sel)

#improve data
pheno_imp.list.bmi <- lapply(pheno_imp.list.bmi, function(x){
  x <- x[x$bmi_present=="yes",]
  x
})

#put it back
pheno_subvars_imp_sel.bmi <- datlist2mids(pheno_imp.list.bmi)

#select to check
imp30_sel.bmi     <- complete(pheno_subvars_imp_sel.bmi,30)   #get the 30th imputation

nrow(imp30_sel.bmi)




###For diet
pheno_imp.list.diet <- datlist_create(pheno_subvars_imp_sel)

#improve data
pheno_imp.list.diet <- lapply(pheno_imp.list.diet, function(x){
  x <- x[x$diet_present=="yes",]
  x
})

#put it back
pheno_subvars_imp_sel.diet <- datlist2mids(pheno_imp.list.diet)

#select to check
imp30_sel.diet     <- complete(pheno_subvars_imp_sel.diet,30)   #get the 30th imputation

nrow(imp30_sel.diet)




#################################
###Functional enrichment analysis
#################################

names(metacyc_filtered_vars) <- metacyc_filtered_vars  


###Retest uncorrected C-paths in selected samples

#make the functions
mc_func_c_diet <- function(mc){
  
  ###take list apart to rename mc
  pheno_imp.list <- datlist_create(pheno_subvars_imp_sel.diet)
  
  #improve data
  pheno_imp.list <- lapply(pheno_imp.list, function(x){
    x$pathway <- x[,mc]
    x
  })
  
  #put it back
  pheno_subvars_imp_sel2 <- datlist2mids(pheno_imp.list)   
  
  ###select model
  lmSingle <- summary(pool(with(pheno_subvars_imp_sel2, lm(pathway ~ scale(post_contextual_risk) + scale(post_parental_risk) + scale(post_interpersonal_risk) + 
                                                            scale(post_direct_victimization) + scale(post_life_events) + 
                                                            sex_boy + AgeCollect + 
                                                            C1 + C2 + C3 + C4 + C5 + 
                                                            TimeInMail + DNAIsolationBatch + SeqBatch_2cat + Season_Production + Number_of_Reads))))
  lmSingle
  
}


mc_func_c_bmi <- function(mc){
  
  ###take list apart to rename mc
  pheno_imp.list <- datlist_create(pheno_subvars_imp_sel.bmi)
  
  #improve data
  pheno_imp.list <- lapply(pheno_imp.list, function(x){
    x$pathway <- x[,mc]
    x
  })
  
  #put it back
  pheno_subvars_imp_sel2 <- datlist2mids(pheno_imp.list)   
  
  ###select model
  lmSingle <- summary(pool(with(pheno_subvars_imp_sel2, lm(pathway ~ scale(post_contextual_risk) + scale(post_parental_risk) + scale(post_interpersonal_risk) + 
                                                             scale(post_direct_victimization) + scale(post_life_events) + 
                                                             sex_boy + AgeCollect + 
                                                             C1 + C2 + C3 + C4 + C5 + 
                                                             TimeInMail + DNAIsolationBatch + SeqBatch_2cat + Season_Production + Number_of_Reads))))
  lmSingle
  
}


#run & save the functions
mc_list_c_diet        <- mclapply(metacyc_filtered_vars, mc_func_c_diet, mc.cores=4)
filename_c_diet       <- "func_enrichment_fit_list_M1_perstressor_sc_MED_C_diet_230316.Rda"
saveRDS(mc_list_c_diet, file = filename_c_diet)

mc_list_c_bmi        <- mclapply(metacyc_filtered_vars, mc_func_c_bmi, mc.cores=4)
filename_c_bmi       <- "func_enrichment_fit_list_M1_perstressor_sc_MED_C_bmi_230316.Rda"
saveRDS(mc_list_c_bmi, file = filename_c_bmi)



###Run A paths
a_bmi <- summary(pool(with(pheno_subvars_imp_sel.bmi, lm(sdsbmiforage9childF ~ scale(post_contextual_risk) + scale(post_parental_risk) + 
                                                           scale(post_interpersonal_risk) + scale(post_direct_victimization) + 
                                                           scale(post_life_events) + sex_boy + AgeCollect + 
                                                           C1 + C2 + C3 + C4 + C5 + 
                                                           TimeInMail + DNAIsolationBatch + SeqBatch_2cat + Season_Production + 
                                                           Number_of_Reads))))
filename_a_bmi       <- "func_enrichment_fit_list_M1_perstressor_sc_MED_A_sdsbmi_230505.Rda"
saveRDS(a_bmi, file = filename_a_bmi)



a_diet_dietscore <- summary(pool(with(pheno_subvars_imp_sel.diet, lm(DietScore_8y ~ scale(post_contextual_risk) + scale(post_parental_risk) + 
                                                                        scale(post_interpersonal_risk) + scale(post_direct_victimization) + 
                                                                        scale(post_life_events) + sex_boy + AgeCollect + 
                                                                        C1 + C2 + C3 + C4 + C5 + 
                                                                        TimeInMail + DNAIsolationBatch + SeqBatch_2cat + Season_Production + 
                                                                        Number_of_Reads))))
filename_a_diet_dietscore       <- "func_enrichment_fit_list_M1_perstressor_sc_MED_A_diet_dietscore_230316.Rda"
saveRDS(a_diet_dietscore, file = filename_a_diet_dietscore)



a_diet_kcal <- summary(pool(with(pheno_subvars_imp_sel.diet, lm(Energy_kcal ~ scale(post_contextual_risk) + scale(post_parental_risk) + 
                                                                            scale(post_interpersonal_risk) + scale(post_direct_victimization) + 
                                                                            scale(post_life_events) + sex_boy + AgeCollect + 
                                                                            C1 + C2 + C3 + C4 + C5 + 
                                                                            TimeInMail + DNAIsolationBatch + SeqBatch_2cat + Season_Production + 
                                                                            Number_of_Reads))))
filename_a_diet_kcal       <- "func_enrichment_fit_list_M1_perstressor_sc_MED_A_diet_kcal_230316.Rda"
saveRDS(a_diet_kcal, file = filename_a_diet_kcal)


a_diet_prot <- summary(pool(with(pheno_subvars_imp_sel.diet, lm(Protein_total_Epct ~ scale(post_contextual_risk) + scale(post_parental_risk) + 
                                                                       scale(post_interpersonal_risk) + scale(post_direct_victimization) + 
                                                                       scale(post_life_events) + sex_boy + AgeCollect + 
                                                                       C1 + C2 + C3 + C4 + C5 + 
                                                                       TimeInMail + DNAIsolationBatch + SeqBatch_2cat + Season_Production + 
                                                                       Number_of_Reads))))
filename_a_diet_prot       <- "func_enrichment_fit_list_M1_perstressor_sc_MED_A_diet_prot_230316.Rda"
saveRDS(a_diet_prot, file = filename_a_diet_prot)



a_diet_fat <- summary(pool(with(pheno_subvars_imp_sel.diet, lm(Fat_total_Epct ~ scale(post_contextual_risk) + scale(post_parental_risk) + 
                                                                       scale(post_interpersonal_risk) + scale(post_direct_victimization) + 
                                                                       scale(post_life_events) + sex_boy + AgeCollect + 
                                                                       C1 + C2 + C3 + C4 + C5 + 
                                                                       TimeInMail + DNAIsolationBatch + SeqBatch_2cat + Season_Production + 
                                                                       Number_of_Reads))))
filename_a_diet_fat       <- "func_enrichment_fit_list_M1_perstressor_sc_MED_A_diet_fat_230316.Rda"
saveRDS(a_diet_fat, file = filename_a_diet_fat)


a_diet_carb <- summary(pool(with(pheno_subvars_imp_sel.diet, lm(Carbohydrates_total_Epct ~ scale(post_contextual_risk) + scale(post_parental_risk) + 
                                                                      scale(post_interpersonal_risk) + scale(post_direct_victimization) + 
                                                                      scale(post_life_events) + sex_boy + AgeCollect + 
                                                                      C1 + C2 + C3 + C4 + C5 + 
                                                                      TimeInMail + DNAIsolationBatch + SeqBatch_2cat + Season_Production + 
                                                                      Number_of_Reads))))
filename_a_diet_carb       <- "func_enrichment_fit_list_M1_perstressor_sc_MED_A_diet_carb_230316.Rda"
saveRDS(a_diet_carb, file = filename_a_diet_carb)





a_diet_fiber <- summary(pool(with(pheno_subvars_imp_sel.diet, lm(Dietary_fiber_g_per_MJ ~ scale(post_contextual_risk) + scale(post_parental_risk) + 
                                                                                               scale(post_interpersonal_risk) + scale(post_direct_victimization) + 
                                                                                               scale(post_life_events) + sex_boy + AgeCollect + 
                                                                                               C1 + C2 + C3 + C4 + C5 + 
                                                                                               TimeInMail + DNAIsolationBatch + SeqBatch_2cat + Season_Production + 
                                                                                               Number_of_Reads))))
filename_a_diet_fiber       <- "func_enrichment_fit_list_M1_perstressor_sc_MED_A_diet_fiber_230316.Rda"
saveRDS(a_diet_fiber, file = filename_a_diet_fiber)





###Run B & corrected C-paths in selected samples

#make the functions
mc_func_bc_bmi <- function(mc){
  
  ###take list apart to rename mc
  pheno_imp.list <- datlist_create(pheno_subvars_imp_sel.bmi)
  
  #improve data
  pheno_imp.list <- lapply(pheno_imp.list, function(x){
    x$pathway <- x[,mc]
    x
  })
  
  #put it back
  pheno_subvars_imp_sel2 <- datlist2mids(pheno_imp.list)   
  
  ###select model
  lmSingle <- summary(pool(with(pheno_subvars_imp_sel2, lm(pathway ~ scale(post_contextual_risk) + scale(post_parental_risk) + scale(post_interpersonal_risk) + 
                                                             scale(post_direct_victimization) + scale(post_life_events) + 
                                                             sex_boy + AgeCollect + 
                                                             C1 + C2 + C3 + C4 + C5 + 
                                                             TimeInMail + DNAIsolationBatch + SeqBatch_2cat + Season_Production + Number_of_Reads + sdsbmiforage9childF))))
  lmSingle
  
}


mc_func_bc_diet_dietscore <- function(mc){
  
  ###take list apart to rename mc
  pheno_imp.list <- datlist_create(pheno_subvars_imp_sel.diet)
  
  #improve data
  pheno_imp.list <- lapply(pheno_imp.list, function(x){
    x$pathway <- x[,mc]
    x
  })
  
  #put it back
  pheno_subvars_imp_sel2 <- datlist2mids(pheno_imp.list)   
  
  ###select model
  lmSingle <- summary(pool(with(pheno_subvars_imp_sel2, lm(pathway ~ scale(post_contextual_risk) + scale(post_parental_risk) + scale(post_interpersonal_risk) + 
                                                             scale(post_direct_victimization) + scale(post_life_events) + 
                                                             sex_boy + AgeCollect + 
                                                             C1 + C2 + C3 + C4 + C5 + 
                                                             TimeInMail + DNAIsolationBatch + SeqBatch_2cat + Season_Production + Number_of_Reads + DietScore_8y))))
  lmSingle
  
}


mc_func_bc_diet_kcal <- function(mc){
  
  ###take list apart to rename mc
  pheno_imp.list <- datlist_create(pheno_subvars_imp_sel.diet)
  
  #improve data
  pheno_imp.list <- lapply(pheno_imp.list, function(x){
    x$pathway <- x[,mc]
    x
  })
  
  #put it back
  pheno_subvars_imp_sel2 <- datlist2mids(pheno_imp.list)   
  
  ###select model
  lmSingle <- summary(pool(with(pheno_subvars_imp_sel2, lm(pathway ~ scale(post_contextual_risk) + scale(post_parental_risk) + scale(post_interpersonal_risk) + 
                                                             scale(post_direct_victimization) + scale(post_life_events) + 
                                                             sex_boy + AgeCollect + 
                                                             C1 + C2 + C3 + C4 + C5 + 
                                                             TimeInMail + DNAIsolationBatch + SeqBatch_2cat + Season_Production + Number_of_Reads + Energy_kcal))))
  lmSingle
  
}


mc_func_bc_diet_prot <- function(mc){
  
  ###take list apart to rename mc
  pheno_imp.list <- datlist_create(pheno_subvars_imp_sel.diet)
  
  #improve data
  pheno_imp.list <- lapply(pheno_imp.list, function(x){
    x$pathway <- x[,mc]
    x
  })
  
  #put it back
  pheno_subvars_imp_sel2 <- datlist2mids(pheno_imp.list)   
  
  ###select model
  lmSingle <- summary(pool(with(pheno_subvars_imp_sel2, lm(pathway ~ scale(post_contextual_risk) + scale(post_parental_risk) + scale(post_interpersonal_risk) + 
                                                             scale(post_direct_victimization) + scale(post_life_events) + 
                                                             sex_boy + AgeCollect + 
                                                             C1 + C2 + C3 + C4 + C5 + 
                                                             TimeInMail + DNAIsolationBatch + SeqBatch_2cat + Season_Production + Number_of_Reads + Protein_total_Epct))))
  lmSingle
  
}


mc_func_bc_diet_fat <- function(mc){
  
  ###take list apart to rename mc
  pheno_imp.list <- datlist_create(pheno_subvars_imp_sel.diet)
  
  #improve data
  pheno_imp.list <- lapply(pheno_imp.list, function(x){
    x$pathway <- x[,mc]
    x
  })
  
  #put it back
  pheno_subvars_imp_sel2 <- datlist2mids(pheno_imp.list)   
  
  ###select model
  lmSingle <- summary(pool(with(pheno_subvars_imp_sel2, lm(pathway ~ scale(post_contextual_risk) + scale(post_parental_risk) + scale(post_interpersonal_risk) + 
                                                             scale(post_direct_victimization) + scale(post_life_events) + 
                                                             sex_boy + AgeCollect + 
                                                             C1 + C2 + C3 + C4 + C5 + 
                                                             TimeInMail + DNAIsolationBatch + SeqBatch_2cat + Season_Production + Number_of_Reads + Fat_total_Epct))))
  lmSingle
  
}


mc_func_bc_diet_carb <- function(mc){
  
  ###take list apart to rename mc
  pheno_imp.list <- datlist_create(pheno_subvars_imp_sel.diet)
  
  #improve data
  pheno_imp.list <- lapply(pheno_imp.list, function(x){
    x$pathway <- x[,mc]
    x
  })
  
  #put it back
  pheno_subvars_imp_sel2 <- datlist2mids(pheno_imp.list)   
  
  ###select model
  lmSingle <- summary(pool(with(pheno_subvars_imp_sel2, lm(pathway ~ scale(post_contextual_risk) + scale(post_parental_risk) + scale(post_interpersonal_risk) + 
                                                             scale(post_direct_victimization) + scale(post_life_events) + 
                                                             sex_boy + AgeCollect + 
                                                             C1 + C2 + C3 + C4 + C5 + 
                                                             TimeInMail + DNAIsolationBatch + SeqBatch_2cat + Season_Production + Number_of_Reads + Carbohydrates_total_Epct))))
  lmSingle
  
}


mc_func_bc_diet_fiber <- function(mc){
  
  ###take list apart to rename mc
  pheno_imp.list <- datlist_create(pheno_subvars_imp_sel.diet)
  
  #improve data
  pheno_imp.list <- lapply(pheno_imp.list, function(x){
    x$pathway <- x[,mc]
    x
  })
  
  #put it back
  pheno_subvars_imp_sel2 <- datlist2mids(pheno_imp.list)   
  
  ###select model
  lmSingle <- summary(pool(with(pheno_subvars_imp_sel2, lm(pathway ~ scale(post_contextual_risk) + scale(post_parental_risk) + scale(post_interpersonal_risk) + 
                                                             scale(post_direct_victimization) + scale(post_life_events) + 
                                                             sex_boy + AgeCollect + 
                                                             C1 + C2 + C3 + C4 + C5 + 
                                                             TimeInMail + DNAIsolationBatch + SeqBatch_2cat + Season_Production + Number_of_Reads + Dietary_fiber_g_per_MJ))))
  lmSingle
  
}



#run & save the functions
mc_list_bc_bmi  <- mclapply(metacyc_filtered_vars, mc_func_bc_bmi, mc.cores=4)
filename_bc_bmi <- "func_enrichment_fit_list_M1_perstressor_sc_MED_BC_sdsbmi_230505.Rda"
saveRDS(mc_list_bc_bmi, file = filename_bc_bmi)

mc_list_bc_diet_dietscore  <- mclapply(metacyc_filtered_vars, mc_func_bc_diet_dietscore, mc.cores=4)
filename_bc_diet_dietscore <- "func_enrichment_fit_list_M1_perstressor_sc_MED_BC_diet_dietscore_230316.Rda"
saveRDS(mc_list_bc_diet_dietscore, file = filename_bc_diet_dietscore)

mc_list_bc_diet_kcal  <- mclapply(metacyc_filtered_vars, mc_func_bc_diet_kcal, mc.cores=4)
filename_bc_diet_kcal <- "func_enrichment_fit_list_M1_perstressor_sc_MED_BC_diet_kcal_230316.Rda"
saveRDS(mc_list_bc_diet_kcal, file = filename_bc_diet_kcal)

mc_list_bc_diet_prot  <- mclapply(metacyc_filtered_vars, mc_func_bc_diet_prot, mc.cores=4)
filename_bc_diet_prot <- "func_enrichment_fit_list_M1_perstressor_sc_MED_BC_diet_prot_230316.Rda"
saveRDS(mc_list_bc_diet_prot, file = filename_bc_diet_prot)

mc_list_bc_diet_fat  <- mclapply(metacyc_filtered_vars, mc_func_bc_diet_fat, mc.cores=4)
filename_bc_diet_fat <- "func_enrichment_fit_list_M1_perstressor_sc_MED_BC_diet_fat_230316.Rda"
saveRDS(mc_list_bc_diet_fat, file = filename_bc_diet_fat)

mc_list_bc_diet_carb  <- mclapply(metacyc_filtered_vars, mc_func_bc_diet_carb, mc.cores=4)
filename_bc_diet_carb <- "func_enrichment_fit_list_M1_perstressor_sc_MED_BC_diet_carb_230316.Rda"
saveRDS(mc_list_bc_diet_carb, file = filename_bc_diet_carb)

mc_list_bc_diet_fiber  <- mclapply(metacyc_filtered_vars, mc_func_bc_diet_fiber, mc.cores=4)
filename_bc_diet_fiber <- "func_enrichment_fit_list_M1_perstressor_sc_MED_BC_diet_fiber_230316.Rda"
saveRDS(mc_list_bc_diet_fiber, file = filename_bc_diet_fiber)

  


####################################################################### INTERPRET

###Load results
#C path uncorrected
mc_list_c_bmi  <- readRDS("func_enrichment_fit_list_M1_perstressor_sc_MED_C_bmi_230316.Rda")
mc_list_c_diet <- readRDS("func_enrichment_fit_list_M1_perstressor_sc_MED_C_diet_230316.Rda")

#A path
a_bmi             <- readRDS("func_enrichment_fit_list_M1_perstressor_sc_MED_A_sdsbmi_230505.Rda")
a_diet_dietscore  <- readRDS("func_enrichment_fit_list_M1_perstressor_sc_MED_A_diet_dietscore_230316.Rda")
a_diet_kcal       <- readRDS("func_enrichment_fit_list_M1_perstressor_sc_MED_A_diet_kcal_230316.Rda")
a_diet_prot       <- readRDS("func_enrichment_fit_list_M1_perstressor_sc_MED_A_diet_prot_230316.Rda")
a_diet_fat        <- readRDS("func_enrichment_fit_list_M1_perstressor_sc_MED_A_diet_fat_230316.Rda")
a_diet_carb       <- readRDS("func_enrichment_fit_list_M1_perstressor_sc_MED_A_diet_carb_230316.Rda")
a_diet_fiber      <- readRDS("func_enrichment_fit_list_M1_perstressor_sc_MED_A_diet_fiber_230316.Rda")

#BC paths corrected
mc_list_bc_bmi            <- readRDS("func_enrichment_fit_list_M1_perstressor_sc_MED_BC_sdsbmi_230505.Rda")
mc_list_bc_diet_dietscore <- readRDS("func_enrichment_fit_list_M1_perstressor_sc_MED_BC_diet_dietscore_230316.Rda")
mc_list_bc_diet_kcal      <- readRDS("func_enrichment_fit_list_M1_perstressor_sc_MED_BC_diet_kcal_230316.Rda")
mc_list_bc_diet_prot      <- readRDS("func_enrichment_fit_list_M1_perstressor_sc_MED_BC_diet_prot_230316.Rda")
mc_list_bc_diet_fat       <- readRDS("func_enrichment_fit_list_M1_perstressor_sc_MED_BC_diet_fat_230316.Rda")
mc_list_bc_diet_carb      <- readRDS("func_enrichment_fit_list_M1_perstressor_sc_MED_BC_diet_carb_230316.Rda")
mc_list_bc_diet_fiber     <- readRDS("func_enrichment_fit_list_M1_perstressor_sc_MED_BC_diet_fiber_230316.Rda")



#results_TRPSYN.PWY <-


pathways <- c("TRPSYN.PWY","PWY.7234","P125.PWY")
list.dfs <- list()
counter <- 0

for(pathway in pathways){
  
  counter <- counter + 1
  
  bmi_c_path_est    <- mc_list_c_bmi[[pathway]][mc_list_c_bmi[[pathway]]$term=="scale(post_contextual_risk)","estimate"]
  bmi_c_path_se     <- mc_list_c_bmi[[pathway]][mc_list_c_bmi[[pathway]]$term=="scale(post_contextual_risk)","std.error"]
  bmi_c_path_ci95_1 <- mc_list_c_bmi[[pathway]][mc_list_c_bmi[[pathway]]$term=="scale(post_contextual_risk)","estimate"] - (1.96*mc_list_c_bmi[[pathway]][mc_list_c_bmi[[pathway]]$term=="scale(post_contextual_risk)","std.error"])
  bmi_c_path_ci95_2 <- mc_list_c_bmi[[pathway]][mc_list_c_bmi[[pathway]]$term=="scale(post_contextual_risk)","estimate"] + (1.96*mc_list_c_bmi[[pathway]][mc_list_c_bmi[[pathway]]$term=="scale(post_contextual_risk)","std.error"])
  bmi_c_path_p      <- mc_list_c_bmi[[pathway]][mc_list_c_bmi[[pathway]]$term=="scale(post_contextual_risk)","p.value"]
  
  bmi_a_path_est    <- a_bmi[a_bmi$term=="scale(post_contextual_risk)","estimate"]
  bmi_a_path_se     <- a_bmi[a_bmi$term=="scale(post_contextual_risk)","std.error"]
  bmi_a_path_ci95_1 <- a_bmi[a_bmi$term=="scale(post_contextual_risk)","estimate"] - (1.96*a_bmi[a_bmi$term=="scale(post_contextual_risk)","std.error"])
  bmi_a_path_ci95_2 <- a_bmi[a_bmi$term=="scale(post_contextual_risk)","estimate"] + (1.96*a_bmi[a_bmi$term=="scale(post_contextual_risk)","std.error"])
  bmi_a_path_p      <- a_bmi[a_bmi$term=="scale(post_contextual_risk)","p.value"]
  
  bmi_bc_c_path_est    <- mc_list_bc_bmi[[pathway]][mc_list_bc_bmi[[pathway]]$term=="scale(post_contextual_risk)","estimate"]
  bmi_bc_c_path_se     <- mc_list_bc_bmi[[pathway]][mc_list_bc_bmi[[pathway]]$term=="scale(post_contextual_risk)","std.error"]
  bmi_bc_c_path_ci95_1 <- mc_list_bc_bmi[[pathway]][mc_list_bc_bmi[[pathway]]$term=="scale(post_contextual_risk)","estimate"] - (1.96*mc_list_bc_bmi[[pathway]][mc_list_bc_bmi[[pathway]]$term=="scale(post_contextual_risk)","std.error"])
  bmi_bc_c_path_ci95_2 <- mc_list_bc_bmi[[pathway]][mc_list_bc_bmi[[pathway]]$term=="scale(post_contextual_risk)","estimate"] + (1.96*mc_list_bc_bmi[[pathway]][mc_list_bc_bmi[[pathway]]$term=="scale(post_contextual_risk)","std.error"])
  bmi_bc_c_path_p      <- mc_list_bc_bmi[[pathway]][mc_list_bc_bmi[[pathway]]$term=="scale(post_contextual_risk)","p.value"]
  
  bmi_bc_b_path_est    <- mc_list_bc_bmi[[pathway]][mc_list_bc_bmi[[pathway]]$term=="sdsbmiforage9childF","estimate"]
  bmi_bc_b_path_se     <- mc_list_bc_bmi[[pathway]][mc_list_bc_bmi[[pathway]]$term=="sdsbmiforage9childF","std.error"]
  bmi_bc_b_path_ci95_1 <- mc_list_bc_bmi[[pathway]][mc_list_bc_bmi[[pathway]]$term=="sdsbmiforage9childF","estimate"] - (1.96*mc_list_bc_bmi[[pathway]][mc_list_bc_bmi[[pathway]]$term=="sdsbmiforage9childF","std.error"])
  bmi_bc_b_path_ci95_2 <- mc_list_bc_bmi[[pathway]][mc_list_bc_bmi[[pathway]]$term=="sdsbmiforage9childF","estimate"] + (1.96*mc_list_bc_bmi[[pathway]][mc_list_bc_bmi[[pathway]]$term=="sdsbmiforage9childF","std.error"])
  bmi_bc_b_path_p      <- mc_list_bc_bmi[[pathway]][mc_list_bc_bmi[[pathway]]$term=="sdsbmiforage9childF","p.value"]
  
  bmi_ab_path_est    <- bmi_a_path_est*bmi_bc_b_path_est
  bmi_ab_path_se     <- sqrt( (abs(bmi_a_path_est)*(bmi_bc_b_path_se))^2 + (abs(bmi_bc_b_path_est)*(bmi_a_path_se))^2 )
  bmi_ab_path_ci95_1 <- bmi_ab_path_est-(1.96*bmi_ab_path_se)
  bmi_ab_path_ci95_2 <- bmi_ab_path_est+(1.96*bmi_ab_path_se)
  bmi_ab_path_z      <- bmi_ab_path_est/bmi_ab_path_se
  bmi_ab_path_p      <- 2*pnorm(abs(bmi_ab_path_z), lower.tail=FALSE)
  
  sdsbmiforage9childF <- c(bmi_c_path_est, bmi_c_path_ci95_1, bmi_c_path_ci95_2, bmi_c_path_p,
                           bmi_a_path_est, bmi_a_path_ci95_1, bmi_a_path_ci95_2, bmi_a_path_p,
                           bmi_bc_b_path_est, bmi_bc_b_path_ci95_1, bmi_bc_b_path_ci95_2, bmi_bc_b_path_p,
                           bmi_bc_c_path_est, bmi_bc_c_path_ci95_1, bmi_bc_c_path_ci95_2, bmi_bc_c_path_p,
                           bmi_ab_path_est, bmi_ab_path_ci95_1, bmi_ab_path_ci95_2, bmi_ab_path_p)
  
  
  diet_c_path_est    <- mc_list_c_diet[[pathway]][mc_list_c_diet[[pathway]]$term=="scale(post_contextual_risk)","estimate"]
  diet_c_path_se     <- mc_list_c_diet[[pathway]][mc_list_c_diet[[pathway]]$term=="scale(post_contextual_risk)","std.error"]
  diet_c_path_ci95_1 <- mc_list_c_diet[[pathway]][mc_list_c_diet[[pathway]]$term=="scale(post_contextual_risk)","estimate"] - (1.96*mc_list_c_diet[[pathway]][mc_list_c_diet[[pathway]]$term=="scale(post_contextual_risk)","std.error"])
  diet_c_path_ci95_2 <- mc_list_c_diet[[pathway]][mc_list_c_diet[[pathway]]$term=="scale(post_contextual_risk)","estimate"] + (1.96*mc_list_c_diet[[pathway]][mc_list_c_diet[[pathway]]$term=="scale(post_contextual_risk)","std.error"])
  diet_c_path_p      <- mc_list_c_diet[[pathway]][mc_list_c_diet[[pathway]]$term=="scale(post_contextual_risk)","p.value"]
  
  diet_dietscore_a_path_est    <- a_diet_dietscore[a_diet_dietscore$term=="scale(post_contextual_risk)","estimate"]
  diet_dietscore_a_path_se     <- a_diet_dietscore[a_diet_dietscore$term=="scale(post_contextual_risk)","std.error"]
  diet_dietscore_a_path_ci95_1 <- a_diet_dietscore[a_diet_dietscore$term=="scale(post_contextual_risk)","estimate"] - (1.96*a_diet_dietscore[a_diet_dietscore$term=="scale(post_contextual_risk)","std.error"])
  diet_dietscore_a_path_ci95_2 <- a_diet_dietscore[a_diet_dietscore$term=="scale(post_contextual_risk)","estimate"] + (1.96*a_diet_dietscore[a_diet_dietscore$term=="scale(post_contextual_risk)","std.error"])
  diet_dietscore_a_path_p      <- a_diet_dietscore[a_diet_dietscore$term=="scale(post_contextual_risk)","p.value"]
  
  diet_dietscore_bc_c_path_est    <- mc_list_bc_diet_dietscore[[pathway]][mc_list_bc_diet_dietscore[[pathway]]$term=="scale(post_contextual_risk)","estimate"]
  diet_dietscore_bc_c_path_se     <- mc_list_bc_diet_dietscore[[pathway]][mc_list_bc_diet_dietscore[[pathway]]$term=="scale(post_contextual_risk)","std.error"]
  diet_dietscore_bc_c_path_ci95_1 <- mc_list_bc_diet_dietscore[[pathway]][mc_list_bc_diet_dietscore[[pathway]]$term=="scale(post_contextual_risk)","estimate"] - (1.96*mc_list_bc_diet_dietscore[[pathway]][mc_list_bc_diet_dietscore[[pathway]]$term=="scale(post_contextual_risk)","std.error"])
  diet_dietscore_bc_c_path_ci95_2 <- mc_list_bc_diet_dietscore[[pathway]][mc_list_bc_diet_dietscore[[pathway]]$term=="scale(post_contextual_risk)","estimate"] + (1.96*mc_list_bc_diet_dietscore[[pathway]][mc_list_bc_diet_dietscore[[pathway]]$term=="scale(post_contextual_risk)","std.error"])
  diet_dietscore_bc_c_path_p      <- mc_list_bc_diet_dietscore[[pathway]][mc_list_bc_diet_dietscore[[pathway]]$term=="scale(post_contextual_risk)","p.value"]
  
  diet_dietscore_bc_b_path_est    <- mc_list_bc_diet_dietscore[[pathway]][mc_list_bc_diet_dietscore[[pathway]]$term=="DietScore_8y","estimate"]
  diet_dietscore_bc_b_path_se     <- mc_list_bc_diet_dietscore[[pathway]][mc_list_bc_diet_dietscore[[pathway]]$term=="DietScore_8y","std.error"]
  diet_dietscore_bc_b_path_ci95_1 <- mc_list_bc_diet_dietscore[[pathway]][mc_list_bc_diet_dietscore[[pathway]]$term=="DietScore_8y","estimate"] - (1.96*mc_list_bc_diet_dietscore[[pathway]][mc_list_bc_diet_dietscore[[pathway]]$term=="DietScore_8y","std.error"])
  diet_dietscore_bc_b_path_ci95_2 <- mc_list_bc_diet_dietscore[[pathway]][mc_list_bc_diet_dietscore[[pathway]]$term=="DietScore_8y","estimate"] + (1.96*mc_list_bc_diet_dietscore[[pathway]][mc_list_bc_diet_dietscore[[pathway]]$term=="DietScore_8y","std.error"])
  diet_dietscore_bc_b_path_p      <- mc_list_bc_diet_dietscore[[pathway]][mc_list_bc_diet_dietscore[[pathway]]$term=="DietScore_8y","p.value"]
  
  diet_dietscore_ab_path_est    <- diet_dietscore_a_path_est*diet_dietscore_bc_b_path_est
  diet_dietscore_ab_path_se     <- sqrt( (abs(diet_dietscore_a_path_est)*(diet_dietscore_bc_b_path_se))^2 + (abs(diet_dietscore_bc_b_path_est)*(diet_dietscore_a_path_se))^2 )
  diet_dietscore_ab_path_ci95_1 <- diet_dietscore_ab_path_est-(1.96*diet_dietscore_ab_path_se)
  diet_dietscore_ab_path_ci95_2 <- diet_dietscore_ab_path_est+(1.96*diet_dietscore_ab_path_se)
  diet_dietscore_ab_path_z      <- diet_dietscore_ab_path_est/diet_dietscore_ab_path_se
  diet_dietscore_ab_path_p      <- 2*pnorm(abs(diet_dietscore_ab_path_z), lower.tail=FALSE)
  
  DietScore_8y <- c(diet_c_path_est, diet_c_path_ci95_1, diet_c_path_ci95_2, diet_c_path_p,
                    diet_dietscore_a_path_est, diet_dietscore_a_path_ci95_1, diet_dietscore_a_path_ci95_2, diet_dietscore_a_path_p,
                    diet_dietscore_bc_b_path_est, diet_dietscore_bc_b_path_ci95_1, diet_dietscore_bc_b_path_ci95_2, diet_dietscore_bc_b_path_p,
                    diet_dietscore_bc_c_path_est, diet_dietscore_bc_c_path_ci95_1, diet_dietscore_bc_c_path_ci95_2, diet_dietscore_bc_c_path_p,
                    diet_dietscore_ab_path_est, diet_dietscore_ab_path_ci95_1, diet_dietscore_ab_path_ci95_2, diet_dietscore_ab_path_p)
  
  
  diet_c_path_est    <- mc_list_c_diet[[pathway]][mc_list_c_diet[[pathway]]$term=="scale(post_contextual_risk)","estimate"]
  diet_c_path_se     <- mc_list_c_diet[[pathway]][mc_list_c_diet[[pathway]]$term=="scale(post_contextual_risk)","std.error"]
  diet_c_path_ci95_1 <- mc_list_c_diet[[pathway]][mc_list_c_diet[[pathway]]$term=="scale(post_contextual_risk)","estimate"] - (1.96*mc_list_c_diet[[pathway]][mc_list_c_diet[[pathway]]$term=="scale(post_contextual_risk)","std.error"])
  diet_c_path_ci95_2 <- mc_list_c_diet[[pathway]][mc_list_c_diet[[pathway]]$term=="scale(post_contextual_risk)","estimate"] + (1.96*mc_list_c_diet[[pathway]][mc_list_c_diet[[pathway]]$term=="scale(post_contextual_risk)","std.error"])
  diet_c_path_p      <- mc_list_c_diet[[pathway]][mc_list_c_diet[[pathway]]$term=="scale(post_contextual_risk)","p.value"]
  
  diet_kcal_a_path_est    <- a_diet_kcal[a_diet_kcal$term=="scale(post_contextual_risk)","estimate"]
  diet_kcal_a_path_se     <- a_diet_kcal[a_diet_kcal$term=="scale(post_contextual_risk)","std.error"]
  diet_kcal_a_path_ci95_1 <- a_diet_kcal[a_diet_kcal$term=="scale(post_contextual_risk)","estimate"] - (1.96*a_diet_kcal[a_diet_kcal$term=="scale(post_contextual_risk)","std.error"])
  diet_kcal_a_path_ci95_2 <- a_diet_kcal[a_diet_kcal$term=="scale(post_contextual_risk)","estimate"] + (1.96*a_diet_kcal[a_diet_kcal$term=="scale(post_contextual_risk)","std.error"])
  diet_kcal_a_path_p      <- a_diet_kcal[a_diet_kcal$term=="scale(post_contextual_risk)","p.value"]
  
  diet_kcal_bc_c_path_est    <- mc_list_bc_diet_kcal[[pathway]][mc_list_bc_diet_kcal[[pathway]]$term=="scale(post_contextual_risk)","estimate"]
  diet_kcal_bc_c_path_se     <- mc_list_bc_diet_kcal[[pathway]][mc_list_bc_diet_kcal[[pathway]]$term=="scale(post_contextual_risk)","std.error"]
  diet_kcal_bc_c_path_ci95_1 <- mc_list_bc_diet_kcal[[pathway]][mc_list_bc_diet_kcal[[pathway]]$term=="scale(post_contextual_risk)","estimate"] - (1.96*mc_list_bc_diet_kcal[[pathway]][mc_list_bc_diet_kcal[[pathway]]$term=="scale(post_contextual_risk)","std.error"])
  diet_kcal_bc_c_path_ci95_2 <- mc_list_bc_diet_kcal[[pathway]][mc_list_bc_diet_kcal[[pathway]]$term=="scale(post_contextual_risk)","estimate"] + (1.96*mc_list_bc_diet_kcal[[pathway]][mc_list_bc_diet_kcal[[pathway]]$term=="scale(post_contextual_risk)","std.error"])
  diet_kcal_bc_c_path_p      <- mc_list_bc_diet_kcal[[pathway]][mc_list_bc_diet_kcal[[pathway]]$term=="scale(post_contextual_risk)","p.value"]
  
  diet_kcal_bc_b_path_est    <- mc_list_bc_diet_kcal[[pathway]][mc_list_bc_diet_kcal[[pathway]]$term=="Energy_kcal","estimate"]
  diet_kcal_bc_b_path_se     <- mc_list_bc_diet_kcal[[pathway]][mc_list_bc_diet_kcal[[pathway]]$term=="Energy_kcal","std.error"]
  diet_kcal_bc_b_path_ci95_1 <- mc_list_bc_diet_kcal[[pathway]][mc_list_bc_diet_kcal[[pathway]]$term=="Energy_kcal","estimate"] - (1.96*mc_list_bc_diet_kcal[[pathway]][mc_list_bc_diet_kcal[[pathway]]$term=="Energy_kcal","std.error"])
  diet_kcal_bc_b_path_ci95_2 <- mc_list_bc_diet_kcal[[pathway]][mc_list_bc_diet_kcal[[pathway]]$term=="Energy_kcal","estimate"] + (1.96*mc_list_bc_diet_kcal[[pathway]][mc_list_bc_diet_kcal[[pathway]]$term=="Energy_kcal","std.error"])
  diet_kcal_bc_b_path_p      <- mc_list_bc_diet_kcal[[pathway]][mc_list_bc_diet_kcal[[pathway]]$term=="Energy_kcal","p.value"]
  
  diet_kcal_ab_path_est    <- diet_kcal_a_path_est*diet_kcal_bc_b_path_est
  diet_kcal_ab_path_se     <- sqrt( (abs(diet_kcal_a_path_est)*(diet_kcal_bc_b_path_se))^2 + (abs(diet_kcal_bc_b_path_est)*(diet_kcal_a_path_se))^2 )
  diet_kcal_ab_path_ci95_1 <- diet_kcal_ab_path_est-(1.96*diet_kcal_ab_path_se)
  diet_kcal_ab_path_ci95_2 <- diet_kcal_ab_path_est+(1.96*diet_kcal_ab_path_se)
  diet_kcal_ab_path_z      <- diet_kcal_ab_path_est/diet_kcal_ab_path_se
  diet_kcal_ab_path_p      <- 2*pnorm(abs(diet_kcal_ab_path_z), lower.tail=FALSE)
  
  Energy_kcal <- c(diet_c_path_est, diet_c_path_ci95_1, diet_c_path_ci95_2, diet_c_path_p,
                   diet_kcal_a_path_est, diet_kcal_a_path_ci95_1, diet_kcal_a_path_ci95_2, diet_kcal_a_path_p,
                   diet_kcal_bc_b_path_est, diet_kcal_bc_b_path_ci95_1, diet_kcal_bc_b_path_ci95_2, diet_kcal_bc_b_path_p,
                   diet_kcal_bc_c_path_est, diet_kcal_bc_c_path_ci95_1, diet_kcal_bc_c_path_ci95_2, diet_kcal_bc_c_path_p,
                   diet_kcal_ab_path_est, diet_kcal_ab_path_ci95_1, diet_kcal_ab_path_ci95_2, diet_kcal_ab_path_p)
  
  
  
  diet_c_path_est    <- mc_list_c_diet[[pathway]][mc_list_c_diet[[pathway]]$term=="scale(post_contextual_risk)","estimate"]
  diet_c_path_se     <- mc_list_c_diet[[pathway]][mc_list_c_diet[[pathway]]$term=="scale(post_contextual_risk)","std.error"]
  diet_c_path_ci95_1 <- mc_list_c_diet[[pathway]][mc_list_c_diet[[pathway]]$term=="scale(post_contextual_risk)","estimate"] - (1.96*mc_list_c_diet[[pathway]][mc_list_c_diet[[pathway]]$term=="scale(post_contextual_risk)","std.error"])
  diet_c_path_ci95_2 <- mc_list_c_diet[[pathway]][mc_list_c_diet[[pathway]]$term=="scale(post_contextual_risk)","estimate"] + (1.96*mc_list_c_diet[[pathway]][mc_list_c_diet[[pathway]]$term=="scale(post_contextual_risk)","std.error"])
  diet_c_path_p      <- mc_list_c_diet[[pathway]][mc_list_c_diet[[pathway]]$term=="scale(post_contextual_risk)","p.value"]
  
  diet_prot_a_path_est    <- a_diet_prot[a_diet_prot$term=="scale(post_contextual_risk)","estimate"]
  diet_prot_a_path_se     <- a_diet_prot[a_diet_prot$term=="scale(post_contextual_risk)","std.error"]
  diet_prot_a_path_ci95_1 <- a_diet_prot[a_diet_prot$term=="scale(post_contextual_risk)","estimate"] - (1.96*a_diet_prot[a_diet_prot$term=="scale(post_contextual_risk)","std.error"])
  diet_prot_a_path_ci95_2 <- a_diet_prot[a_diet_prot$term=="scale(post_contextual_risk)","estimate"] + (1.96*a_diet_prot[a_diet_prot$term=="scale(post_contextual_risk)","std.error"])
  diet_prot_a_path_p      <- a_diet_prot[a_diet_prot$term=="scale(post_contextual_risk)","p.value"]
  
  diet_prot_bc_c_path_est    <- mc_list_bc_diet_prot[[pathway]][mc_list_bc_diet_prot[[pathway]]$term=="scale(post_contextual_risk)","estimate"]
  diet_prot_bc_c_path_se     <- mc_list_bc_diet_prot[[pathway]][mc_list_bc_diet_prot[[pathway]]$term=="scale(post_contextual_risk)","std.error"]
  diet_prot_bc_c_path_ci95_1 <- mc_list_bc_diet_prot[[pathway]][mc_list_bc_diet_prot[[pathway]]$term=="scale(post_contextual_risk)","estimate"] - (1.96*mc_list_bc_diet_prot[[pathway]][mc_list_bc_diet_prot[[pathway]]$term=="scale(post_contextual_risk)","std.error"])
  diet_prot_bc_c_path_ci95_2 <- mc_list_bc_diet_prot[[pathway]][mc_list_bc_diet_prot[[pathway]]$term=="scale(post_contextual_risk)","estimate"] + (1.96*mc_list_bc_diet_prot[[pathway]][mc_list_bc_diet_prot[[pathway]]$term=="scale(post_contextual_risk)","std.error"])
  diet_prot_bc_c_path_p      <- mc_list_bc_diet_prot[[pathway]][mc_list_bc_diet_prot[[pathway]]$term=="scale(post_contextual_risk)","p.value"]
  
  diet_prot_bc_b_path_est    <- mc_list_bc_diet_prot[[pathway]][mc_list_bc_diet_prot[[pathway]]$term=="Protein_total_Epct","estimate"]
  diet_prot_bc_b_path_se     <- mc_list_bc_diet_prot[[pathway]][mc_list_bc_diet_prot[[pathway]]$term=="Protein_total_Epct","std.error"]
  diet_prot_bc_b_path_ci95_1 <- mc_list_bc_diet_prot[[pathway]][mc_list_bc_diet_prot[[pathway]]$term=="Protein_total_Epct","estimate"] - (1.96*mc_list_bc_diet_prot[[pathway]][mc_list_bc_diet_prot[[pathway]]$term=="Protein_total_Epct","std.error"])
  diet_prot_bc_b_path_ci95_2 <- mc_list_bc_diet_prot[[pathway]][mc_list_bc_diet_prot[[pathway]]$term=="Protein_total_Epct","estimate"] + (1.96*mc_list_bc_diet_prot[[pathway]][mc_list_bc_diet_prot[[pathway]]$term=="Protein_total_Epct","std.error"])
  diet_prot_bc_b_path_p      <- mc_list_bc_diet_prot[[pathway]][mc_list_bc_diet_prot[[pathway]]$term=="Protein_total_Epct","p.value"]
  
  diet_prot_ab_path_est    <- diet_prot_a_path_est*diet_prot_bc_b_path_est
  diet_prot_ab_path_se     <- sqrt( (abs(diet_prot_a_path_est)*(diet_prot_bc_b_path_se))^2 + (abs(diet_prot_bc_b_path_est)*(diet_prot_a_path_se))^2 )
  diet_prot_ab_path_ci95_1 <- diet_prot_ab_path_est-(1.96*diet_prot_ab_path_se)
  diet_prot_ab_path_ci95_2 <- diet_prot_ab_path_est+(1.96*diet_prot_ab_path_se)
  diet_prot_ab_path_z      <- diet_prot_ab_path_est/diet_prot_ab_path_se
  diet_prot_ab_path_p      <- 2*pnorm(abs(diet_prot_ab_path_z), lower.tail=FALSE)
  
  Protein_total_Epct <- c(diet_c_path_est, diet_c_path_ci95_1, diet_c_path_ci95_2, diet_c_path_p,
                          diet_prot_a_path_est, diet_prot_a_path_ci95_1, diet_prot_a_path_ci95_2, diet_prot_a_path_p,
                          diet_prot_bc_b_path_est, diet_prot_bc_b_path_ci95_1, diet_prot_bc_b_path_ci95_2, diet_prot_bc_b_path_p,
                          diet_prot_bc_c_path_est, diet_prot_bc_c_path_ci95_1, diet_prot_bc_c_path_ci95_2, diet_prot_bc_c_path_p,
                          diet_prot_ab_path_est, diet_prot_ab_path_ci95_1, diet_prot_ab_path_ci95_2, diet_prot_ab_path_p)
  
  
  
  diet_c_path_est    <- mc_list_c_diet[[pathway]][mc_list_c_diet[[pathway]]$term=="scale(post_contextual_risk)","estimate"]
  diet_c_path_se     <- mc_list_c_diet[[pathway]][mc_list_c_diet[[pathway]]$term=="scale(post_contextual_risk)","std.error"]
  diet_c_path_ci95_1 <- mc_list_c_diet[[pathway]][mc_list_c_diet[[pathway]]$term=="scale(post_contextual_risk)","estimate"] - (1.96*mc_list_c_diet[[pathway]][mc_list_c_diet[[pathway]]$term=="scale(post_contextual_risk)","std.error"])
  diet_c_path_ci95_2 <- mc_list_c_diet[[pathway]][mc_list_c_diet[[pathway]]$term=="scale(post_contextual_risk)","estimate"] + (1.96*mc_list_c_diet[[pathway]][mc_list_c_diet[[pathway]]$term=="scale(post_contextual_risk)","std.error"])
  diet_c_path_p      <- mc_list_c_diet[[pathway]][mc_list_c_diet[[pathway]]$term=="scale(post_contextual_risk)","p.value"]
  
  diet_fat_a_path_est    <- a_diet_fat[a_diet_fat$term=="scale(post_contextual_risk)","estimate"]
  diet_fat_a_path_se     <- a_diet_fat[a_diet_fat$term=="scale(post_contextual_risk)","std.error"]
  diet_fat_a_path_ci95_1 <- a_diet_fat[a_diet_fat$term=="scale(post_contextual_risk)","estimate"] - (1.96*a_diet_fat[a_diet_fat$term=="scale(post_contextual_risk)","std.error"])
  diet_fat_a_path_ci95_2 <- a_diet_fat[a_diet_fat$term=="scale(post_contextual_risk)","estimate"] + (1.96*a_diet_fat[a_diet_fat$term=="scale(post_contextual_risk)","std.error"])
  diet_fat_a_path_p      <- a_diet_fat[a_diet_fat$term=="scale(post_contextual_risk)","p.value"]
  
  diet_fat_bc_c_path_est    <- mc_list_bc_diet_fat[[pathway]][mc_list_bc_diet_fat[[pathway]]$term=="scale(post_contextual_risk)","estimate"]
  diet_fat_bc_c_path_se     <- mc_list_bc_diet_fat[[pathway]][mc_list_bc_diet_fat[[pathway]]$term=="scale(post_contextual_risk)","std.error"]
  diet_fat_bc_c_path_ci95_1 <- mc_list_bc_diet_fat[[pathway]][mc_list_bc_diet_fat[[pathway]]$term=="scale(post_contextual_risk)","estimate"] - (1.96*mc_list_bc_diet_fat[[pathway]][mc_list_bc_diet_fat[[pathway]]$term=="scale(post_contextual_risk)","std.error"])
  diet_fat_bc_c_path_ci95_2 <- mc_list_bc_diet_fat[[pathway]][mc_list_bc_diet_fat[[pathway]]$term=="scale(post_contextual_risk)","estimate"] + (1.96*mc_list_bc_diet_fat[[pathway]][mc_list_bc_diet_fat[[pathway]]$term=="scale(post_contextual_risk)","std.error"])
  diet_fat_bc_c_path_p      <- mc_list_bc_diet_fat[[pathway]][mc_list_bc_diet_fat[[pathway]]$term=="scale(post_contextual_risk)","p.value"]
  
  diet_fat_bc_b_path_est    <- mc_list_bc_diet_fat[[pathway]][mc_list_bc_diet_fat[[pathway]]$term=="Fat_total_Epct","estimate"]
  diet_fat_bc_b_path_se     <- mc_list_bc_diet_fat[[pathway]][mc_list_bc_diet_fat[[pathway]]$term=="Fat_total_Epct","std.error"]
  diet_fat_bc_b_path_ci95_1 <- mc_list_bc_diet_fat[[pathway]][mc_list_bc_diet_fat[[pathway]]$term=="Fat_total_Epct","estimate"] - (1.96*mc_list_bc_diet_fat[[pathway]][mc_list_bc_diet_fat[[pathway]]$term=="Fat_total_Epct","std.error"])
  diet_fat_bc_b_path_ci95_2 <- mc_list_bc_diet_fat[[pathway]][mc_list_bc_diet_fat[[pathway]]$term=="Fat_total_Epct","estimate"] + (1.96*mc_list_bc_diet_fat[[pathway]][mc_list_bc_diet_fat[[pathway]]$term=="Fat_total_Epct","std.error"])
  diet_fat_bc_b_path_p      <- mc_list_bc_diet_fat[[pathway]][mc_list_bc_diet_fat[[pathway]]$term=="Fat_total_Epct","p.value"]
  
  diet_fat_ab_path_est    <- diet_fat_a_path_est*diet_fat_bc_b_path_est
  diet_fat_ab_path_se     <- sqrt( (abs(diet_fat_a_path_est)*(diet_fat_bc_b_path_se))^2 + (abs(diet_fat_bc_b_path_est)*(diet_fat_a_path_se))^2 )
  diet_fat_ab_path_ci95_1 <- diet_fat_ab_path_est-(1.96*diet_fat_ab_path_se)
  diet_fat_ab_path_ci95_2 <- diet_fat_ab_path_est+(1.96*diet_fat_ab_path_se)
  diet_fat_ab_path_z      <- diet_fat_ab_path_est/diet_fat_ab_path_se
  diet_fat_ab_path_p      <- 2*pnorm(abs(diet_fat_ab_path_z), lower.tail=FALSE)
  
  Fat_total_Epct <- c(diet_c_path_est, diet_c_path_ci95_1, diet_c_path_ci95_2, diet_c_path_p,
                      diet_fat_a_path_est, diet_fat_a_path_ci95_1, diet_fat_a_path_ci95_2, diet_fat_a_path_p,
                      diet_fat_bc_b_path_est, diet_fat_bc_b_path_ci95_1, diet_fat_bc_b_path_ci95_2, diet_fat_bc_b_path_p,
                      diet_fat_bc_c_path_est, diet_fat_bc_c_path_ci95_1, diet_fat_bc_c_path_ci95_2, diet_fat_bc_c_path_p,
                      diet_fat_ab_path_est, diet_fat_ab_path_ci95_1, diet_fat_ab_path_ci95_2, diet_fat_ab_path_p)
  
  
  
  
  
  diet_c_path_est    <- mc_list_c_diet[[pathway]][mc_list_c_diet[[pathway]]$term=="scale(post_contextual_risk)","estimate"]
  diet_c_path_se     <- mc_list_c_diet[[pathway]][mc_list_c_diet[[pathway]]$term=="scale(post_contextual_risk)","std.error"]
  diet_c_path_ci95_1 <- mc_list_c_diet[[pathway]][mc_list_c_diet[[pathway]]$term=="scale(post_contextual_risk)","estimate"] - (1.96*mc_list_c_diet[[pathway]][mc_list_c_diet[[pathway]]$term=="scale(post_contextual_risk)","std.error"])
  diet_c_path_ci95_2 <- mc_list_c_diet[[pathway]][mc_list_c_diet[[pathway]]$term=="scale(post_contextual_risk)","estimate"] + (1.96*mc_list_c_diet[[pathway]][mc_list_c_diet[[pathway]]$term=="scale(post_contextual_risk)","std.error"])
  diet_c_path_p      <- mc_list_c_diet[[pathway]][mc_list_c_diet[[pathway]]$term=="scale(post_contextual_risk)","p.value"]
  
  diet_carb_a_path_est    <- a_diet_carb[a_diet_carb$term=="scale(post_contextual_risk)","estimate"]
  diet_carb_a_path_se     <- a_diet_carb[a_diet_carb$term=="scale(post_contextual_risk)","std.error"]
  diet_carb_a_path_ci95_1 <- a_diet_carb[a_diet_carb$term=="scale(post_contextual_risk)","estimate"] - (1.96*a_diet_carb[a_diet_carb$term=="scale(post_contextual_risk)","std.error"])
  diet_carb_a_path_ci95_2 <- a_diet_carb[a_diet_carb$term=="scale(post_contextual_risk)","estimate"] + (1.96*a_diet_carb[a_diet_carb$term=="scale(post_contextual_risk)","std.error"])
  diet_carb_a_path_p      <- a_diet_carb[a_diet_carb$term=="scale(post_contextual_risk)","p.value"]
  
  diet_carb_bc_c_path_est    <- mc_list_bc_diet_carb[[pathway]][mc_list_bc_diet_carb[[pathway]]$term=="scale(post_contextual_risk)","estimate"]
  diet_carb_bc_c_path_se     <- mc_list_bc_diet_carb[[pathway]][mc_list_bc_diet_carb[[pathway]]$term=="scale(post_contextual_risk)","std.error"]
  diet_carb_bc_c_path_ci95_1 <- mc_list_bc_diet_carb[[pathway]][mc_list_bc_diet_carb[[pathway]]$term=="scale(post_contextual_risk)","estimate"] - (1.96*mc_list_bc_diet_carb[[pathway]][mc_list_bc_diet_carb[[pathway]]$term=="scale(post_contextual_risk)","std.error"])
  diet_carb_bc_c_path_ci95_2 <- mc_list_bc_diet_carb[[pathway]][mc_list_bc_diet_carb[[pathway]]$term=="scale(post_contextual_risk)","estimate"] + (1.96*mc_list_bc_diet_carb[[pathway]][mc_list_bc_diet_carb[[pathway]]$term=="scale(post_contextual_risk)","std.error"])
  diet_carb_bc_c_path_p      <- mc_list_bc_diet_carb[[pathway]][mc_list_bc_diet_carb[[pathway]]$term=="scale(post_contextual_risk)","p.value"]
  
  diet_carb_bc_b_path_est    <- mc_list_bc_diet_carb[[pathway]][mc_list_bc_diet_carb[[pathway]]$term=="Carbohydrates_total_Epct","estimate"]
  diet_carb_bc_b_path_se     <- mc_list_bc_diet_carb[[pathway]][mc_list_bc_diet_carb[[pathway]]$term=="Carbohydrates_total_Epct","std.error"]
  diet_carb_bc_b_path_ci95_1 <- mc_list_bc_diet_carb[[pathway]][mc_list_bc_diet_carb[[pathway]]$term=="Carbohydrates_total_Epct","estimate"] - (1.96*mc_list_bc_diet_carb[[pathway]][mc_list_bc_diet_carb[[pathway]]$term=="Carbohydrates_total_Epct","std.error"])
  diet_carb_bc_b_path_ci95_2 <- mc_list_bc_diet_carb[[pathway]][mc_list_bc_diet_carb[[pathway]]$term=="Carbohydrates_total_Epct","estimate"] + (1.96*mc_list_bc_diet_carb[[pathway]][mc_list_bc_diet_carb[[pathway]]$term=="Carbohydrates_total_Epct","std.error"])
  diet_carb_bc_b_path_p      <- mc_list_bc_diet_carb[[pathway]][mc_list_bc_diet_carb[[pathway]]$term=="Carbohydrates_total_Epct","p.value"]
  
  diet_carb_ab_path_est    <- diet_carb_a_path_est*diet_carb_bc_b_path_est
  diet_carb_ab_path_se     <- sqrt( (abs(diet_carb_a_path_est)*(diet_carb_bc_b_path_se))^2 + (abs(diet_carb_bc_b_path_est)*(diet_carb_a_path_se))^2 )
  diet_carb_ab_path_ci95_1 <- diet_carb_ab_path_est-(1.96*diet_carb_ab_path_se)
  diet_carb_ab_path_ci95_2 <- diet_carb_ab_path_est+(1.96*diet_carb_ab_path_se)
  diet_carb_ab_path_z      <- diet_carb_ab_path_est/diet_carb_ab_path_se
  diet_carb_ab_path_p      <- 2*pnorm(abs(diet_carb_ab_path_z), lower.tail=FALSE)
  
  Carbohydrates_total_Epct <- c(diet_c_path_est, diet_c_path_ci95_1, diet_c_path_ci95_2, diet_c_path_p,
                                diet_carb_a_path_est, diet_carb_a_path_ci95_1, diet_carb_a_path_ci95_2, diet_carb_a_path_p,
                                diet_carb_bc_b_path_est, diet_carb_bc_b_path_ci95_1, diet_carb_bc_b_path_ci95_2, diet_carb_bc_b_path_p,
                                diet_carb_bc_c_path_est, diet_carb_bc_c_path_ci95_1, diet_carb_bc_c_path_ci95_2, diet_carb_bc_c_path_p,
                                diet_carb_ab_path_est, diet_carb_ab_path_ci95_1, diet_carb_ab_path_ci95_2, diet_carb_ab_path_p)
  
  
  
  
  
  diet_c_path_est    <- mc_list_c_diet[[pathway]][mc_list_c_diet[[pathway]]$term=="scale(post_contextual_risk)","estimate"]
  diet_c_path_se     <- mc_list_c_diet[[pathway]][mc_list_c_diet[[pathway]]$term=="scale(post_contextual_risk)","std.error"]
  diet_c_path_ci95_1 <- mc_list_c_diet[[pathway]][mc_list_c_diet[[pathway]]$term=="scale(post_contextual_risk)","estimate"] - (1.96*mc_list_c_diet[[pathway]][mc_list_c_diet[[pathway]]$term=="scale(post_contextual_risk)","std.error"])
  diet_c_path_ci95_2 <- mc_list_c_diet[[pathway]][mc_list_c_diet[[pathway]]$term=="scale(post_contextual_risk)","estimate"] + (1.96*mc_list_c_diet[[pathway]][mc_list_c_diet[[pathway]]$term=="scale(post_contextual_risk)","std.error"])
  diet_c_path_p      <- mc_list_c_diet[[pathway]][mc_list_c_diet[[pathway]]$term=="scale(post_contextual_risk)","p.value"]
  
  diet_fiber_a_path_est    <- a_diet_fiber[a_diet_fiber$term=="scale(post_contextual_risk)","estimate"]
  diet_fiber_a_path_se     <- a_diet_fiber[a_diet_fiber$term=="scale(post_contextual_risk)","std.error"]
  diet_fiber_a_path_ci95_1 <- a_diet_fiber[a_diet_fiber$term=="scale(post_contextual_risk)","estimate"] - (1.96*a_diet_fiber[a_diet_fiber$term=="scale(post_contextual_risk)","std.error"])
  diet_fiber_a_path_ci95_2 <- a_diet_fiber[a_diet_fiber$term=="scale(post_contextual_risk)","estimate"] + (1.96*a_diet_fiber[a_diet_fiber$term=="scale(post_contextual_risk)","std.error"])
  diet_fiber_a_path_p      <- a_diet_fiber[a_diet_fiber$term=="scale(post_contextual_risk)","p.value"]
  
  diet_fiber_bc_c_path_est    <- mc_list_bc_diet_fiber[[pathway]][mc_list_bc_diet_fiber[[pathway]]$term=="scale(post_contextual_risk)","estimate"]
  diet_fiber_bc_c_path_se     <- mc_list_bc_diet_fiber[[pathway]][mc_list_bc_diet_fiber[[pathway]]$term=="scale(post_contextual_risk)","std.error"]
  diet_fiber_bc_c_path_ci95_1 <- mc_list_bc_diet_fiber[[pathway]][mc_list_bc_diet_fiber[[pathway]]$term=="scale(post_contextual_risk)","estimate"] - (1.96*mc_list_bc_diet_fiber[[pathway]][mc_list_bc_diet_fiber[[pathway]]$term=="scale(post_contextual_risk)","std.error"])
  diet_fiber_bc_c_path_ci95_2 <- mc_list_bc_diet_fiber[[pathway]][mc_list_bc_diet_fiber[[pathway]]$term=="scale(post_contextual_risk)","estimate"] + (1.96*mc_list_bc_diet_fiber[[pathway]][mc_list_bc_diet_fiber[[pathway]]$term=="scale(post_contextual_risk)","std.error"])
  diet_fiber_bc_c_path_p      <- mc_list_bc_diet_fiber[[pathway]][mc_list_bc_diet_fiber[[pathway]]$term=="scale(post_contextual_risk)","p.value"]
  
  diet_fiber_bc_b_path_est    <- mc_list_bc_diet_fiber[[pathway]][mc_list_bc_diet_fiber[[pathway]]$term=="Dietary_fiber_g_per_MJ","estimate"]
  diet_fiber_bc_b_path_se     <- mc_list_bc_diet_fiber[[pathway]][mc_list_bc_diet_fiber[[pathway]]$term=="Dietary_fiber_g_per_MJ","std.error"]
  diet_fiber_bc_b_path_ci95_1 <- mc_list_bc_diet_fiber[[pathway]][mc_list_bc_diet_fiber[[pathway]]$term=="Dietary_fiber_g_per_MJ","estimate"] - (1.96*mc_list_bc_diet_fiber[[pathway]][mc_list_bc_diet_fiber[[pathway]]$term=="Dietary_fiber_g_per_MJ","std.error"])
  diet_fiber_bc_b_path_ci95_2 <- mc_list_bc_diet_fiber[[pathway]][mc_list_bc_diet_fiber[[pathway]]$term=="Dietary_fiber_g_per_MJ","estimate"] + (1.96*mc_list_bc_diet_fiber[[pathway]][mc_list_bc_diet_fiber[[pathway]]$term=="Dietary_fiber_g_per_MJ","std.error"])
  diet_fiber_bc_b_path_p      <- mc_list_bc_diet_fiber[[pathway]][mc_list_bc_diet_fiber[[pathway]]$term=="Dietary_fiber_g_per_MJ","p.value"]
  
  diet_fiber_ab_path_est    <- diet_fiber_a_path_est*diet_fiber_bc_b_path_est
  diet_fiber_ab_path_se     <- sqrt( (abs(diet_fiber_a_path_est)*(diet_fiber_bc_b_path_se))^2 + (abs(diet_fiber_bc_b_path_est)*(diet_fiber_a_path_se))^2 )
  diet_fiber_ab_path_ci95_1 <- diet_fiber_ab_path_est-(1.96*diet_fiber_ab_path_se)
  diet_fiber_ab_path_ci95_2 <- diet_fiber_ab_path_est+(1.96*diet_fiber_ab_path_se)
  diet_fiber_ab_path_z      <- diet_fiber_ab_path_est/diet_fiber_ab_path_se
  diet_fiber_ab_path_p      <- 2*pnorm(abs(diet_fiber_ab_path_z), lower.tail=FALSE)
  
  Dietary_fiber_g_per_MJ <- c(diet_c_path_est, diet_c_path_ci95_1, diet_c_path_ci95_2, diet_c_path_p,
                              diet_fiber_a_path_est, diet_fiber_a_path_ci95_1, diet_fiber_a_path_ci95_2, diet_fiber_a_path_p,
                              diet_fiber_bc_b_path_est, diet_fiber_bc_b_path_ci95_1, diet_fiber_bc_b_path_ci95_2, diet_fiber_bc_b_path_p,
                              diet_fiber_bc_c_path_est, diet_fiber_bc_c_path_ci95_1, diet_fiber_bc_c_path_ci95_2, diet_fiber_bc_c_path_p,
                              diet_fiber_ab_path_est, diet_fiber_ab_path_ci95_1, diet_fiber_ab_path_ci95_2, diet_fiber_ab_path_p)
  
  
  df           <- rbind(sdsbmiforage9childF, DietScore_8y, Energy_kcal, Protein_total_Epct, Fat_total_Epct, Carbohydrates_total_Epct, Dietary_fiber_g_per_MJ)
  colnames(df) <- c("c_path_est", "c_path_ci95_1", "c_path_ci95_2", "c_path_p",
                    "a_path_est", "a_path_ci95_1", "a_path_ci95_2", "a_path_p",
                    "bc_b_path_est", "bc_b_path_ci95_1", "bc_b_path_ci95_2", "bc_b_path_p",
                    "bc_c_path_est", "bc_c_path_ci95_1", "bc_c_path_ci95_2", "bc_c_path_p",
                    "ab_path_est", "ab_path_ci95_1", "ab_path_ci95_2", "ab_path_p")
  list.dfs[[counter]] <- df
  
}
























