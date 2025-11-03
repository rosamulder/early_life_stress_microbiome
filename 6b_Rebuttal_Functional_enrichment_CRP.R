################################################################################
### ELS - microbiome              ###### Functional enrichment mediation CRP ###
################################################################################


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

crp_10    <- read.spss(file="CHILDSERUM9_01082017.sav", to.data.frame=TRUE)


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





###Add CRP
crp_10$CRP_dum_1to3 <- ifelse((crp_10$CRP9_clean>=1 & crp_10$CRP9_clean<3) & !is.na(crp_10$CRP9_clean),1,
                              ifelse(!is.na(crp_10$CRP9_clean),0,NA))

crp_10$CRP_dum_3plus <- ifelse(crp_10$CRP9_clean>=3 & !is.na(crp_10$CRP9_clean),1,
                               ifelse(!is.na(crp_10$CRP9_clean),0,NA))


pheno_imp.list.crp <- datlist_create(pheno_subvars_imp_sel)

#improve data
pheno_imp.list.crp <- lapply(pheno_imp.list.crp, function(x){
  x <- merge(x, crp_10, all.x=TRUE) 
  x <- x[!is.na(x$CRP9_clean),]
  x
})

#put it back
pheno_subvars_imp_sel.crp <- datlist2mids(pheno_imp.list.crp)

#select to check
imp30_sel.crp     <- complete(pheno_subvars_imp_sel.crp,30)   #get the 30th imputation

nrow(imp30_sel.crp)





#################################
###Functional enrichment analysis
#################################
names(metacyc_filtered_vars) <- metacyc_filtered_vars  


###Retest uncorrected C-paths in selected sample

#make the function
mc_func_c_crp <- function(mc){
  
  ###take list apart to rename mc
  pheno_imp.list <- datlist_create(pheno_subvars_imp_sel.crp)
  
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

#run the function
mc_list_c_crp        <- mclapply(metacyc_filtered_vars, mc_func_c_crp, mc.cores=4)



###Run A paths
a_crp_1to3 <- summary(pool(with(pheno_subvars_imp_sel.crp, lm(CRP_dum_1to3 ~ scale(post_contextual_risk) + scale(post_parental_risk) +    #LET OP: dit had pheno_subvars_imp_sel.bmi moeten zijn. Maar maakt niet uit, toch opnieuw gedaan (230505) met sds bmi
                                                                            scale(post_interpersonal_risk) + scale(post_direct_victimization) + 
                                                                            scale(post_life_events) + sex_boy + AgeCollect + 
                                                                            C1 + C2 + C3 + C4 + C5 + 
                                                                            TimeInMail + DNAIsolationBatch + SeqBatch_2cat + Season_Production + 
                                                                            Number_of_Reads + CRP_dum_3plus))))


a_crp_3plus <- summary(pool(with(pheno_subvars_imp_sel.crp, lm(CRP_dum_3plus ~ scale(post_contextual_risk) + scale(post_parental_risk) +    #LET OP: dit had pheno_subvars_imp_sel.bmi moeten zijn. Maar maakt niet uit, toch opnieuw gedaan (230505) met sds bmi
                                                                scale(post_interpersonal_risk) + scale(post_direct_victimization) + 
                                                                scale(post_life_events) + sex_boy + AgeCollect + 
                                                                C1 + C2 + C3 + C4 + C5 + 
                                                                TimeInMail + DNAIsolationBatch + SeqBatch_2cat + Season_Production + 
                                                                Number_of_Reads + CRP_dum_1to3))))


###Run B & corrected C-paths in selected samples

#make the functions
mc_func_bc_crp <- function(mc){
  
  ###take list apart to rename mc
  pheno_imp.list <- datlist_create(pheno_subvars_imp_sel.crp)
  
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
                                                             TimeInMail + DNAIsolationBatch + SeqBatch_2cat + Season_Production + Number_of_Reads + CRP_dum_1to3 + CRP_dum_3plus))))
  lmSingle
  
}

#run & save the functions
mc_list_bc_crp  <- mclapply(metacyc_filtered_vars, mc_func_bc_crp, mc.cores=4)

  






  
####################################################################### INTERPRET
pathwaynames  <- c("TRPSYN.PWY","PWY.7234","P125.PWY")
pathways      <- c(1,2,3)
list.dfs      <- list()
counter <- 0

for(pathway in pathways){
  
  counter <- counter + 1

  crp_c_path_est    <- mc_list_c_crp[[pathway]][mc_list_c_crp[[pathway]]$term=="scale(post_contextual_risk)","estimate"]
  crp_c_path_se     <- mc_list_c_crp[[pathway]][mc_list_c_crp[[pathway]]$term=="scale(post_contextual_risk)","std.error"]
  crp_c_path_ci95_1 <- mc_list_c_crp[[pathway]][mc_list_c_crp[[pathway]]$term=="scale(post_contextual_risk)","estimate"] - (1.96*mc_list_c_crp[[pathway]][mc_list_c_crp[[pathway]]$term=="scale(post_contextual_risk)","std.error"])
  crp_c_path_ci95_2 <- mc_list_c_crp[[pathway]][mc_list_c_crp[[pathway]]$term=="scale(post_contextual_risk)","estimate"] + (1.96*mc_list_c_crp[[pathway]][mc_list_c_crp[[pathway]]$term=="scale(post_contextual_risk)","std.error"])
  crp_c_path_p      <- mc_list_c_crp[[pathway]][mc_list_c_crp[[pathway]]$term=="scale(post_contextual_risk)","p.value"]
  crp_c_path_stats  <- c(crp_c_path_est, crp_c_path_ci95_1, crp_c_path_ci95_2, crp_c_path_p)
  
  if(crp_c_path_p<0.05){
    crp_1to3_a_path_est    <- a_crp_1to3[a_crp_1to3$term=="scale(post_contextual_risk)","estimate"]
    crp_1to3_a_path_se     <- a_crp_1to3[a_crp_1to3$term=="scale(post_contextual_risk)","std.error"]
    crp_1to3_a_path_ci95_1 <- a_crp_1to3[a_crp_1to3$term=="scale(post_contextual_risk)","estimate"] - (1.96*a_crp_1to3[a_crp_1to3$term=="scale(post_contextual_risk)","std.error"])
    crp_1to3_a_path_ci95_2 <- a_crp_1to3[a_crp_1to3$term=="scale(post_contextual_risk)","estimate"] + (1.96*a_crp_1to3[a_crp_1to3$term=="scale(post_contextual_risk)","std.error"])
    crp_1to3_a_path_p      <- a_crp_1to3[a_crp_1to3$term=="scale(post_contextual_risk)","p.value"]
    crp_1to3_a_path_stats  <- c(crp_1to3_a_path_est, crp_1to3_a_path_ci95_1, crp_1to3_a_path_ci95_2, crp_1to3_a_path_p)
  }else{
    crp_1to3_a_path_p      <- NA
    crp_1to3_a_path_stats  <- c(NA, NA, NA, NA)
  }
  
  if(crp_1to3_a_path_p<0.05 & !is.na(crp_1to3_a_path_p)){
    crp_1to3_bc_c_path_est    <- mc_list_bc_crp[[pathway]][mc_list_bc_crp[[pathway]]$term=="scale(post_contextual_risk)","estimate"]
    crp_1to3_bc_c_path_se     <- mc_list_bc_crp[[pathway]][mc_list_bc_crp[[pathway]]$term=="scale(post_contextual_risk)","std.error"]
    crp_1to3_bc_c_path_ci95_1 <- mc_list_bc_crp[[pathway]][mc_list_bc_crp[[pathway]]$term=="scale(post_contextual_risk)","estimate"] - (1.96*mc_list_bc_crp[[pathway]][mc_list_bc_crp[[pathway]]$term=="scale(post_contextual_risk)","std.error"])
    crp_1to3_bc_c_path_ci95_2 <- mc_list_bc_crp[[pathway]][mc_list_bc_crp[[pathway]]$term=="scale(post_contextual_risk)","estimate"] + (1.96*mc_list_bc_crp[[pathway]][mc_list_bc_crp[[pathway]]$term=="scale(post_contextual_risk)","std.error"])
    crp_1to3_bc_c_path_p      <- mc_list_bc_crp[[pathway]][mc_list_bc_crp[[pathway]]$term=="scale(post_contextual_risk)","p.value"]
    crp_1to3_bc_c_path_stats  <- c(crp_1to3_bc_b_path_est, crp_1to3_bc_b_path_ci95_1, crp_1to3_bc_b_path_ci95_2, crp_1to3_bc_b_path_p)
    
    crp_1to3_bc_b_path_est    <- mc_list_bc_crp[[pathway]][mc_list_bc_crp[[pathway]]$term=="CRP_dum_1to3","estimate"]
    crp_1to3_bc_b_path_se     <- mc_list_bc_crp[[pathway]][mc_list_bc_crp[[pathway]]$term=="CRP_dum_1to3","std.error"]
    crp_1to3_bc_b_path_ci95_1 <- mc_list_bc_crp[[pathway]][mc_list_bc_crp[[pathway]]$term=="CRP_dum_1to3","estimate"] - (1.96*mc_list_bc_crp[[pathway]][mc_list_bc_crp[[pathway]]$term=="CRP_dum_1to3","std.error"])
    crp_1to3_bc_b_path_ci95_2 <- mc_list_bc_crp[[pathway]][mc_list_bc_crp[[pathway]]$term=="CRP_dum_1to3","estimate"] + (1.96*mc_list_bc_crp[[pathway]][mc_list_bc_crp[[pathway]]$term=="CRP_dum_1to3","std.error"])
    crp_1to3_bc_b_path_p      <- mc_list_bc_crp[[pathway]][mc_list_bc_crp[[pathway]]$term=="CRP_dum_1to3","p.value"]
    crp_1to3_bc_b_path_stats  <- c(crp_1to3_bc_c_path_est, crp_1to3_bc_c_path_ci95_1, crp_1to3_bc_c_path_ci95_2, crp_1to3_bc_c_path_p)
    
    crp_1to3_ab_path_est    <- crp_1to3_a_path_est*crp_1to3_bc_b_path_est
    crp_1to3_ab_path_se     <- sqrt( (abs(crp_1to3_a_path_est)*(crp_1to3_bc_b_path_se))^2 + (abs(crp_1to3_bc_b_path_est)*(crp_1to3_a_path_se))^2 )
    crp_1to3_ab_path_ci95_1 <- crp_1to3_ab_path_est-(1.96*crp_1to3_ab_path_se)
    crp_1to3_ab_path_ci95_2 <- crp_1to3_ab_path_est+(1.96*crp_1to3_ab_path_se)
    crp_1to3_ab_path_z      <- crp_1to3_ab_path_est/crp_1to3_ab_path_se
    crp_1to3_ab_path_p      <- 2*pnorm(abs(crp_1to3_ab_path_z), lower.tail=FALSE)
    crp_1to3_ab_path_stats  <- c(crp_1to3_ab_path_est, crp_1to3_ab_path_ci95_1, crp_1to3_ab_path_ci95_2, crp_1to3_ab_path_p)
   }else{
    crp_1to3_bc_b_path_stats  <- c(NA, NA, NA, NA)
    crp_1to3_bc_c_path_stats  <- c(NA, NA, NA, NA)
    crp_1to3_ab_path_stats    <- c(NA, NA, NA, NA)
  }
  
  
  crp_1to3 <- c(crp_c_path_stats,
                crp_1to3_a_path_stats,
                crp_1to3_bc_b_path_stats,
                crp_1to3_bc_c_path_stats,
                crp_1to3_ab_path_stats)
   

    crp_c_path_est    <- mc_list_c_crp[[pathway]][mc_list_c_crp[[pathway]]$term=="scale(post_contextual_risk)","estimate"]
    crp_c_path_se     <- mc_list_c_crp[[pathway]][mc_list_c_crp[[pathway]]$term=="scale(post_contextual_risk)","std.error"]
    crp_c_path_ci95_1 <- mc_list_c_crp[[pathway]][mc_list_c_crp[[pathway]]$term=="scale(post_contextual_risk)","estimate"] - (1.96*mc_list_c_crp[[pathway]][mc_list_c_crp[[pathway]]$term=="scale(post_contextual_risk)","std.error"])
    crp_c_path_ci95_2 <- mc_list_c_crp[[pathway]][mc_list_c_crp[[pathway]]$term=="scale(post_contextual_risk)","estimate"] + (1.96*mc_list_c_crp[[pathway]][mc_list_c_crp[[pathway]]$term=="scale(post_contextual_risk)","std.error"])
    crp_c_path_p      <- mc_list_c_crp[[pathway]][mc_list_c_crp[[pathway]]$term=="scale(post_contextual_risk)","p.value"]
    crp_c_path_stats  <- c(crp_c_path_est, crp_c_path_ci95_1, crp_c_path_ci95_2, crp_c_path_p)

    if(crp_c_path_p<0.05){
      crp_3plus_a_path_est    <- a_crp_3plus[a_crp_3plus$term=="scale(post_contextual_risk)","estimate"]
      crp_3plus_a_path_se     <- a_crp_3plus[a_crp_3plus$term=="scale(post_contextual_risk)","std.error"]
      crp_3plus_a_path_ci95_1 <- a_crp_3plus[a_crp_3plus$term=="scale(post_contextual_risk)","estimate"] - (1.96*a_crp_3plus[a_crp_3plus$term=="scale(post_contextual_risk)","std.error"])
      crp_3plus_a_path_ci95_2 <- a_crp_3plus[a_crp_3plus$term=="scale(post_contextual_risk)","estimate"] + (1.96*a_crp_3plus[a_crp_3plus$term=="scale(post_contextual_risk)","std.error"])
      crp_3plus_a_path_p      <- a_crp_3plus[a_crp_3plus$term=="scale(post_contextual_risk)","p.value"]
      crp_3plus_a_path_stats  <- c(crp_3plus_a_path_est, crp_3plus_a_path_ci95_1, crp_3plus_a_path_ci95_2, crp_3plus_a_path_p)
    }else{
      crp_1to3_a_path_p      <- NA
      crp_1to3_a_path_stats  <- c(NA, NA, NA, NA)
    }
  
    
  if(crp_3plus_a_path_p<0.05 & !is.na(crp_3plus_a_path_p)){
    crp_3plus_bc_c_path_est    <- mc_list_bc_crp[[pathway]][mc_list_bc_crp[[pathway]]$term=="scale(post_contextual_risk)","estimate"]
    crp_3plus_bc_c_path_se     <- mc_list_bc_crp[[pathway]][mc_list_bc_crp[[pathway]]$term=="scale(post_contextual_risk)","std.error"]
    crp_3plus_bc_c_path_ci95_1 <- mc_list_bc_crp[[pathway]][mc_list_bc_crp[[pathway]]$term=="scale(post_contextual_risk)","estimate"] - (1.96*mc_list_bc_crp[[pathway]][mc_list_bc_crp[[pathway]]$term=="scale(post_contextual_risk)","std.error"])
    crp_3plus_bc_c_path_ci95_2 <- mc_list_bc_crp[[pathway]][mc_list_bc_crp[[pathway]]$term=="scale(post_contextual_risk)","estimate"] + (1.96*mc_list_bc_crp[[pathway]][mc_list_bc_crp[[pathway]]$term=="scale(post_contextual_risk)","std.error"])
    crp_3plus_bc_c_path_p      <- mc_list_bc_crp[[pathway]][mc_list_bc_crp[[pathway]]$term=="scale(post_contextual_risk)","p.value"]
    crp_3plus_bc_c_path_stats  <- c(crp_3plus_bc_b_path_est, crp_3plus_bc_b_path_ci95_1, crp_3plus_bc_b_path_ci95_2, crp_3plus_bc_b_path_p)
    
    crp_3plus_bc_b_path_est    <- mc_list_bc_crp[[pathway]][mc_list_bc_crp[[pathway]]$term=="CRP_dum_3plus","estimate"]
    crp_3plus_bc_b_path_se     <- mc_list_bc_crp[[pathway]][mc_list_bc_crp[[pathway]]$term=="CRP_dum_3plus","std.error"]
    crp_3plus_bc_b_path_ci95_1 <- mc_list_bc_crp[[pathway]][mc_list_bc_crp[[pathway]]$term=="CRP_dum_3plus","estimate"] - (1.96*mc_list_bc_crp[[pathway]][mc_list_bc_crp[[pathway]]$term=="CRP_dum_3plus","std.error"])
    crp_3plus_bc_b_path_ci95_2 <- mc_list_bc_crp[[pathway]][mc_list_bc_crp[[pathway]]$term=="CRP_dum_3plus","estimate"] + (1.96*mc_list_bc_crp[[pathway]][mc_list_bc_crp[[pathway]]$term=="CRP_dum_3plus","std.error"])
    crp_3plus_bc_b_path_p      <- mc_list_bc_crp[[pathway]][mc_list_bc_crp[[pathway]]$term=="CRP_dum_3plus","p.value"]
    crp_3plus_bc_b_path_stats  <- c(crp_3plus_bc_c_path_est, crp_3plus_bc_c_path_ci95_1, crp_3plus_bc_c_path_ci95_2, crp_3plus_bc_c_path_p)
    
    crp_3plus_ab_path_est    <- crp_3plus_a_path_est*crp_3plus_bc_b_path_est
    crp_3plus_ab_path_se     <- sqrt( (abs(crp_3plus_a_path_est)*(crp_3plus_bc_b_path_se))^2 + (abs(crp_3plus_bc_b_path_est)*(crp_3plus_a_path_se))^2 )
    crp_3plus_ab_path_ci95_1 <- crp_3plus_ab_path_est-(1.96*crp_3plus_ab_path_se)
    crp_3plus_ab_path_ci95_2 <- crp_3plus_ab_path_est+(1.96*crp_3plus_ab_path_se)
    crp_3plus_ab_path_z      <- crp_3plus_ab_path_est/crp_3plus_ab_path_se
    crp_3plus_ab_path_p      <- 2*pnorm(abs(crp_3plus_ab_path_z), lower.tail=FALSE)
    crp_3plus_ab_path_stats  <- c(crp_3plus_ab_path_est, crp_3plus_ab_path_ci95_1, crp_3plus_ab_path_ci95_2, crp_3plus_ab_path_p)
  }else{
    crp_3plus_bc_b_path_stats  <- c(NA, NA, NA, NA)
    crp_3plus_bc_c_path_stats  <- c(NA, NA, NA, NA)
    crp_3plus_ab_path_stats    <- c(NA, NA, NA, NA)
  }
    
  crp_3plus <- c(crp_c_path_stats,
                 crp_3plus_a_path_stats,
                 crp_3plus_bc_b_path_stats,
                 crp_3plus_bc_c_path_stats,
                 crp_3plus_ab_path_stats)
  

  df           <- rbind(crp_1to3, crp_3plus)
  colnames(df) <- c("c_path_est", "c_path_ci95_1", "c_path_ci95_2", "c_path_p",
                    "a_path_est", "a_path_ci95_1", "a_path_ci95_2", "a_path_p",
                    "bc_b_path_est", "bc_b_path_ci95_1", "bc_b_path_ci95_2", "bc_b_path_p",
                    "bc_c_path_est", "bc_c_path_ci95_1", "bc_c_path_ci95_2", "bc_c_path_p",
                    "ab_path_est", "ab_path_ci95_1", "ab_path_ci95_2", "ab_path_p")
  list.dfs[[counter]] <- df
  
}

names(list.dfs) <- pathwaynames

list.dfs


































