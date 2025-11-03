##########################################################################
### ELS - microbiome              ###### Alpha diversity mediation DII ###
##########################################################################

################
###Load packages
################
library(mice)
library(miceadds)     
library(corrplot)
library(foreign)
library(ggmice)
library(Hmisc)


############
###Load data
############
load(file="els_microbiome_pheno_imputed_230315.RData")   #pheno_subvars_imp
load(file="elsmicrobiome_pheno_selected_230315.RData")   #pheno_sel

dii_8 <- read.spss("20180606_Rosalie_ChildrenDIIdensity.sav", to.data.frame=TRUE)


##############################

summary(dii_8$Cdiidensity)
hist(dii_8$Cdiidensity)



###############################################################
###Select imputed pheno on presence of predictor & outcome info
###############################################################
pheno_imp.list <- datlist_create(pheno_subvars_imp)

#improve data
pheno_imp.list <- lapply(pheno_imp.list, function(x){
  x <- x[x$elsmicrobiome_present_nosibs=="yes",]
  x
})

#put it back
pheno_imp_sel <- datlist2mids(pheno_imp.list)

#select to check
imp30_sel     <- complete(pheno_imp_sel,30)   #get the 30th imputation

nrow(imp30_sel)




#########################################################
###Follow up: mediation
#########################################################

###############
### Select sets 
###############
pheno_imp.list <- datlist_create(pheno_imp_sel)

pheno_imp.list <- lapply(pheno_imp.list, function(x){
  x <- merge(x, dii_8, all.x=TRUE) 
  x <- x[!is.na(x$Cdiidensity),]
  x
})

#put it back
pheno_imp_sel <- datlist2mids(pheno_imp.list)

#select to check
imp30_sel     <- complete(pheno_imp_sel,30)   #get the 30th imputation

nrow(imp30_sel)




###########################
###Run the mediation models  
###########################


### Richness
mediators <- c("Cdiidensity")  

df_richness           <- data.frame(matrix(ncol=20, nrow=length(mediators)))
rownames(df_richness) <- mediators
colnames(df_richness) <- c("c_path_est", "c_path_ci95_1", "c_path_ci95_2", "c_path_p",
                           "a_path_est", "a_path_ci95_1", "a_path_ci95_2", "a_path_p",
                           "bc_b_path_est", "bc_b_path_ci95_1", "bc_b_path_ci95_2", "bc_b_path_p",
                           "bc_c_path_est", "bc_c_path_ci95_1", "bc_c_path_ci95_2", "bc_c_path_p",
                           "ab_path_est", "ab_path_ci95_1", "ab_path_ci95_2", "ab_path_p")


for(mediator in mediators){
  
  df.imp <- pheno_imp_sel
  
  c_path_txt    <- "scale(Alpha_observed) ~ scale(post_life_events) + scale(post_contextual_risk) + scale(post_parental_risk) + 
                    scale(post_interpersonal_risk) + scale(post_direct_victimization) + 
                    sex_boy + AgeCollect + C1 + C2 + C3 + C4 + C5 + TimeInMail + DNAIsolationBatch + SeqBatch_2cat + 
                    Season_Production + Number_of_Reads"
  c_path        <- summary(pool(with(df.imp, lm(as.formula(c_path_txt)))))
  c_path_est    <- c_path[3,2]
  c_path_se     <- c_path[3,3]
  c_path_ci95_1 <- c_path_est-(1.96*c_path_se)
  c_path_ci95_2 <- c_path_est+(1.96*c_path_se)
  c_path_p      <- c_path[3,6]
  c_path_stats  <- c(c_path_est, c_path_ci95_1, c_path_ci95_2, c_path_p)
  
  
  if(c_path_p<0.05){
    a_path_txt    <- paste0("scale(", mediator, ") ~ scale(post_life_events) + scale(post_contextual_risk) + scale(post_parental_risk) + 
                             scale(post_interpersonal_risk) + scale(post_direct_victimization) + 
                             sex_boy + AgeCollect + C1 + C2 + C3 + C4 + C5 + TimeInMail + DNAIsolationBatch + SeqBatch_2cat + Season_Production + Number_of_Reads")
    a_path        <- summary(pool(with(df.imp, lm(as.formula(a_path_txt)))))
    a_path_est    <- a_path[3,2]
    a_path_se     <- a_path[3,3]
    a_path_ci95_1 <- a_path_est-(1.96*a_path_se)
    a_path_ci95_2 <- a_path_est+(1.96*a_path_se)
    a_path_p      <- a_path[3,6]
    a_path_stats  <- c(a_path_est, a_path_ci95_1, a_path_ci95_2, a_path_p)
  }else{
    a_path_stats  <- c(NA, NA, NA, NA)  
    a_path_p      <- NA
  }
  
  
  if(a_path_p<0.05 & !is.na(a_path_p)){
    bc_path_txt       <- paste0("scale(Alpha_observed) ~ scale(post_life_events) + scale(post_contextual_risk) + scale(post_parental_risk) + 
                                 scale(post_interpersonal_risk) + scale(post_direct_victimization) + 
                                 sex_boy + AgeCollect + C1 + C2 + C3 + C4 + C5 + TimeInMail + DNAIsolationBatch + SeqBatch_2cat + Season_Production + Number_of_Reads + ",mediator)
    bc_path          <- summary(pool(with(df.imp, lm(as.formula(bc_path_txt)))))
    bc_path_c_est    <- bc_path[3,2]
    bc_path_c_se     <- bc_path[3,3]
    bc_path_c_ci95_1 <- bc_path_c_est-(1.96*bc_path_c_se)
    bc_path_c_ci95_2 <- bc_path_c_est+(1.96*bc_path_c_se)
    bc_path_c_p      <- bc_path[3,6]
    bc_path_c_stats  <- c(bc_path_c_est, bc_path_c_ci95_1, bc_path_c_ci95_2, bc_path_c_p)  
    bc_path_b_est    <- bc_path[21,2]
    bc_path_b_se     <- bc_path[21,3]
    bc_path_b_ci95_1 <- bc_path_b_est-(1.96*bc_path_b_se)
    bc_path_b_ci95_2 <- bc_path_b_est+(1.96*bc_path_b_se)
    bc_path_b_p      <- bc_path[21,6]
    bc_path_b_stats  <- c(bc_path_b_est, bc_path_b_ci95_1, bc_path_b_ci95_2, bc_path_b_p)  
    
    
    ab_path_est    <- a_path_est*bc_path_b_est
    ab_path_se     <- sqrt( (abs(a_path_est)*(bc_path_b_se))^2 + (abs(bc_path_b_est)*(a_path_se))^2 )
    ab_path_ci95_1 <- ab_path_est-(1.96*ab_path_se)
    ab_path_ci95_2 <- ab_path_est+(1.96*ab_path_se)
    ab_path_z      <- ab_path_est/ab_path_se
    ab_path_p      <- 2*pnorm(abs(ab_path_z), lower.tail=FALSE)
    ab_path_stats  <- c(ab_path_est, ab_path_ci95_1, ab_path_ci95_2, ab_path_p)  
  }else{
    bc_path_b_stats  <- c(NA, NA, NA, NA)  
    bc_path_c_stats  <- c(NA, NA, NA, NA)  
    ab_path_stats    <- c(NA, NA, NA, NA)  
  }
  
  
  fullrow      <- c(c_path_stats,
                    a_path_stats,
                    bc_path_b_stats,
                    bc_path_c_stats,
                    ab_path_stats)
  
  df_richness[mediator,] <- fullrow
  
}
df_richness




### Shannon
mediators <- c("Cdiidensity")  

df_shannon           <- data.frame(matrix(ncol=20, nrow=length(mediators)))
rownames(df_shannon) <- mediators
colnames(df_shannon) <- c("c_path_est", "c_path_ci95_1", "c_path_ci95_2", "c_path_p",
                           "a_path_est", "a_path_ci95_1", "a_path_ci95_2", "a_path_p",
                           "bc_b_path_est", "bc_b_path_ci95_1", "bc_b_path_ci95_2", "bc_b_path_p",
                           "bc_c_path_est", "bc_c_path_ci95_1", "bc_c_path_ci95_2", "bc_c_path_p",
                           "ab_path_est", "ab_path_ci95_1", "ab_path_ci95_2", "ab_path_p")


for(mediator in mediators){
  
  
  df.imp <- pheno_imp_sel
  
  c_path_txt    <- "scale(Alpha_shannon) ~ scale(post_life_events) + scale(post_contextual_risk) + scale(post_parental_risk) + 
                    scale(post_interpersonal_risk) + scale(post_direct_victimization) + 
                    sex_boy + AgeCollect + C1 + C2 + C3 + C4 + C5 + TimeInMail + DNAIsolationBatch + SeqBatch_2cat + 
                    Season_Production + Number_of_Reads"
  c_path        <- summary(pool(with(df.imp, lm(as.formula(c_path_txt)))))
  c_path_est    <- c_path[3,2]
  c_path_se     <- c_path[3,3]
  c_path_ci95_1 <- c_path_est-(1.96*c_path_se)
  c_path_ci95_2 <- c_path_est+(1.96*c_path_se)
  c_path_p      <- c_path[3,6]
  c_path_stats  <- c(c_path_est, c_path_ci95_1, c_path_ci95_2, c_path_p)
  
  
  if(c_path_p<0.05){
    a_path_txt    <- paste0("scale(", mediator, ") ~ scale(post_life_events) + scale(post_contextual_risk) + scale(post_parental_risk) + 
                             scale(post_interpersonal_risk) + scale(post_direct_victimization) + 
                             sex_boy + AgeCollect + C1 + C2 + C3 + C4 + C5 + TimeInMail + DNAIsolationBatch + SeqBatch_2cat + Season_Production + Number_of_Reads")
    a_path        <- summary(pool(with(df.imp, lm(as.formula(a_path_txt)))))
    a_path_est    <- a_path[3,2]
    a_path_se     <- a_path[3,3]
    a_path_ci95_1 <- a_path_est-(1.96*a_path_se)
    a_path_ci95_2 <- a_path_est+(1.96*a_path_se)
    a_path_p      <- a_path[3,6]
    a_path_stats  <- c(a_path_est, a_path_ci95_1, a_path_ci95_2, a_path_p)
  }else{
    a_path_stats  <- c(NA, NA, NA, NA)  
    a_path_p      <- NA
  }
  
  
  if(a_path_p<0.05 & !is.na(a_path_p)){
  bc_path_txt       <- paste0("scale(Alpha_shannon) ~ scale(post_life_events) + scale(post_contextual_risk) + scale(post_parental_risk) + 
                               scale(post_interpersonal_risk) + scale(post_direct_victimization) + 
                               sex_boy + AgeCollect + C1 + C2 + C3 + C4 + C5 + TimeInMail + DNAIsolationBatch + SeqBatch_2cat + Season_Production + Number_of_Reads + ",mediator)
    bc_path          <- summary(pool(with(df.imp, lm(as.formula(bc_path_txt)))))
    bc_path_c_est    <- bc_path[3,2]
    bc_path_c_se     <- bc_path[3,3]
    bc_path_c_ci95_1 <- bc_path_c_est-(1.96*bc_path_c_se)
    bc_path_c_ci95_2 <- bc_path_c_est+(1.96*bc_path_c_se)
    bc_path_c_p      <- bc_path[3,6]
    bc_path_c_stats  <- c(bc_path_c_est, bc_path_c_ci95_1, bc_path_c_ci95_2, bc_path_c_p)  
    bc_path_b_est    <- bc_path[21,2]
    bc_path_b_se     <- bc_path[21,3]
    bc_path_b_ci95_1 <- bc_path_b_est-(1.96*bc_path_b_se)
    bc_path_b_ci95_2 <- bc_path_b_est+(1.96*bc_path_b_se)
    bc_path_b_p      <- bc_path[21,6]
    bc_path_b_stats  <- c(bc_path_b_est, bc_path_b_ci95_1, bc_path_b_ci95_2, bc_path_b_p)  
    
    
    ab_path_est    <- a_path_est*bc_path_b_est
    ab_path_se     <- sqrt( (abs(a_path_est)*(bc_path_b_se))^2 + (abs(bc_path_b_est)*(a_path_se))^2 )
    ab_path_ci95_1 <- ab_path_est-(1.96*ab_path_se)
    ab_path_ci95_2 <- ab_path_est+(1.96*ab_path_se)
    ab_path_z      <- ab_path_est/ab_path_se
    ab_path_p      <- 2*pnorm(abs(ab_path_z), lower.tail=FALSE)
    ab_path_stats  <- c(ab_path_est, ab_path_ci95_1, ab_path_ci95_2, ab_path_p)  
  }else{
    bc_path_b_stats  <- c(NA, NA, NA, NA)  
    bc_path_c_stats  <- c(NA, NA, NA, NA)  
    ab_path_stats    <- c(NA, NA, NA, NA)  
  }
  
  
  fullrow      <- c(c_path_stats,
                    a_path_stats,
                    bc_path_b_stats,
                    bc_path_c_stats,
                    ab_path_stats)
  
  df_shannon[mediator,] <- fullrow
  
}
df_shannon









