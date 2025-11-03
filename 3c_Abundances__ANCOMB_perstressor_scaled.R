####################################################################
### ELS - microbiome              ###### Abundances per stressor ###
####################################################################



################
###Load packages
################
library(mice)
library(miceadds)    
library(microbiome)
library(lme4)       
library(parallel) 
library(MASS)        
library(lsr)       
library(rlang)
library(phyloseq)
library(dplyr)
library(ggrepel)
library(ANCOMBC)


############
###Load data
############
#imputed file
load(file="els_microbiome_pheno_imputed_230315.RData")   # pheno_subvars_imp


#phyloseq object genera
micro_genus_selpart_selgenus <- readRDS("GenR_phyloseq_TotalAbundance-SamplePrevalence-flt_tree_v138_ASV-IDs_07102021_togenera_230105.rds")



#############################
### Select imputed pheno file
#############################
# merge
pheno_imp.list <- datlist_create(pheno_subvars_imp)

#improve data
pheno_imp.list <- lapply(pheno_imp.list, function(x){
  x <- x[x$elsmicrobiome_present=="yes",]
  x
})

#put it back
pheno_subvars_imp_sel <- datlist2mids(pheno_imp.list)  

#select to check
imp30_sel     <- complete(pheno_subvars_imp_sel,30)  
nrow(imp30_sel)



##########################
### Select phyloseq object
##########################
micro_genus_selpart2_selgenus <- prune_samples(sample_names(micro_genus_selpart_selgenus) %in% imp30_sel$IDC, micro_genus_selpart_selgenus)


#check
dim(as.data.frame(micro_genus_selpart2_selgenus@otu_table@.Data))

identical(imp30_sel$IDC, sample_names(micro_genus_selpart_selgenus))


### remove phenotype columns, will merge in my own in each loop for each imputation
dim(sample_data(micro_genus_selpart2_selgenus))

sample_data(micro_genus_selpart2_selgenus)[,2:18] <- list(NULL)

dim(sample_data(micro_genus_selpart2_selgenus))


########################
###Reorder imputed pheno
########################
#for every imputation. This is necessary for ancomb bc I cannot merge the sample data of phyloseq, but I can use cbind

# merge
pheno_imp.list <- datlist_create(pheno_subvars_imp_sel)

#improve data
pheno_imp.list <- lapply(pheno_imp.list, function(x){
  x <- x[match(sample_data(micro_genus_selpart2_selgenus)$IDC, x$IDC),]
  x
})

#put it back
pheno_subvars_imp_sel <- datlist2mids(pheno_imp.list)   #misleading, this is actually not a list


#select to check
imp30_sel     <- complete(pheno_subvars_imp_sel,30)   #get the 30th imputation

nrow(imp30_sel)

identical(as.character(sample_data(micro_genus_selpart2_selgenus)$IDC), as.character(imp30_sel$IDC))


############################
### Run ANCOMB analyses - M1
############################
#https://rdrr.io/bioc/ANCOMBC/man/ancombc.html


###Set the function
ancomb_M1 <- function(x){
  
  #get imputed pheno
  listx       <- complete(pheno_subvars_imp_sel, x)
  
  
  #merge into pheno part of phyloseq object (on genus level)
  sample_data(micro_genus_selpart2_selgenus) <- cbind(sample_data(micro_genus_selpart2_selgenus), listx)   # note that order is the same
  
  #run ancomb
  out = ancombc(phyloseq = micro_genus_selpart2_selgenus, formula = "scale(post_life_events) + scale(post_contextual_risk) + scale(post_parental_risk) + 
                scale(post_interpersonal_risk) + scale(post_direct_victimization) + 
                sex_boy + AgeCollect + 
                C1 + C2 + C3 + C4 + C5 + 
                TimeInMail + DNAIsolationBatch + SeqBatch_2cat + Season_Production", 
                p_adj_method = "fdr", zero_cut = 0.90, lib_cut = 1000, 
                group = NULL, struc_zero = FALSE, neg_lb = TRUE, tol = 1e-5, 
                max_iter = 100, conserve = TRUE, alpha = 0.05, global = FALSE)    
  out
  
}


###Run the function
out_list_M1 <- mclapply(1:length(pheno_imp.list), ancomb_M1, mc.cores=3)


############
###Save - M1
############
save(out_list_M1, file="ASV_Abundances_WAS_ANCOMB_M1_perstressor_scaled_230316.RData")





##################
### Obtain results
##################
load(file="ASV_Abundances_WAS_ANCOMB_M1_perstressor_scaled_230316.RData")   #out_list_M1

taxtable <- tax_table(micro_genus_selpart2_selgenus)


# one table per model
out_list <- NULL

for (i in 1:length(out_list_M1)){

  # collect out's in list
  out_list[[i]] <- rownames(out_list_M1[[i]][["res"]][["beta"]])
  out_list[[i]] <- cbind(out_list[[i]], ASV = rownames(out_list_M1[[i]][["res"]][["beta"]]))
  out_list[[i]] <- cbind(out_list[[i]], beta_LE = out_list_M1[[i]][["res"]][["beta"]][["scale(post_life_events)"]])
  out_list[[i]] <- out_list[[i]][,2:3]
  out_list[[i]] <- cbind(out_list[[i]], se_LE = out_list_M1[[i]][["res"]][["se"]][["scale(post_life_events)"]])
  out_list[[i]] <- cbind(out_list[[i]], W_LE = out_list_M1[[i]][["res"]][["W"]][["scale(post_life_events)"]])
  out_list[[i]] <- cbind(out_list[[i]], p_val_LE = out_list_M1[[i]][["res"]][["p_val"]][["scale(post_life_events)"]])
  out_list[[i]] <- cbind(out_list[[i]], q_val_LE = out_list_M1[[i]][["res"]][["q_val"]][["scale(post_life_events)"]])

  out_list[[i]] <- cbind(out_list[[i]], beta_CR = out_list_M1[[i]][["res"]][["beta"]][["scale(post_contextual_risk)"]])
  out_list[[i]] <- cbind(out_list[[i]], se_CR = out_list_M1[[i]][["res"]][["se"]][["scale(post_contextual_risk)"]])
  out_list[[i]] <- cbind(out_list[[i]], W_CR = out_list_M1[[i]][["res"]][["W"]][["scale(post_contextual_risk)"]])
  out_list[[i]] <- cbind(out_list[[i]], p_val_CR = out_list_M1[[i]][["res"]][["p_val"]][["scale(post_contextual_risk)"]])
  out_list[[i]] <- cbind(out_list[[i]], q_val_CR = out_list_M1[[i]][["res"]][["q_val"]][["scale(post_contextual_risk)"]])

  out_list[[i]] <- cbind(out_list[[i]], beta_PR = out_list_M1[[i]][["res"]][["beta"]][["scale(post_parental_risk)"]])
  out_list[[i]] <- cbind(out_list[[i]], se_PR = out_list_M1[[i]][["res"]][["se"]][["scale(post_parental_risk)"]])
  out_list[[i]] <- cbind(out_list[[i]], W_PR = out_list_M1[[i]][["res"]][["W"]][["scale(post_parental_risk)"]])
  out_list[[i]] <- cbind(out_list[[i]], p_val_PR = out_list_M1[[i]][["res"]][["p_val"]][["scale(post_parental_risk)"]])
  out_list[[i]] <- cbind(out_list[[i]], q_val_PR = out_list_M1[[i]][["res"]][["q_val"]][["scale(post_parental_risk)"]])

  out_list[[i]] <- cbind(out_list[[i]], beta_IR = out_list_M1[[i]][["res"]][["beta"]][["scale(post_interpersonal_risk)"]])
  out_list[[i]] <- cbind(out_list[[i]], se_IR = out_list_M1[[i]][["res"]][["se"]][["scale(post_interpersonal_risk)"]])
  out_list[[i]] <- cbind(out_list[[i]], W_IR = out_list_M1[[i]][["res"]][["W"]][["scale(post_interpersonal_risk)"]])
  out_list[[i]] <- cbind(out_list[[i]], p_val_IR = out_list_M1[[i]][["res"]][["p_val"]][["scale(post_interpersonal_risk)"]])
  out_list[[i]] <- cbind(out_list[[i]], q_val_IR = out_list_M1[[i]][["res"]][["q_val"]][["scale(post_interpersonal_risk)"]])

  out_list[[i]] <- cbind(out_list[[i]], beta_DV = out_list_M1[[i]][["res"]][["beta"]][["scale(post_direct_victimization)"]])
  out_list[[i]] <- cbind(out_list[[i]], se_DV = out_list_M1[[i]][["res"]][["se"]][["scale(post_direct_victimization)"]])
  out_list[[i]] <- cbind(out_list[[i]], W_DV = out_list_M1[[i]][["res"]][["W"]][["scale(post_direct_victimization)"]])
  out_list[[i]] <- cbind(out_list[[i]], p_val_DV = out_list_M1[[i]][["res"]][["p_val"]][["scale(post_direct_victimization)"]])
  out_list[[i]] <- cbind(out_list[[i]], q_val_DV = out_list_M1[[i]][["res"]][["q_val"]][["scale(post_direct_victimization)"]])

} # end list loop


# make a 3D variable
resultSingle <- NULL

out_array <- simplify2array(out_list)

for (i in 1:dim(out_array)[1]) {

  asvname <- out_array[i, "ASV", 1]

  tablerow <- data.frame(
    pheno = "postnatal_stress",
    asv = asvname,
    genus = taxtable@.Data[rownames(taxtable@.Data)==asvname,"Genus"],
    family = taxtable@.Data[rownames(taxtable@.Data)==asvname,"Family"],
    order = taxtable@.Data[rownames(taxtable@.Data)==asvname,"Order"],
    class = taxtable@.Data[rownames(taxtable@.Data)==asvname,"Class"],
    phylum = taxtable@.Data[rownames(taxtable@.Data)==asvname,"Phylum"],
    #model = model,
    n = nrow(sample_data(micro_genus_selpart2_selgenus)),
    beta_LE_median = median(as.numeric(out_array[i,"beta_LE",])),
    beta_LE_q1 = summary(as.numeric(out_array[i,"beta_LE",]))[2][[1]],
    beta_LE_q3 = summary(as.numeric(out_array[i,"beta_LE",]))[5][[1]],
    beta_LE_varpct = abs(var(as.numeric(out_array[i,"beta_LE",]))/median(as.numeric(out_array[i,"beta_LE",]))*100),
    se_LE_median = median(as.numeric(out_array[i,"se_LE",])),
    se_LE_q1 = summary(as.numeric(out_array[i,"se_LE",]))[2][[1]],
    se_LE_q3 = summary(as.numeric(out_array[i,"se_LE",]))[5][[1]],
    se_LE_varpct = abs(var(as.numeric(out_array[i,"se_LE",]))/mean(as.numeric(out_array[i,"se_LE",]))*100),
    W_LE_median = median(as.numeric(out_array[i,"W_LE",])),
    W_LE_q1 = summary(as.numeric(out_array[i,"W_LE",]))[2][[1]],
    W_LE_q3 = summary(as.numeric(out_array[i,"W_LE",]))[5][[1]],
    W_LE_varpct = abs(var(as.numeric(out_array[i,"W_LE",]))/mean(as.numeric(out_array[i,"W_LE",]))*100),
    p_val_LE_median = median(as.numeric(out_array[i,"p_val_LE",])),
    p_val_LE_q1 = summary(as.numeric(out_array[i,"p_val_LE",]))[2][[1]],
    p_val_LE_q3 = summary(as.numeric(out_array[i,"p_val_LE",]))[5][[1]],
    p_val_LE_varpct = abs(var(as.numeric(out_array[i,"p_val_LE",]))/mean(as.numeric(out_array[i,"p_val_LE",]))*100),
    q_val_LE_median = median(as.numeric(out_array[i,"q_val_LE",])),
    q_val_LE_q1 = summary(as.numeric(out_array[i,"q_val_LE",]))[2][[1]],
    q_val_LE_q3 = summary(as.numeric(out_array[i,"q_val_LE",]))[5][[1]],
    q_val_LE_varpct = abs(var(as.numeric(out_array[i,"q_val_LE",]))/mean(as.numeric(out_array[i,"q_val_LE",]))*100),

    beta_CR_median = median(as.numeric(out_array[i,"beta_CR",])),
    beta_CR_q1 = summary(as.numeric(out_array[i,"beta_CR",]))[2][[1]],
    beta_CR_q3 = summary(as.numeric(out_array[i,"beta_CR",]))[5][[1]],
    beta_CR_varpct = abs(var(as.numeric(out_array[i,"beta_CR",]))/median(as.numeric(out_array[i,"beta_CR",]))*100),
    se_CR_median = median(as.numeric(out_array[i,"se_CR",])),
    se_CR_q1 = summary(as.numeric(out_array[i,"se_CR",]))[2][[1]],
    se_CR_q3 = summary(as.numeric(out_array[i,"se_CR",]))[5][[1]],
    se_CR_varpct = abs(var(as.numeric(out_array[i,"se_CR",]))/mean(as.numeric(out_array[i,"se_CR",]))*100),
    W_CR_median = median(as.numeric(out_array[i,"W_CR",])),
    W_CR_q1 = summary(as.numeric(out_array[i,"W_CR",]))[2][[1]],
    W_CR_q3 = summary(as.numeric(out_array[i,"W_CR",]))[5][[1]],
    W_CR_varpct = abs(var(as.numeric(out_array[i,"W_CR",]))/mean(as.numeric(out_array[i,"W_CR",]))*100),
    p_val_CR_median = median(as.numeric(out_array[i,"p_val_CR",])),
    p_val_CR_q1 = summary(as.numeric(out_array[i,"p_val_CR",]))[2][[1]],
    p_val_CR_q3 = summary(as.numeric(out_array[i,"p_val_CR",]))[5][[1]],
    p_val_CR_varpct = abs(var(as.numeric(out_array[i,"p_val_CR",]))/mean(as.numeric(out_array[i,"p_val_CR",]))*100),
    q_val_CR_median = median(as.numeric(out_array[i,"q_val_CR",])),
    q_val_CR_q1 = summary(as.numeric(out_array[i,"q_val_CR",]))[2][[1]],
    q_val_CR_q3 = summary(as.numeric(out_array[i,"q_val_CR",]))[5][[1]],
    q_val_CR_varpct = abs(var(as.numeric(out_array[i,"q_val_CR",]))/mean(as.numeric(out_array[i,"q_val_CR",]))*100),

    beta_PR_median = median(as.numeric(out_array[i,"beta_PR",])),
    beta_PR_q1 = summary(as.numeric(out_array[i,"beta_PR",]))[2][[1]],
    beta_PR_q3 = summary(as.numeric(out_array[i,"beta_PR",]))[5][[1]],
    beta_PR_varpct = abs(var(as.numeric(out_array[i,"beta_PR",]))/median(as.numeric(out_array[i,"beta_PR",]))*100),
    se_PR_median = median(as.numeric(out_array[i,"se_PR",])),
    se_PR_q1 = summary(as.numeric(out_array[i,"se_PR",]))[2][[1]],
    se_PR_q3 = summary(as.numeric(out_array[i,"se_PR",]))[5][[1]],
    se_PR_varpct = abs(var(as.numeric(out_array[i,"se_PR",]))/mean(as.numeric(out_array[i,"se_PR",]))*100),
    W_PR_median = median(as.numeric(out_array[i,"W_PR",])),
    W_PR_q1 = summary(as.numeric(out_array[i,"W_PR",]))[2][[1]],
    W_PR_q3 = summary(as.numeric(out_array[i,"W_PR",]))[5][[1]],
    W_PR_varpct = abs(var(as.numeric(out_array[i,"W_PR",]))/mean(as.numeric(out_array[i,"W_PR",]))*100),
    p_val_PR_median = median(as.numeric(out_array[i,"p_val_PR",])),
    p_val_PR_q1 = summary(as.numeric(out_array[i,"p_val_PR",]))[2][[1]],
    p_val_PR_q3 = summary(as.numeric(out_array[i,"p_val_PR",]))[5][[1]],
    p_val_PR_varpct = abs(var(as.numeric(out_array[i,"p_val_PR",]))/mean(as.numeric(out_array[i,"p_val_PR",]))*100),
    q_val_PR_median = median(as.numeric(out_array[i,"q_val_PR",])),
    q_val_PR_q1 = summary(as.numeric(out_array[i,"q_val_PR",]))[2][[1]],
    q_val_PR_q3 = summary(as.numeric(out_array[i,"q_val_PR",]))[5][[1]],
    q_val_PR_varpct = abs(var(as.numeric(out_array[i,"q_val_PR",]))/mean(as.numeric(out_array[i,"q_val_PR",]))*100),

    beta_IR_median = median(as.numeric(out_array[i,"beta_IR",])),
    beta_IR_q1 = summary(as.numeric(out_array[i,"beta_IR",]))[2][[1]],
    beta_IR_q3 = summary(as.numeric(out_array[i,"beta_IR",]))[5][[1]],
    beta_IR_varpct = abs(var(as.numeric(out_array[i,"beta_IR",]))/median(as.numeric(out_array[i,"beta_IR",]))*100),
    se_IR_median = median(as.numeric(out_array[i,"se_IR",])),
    se_IR_q1 = summary(as.numeric(out_array[i,"se_IR",]))[2][[1]],
    se_IR_q3 = summary(as.numeric(out_array[i,"se_IR",]))[5][[1]],
    se_IR_varpct = abs(var(as.numeric(out_array[i,"se_IR",]))/mean(as.numeric(out_array[i,"se_IR",]))*100),
    W_IR_median = median(as.numeric(out_array[i,"W_IR",])),
    W_IR_q1 = summary(as.numeric(out_array[i,"W_IR",]))[2][[1]],
    W_IR_q3 = summary(as.numeric(out_array[i,"W_IR",]))[5][[1]],
    W_IR_varpct = abs(var(as.numeric(out_array[i,"W_IR",]))/mean(as.numeric(out_array[i,"W_IR",]))*100),
    p_val_IR_median = median(as.numeric(out_array[i,"p_val_IR",])),
    p_val_IR_q1 = summary(as.numeric(out_array[i,"p_val_IR",]))[2][[1]],
    p_val_IR_q3 = summary(as.numeric(out_array[i,"p_val_IR",]))[5][[1]],
    p_val_IR_varpct = abs(var(as.numeric(out_array[i,"p_val_IR",]))/mean(as.numeric(out_array[i,"p_val_IR",]))*100),
    q_val_IR_median = median(as.numeric(out_array[i,"q_val_IR",])),
    q_val_IR_q1 = summary(as.numeric(out_array[i,"q_val_IR",]))[2][[1]],
    q_val_IR_q3 = summary(as.numeric(out_array[i,"q_val_IR",]))[5][[1]],
    q_val_IR_varpct = abs(var(as.numeric(out_array[i,"q_val_IR",]))/mean(as.numeric(out_array[i,"q_val_IR",]))*100),

    beta_DV_median = median(as.numeric(out_array[i,"beta_DV",])),
    beta_DV_q1 = summary(as.numeric(out_array[i,"beta_DV",]))[2][[1]],
    beta_DV_q3 = summary(as.numeric(out_array[i,"beta_DV",]))[5][[1]],
    beta_DV_varpct = abs(var(as.numeric(out_array[i,"beta_DV",]))/median(as.numeric(out_array[i,"beta_DV",]))*100),
    se_DV_median = median(as.numeric(out_array[i,"se_DV",])),
    se_DV_q1 = summary(as.numeric(out_array[i,"se_DV",]))[2][[1]],
    se_DV_q3 = summary(as.numeric(out_array[i,"se_DV",]))[5][[1]],
    se_DV_varpct = abs(var(as.numeric(out_array[i,"se_DV",]))/mean(as.numeric(out_array[i,"se_DV",]))*100),
    W_DV_median = median(as.numeric(out_array[i,"W_DV",])),
    W_DV_q1 = summary(as.numeric(out_array[i,"W_DV",]))[2][[1]],
    W_DV_q3 = summary(as.numeric(out_array[i,"W_DV",]))[5][[1]],
    W_DV_varpct = abs(var(as.numeric(out_array[i,"W_DV",]))/mean(as.numeric(out_array[i,"W_DV",]))*100),
    p_val_DV_median = median(as.numeric(out_array[i,"p_val_DV",])),
    p_val_DV_q1 = summary(as.numeric(out_array[i,"p_val_DV",]))[2][[1]],
    p_val_DV_q3 = summary(as.numeric(out_array[i,"p_val_DV",]))[5][[1]],
    p_val_DV_varpct = abs(var(as.numeric(out_array[i,"p_val_DV",]))/mean(as.numeric(out_array[i,"p_val_DV",]))*100),
    q_val_DV_median = median(as.numeric(out_array[i,"q_val_DV",])),
    q_val_DV_q1 = summary(as.numeric(out_array[i,"q_val_DV",]))[2][[1]],
    q_val_DV_q3 = summary(as.numeric(out_array[i,"q_val_DV",]))[5][[1]],
    q_val_DV_varpct = abs(var(as.numeric(out_array[i,"q_val_DV",]))/mean(as.numeric(out_array[i,"q_val_DV",]))*100),
    stringsAsFactors = FALSE)

  resultSingle <- rbind(resultSingle, tablerow)

} # end for ASV loop

rownames(resultSingle) <- NULL

resultSingle <- resultSingle[order(resultSingle$p_val_CR_median),]


write.table(resultSingle, file = "ASV_Abundances_WAS_ANCOMB_M1_Table_perstressors_scaled_230808.txt", col.names = TRUE, row.names = FALSE, sep = "\t", quote = F)


resultSingle_LE <- resultSingle[,c(1:8,9:28)]
resultSingle_CR <- resultSingle[,c(1:8,29:48)]
resultSingle_PR <- resultSingle[,c(1:8,49:68)]
resultSingle_IR <- resultSingle[,c(1:8,69:88)]
resultSingle_DV <- resultSingle[,c(1:8,89:108)]

resultSingle_LE <- resultSingle_LE[order(resultSingle_LE$p_val_LE_median),]
resultSingle_CR <- resultSingle_CR[order(resultSingle_CR$p_val_CR_median),]
resultSingle_PR <- resultSingle_PR[order(resultSingle_PR$p_val_PR_median),]
resultSingle_IR <- resultSingle_IR[order(resultSingle_IR$p_val_IR_median),]
resultSingle_DV <- resultSingle_DV[order(resultSingle_DV$p_val_DV_median),]


write.table(resultSingle_LE, file = "ASV_Abundances_WAS_ANCOMB_M1_Table_perstressors_LE_scaled_230808.txt", col.names = TRUE, row.names = FALSE, sep = "\t", quote = F)
write.table(resultSingle_CR, file = "ASV_Abundances_WAS_ANCOMB_M1_Table_perstressors_CR_scaled_230808.txt", col.names = TRUE, row.names = FALSE, sep = "\t", quote = F)
write.table(resultSingle_PR, file = "ASV_Abundances_WAS_ANCOMB_M1_Table_perstressors_PR_scaled_230808.txt", col.names = TRUE, row.names = FALSE, sep = "\t", quote = F)
write.table(resultSingle_IR, file = "ASV_Abundances_WAS_ANCOMB_M1_Table_perstressors_IR_scaled_230808.txt", col.names = TRUE, row.names = FALSE, sep = "\t", quote = F)
write.table(resultSingle_DV, file = "ASV_Abundances_WAS_ANCOMB_M1_Table_perstressors_DV_scaled_230808.txt", col.names = TRUE, row.names = FALSE, sep = "\t", quote = F)


min(resultSingle$q_val_LE_median)
min(resultSingle$q_val_CR_median)
min(resultSingle$q_val_PR_median)
min(resultSingle$q_val_IR_median)
min(resultSingle$q_val_DV_median)

resultSingle <- resultSingle[order(resultSingle$p_val_CR_median),]
resultSingle[1:4,c("pheno","asv","taxon","n","beta_CR_median","se_CR_median","p_val_CR_median","q_val_CR_median","p_val_CR_min","p_val_CR_max")]




