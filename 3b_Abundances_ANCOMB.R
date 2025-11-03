#######################################################
### ELS - microbiome              ###### Abundances ###
#######################################################


################
###Load packages
################
library(mice)
library(miceadds)     #for datalist2mids()

#library(phyloseq)
library(microbiome)

library(lme4)         #for lm()
library(parallel)     #for mclapply()
library(MASS)         #for rlm()
library(lsr)          #for tFrame()

library(rlang)
library(phyloseq)
library(dplyr)
library(ggrepel)

# if (!require("BiocManager", quietly = TRUE))
#   install.packages("BiocManager")
# 
# BiocManager::install("ANCOMBC")

library(ANCOMBC)


############
###Load data
############
#imputed file
load(file="/home/r.mulder/GENR3/Projects/Microbiome/Data/els_microbiome_pheno_imputed_230315.RData")   # pheno_subvars_imp

#genera
#load(file="/home/r.mulder/GENR3/Projects/Microbiome/Data/micro_genera_clr_230105.RData")               # micro_genera.clr

#phyloseq object genera
micro_genus_selpart_selgenus <- readRDS("/home/r.mulder/GENR3/Projects/Microbiome/Data/GenR_phyloseq_TotalAbundance-SamplePrevalence-flt_tree_v138_ASV-IDs_07102021_togenera_230105.rds")




#############################
### Select imputed pheno file
#############################
# merge
pheno_imp.list <- datlist_create(pheno_subvars_imp)

#improve data
pheno_imp.list <- lapply(pheno_imp.list, function(x){
  x <- x[x$elsmicrobiome_present=="yes",]
  #x <- merge(x, micro_genera.clr, by.x="IDC", by.y="row.names", all.x=TRUE)
  x
})

#put it back
pheno_subvars_imp_sel <- datlist2mids(pheno_imp.list)   #misleading, this is actually not a list

#select to check
imp30_sel     <- complete(pheno_subvars_imp_sel,30)   #get the 30th imputation

nrow(imp30_sel)
#2004 


##########################
### Select phyloseq object
##########################
micro_genus_selpart2_selgenus <- prune_samples(sample_names(micro_genus_selpart_selgenus) %in% imp30_sel$IDC, micro_genus_selpart_selgenus)


#check
dim(as.data.frame(micro_genus_selpart2_selgenus@otu_table@.Data))
# 2004  104

identical(imp30_sel$IDC, sample_names(micro_genus_selpart_selgenus))
# FALSE
# I will take care of this below


### remove phenotype columns, will merge in my own in each loop for each imputation
dim(sample_data(micro_genus_selpart2_selgenus))
# 2004   18

sample_data(micro_genus_selpart2_selgenus)[,2:18] <- list(NULL)

dim(sample_data(micro_genus_selpart2_selgenus))
# 2004    1

#now it only has IDC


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
#2218 

identical(as.character(sample_data(micro_genus_selpart2_selgenus)$IDC), as.character(imp30_sel$IDC))
# TRUE


# #################################
# ###Reorder CLR-transformed genera
# #################################
# 
# ###First participants
# 
# #first check
# identical(as.character(sample_data(micro_genus_selpart2_selgenus)$IDC), rownames(micro_genera.clr))
# #FALSE
# 
# micro_genera.clr <- micro_genera.clr[match(sample_data(micro_genus_selpart2_selgenus)$IDC, rownames(micro_genera.clr)),]
# 
# #check again
# identical(as.character(sample_data(micro_genus_selpart2_selgenus)$IDC), rownames(micro_genera.clr))
# #TRUE
# identical(rownames(micro_genus_selpart2_selgenus@otu_table), rownames(micro_genera.clr))
# #TRUE
# 
# ###Then check genera
# identical(colnames(micro_genus_selpart2_selgenus@otu_table), colnames(micro_genera.clr))
# #TRUE
# 
# 
# #######################################################
# ###Replace ASVs with CLR-transformed genera in phyloseq
# #######################################################
# micro_genus_selpart2_selgenus@otu_table@.Data <- as.matrix(micro_genera.clr)

# ##dit is niet nodig:
# #https://github.com/FrederickHuangLin/ANCOMBC/issues/19 
# #The ANCOM-BC methodology is developed for differential abundance analysis with regards to absolute abundances, i.e. reading in raw counts data is required. Using fractional relative abundances is highly not recommended.

# #https://microbiome.github.io/OMA/differential-abundance.html - also doesn't mention that CLR transformation is necessary, even though it shows it for the others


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
  out = ancombc(phyloseq = micro_genus_selpart2_selgenus, formula = "scale(postnatal_stress_min50) + sex_boy + AgeCollect + 
                C1 + C2 + C3 + C4 + C5 + 
                TimeInMail + DNAIsolationBatch + SeqBatch_2cat + Season_Production", 
                p_adj_method = "fdr", zero_cut = 0.90, lib_cut = 1000, 
                group = NULL, struc_zero = FALSE, neg_lb = TRUE, tol = 1e-5, 
                max_iter = 100, conserve = TRUE, alpha = 0.05, global = FALSE)    
  # NOTE:  Robert lijkt group te specificeren als gedichotomiseerde CBCL variable (>0 = 1). Maar zet ook CBCL var als variabele of interest. 
  #        Hij had ook struc_zero = TRUE (whether to detect structural zeros), maar dit kan volgens documentation alleen als group niet 'NULL' is. (struc_zero default waarde is FALSE)
  #        Hij had ook neg_lb = TRUE: whether to classify taxon as structural zero in corresponding study group using lower asymptotic bound en dit kan blijkbaar nog steeds
  # NOTE2: Robert had ook Number of Reads - als categorie omdat hij niet runde als continue. Maar de reden daarvoor was dat ANCOMB al corrigeert voor no. reads. Dus hoeft er niet in. 
  
  out
  
}



###Run the function
out_list_M1 <- mclapply(1:length(pheno_imp.list), ancomb_M1, mc.cores=4)


############
###Save - M1
############
save(out_list_M1, file="/home/r.mulder/GENR3/Projects/Microbiome/Results/Abundances/ANCOMB/ASV_Abundances_WAS_ANCOMB_M1_230316.RData")






##################
### Obtain results
##################
load(file="/home/r.mulder/GENR3/Projects/Microbiome/Results/Abundances/ANCOMB/ASV_Abundances_WAS_ANCOMB_M1_230316.RData")   #out_list_M1

taxtable <- tax_table(micro_genus_selpart2_selgenus)


# one table per model
out_list <- NULL

for (i in 1:length(out_list_M1)){

  # collect out's in list
  out_list[[i]] <- rownames(out_list_M1[[i]][["res"]][["beta"]])
  out_list[[i]] <- cbind(out_list[[i]], ASV = rownames(out_list_M1[[i]][["res"]][["beta"]]))
  out_list[[i]] <- cbind(out_list[[i]], beta = out_list_M1[[i]][["res"]][["beta"]][["scale(postnatal_stress_min50)"]])
  out_list[[i]] <- out_list[[i]][,2:3]
  out_list[[i]] <- cbind(out_list[[i]], se = out_list_M1[[i]][["res"]][["se"]][["scale(postnatal_stress_min50)"]])
  out_list[[i]] <- cbind(out_list[[i]], W = out_list_M1[[i]][["res"]][["W"]][["scale(postnatal_stress_min50)"]])
  out_list[[i]] <- cbind(out_list[[i]], p_val = out_list_M1[[i]][["res"]][["p_val"]][["scale(postnatal_stress_min50)"]])
  out_list[[i]] <- cbind(out_list[[i]], q_val = out_list_M1[[i]][["res"]][["q_val"]][["scale(postnatal_stress_min50)"]])

} # end list loop


# out_list <- NULL    # this works better, doesn't make the numbers as characters, but then simplify2array doesn't work
#
# for (i in 1:length(out_list_M1)){
#
#   # collect out's in list
#   out_list[[i]] <- data.frame(ASV = rownames(out_list_M1[[i]][["res"]][["beta"]]),
#                               beta = out_list_M1[[i]][["res"]][["beta"]][["scale(postnatal_stress_min50)"]],
#                               se = out_list_M1[[i]][["res"]][["se"]][["scale(postnatal_stress_min50)"]],
#                               W = out_list_M1[[i]][["res"]][["W"]][["scale(postnatal_stress_min50)"]],
#                               p_val = out_list_M1[[i]][["res"]][["p_val"]][["scale(postnatal_stress_min50)"]],
#                               q_val = out_list_M1[[i]][["res"]][["q_val"]][["scale(postnatal_stress_min50)"]],
#                               stringsAsFactors = FALSE)
#
# } # end list loop


# make a 3D variable - verschil met vorige versie: nu 3IQR
resultSingle <- NULL

out_array <- simplify2array(out_list)

for (i in 1:dim(out_array)[1]) {

  asvname <- out_array[i, "ASV", 1]

  tablerow <- data.frame(
    pheno = "postnatal_stress",
    asv = asvname[[1]],
    genus = taxtable@.Data[rownames(taxtable@.Data)==asvname,"Genus"],
    family = taxtable@.Data[rownames(taxtable@.Data)==asvname,"Family"],
    order = taxtable@.Data[rownames(taxtable@.Data)==asvname,"Order"],
    class = taxtable@.Data[rownames(taxtable@.Data)==asvname,"Class"],
    phylum = taxtable@.Data[rownames(taxtable@.Data)==asvname,"Phylum"],
    #model = model,
    n = nrow(sample_data(micro_genus_selpart2_selgenus)),
    beta_median = median(as.numeric(out_array[i,"beta",])),
    beta_q1 = summary(as.numeric(out_array[i,"beta",]))[2][[1]],
    beta_q3 = summary(as.numeric(out_array[i,"beta",]))[5][[1]],
    beta_varpct = abs(var(as.numeric(out_array[i,"beta",]))/median(as.numeric(out_array[i,"beta",]))*100),
    se_median = median(as.numeric(out_array[i,"se",])),
    se_q1 = summary(as.numeric(out_array[i,"se",]))[2][[1]],
    se_q3 = summary(as.numeric(out_array[i,"se",]))[5][[1]],
    se_varpct = abs(var(as.numeric(out_array[i,"se",]))/mean(as.numeric(out_array[i,"se",]))*100),
    W_median = median(as.numeric(out_array[i,"W",])),
    W_q1 = summary(as.numeric(out_array[i,"W",]))[2][[1]],
    W_q3 = summary(as.numeric(out_array[i,"W",]))[5][[1]],
    W_varpct = abs(var(as.numeric(out_array[i,"W",]))/mean(as.numeric(out_array[i,"W",]))*100),
    p_val_median = median(as.numeric(out_array[i,"p_val",])),
    p_val_q1 = summary(as.numeric(out_array[i,"p_val",]))[2][[1]],
    p_val_q3 = summary(as.numeric(out_array[i,"p_val",]))[5][[1]],
    p_val_varpct = abs(var(as.numeric(out_array[i,"p_val",]))/mean(as.numeric(out_array[i,"p_val",]))*100),
    q_val_median = median(as.numeric(out_array[i,"q_val",])),
    q_val_q1 = summary(as.numeric(out_array[i,"q_val",]))[2][[1]],
    q_val_q3 = summary(as.numeric(out_array[i,"q_val",]))[5][[1]],
    q_val_varpct = abs(var(as.numeric(out_array[i,"q_val",]))/mean(as.numeric(out_array[i,"q_val",]))*100),
    stringsAsFactors = FALSE)

  
  resultSingle <- rbind(resultSingle, tablerow)

} # end for ASV loop

rownames(resultSingle) <- NULL

resultSingle <- resultSingle[order(resultSingle$p_val_median),]

resultSingle$p_val_median_FDR <- p.adjust(resultSingle$p_val_median, method="fdr")

write.table(resultSingle, file = "/home/r.mulder/GENR3/Projects/Microbiome/Results/Abundances/ANCOMB/ASV_Abundances_WAS_ANCOMB_M1_Table_230808.txt", col.names = TRUE, row.names = FALSE, sep = "\t", quote = F)

resultSingle[1:10,]
#               pheno    asv                        taxon    n beta_median
# 27 postnatal_stress  ASV56                      CAG-352 2004  0.15700567
# 39 postnatal_stress ASV100 Lachnospiraceae ND3007 group 2004 -0.10963516
# 71 postnatal_stress ASV284                 Holdemanella 2004  0.10053531
# 85 postnatal_stress ASV420                Desulfovibrio 2004  0.07619010
# 66 postnatal_stress ASV239                         <NA> 2004 -0.09889330
# 33 postnatal_stress  ASV71              Intestinibacter 2004  0.09229503
# 13 postnatal_stress  ASV19                         <NA> 2004  0.08287566
# 83 postnatal_stress ASV393                   Prevotella 2004  0.07586534
# 99 postnatal_stress ASV909       Erysipelatoclostridium 2004 -0.05443647
# 43 postnatal_stress ASV120  Erysipelotrichaceae UCG-003 2004 -0.07712682
#       beta_min    beta_max beta_varpct  se_median     se_min     se_max
# 27  0.14330064  0.17523437  0.05020323 0.05849103 0.05820072 0.05892243
# 39 -0.12651389 -0.09670028  0.04117329 0.04398422 0.04374475 0.04434223
# 71  0.08815292  0.11669896  0.04585636 0.04574821 0.04533489 0.04634141
# 85  0.06595431  0.08822940  0.05820058 0.03771560 0.03734368 0.03809528
# 66 -0.11544242 -0.08029395  0.07167768 0.05018480 0.04970395 0.05056089
# 33  0.08270576  0.10021900  0.01982062 0.04742258 0.04712495 0.04777028
# 13  0.07574537  0.09927669  0.05221230 0.04277159 0.04235946 0.04323846
# 83  0.06544622  0.08755671  0.04100535 0.04017094 0.03966381 0.04054213
# 99 -0.06727307 -0.04289309  0.06929172 0.02943147 0.02926939 0.02961813
# 43 -0.09227295 -0.06971067  0.03252754 0.04449959 0.04418869 0.04465877
#      se_varpct  W_median     W_min     W_max  W_varpct p_val_median
# 27 5.212396e-05  2.684579  2.445932  2.988367 0.8418650  0.007262351
# 39 2.791696e-05 -2.498177 -2.872725 -2.196357 0.9365839  0.012483415
# 71 1.331209e-04  2.200448  1.941540  2.542182 0.9426668  0.027778821
# 85 9.995372e-05  2.029180  1.731299  2.349839 1.5645194  0.042441208
# 66 6.930587e-05 -1.976470 -2.294876 -1.597855 1.4524948  0.048106094
# 33 4.331488e-05  1.948773  1.755031  2.111743 0.3965718  0.051322582
# 13 1.313023e-04  1.930859  1.756721  2.321954 1.2327834  0.053516030
# 83 1.111663e-04  1.896511  1.630685  2.178732 0.9722375  0.057893742
# 99 2.737567e-05 -1.850604 -2.287839 -1.459592 2.3921066  0.064246432
# 43 2.654271e-05 -1.735773 -2.076016 -1.572345 0.7117049  0.082607960
#      p_val_min  p_val_max p_val_varpct q_val_median q_val_min q_val_max
# 27 0.002804727 0.01444783    0.1462865    0.5915900 0.2888869 0.7369113
# 39 0.004069481 0.02806643    0.2617838    0.6103314 0.3893942 0.7380417
# 71 0.011016266 0.05219287    0.3685726    0.6515552 0.4598947 0.7380417
# 85 0.018781517 0.08339845    0.7521559    0.6579183 0.4598947 0.7380417
# 66 0.021740244 0.11007529    0.8940627    0.6712153 0.5664218 0.7536797
# 33 0.034708535 0.07925397    0.2236522    0.6579183 0.4598947 0.7380417
# 13 0.020235396 0.07896540    0.5444615    0.6579183 0.4598947 0.7401593
# 83 0.029351565 0.10295676    0.5607706    0.6608975 0.4598947 0.7380417
# 99 0.022146883 0.14440236    1.4530830    0.6745366 0.5664218 0.7536797
# 43 0.037892498 0.11587049    0.4112548    0.6712153 0.5664218 0.7401593
#    q_val_varpct p_val_median_FDR
# 27    2.2603135        0.6428959
# 39    1.4284288        0.6428959
# 71    0.9381532        0.6878803
# 85    0.8869780        0.6878803
# 66    0.4373043        0.6878803
# 33    0.6673779        0.6878803
# 13    0.9523991        0.6878803
# 83    0.6868581        0.6878803
# 99    0.4631965        0.6878803
# 43    0.4584276        0.6878803



#resultSingle <- read.table("/home/r.mulder/GENR3/Projects/Microbiome/Results/Abundances/ANCOMB/ASV_Abundances_WAS_ANCOMB_M1_Table_230316.txt", sep="\t",header=TRUE)





#####################################
###Compare met sensitiviteits analyse
#####################################
load(file="/home/r.mulder/GENR3/Projects/Microbiome/Results/Abundances/RLM/ASV_Abundances_WAS_RLM_M1_230316.RData")  # awas

names <- c("stress.estimate", "stress.se", "stress.stat", "stress.df", "stress.p",
           "sex_boy.estimate", "sex_boy.se", "sex_boy.stat", "sex_boy.df", "sex_boy.p",
           "age_f9.estimate", "age_f9.se", "age_f9.stat", "age_f9.df", "age_f9.p",
           "genPC1.estimate", "genPC1.se", "genPC1.stat", "genPC1.df", "genPC1.p",
           "genPC2.estimate", "genPC2.se", "genPC2.stat", "genPC2.df", "genPC2.p",
           "genPC3.estimate", "genPC3.se", "genPC3.stat", "genPC3.df", "genPC3.p",
           "genPC4.estimate", "genPC4.se", "genPC4.stat", "genPC4.df", "genPC4.p",
           "genPC5.estimate", "genPC5.se", "genPC5.stat", "genPC5.df", "genPC5.p",
           "time_inmail.estimate", "time_inmail.se", "time_inmail.stat", "time_inmail.df", "time_inmail.p",
           "dnaisolbatch.estimate", "dnaisolbatch.se", "dnaisolbatch.stat", "dnaisolbatch.df", "dnaisolbatch.p",
           "seqbatch.estimate", "seqbatch.se", "seqbatch.stat", "seqbatch.df", "seqbatch.p",
           "season_spring.estimate", "season_spring.se", "season_spring.stat", "season_spring.df", "season_spring.p",
           "season_summer.estimate", "season_summer.se", "season_summer.stat", "season_summer.df", "season_summer.p",
           "season_winter.estimate", "season_winter.se", "season_winter.stat", "season_winter.df", "season_winter.p",
           "nr_reads.estimate", "nr_reads.se", "nr_reads.stat", "nr_reads.df", "nr_reads.p")



df    <- as.data.frame(awas[1:length(awas)], names)
df    <- tFrame(as.data.frame(awas, names))

setdiff(as.character(rownames(df)), as.character(resultSingle$asv))
# "ASV380"

#this one we lost in ancombc for some reason

df <- df[rownames(df) %in% as.character(as.character(resultSingle$asv)), ]
df <- df[match(as.character(as.character(resultSingle$asv)), rownames(df)),]
identical(as.character(rownames(df)), as.character(as.character(resultSingle$asv)))
#TRUE

p_ancomb <- resultSingle$p_val_median
p_rlm    <- df$stress.p

cor.test(p_ancomb, p_rlm)
# data:  p_ancomb and p_rlm
# t = 8.4678, df = 101, p-value = 2.081e-13
# alternative hypothesis: true correlation is not equal to 0
# 95 percent confidence interval:
#   0.5150493 0.7449767
# sample estimates:
#   cor
# 0.6443487



est_ancomb <- resultSingle$beta_median
est_rlm    <- df$stress.estimate
cor.test(est_ancomb, est_rlm)
# data:  est_ancomb and est_rlm
# t = 17.361, df = 101, p-value < 2.2e-16
# alternative hypothesis: true correlation is not equal to 0
# 95 percent confidence interval:
#   0.8071155 0.9070615
# sample estimates:
#   cor
# 0.8654583


cor.test(est_ancomb, est_rlm)$p.value
# 4.385254e-32



#what about estimates and se, one larger than the other?

summary(est_ancomb, est_rlm)
#       Min.    1st Qu.     Median       Mean    3rd Qu.       Max.
# -0.0957179 -0.0301835 -0.0014935 -0.0009037  0.0218775  0.1347591
#so estimate ancomb bc is typically a little bit smaller

summary(resultSingle$se_median, df$stress.se)
# Min. 1st Qu.  Median    Mean 3rd Qu.    Max.
# 0.02198 0.03360 0.03861 0.03966 0.04377 0.08596
# and SE is typically a little bit larger with ancomb bc





