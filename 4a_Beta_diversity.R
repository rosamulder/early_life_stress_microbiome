###########################################################
### ELS - microbiome              ###### Beta diversity ###
###########################################################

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


############
###Load data
############
load(file="els_microbiome_pheno_imputed_230315.RData")   # pheno_subvars_imp

#genera
load(file="micro_genera_clr_230105.RData")               # micro_genera.clr 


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
pheno_subvars_imp_sel <- datlist2mids(pheno_imp.list)   #misleading, this is actually not a list

#select to check
imp30_sel     <- complete(pheno_subvars_imp_sel,30)   #get the 30th imputation

nrow(imp30_sel)



micro_genera.clr <- micro_genera.clr[rownames(micro_genera.clr)%in%imp30_sel$IDC,]

#check
dim(micro_genera.clr)

# should be the number of participants in selected pheno set
identical(rownames(micro_genera.clr), imp30_sel$IDC)

#order
micro_genera.clr <- micro_genera.clr[match(imp30_sel$IDC, rownames(micro_genera.clr)),]

#check again
identical(as.numeric(rownames(micro_genera.clr)), imp30_sel$IDC)



# The species that remained after filtering were put in a variable for looping through the columns
species_filtered_vars <- colnames(micro_genera.clr)


###############################################################
### CHOOSE TABLE                                            ###
### different analyses and tables are manually chosen here  ###
###############################################################
### MODEL 1
# SPECIES LEVEL
analysis_label <- "species" # to be used in filename
OTUtable.clr <- data.frame(pheno_imp.list[[1]][,species_filtered_vars]) # here I take out the OUT table of the filtered species


###Set the function
adonis_onimputed_M1 <- function(x){

  listx       <- complete(pheno_subvars_imp_sel, x)

  TEMP_OTU <- OTUtable.clr
  
  # select and run model
  fit <- adonis2(TEMP_OTU ~ sex_boy + AgeCollect + 
                    C1 + C2 + C3 + C4 + C5 + 
                    TimeInMail + DNAIsolationBatch + SeqBatch_2cat + Season_Production + 
                    scale(postnatal_stress_min50),                                                                 # phenotype of interest is now LAST
                    data = listx,
                    permutations = 999, method = "euclidean")

  # collect fits in list
  fit
}



###Run the function
FIT_LIST_M1 <- mclapply(1:length(pheno_imp.list), adonis_onimputed_M1, mc.cores=4)

  
###Save   
filename <- "beta_fit_list_genera_M1_nornreads_230927.Rda"
saveRDS(FIT_LIST_M1, file = filename)

rm(FIT_LIST_M1)





####################################################################### INTERPRET

FIT_LIST_M1 <- readRDS("beta_fit_list_genera_M1_nornreads_230927.Rda")


variablename <- "scale(postnatal_stress_min50)"

modellen <- list(FIT_LIST_M1)

resultPool <- NULL

i <- 0

for(model in modellen){

  i <- i +1

  F <- sapply(model, function(dat){ na.omit(dat$F[rownames(dat)%in%variablename]) })    
  R2  <- sapply(model, function(dat){na.omit(dat$R2[rownames(dat)%in%variablename])})
  p  <- sapply(model, function(dat){na.omit(dat[,"Pr(>F)"][rownames(dat)%in%variablename])})

  tablerow <- data.frame(
    model = paste0("model_",i),
    n_imp = length(FIT_LIST_M1),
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

write.table(resultPool, file = "Beta_div_median_pool_adonis_nornreads_230927.txt", col.names = TRUE, row.names = FALSE, sep = "\t", quote = FALSE)


resultPool






