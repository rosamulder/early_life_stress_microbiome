#######################################################################
### ELS - microbiome              ###### Abundances sensitivity RLM ###
#######################################################################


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


############
###Load data
############
#imputed file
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
identical(rownames(micro_genera.clr), imp30_sel$IDC)


###############
###Genera names
###############
genera        <- colnames(micro_genera.clr)
names(genera) <- genera



########
###A-WAS
########
#create ewas function
pooledrlm <- function(x){

 # tryCatch({

    #first add genus to dataset
    genus           <- micro_genera.clr[,x]
    set.seed(31415)
    pheno_subvars_imp_sel2  <- mice:::cbind.mids(pheno_subvars_imp_sel, genus)     # important that pheno and ch3 are in the same order!

    #pooled regressions
    regr  <- summary(pool(with(pheno_subvars_imp_sel2, rlm(genus ~ scale(postnatal_stress_min50) + sex_boy + AgeCollect + C1 + C2 + C3 + C4 + C5 + TimeInMail + DNAIsolationBatch + SeqBatch_2cat + Season_Production + Number_of_Reads))))

    #get results
    stress.estimate  <- regr[regr$term=="scale(postnatal_stress_min50)","estimate"]
    stress.se        <- regr[regr$term=="scale(postnatal_stress_min50)","std.error"]
    stress.stat      <- regr[regr$term=="scale(postnatal_stress_min50)","statistic"]
    stress.df        <- regr[regr$term=="scale(postnatal_stress_min50)","df"]
    stress.p         <- regr[regr$term=="scale(postnatal_stress_min50)","p.value"]

    sex_boy.estimate  <- regr[regr$term=="sex_boy1_boy","estimate"]
    sex_boy.se        <- regr[regr$term=="sex_boy1_boy","std.error"]
    sex_boy.stat      <- regr[regr$term=="sex_boy1_boy","statistic"]
    sex_boy.df        <- regr[regr$term=="sex_boy1_boy","df"]
    sex_boy.p         <- regr[regr$term=="sex_boy1_boy","p.value"]
    
    age_f9.estimate  <- regr[regr$term=="AgeCollect","estimate"]
    age_f9.se        <- regr[regr$term=="AgeCollect","std.error"]
    age_f9.stat      <- regr[regr$term=="AgeCollect","statistic"]
    age_f9.df        <- regr[regr$term=="AgeCollect","df"]
    age_f9.p         <- regr[regr$term=="AgeCollect","p.value"]
    
    genPC1.estimate  <- regr[regr$term=="C1","estimate"]
    genPC1.se        <- regr[regr$term=="C1","std.error"]
    genPC1.stat      <- regr[regr$term=="C1","statistic"]
    genPC1.df        <- regr[regr$term=="C1","df"]
    genPC1.p         <- regr[regr$term=="C1","p.value"]

    genPC2.estimate  <- regr[regr$term=="C2","estimate"]
    genPC2.se        <- regr[regr$term=="C2","std.error"]
    genPC2.stat      <- regr[regr$term=="C2","statistic"]
    genPC2.df        <- regr[regr$term=="C2","df"]
    genPC2.p         <- regr[regr$term=="C2","p.value"]

    genPC3.estimate  <- regr[regr$term=="C3","estimate"]
    genPC3.se        <- regr[regr$term=="C3","std.error"]
    genPC3.stat      <- regr[regr$term=="C3","statistic"]
    genPC3.df        <- regr[regr$term=="C3","df"]
    genPC3.p         <- regr[regr$term=="C3","p.value"]

    genPC4.estimate  <- regr[regr$term=="C4","estimate"]
    genPC4.se        <- regr[regr$term=="C4","std.error"]
    genPC4.stat      <- regr[regr$term=="C4","statistic"]
    genPC4.df        <- regr[regr$term=="C4","df"]
    genPC4.p         <- regr[regr$term=="C4","p.value"]

    genPC5.estimate  <- regr[regr$term=="C5","estimate"]
    genPC5.se        <- regr[regr$term=="C5","std.error"]
    genPC5.stat      <- regr[regr$term=="C5","statistic"]
    genPC5.df        <- regr[regr$term=="C5","df"]
    genPC5.p         <- regr[regr$term=="C5","p.value"]
    
    time_inmail.estimate  <- regr[regr$term=="TimeInMail","estimate"]
    time_inmail.se        <- regr[regr$term=="TimeInMail","std.error"]
    time_inmail.stat      <- regr[regr$term=="TimeInMail","statistic"]
    time_inmail.df        <- regr[regr$term=="TimeInMail","df"]
    time_inmail.p         <- regr[regr$term=="TimeInMail","p.value"]
    
    dnaisolbatch.estimate  <- regr[regr$term=="DNAIsolationBatch1","estimate"]
    dnaisolbatch.se        <- regr[regr$term=="DNAIsolationBatch1","std.error"]
    dnaisolbatch.stat      <- regr[regr$term=="DNAIsolationBatch1","statistic"]
    dnaisolbatch.df        <- regr[regr$term=="DNAIsolationBatch1","df"]
    dnaisolbatch.p         <- regr[regr$term=="DNAIsolationBatch1","p.value"]

    seqbatch.estimate  <- regr[regr$term=="SeqBatch_2cat1","estimate"]
    seqbatch.se        <- regr[regr$term=="SeqBatch_2cat1","std.error"]
    seqbatch.stat      <- regr[regr$term=="SeqBatch_2cat1","statistic"]
    seqbatch.df        <- regr[regr$term=="SeqBatch_2cat1","df"]
    seqbatch.p         <- regr[regr$term=="SeqBatch_2cat1","p.value"]
    
    season_spring.estimate  <- regr[regr$term=="Season_ProductionSpring","estimate"]
    season_spring.se        <- regr[regr$term=="Season_ProductionSpring","std.error"]
    season_spring.stat      <- regr[regr$term=="Season_ProductionSpring","statistic"]
    season_spring.df        <- regr[regr$term=="Season_ProductionSpring","df"]
    season_spring.p         <- regr[regr$term=="Season_ProductionSpring","p.value"]

    season_summer.estimate  <- regr[regr$term=="Season_ProductionSummer","estimate"]
    season_summer.se        <- regr[regr$term=="Season_ProductionSummer","std.error"]
    season_summer.stat      <- regr[regr$term=="Season_ProductionSummer","statistic"]
    season_summer.df        <- regr[regr$term=="Season_ProductionSummer","df"]
    season_summer.p         <- regr[regr$term=="Season_ProductionSummer","p.value"]

    season_winter.estimate  <- regr[regr$term=="Season_ProductionWinter","estimate"]
    season_winter.se        <- regr[regr$term=="Season_ProductionWinter","std.error"]
    season_winter.stat      <- regr[regr$term=="Season_ProductionWinter","statistic"]
    season_winter.df        <- regr[regr$term=="Season_ProductionWinter","df"]
    season_winter.p         <- regr[regr$term=="Season_ProductionWinter","p.value"]
    
    nr_reads.estimate  <- regr[regr$term=="Number_of_Reads","estimate"]
    nr_reads.se        <- regr[regr$term=="Number_of_Reads","std.error"]
    nr_reads.stat      <- regr[regr$term=="Number_of_Reads","statistic"]
    nr_reads.df        <- regr[regr$term=="Number_of_Reads","df"]
    nr_reads.p         <- regr[regr$term=="Number_of_Reads","p.value"]
    
    
    saveit                 <- c(stress.estimate, stress.se, stress.stat, stress.df, stress.p,
                                sex_boy.estimate, sex_boy.se, sex_boy.stat, sex_boy.df, sex_boy.p,
                                age_f9.estimate, age_f9.se, age_f9.stat, age_f9.df, age_f9.p,
                                genPC1.estimate, genPC1.se, genPC1.stat, genPC1.df, genPC1.p,
                                genPC2.estimate, genPC2.se, genPC2.stat, genPC2.df, genPC2.p,
                                genPC3.estimate, genPC3.se, genPC3.stat, genPC3.df, genPC3.p,
                                genPC4.estimate, genPC4.se, genPC4.stat, genPC4.df, genPC4.p,
                                genPC5.estimate, genPC5.se, genPC5.stat, genPC5.df, genPC5.p,
                                time_inmail.estimate, time_inmail.se, time_inmail.stat, time_inmail.df, time_inmail.p,
                                dnaisolbatch.estimate, dnaisolbatch.se, dnaisolbatch.stat, dnaisolbatch.df, dnaisolbatch.p,
                                seqbatch.estimate, seqbatch.se, seqbatch.stat, seqbatch.df, seqbatch.p,
                                season_spring.estimate, season_spring.se, season_spring.stat, season_spring.df, season_spring.p,
                                season_summer.estimate, season_summer.se, season_summer.stat, season_summer.df, season_summer.p,
                                season_winter.estimate, season_winter.se, season_winter.stat, season_winter.df, season_winter.p,
                                nr_reads.estimate, nr_reads.se, nr_reads.stat, nr_reads.df, nr_reads.p)
    
}

#apply function using multiple cores
time1 <- Sys.time()

awas <- mclapply(genera, pooledrlm, mc.cores=3)     

time2 <- Sys.time()
timediff <- difftime(time2, time1, units="mins")
print(timediff)   


##########
###Save it
##########
save(awas, file="ASV_Abundances_WAS_RLM_M1_230316.RData") 



################################
###To check, make it a dataframe
################################
micro_genus_selpart_selgenus <- readRDS("GenR_phyloseq_TotalAbundance-SamplePrevalence-flt_tree_v138_ASV-IDs_07102021_togenera_230105.rds")


#results
load(file="ASV_Abundances_WAS_RLM_M1_230316.RData")  # awas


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

#order by p
df    <- df[order(df$stress.p),]

#check top 10
print(df[1:10,])



###Add info
df$stress.95ci.1 <- df$stress.estimate-(1.96*df$stress.se)
df$stress.95ci.2 <- df$stress.estimate+(1.96*df$stress.se)

df$stress.p.fdr  <- p.adjust(df$stress.p, "fdr")

taxa <- micro_genus_selpart_selgenus@tax_table

df <- merge(df, taxa, by="row.names", all.x=TRUE)
rownames(df) <- df$Row.names
df$Row.names <- NULL

df    <- df[order(df$stress.p),]


###Save
save(awas, file="ASV_Abundances_WAS_RLM_M1_df_230316.RData")  #ADJUST location, cohort, date


###Select
df.sub <- df[,c("stress.estimate","stress.95ci.1","stress.95ci.2","stress.p","stress.p.fdr",
                    "Kingdom","Phylum","Class","Order","Family","Genus","Species")]
df.sub[1:10,]
 

table(df$Kingdom)


length(which(is.na(df$Species)))


###Write out
write.table(df.sub, file="ASV_Abundances_WAS_RLM_M1_df_Table_230316.txt", row.names=TRUE, col.names=TRUE, quote=FALSE, sep="\t")




### ANCOMBC threw out ASV380: 
df.sub <- df.sub[!rownames(df.sub)%in%"ASV380",]

#redo
df$stress.p.fdr  <- p.adjust(df$stress.p, "fdr")


#also put in same order as ancom output:
ancom <- read.table(file = "ASV_Abundances_WAS_ANCOMB_M1_Table_230713.txt", header=TRUE, sep="\t")  
ancom <- ancom[order(ancom$p_val_median), ]


df.sub <- df.sub[match(ancom$asv, rownames(df.sub)),]


write.table(df.sub, file="ASV_Abundances_WAS_RLM_M1_df_Table_230714.txt", row.names=TRUE, col.names=TRUE, quote=FALSE, sep="\t")


















