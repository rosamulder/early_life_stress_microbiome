############################################################
### ELS - microbiome              ###### Alpha diversity ###
############################################################


################
###Load packages
################
library(mice)
library(miceadds)   


############
###Load data
############
load(file="els_microbiome_pheno_imputed_230315.RData")   #pheno_subvars_imp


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




##########
###Analyse
##########
#alpha observed = richness
richness <- summary(pool(with(pheno_imp_sel, lm(scale(Alpha_observed) ~ scale(postnatal_stress_min50) + sex_boy + AgeCollect + C1 + C2 + C3 + C4 + C5 + TimeInMail + DNAIsolationBatch + SeqBatch_2cat + Season_Production + Number_of_Reads))))
richness


shannon <- summary(pool(with(pheno_imp_sel, lm(scale(Alpha_shannon) ~ scale(postnatal_stress_min50) + sex_boy + AgeCollect + C1 + C2 + C3 + C4 + C5 + TimeInMail + DNAIsolationBatch + SeqBatch_2cat + Season_Production + Number_of_Reads))))
shannon


inv.simpson <- summary(pool(with(pheno_imp_sel, lm(scale(Alpha_invsimpson) ~ scale(postnatal_stress_min50) + sex_boy + AgeCollect + C1 + C2 + C3 + C4 + C5 + TimeInMail + DNAIsolationBatch + SeqBatch_2cat + Season_Production + Number_of_Reads))))
inv.simpson



##################
###Combine results
##################
#combine
df <- rbind(richness[2,c("estimate","std.error","p.value")],
            shannon[2,c("estimate","std.error","p.value")],
            inv.simpson[2,c("estimate","std.error","p.value")])

rownames(df) <- c("richness","shannon","inv.simpson")

#add info
df$ci.95.1 <- df$estimate-(1.96*df$std.error)
df$ci.95.2 <- df$estimate+(1.96*df$std.error)

df$p.value.fdr  <- p.adjust(df$p.value, "fdr")


df[,c("estimate","ci.95.1","ci.95.2","p.value","p.value.fdr")]



#######
###Save
#######
write.table(df, file="Alpha_div_230315.txt", row.names=TRUE, col.names=TRUE, sep="\t", quote=FALSE)






