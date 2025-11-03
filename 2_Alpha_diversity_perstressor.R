############################################################
### ELS - microbiome              ###### Alpha diversity ###
############################################################


################
###Load packages
################
library(mice)
library(miceadds)     #for datalist2mids()
library(corrplot)
library(foreign)

library(ggmice)
library(Hmisc)

############
###Load data
############
load(file="els_microbiome_pheno_imputed_230315.RData")   #pheno_subvars_imp
load(file="elsmicrobiome_pheno_selected_230315.RData")   #pheno_sel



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



########################
###Checks stress domains
########################
length(which(is.na(imp30_sel$post_life_events)))
length(which(is.na(imp30_sel$post_contextual_risk)))
length(which(is.na(imp30_sel$post_parental_risk)))
length(which(is.na(imp30_sel$post_interpersonal_risk)))
length(which(is.na(imp30_sel$post_direct_victimization)))

cor(imp30_sel[,c("post_life_events","post_contextual_risk","post_parental_risk","post_interpersonal_risk","post_direct_victimization")], use="pairwise.complete.obs")
rcorr(as.matrix(imp30_sel[,c("post_life_events","post_contextual_risk","post_parental_risk","post_interpersonal_risk","post_direct_victimization")]))


vars.tomatrix <- imp30_sel[,c("postnatal_stress_min50","post_life_events","post_contextual_risk","post_parental_risk","post_interpersonal_risk","post_direct_victimization",
                              "sex_boy","AgeCollect","C1","C2","C3","C4","C5","C6","C7","C8","C9","C10",
                              "TimeInMail","DNAIsolationBatch","SeqBatch_2cat","Season_Production","Number_of_Reads",
                              "bmichild9","DietScore_8y","Energy_kcal","Protein_total_g","Protein_total_Epct","Fat_total_g","Fat_total_Epct",
                              "Carbohydrates_total_g", "Carbohydrates_total_Epct","Dietary_fiber_total_g","Dietary_fiber_g_per_MJ","ethnLab","AntibioticUse","ProbioticUse","educm_uni")]

vars.matrix <- model.matrix(~ 0 + ., data=vars.tomatrix)

dim(vars.matrix)

corrplot(cor(vars.matrix))




##########
###Analyse
##########
#alpha observed = richness 
richness_all <- summary(pool(with(pheno_imp_sel, lm(scale(Alpha_observed) ~ scale(post_life_events) + scale(post_contextual_risk) + scale(post_parental_risk) + scale(post_interpersonal_risk) + scale(post_direct_victimization) + 
                                                sex_boy + AgeCollect + C1 + C2 + C3 + C4 + C5 + TimeInMail + DNAIsolationBatch + SeqBatch_2cat + Season_Production + Number_of_Reads))))

shannon_all <- summary(pool(with(pheno_imp_sel, lm(scale(Alpha_shannon) ~ scale(post_life_events) + scale(post_contextual_risk) + scale(post_parental_risk) + scale(post_interpersonal_risk) + scale(post_direct_victimization) +                                                 
                                                     sex_boy + AgeCollect + C1 + C2 + C3 + C4 + C5 + TimeInMail + DNAIsolationBatch + SeqBatch_2cat + Season_Production + Number_of_Reads))))

inv.simpson_all <- summary(pool(with(pheno_imp_sel, lm(scale(Alpha_invsimpson) ~ scale(post_life_events) + scale(post_contextual_risk) + scale(post_parental_risk) + scale(post_interpersonal_risk) + scale(post_direct_victimization) +
                                                     sex_boy + AgeCollect + C1 + C2 + C3 + C4 + C5 + TimeInMail + DNAIsolationBatch + SeqBatch_2cat + Season_Production + Number_of_Reads))))





##################
###Combine results
##################

###Results for all stressors in one regression

#combine
df_allinone <- rbind.data.frame(c(richness_all[2,c("estimate","std.error","p.value")],
                                     richness_all[3,c("estimate","std.error","p.value")],
                                     richness_all[4,c("estimate","std.error","p.value")],
                                     richness_all[5,c("estimate","std.error","p.value")],
                                     richness_all[6,c("estimate","std.error","p.value")]),
                                   c(shannon_all[2,c("estimate","std.error","p.value")],
                                     shannon_all[3,c("estimate","std.error","p.value")],
                                     shannon_all[4,c("estimate","std.error","p.value")],
                                     shannon_all[5,c("estimate","std.error","p.value")],
                                     shannon_all[6,c("estimate","std.error","p.value")]),
                                   c(inv.simpson_all[2,c("estimate","std.error","p.value")],
                                     inv.simpson_all[3,c("estimate","std.error","p.value")],
                                     inv.simpson_all[4,c("estimate","std.error","p.value")],
                                     inv.simpson_all[5,c("estimate","std.error","p.value")],
                                     inv.simpson_all[6,c("estimate","std.error","p.value")]))


colnames(df_allinone) <- c("le_estimate","le_std.error","le_p.value","cr_estimate","cr_std.error","cr_p.value","pr_estimate","pr_std.error","pr_p.value","ir_estimate","ir_std.error","ir_p.value","dv_estimate","dv_std.error","dv_p.value")
rownames(df_allinone) <- c("richness","shannon","inv.simpson")

#add info
df_allinone$le_ci.95.1 <- df_allinone$le_estimate-(1.96*df_allinone$le_std.error)
df_allinone$le_ci.95.2 <- df_allinone$le_estimate+(1.96*df_allinone$le_std.error)
df_allinone$cr_ci.95.1 <- df_allinone$cr_estimate-(1.96*df_allinone$cr_std.error)
df_allinone$cr_ci.95.2 <- df_allinone$cr_estimate+(1.96*df_allinone$cr_std.error)
df_allinone$pr_ci.95.1 <- df_allinone$pr_estimate-(1.96*df_allinone$pr_std.error)
df_allinone$pr_ci.95.2 <- df_allinone$pr_estimate+(1.96*df_allinone$pr_std.error)
df_allinone$ir_ci.95.1 <- df_allinone$ir_estimate-(1.96*df_allinone$ir_std.error)
df_allinone$ir_ci.95.2 <- df_allinone$ir_estimate+(1.96*df_allinone$ir_std.error)
df_allinone$dv_ci.95.1 <- df_allinone$dv_estimate-(1.96*df_allinone$dv_std.error)
df_allinone$dv_ci.95.2 <- df_allinone$dv_estimate+(1.96*df_allinone$dv_std.error)


df_allinone$le_p.value.fdr  <- p.adjust(df_allinone$le_p.value, "fdr")
df_allinone$cr_p.value.fdr  <- p.adjust(df_allinone$cr_p.value, "fdr")
df_allinone$pr_p.value.fdr  <- p.adjust(df_allinone$pr_p.value, "fdr")
df_allinone$ir_p.value.fdr  <- p.adjust(df_allinone$ir_p.value, "fdr")
df_allinone$dv_p.value.fdr  <- p.adjust(df_allinone$dv_p.value, "fdr")


df_allinone <- df_allinone[,c("le_estimate","le_ci.95.1","le_ci.95.2","le_p.value","le_p.value.fdr",
                              "cr_estimate","cr_ci.95.1","cr_ci.95.2","cr_p.value","cr_p.value.fdr",
                              "pr_estimate","pr_ci.95.1","pr_ci.95.2","pr_p.value","pr_p.value.fdr",
                              "ir_estimate","ir_ci.95.1","ir_ci.95.2","ir_p.value","ir_p.value.fdr",
                              "dv_estimate","dv_ci.95.1","dv_ci.95.2","dv_p.value","dv_p.value.fdr")]
df_allinone



##########
###Save it
##########
write.table(df_allinone, file="Alpha_div_perstressor_230315.txt", row.names=TRUE, col.names=TRUE, sep="\t", quote=FALSE)




##########
###Plot it
##########
plot(scale(imp30_sel$post_contextual_risk), imp30_sel$Alpha_observed, xlab="contextual stress", ylab="microbiome richness")


cor.r <- format(round(cor.test(scale(imp30_sel$post_contextual_risk), imp30_sel$Alpha_observed, method="spearman")$estimate[[1]],digits=2),nsmall=2)
cor.p <- signif(cor.test(scale(imp30_sel$post_contextual_risk), imp30_sel$Alpha_observed, method="spearman")$p.value[[1]], digits=3)

plot(imp30_sel$post_contextual_risk, imp30_sel$Alpha_observed, xlab="contextual risk", ylab="microbiome richness", pch=1, col="#2e4a85")
abline(lm(imp30_sel$Alpha_observed ~imp30_sel$post_contextual_risk), col="#f03043")
text(x=1, y=340, pos=2, labels=bquote("Spearman's " ~ italic(r) ~ " = " ~ .(cor.r) ~ ", " ~ italic(p) ~ " = " ~ .(cor.p)))

cor.test(scale(imp30_sel$post_contextual_risk), imp30_sel$Alpha_observed)


cor.r <- format(round(cor.test(scale(imp30_sel$post_contextual_risk), imp30_sel$Alpha_shannon, method="spearman")$estimate[[1]],digits=2),nsmall=2)
cor.p <- signif(cor.test(scale(imp30_sel$post_contextual_risk), imp30_sel$Alpha_shannon, method="spearman")$p.value[[1]], digits=3)

plot(imp30_sel$post_contextual_risk, imp30_sel$Alpha_shannon, xlab="contextual risk", ylab="Shannon diversity", pch=1, col="#2e4a85")     
abline(lm(imp30_sel$Alpha_shannon ~imp30_sel$post_contextual_risk), col="#f03043")
text(x=1, y=5.0, pos=2, labels=bquote("Spearman's " ~ italic(r) ~ " = " ~ .(cor.r) ~ ", " ~ italic(p) ~ " = " ~ .(cor.p)))

cor.test(scale(imp30_sel$post_contextual_risk), imp30_sel$Alpha_shannon)



#model 2
fit_richness_perstressor <- with(pheno_imp_sel, lm(scale(Alpha_observed) ~ scale(post_life_events) + scale(post_contextual_risk) + scale(post_parental_risk) + scale(post_interpersonal_risk) + scale(post_direct_victimization) + 
                                                     sex_boy + agechild9_visit1 + C1 + C2 + C3 + C4 + C5 + TimeInMail + DNAIsolationBatch + SeqBatch_2cat + Season_Production + Number_of_Reads))

predm <- lapply(getfit(fit_richness_perstressor), predict, se.fit = TRUE)  
Q <- sapply(predm, `[[`, "fit")               
U <- sapply(predm, `[[`, "se.fit")^2
dfcom <- predm[[1]]$df

# pool predictions
pred <- matrix(NA, nrow = nrow(Q), ncol = 3,
               dimnames = list(NULL, c("fit", "se.fit", "df")))
for(i in 1:nrow(Q)) {
  pi <- pool.scalar(Q[i, ], U[i, ], n = dfcom + 1)
  pred[i, 1] <- pi[["qbar"]]
  pred[i, 2] <- sqrt(pi[["t"]])
  pred[i, 3] <- pi[["df"]]
}


#eerst df van maken
pred.df <- as.data.frame(pred)
#x toevoegen
pred.df$post_contextual_risk <- imp30_sel$post_contextual_risk
#plot

png("Plot_richness_CR_230808.png", type="cairo", width=680, height=680)
ggmice(pred.df, ggplot2::aes(x=post_contextual_risk, y=fit)) + 
  ggplot2::geom_point(ggplot2::aes(y=pred.df$fit), color="#2e4a85") +
  ggplot2::geom_smooth(method="lm", level=0.95, color="#f03043") +
  ggplot2::xlab("contextual risk") +
  ggplot2::ylab("microbiome richness") +
  theme(axis.text=element_text(size=20), axis.title=element_text(size=20))
dev.off()



### Now for Shannon
fit_richness_perstressor <- with(pheno_imp_sel, lm(scale(Alpha_shannon) ~ scale(post_life_events) + scale(post_contextual_risk) + scale(post_parental_risk) + scale(post_interpersonal_risk) + scale(post_direct_victimization) + 
                                                     sex_boy + agechild9_visit1 + C1 + C2 + C3 + C4 + C5 + TimeInMail + DNAIsolationBatch + SeqBatch_2cat + Season_Production + Number_of_Reads))

predm <- lapply(getfit(fit_richness_perstressor), predict, se.fit = TRUE)
Q <- sapply(predm, `[[`, "fit")
U <- sapply(predm, `[[`, "se.fit")^2
dfcom <- predm[[1]]$df

# pool predictions
pred <- matrix(NA, nrow = nrow(Q), ncol = 3,
               dimnames = list(NULL, c("fit", "se.fit", "df")))
for(i in 1:nrow(Q)) {
  pi <- pool.scalar(Q[i, ], U[i, ], n = dfcom + 1)
  pred[i, 1] <- pi[["qbar"]]
  pred[i, 2] <- sqrt(pi[["t"]])
  pred[i, 3] <- pi[["df"]]
}


#eerst df van maken
pred.df <- as.data.frame(pred)
#x toevoegen
pred.df$post_contextual_risk <- imp30_sel$post_contextual_risk
#plot
png("Plot_shannon_CR_230808.png", type="cairo", width=680, height=680)
ggmice(pred.df, ggplot2::aes(x=post_contextual_risk, y=fit)) + 
  ggplot2::geom_point(ggplot2::aes(y=pred.df$fit), color="#2e4a85") +
  ggplot2::geom_smooth(method="lm", level=0.95, color="#f03043") +
  #ggplot2::ylim(-1.5, 3.2) +
  ggplot2::xlab("contextual risk") +
  ggplot2::ylab("Shannon diversity") +
  theme(axis.text=element_text(size=20), axis.title=element_text(size=20))
dev.off()


### CHECK: wat gebeurt er met de outlier? 
which(imp30_sel$post_contextual_risk[max(imp30_sel$post_contextual_risk)])

cor.test(scale(imp30_sel[-1837,]$post_contextual_risk), imp30_sel[-1837,]$Alpha_observed)
cor.test(scale(imp30_sel[-1837,]$post_contextual_risk), imp30_sel[-1837,]$Alpha_shannon)


#also check the full model:
pheno_imp.list2 <- datlist_create(pheno_subvars_imp)

#remove outlier
pheno_imp.list2 <- lapply(pheno_imp.list2, function(x){
  x <- x[-1837,]
  x
})

#put it back
pheno_imp_sel2 <- datlist2mids(pheno_imp.list2)


richness_all <- summary(pool(with(pheno_imp_sel2, lm(scale(Alpha_observed) ~ scale(post_life_events) + scale(post_contextual_risk) + scale(post_parental_risk) + scale(post_interpersonal_risk) + scale(post_direct_victimization) + 
                                                      sex_boy + AgeCollect + C1 + C2 + C3 + C4 + C5 + TimeInMail + DNAIsolationBatch + SeqBatch_2cat + Season_Production + Number_of_Reads))))

shannon_all <- summary(pool(with(pheno_imp_sel2, lm(scale(Alpha_shannon) ~ scale(post_life_events) + scale(post_contextual_risk) + scale(post_parental_risk) + scale(post_interpersonal_risk) + scale(post_direct_victimization) +                                                 
                                                     sex_boy + AgeCollect + C1 + C2 + C3 + C4 + C5 + TimeInMail + DNAIsolationBatch + SeqBatch_2cat + Season_Production + Number_of_Reads))))

richness_all[3,]
shannon_all[3,]





#################################################################################################
###Sensitivity: select time in mail max 3 days - only for contextual stress
#################################################################################################
pheno_imp.list.shortinmail <- datlist_create(pheno_imp_sel)

#improve data
pheno_imp.list.shortinmail <- lapply(pheno_imp.list.shortinmail, function(x){
  x <- x[x$TimeInMail<4,]
  x
})

#put it back
pheno_imp_sel.shortinmail <- datlist2mids(pheno_imp.list.shortinmail)

#select to check
imp30_sel.shortinmail     <- complete(pheno_imp_sel.shortinmail,30)   #get the 30th imputation

nrow(imp30_sel.shortinmail)

summary(imp30_sel.shortinmail$TimeInMail)




##########
###Analyse
##########
#alpha observed = richness
richness_all.shortinmail <- summary(pool(with(pheno_imp_sel.shortinmail, lm(scale(Alpha_observed) ~ scale(post_life_events) + scale(post_contextual_risk) + scale(post_parental_risk) + scale(post_interpersonal_risk) + scale(post_direct_victimization) + 
                                                      sex_boy + AgeCollect + C1 + C2 + C3 + C4 + C5 + TimeInMail + DNAIsolationBatch + SeqBatch_2cat + Season_Production + Number_of_Reads))))

shannon_all.shortinmail <- summary(pool(with(pheno_imp_sel.shortinmail, lm(scale(Alpha_shannon) ~ scale(post_life_events) + scale(post_contextual_risk) + scale(post_parental_risk) + scale(post_interpersonal_risk) + scale(post_direct_victimization) +                                                 
                                                     sex_boy + AgeCollect + C1 + C2 + C3 + C4 + C5 + TimeInMail + DNAIsolationBatch + SeqBatch_2cat + Season_Production + Number_of_Reads))))

inv.simpson_all.shortinmail <- summary(pool(with(pheno_imp_sel.shortinmail, lm(scale(Alpha_invsimpson) ~ scale(post_life_events) + scale(post_contextual_risk) + scale(post_parental_risk) + scale(post_interpersonal_risk) + scale(post_direct_victimization) +
                                                         sex_boy + AgeCollect + C1 + C2 + C3 + C4 + C5 + TimeInMail + DNAIsolationBatch + SeqBatch_2cat + Season_Production + Number_of_Reads))))





##################
###Combine results
##################

###Results for all stressors in one regression

#combine
df_allinone.shortinmail <- rbind.data.frame(c(richness_all.shortinmail[3,c("estimate","std.error","p.value")]),
                                            c(shannon_all.shortinmail[3,c("estimate","std.error","p.value")]),
                                            c(inv.simpson_all.shortinmail[3,c("estimate","std.error","p.value")]))


colnames(df_allinone.shortinmail) <- c("cr_estimate","cr_std.error","cr_p.value")
rownames(df_allinone.shortinmail) <- c("richness","shannon","inv.simpson")

#add info
df_allinone.shortinmail$cr_ci.95.1 <- df_allinone.shortinmail$cr_estimate-(1.96*df_allinone.shortinmail$cr_std.error)
df_allinone.shortinmail$cr_ci.95.2 <- df_allinone.shortinmail$cr_estimate+(1.96*df_allinone.shortinmail$cr_std.error)

df_allinone.shortinmail$cr_p.value.fdr  <- p.adjust(df_allinone.shortinmail$cr_p.value, "fdr")


df_allinone.shortinmail <- df_allinone.shortinmail[,c("cr_estimate","cr_ci.95.1","cr_ci.95.2","cr_p.value","cr_p.value.fdr")]
df_allinone.shortinmail


##########
###Save it
##########
write.table(df_allinone.shortinmail, file="Alpha_div_perstressor_shortinmail_230315.txt", row.names=TRUE, col.names=TRUE, sep="\t", quote=FALSE)





#################################################################################################
###Sensitivity: select for Dutch subsample
#################################################################################################
general       <- read.spss("CHILD-ALLGENERALDATA_12112020.sav", use.value.labels = TRUE,  to.data.frame=TRUE)
general$ethn  <- ifelse(general$ETHNINFv2=="Dutch",0, 
                       ifelse(general$ETHNINFv2=="Indonesian" | general$ETHNINFv2=="American,western" | general$ETHNINFv2=="Asian, western" | 
                                general$ETHNINFv2=="European"| general$ETHNINFv2=="Oceanie",1,2))

general$ethnLab_orig <- factor(general$ethn, levels=c(0,1,2), labels=c('Dutch', 'Other Western', 'Non-Western'))


pheno_imp.list.dutch <- datlist_create(pheno_imp_sel)

#improve data
pheno_imp.list.dutch <- lapply(pheno_imp.list.dutch, function(x){
  x <- merge(x, general[,c("IDC","ethnLab_orig")], by="IDC", all.x=TRUE)
  x <- x[x$ethnLab_orig=="Dutch" & !is.na(x$ethnLab_orig),]
  x
})

#put it back
pheno_imp_sel.dutch <- datlist2mids(pheno_imp.list.dutch)

#select to check
imp30_sel.dutch     <- complete(pheno_imp_sel.dutch,30)   #get the 30th imputation

nrow(imp30_sel.dutch)





##########
###Analyse
##########
#alpha observed = richness
richness_all.dutch <- summary(pool(with(pheno_imp_sel.dutch, lm(scale(Alpha_observed) ~ scale(post_life_events) + scale(post_contextual_risk) + scale(post_parental_risk) + scale(post_interpersonal_risk) + scale(post_direct_victimization) + 
                                                                              sex_boy + AgeCollect + C1 + C2 + C3 + C4 + C5 + TimeInMail + DNAIsolationBatch + SeqBatch_2cat + Season_Production + Number_of_Reads))))

shannon_all.dutch <- summary(pool(with(pheno_imp_sel.dutch, lm(scale(Alpha_shannon) ~ scale(post_life_events) + scale(post_contextual_risk) + scale(post_parental_risk) + scale(post_interpersonal_risk) + scale(post_direct_victimization) +                                                 
                                                                             sex_boy + AgeCollect + C1 + C2 + C3 + C4 + C5 + TimeInMail + DNAIsolationBatch + SeqBatch_2cat + Season_Production + Number_of_Reads))))

inv.simpson_all.dutch <- summary(pool(with(pheno_imp_sel.dutch, lm(scale(Alpha_invsimpson) ~ scale(post_life_events) + scale(post_contextual_risk) + scale(post_parental_risk) + scale(post_interpersonal_risk) + scale(post_direct_victimization) +
                                                                                 sex_boy + AgeCollect + C1 + C2 + C3 + C4 + C5 + TimeInMail + DNAIsolationBatch + SeqBatch_2cat + Season_Production + Number_of_Reads))))





##################
###Combine results
##################
###Results for all stressors in one regression

#combine
df_allinone.dutch <- rbind.data.frame(c(richness_all.dutch[3,c("estimate","std.error","p.value")]),
                                            c(shannon_all.dutch[3,c("estimate","std.error","p.value")]),
                                            c(inv.simpson_all.dutch[3,c("estimate","std.error","p.value")]))


colnames(df_allinone.dutch) <- c("cr_estimate","cr_std.error","cr_p.value")
rownames(df_allinone.dutch) <- c("richness","shannon","inv.simpson")

#add info
df_allinone.dutch$cr_ci.95.1 <- df_allinone.dutch$cr_estimate-(1.96*df_allinone.dutch$cr_std.error)
df_allinone.dutch$cr_ci.95.2 <- df_allinone.dutch$cr_estimate+(1.96*df_allinone.dutch$cr_std.error)

df_allinone.dutch$cr_p.value.fdr  <- p.adjust(df_allinone.dutch$cr_p.value, "fdr")


df_allinone.dutch <- df_allinone.dutch[,c("cr_estimate","cr_ci.95.1","cr_ci.95.2","cr_p.value","cr_p.value.fdr")]
df_allinone.dutch



##########
###Save it
##########
write.table(df_allinone.dutch, file="Alpha_div_perstressor_dutch_230315.txt", row.names=TRUE, col.names=TRUE, sep="\t", quote=FALSE)







#########################################################
###Follow up: mediation
#########################################################

###############
### Select sets 
###############

##selectie vars eraf gevallen, voeg toe:
load(file="elsmicrobiome_pheno_selected_230315.RData")   #pheno_sel

pheno_imp.list <- datlist_create(pheno_imp_sel)

#improve data
pheno_imp.list <- lapply(pheno_imp.list, function(x){
  x <- merge(x, pheno_sel[,c("IDC","sdsbmiforage9childF","Vitamin_B2_mg","bmi_present","diet_present")], all.x=TRUE)  
  x
})

#put it back
pheno_imp_sel <- datlist2mids(pheno_imp.list)

#select to check
imp30_sel     <- complete(pheno_imp_sel,30)   #get the 30th imputation

nrow(imp30_sel)


###For BMI
pheno_imp.list.bmi <- datlist_create(pheno_imp_sel)

#improve data
pheno_imp.list.bmi <- lapply(pheno_imp.list.bmi, function(x){
  x <- x[x$bmi_present=="yes",]
  x
})

#put it back
pheno_imp_sel.bmi <- datlist2mids(pheno_imp.list.bmi)

#select to check
imp30_sel.bmi     <- complete(pheno_imp_sel.bmi,30)   #get the 30th imputation

nrow(imp30_sel.bmi)




###For diet
pheno_imp.list.diet <- datlist_create(pheno_imp_sel)

#improve data
pheno_imp.list.diet <- lapply(pheno_imp.list.diet, function(x){
  x <- x[x$diet_present=="yes",]
  x
})

#put it back
pheno_imp_sel.diet <- datlist2mids(pheno_imp.list.diet)

#select to check
imp30_sel.diet     <- complete(pheno_imp_sel.diet,30)   #get the 30th imputation

nrow(imp30_sel.diet)



###For diet & bmi
pheno_imp.list.dietbmi <- datlist_create(pheno_imp_sel)

#improve data
pheno_imp.list.dietbmi <- lapply(pheno_imp.list.dietbmi, function(x){
  x <- x[x$diet_present=="yes" & x$bmi_present=="yes",]
  x
})

#put it back
pheno_imp_sel.dietbmi <- datlist2mids(pheno_imp.list.dietbmi)

#select to check
imp30_sel.dietbmi     <- complete(pheno_imp_sel.dietbmi,30)   #get the 30th imputation

nrow(imp30_sel.dietbmi)



###########################
###Run the mediation models 
###########################
mediators <- c("sdsbmiforage9childF","DietScore_8y","Energy_kcal","Protein_total_Epct","Fat_total_Epct","Carbohydrates_total_Epct","Dietary_fiber_g_per_MJ")  # veranderd tov oude versie: bmichild9 wordt sdsbmiforage9childF

df_richness           <- data.frame(matrix(ncol=20, nrow=length(mediators)))
rownames(df_richness) <- mediators
colnames(df_richness) <- c("c_path_est", "c_path_ci95_1", "c_path_ci95_2", "c_path_p",
                           "a_path_est", "a_path_ci95_1", "a_path_ci95_2", "a_path_p",
                           "bc_b_path_est", "bc_b_path_ci95_1", "bc_b_path_ci95_2", "bc_b_path_p",
                           "bc_c_path_est", "bc_c_path_ci95_1", "bc_c_path_ci95_2", "bc_c_path_p",
                           "ab_path_est", "ab_path_ci95_1", "ab_path_ci95_2", "ab_path_p")

# veranderd tov van oude versie script:     bmichild9 wordt sdsbmiforage9childF
for(mediator in mediators){
  
  if(mediator=="sdsbmiforage9childF"){
    df.imp <- pheno_imp_sel.bmi
  }else{
    df.imp <- pheno_imp_sel.diet
  }
  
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






#######
###Save
#######
write.table(df_richness, file="Alpha_div_perstressor_mediation_richness_230505.txt", row.names=TRUE, col.names=TRUE, sep="\t", quote=FALSE)



###############################
###Same for Shannon's diversity
###############################
df_shannon           <- data.frame(matrix(ncol=20, nrow=length(mediators)))
rownames(df_shannon) <- mediators
colnames(df_shannon) <- c("c_path_est", "c_path_ci95_1", "c_path_ci95_2", "c_path_p",
                           "a_path_est", "a_path_ci95_1", "a_path_ci95_2", "a_path_p",
                           "bc_b_path_est", "bc_b_path_ci95_1", "bc_b_path_ci95_2", "bc_b_path_p",
                           "bc_c_path_est", "bc_c_path_ci95_1", "bc_c_path_ci95_2", "bc_c_path_p",
                           "ab_path_est", "ab_path_ci95_1", "ab_path_ci95_2", "ab_path_p")

# veranderd tov van oude versie script:     bmichild9 wordt sdsbmiforage9childF
for(mediator in mediators){
  
  if(mediator=="sdsbmiforage9childF"){
    df.imp <- pheno_imp_sel.bmi
  }else{
    df.imp <- pheno_imp_sel.diet
  }
  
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
    bc_path_txt      <- paste0("scale(Alpha_shannon) ~ scale(post_life_events) + scale(post_contextual_risk) + scale(post_parental_risk) + 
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


#######
###Save
#######
write.table(df_shannon, file="Alpha_div_perstressor_mediation_shannon_230505.txt", row.names=TRUE, col.names=TRUE, sep="\t", quote=FALSE)




