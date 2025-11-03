###############################################################################
### ELS - microbiome              ###### Functional enrichment per stressor ###
###############################################################################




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

metacyc_filtered_vars <- readRDS(file = "metacyc_filtered_vars_230112.Rda")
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
#2218 
length(which(is.na(imp30_sel$X3.HYDROXYPHENYLACETATE.DEGRADATION.PWY)))
#0


#################################
###Functional enrichment analysis
#################################

names(metacyc_filtered_vars) <- metacyc_filtered_vars  
  
mc_func <- function(mc){
  
  ###take list apart to rename mc
  pheno_imp.list <- datlist_create(pheno_subvars_imp_sel)
  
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


###Run the function
mc_list <- mclapply(metacyc_filtered_vars, mc_func, mc.cores=4)

  
###Save   
filename <- "func_enrichment_fit_list_M1_perstressor_sc_230316.Rda"
saveRDS(mc_list, file = filename)


  
####################################################################### INTERPRET

mc_list <- readRDS("func_enrichment_fit_list_M1_perstressor_sc_230316.Rda")
mc_abun <- read.table("GENR_MetaCyc_path_abundance.txt")


###Make it a table
mcs   <- names(mc_list)

resultPool <- NULL

for(i in 1:length(mc_list)){

  mc.result <- mc_list[[i]]

  tablerow <- data.frame(
    mc         = mcs[i],

    mc.est.CR      = mc.result[mc.result$term=="scale(post_contextual_risk)","estimate"],
    mc.se.CR       = mc.result[mc.result$term=="scale(post_contextual_risk)","std.error"],
    mc.ci.95.1.CR  = mc.result[mc.result$term=="scale(post_contextual_risk)","estimate"] - (1.96*mc.result[mc.result$term=="scale(post_contextual_risk)","std.error"]),
    mc.ci.95.2.CR  = mc.result[mc.result$term=="scale(post_contextual_risk)","estimate"] + (1.96*mc.result[mc.result$term=="scale(post_contextual_risk)","std.error"]),
    mc.stat.CR     = mc.result[mc.result$term=="scale(post_contextual_risk)","statistic"],
    mc.df.CR       = mc.result[mc.result$term=="scale(post_contextual_risk)","df"],
    mc.p.CR        = mc.result[mc.result$term=="scale(post_contextual_risk)","p.value"],

    mc.est.PR     = mc.result[mc.result$term=="scale(post_parental_risk)","estimate"],
    mc.se.PR      = mc.result[mc.result$term=="scale(post_parental_risk)","std.error"],
    mc.ci.95.1.PR = mc.result[mc.result$term=="scale(post_parental_risk)","estimate"] - (1.96*mc.result[mc.result$term=="scale(post_parental_risk)","std.error"]),
    mc.ci.95.2.PR = mc.result[mc.result$term=="scale(post_parental_risk)","estimate"] + (1.96*mc.result[mc.result$term=="scale(post_parental_risk)","std.error"]),
    mc.stat.PR    = mc.result[mc.result$term=="scale(post_parental_risk)","statistic"],
    mc.df.PR      = mc.result[mc.result$term=="scale(post_parental_risk)","df"],
    mc.p.PR       = mc.result[mc.result$term=="scale(post_parental_risk)","p.value"],

    mc.est.IR     = mc.result[mc.result$term=="scale(post_interpersonal_risk)","estimate"],
    mc.se.IR      = mc.result[mc.result$term=="scale(post_interpersonal_risk)","std.error"],
    mc.ci.95.1.IR = mc.result[mc.result$term=="scale(post_interpersonal_risk)","estimate"] - (1.96*mc.result[mc.result$term=="scale(post_interpersonal_risk)","std.error"]),
    mc.ci.95.2.IR = mc.result[mc.result$term=="scale(post_interpersonal_risk)","estimate"] + (1.96*mc.result[mc.result$term=="scale(post_interpersonal_risk)","std.error"]),
    mc.stat.IR    = mc.result[mc.result$term=="scale(post_interpersonal_risk)","statistic"],
    mc.df.IR      = mc.result[mc.result$term=="scale(post_interpersonal_risk)","df"],
    mc.p.IR       = mc.result[mc.result$term=="scale(post_interpersonal_risk)","p.value"],

    mc.est.DV     = mc.result[mc.result$term=="scale(post_direct_victimization)","estimate"],
    mc.se.DV      = mc.result[mc.result$term=="scale(post_direct_victimization)","std.error"],
    mc.ci.95.1.DV = mc.result[mc.result$term=="scale(post_direct_victimization)","estimate"] - (1.96*mc.result[mc.result$term=="scale(post_direct_victimization)","std.error"]),
    mc.ci.95.2.DV = mc.result[mc.result$term=="scale(post_direct_victimization)","estimate"] + (1.96*mc.result[mc.result$term=="scale(post_direct_victimization)","std.error"]),
    mc.stat.DV    = mc.result[mc.result$term=="scale(post_direct_victimization)","statistic"],
    mc.df.DV      = mc.result[mc.result$term=="scale(post_direct_victimization)","df"],
    mc.p.DV       = mc.result[mc.result$term=="scale(post_direct_victimization)","p.value"],

    mc.est.LE     = mc.result[mc.result$term=="scale(post_life_events)","estimate"],
    mc.se.LE      = mc.result[mc.result$term=="scale(post_life_events)","std.error"],
    mc.ci.95.1.LE = mc.result[mc.result$term=="scale(post_life_events)","estimate"] - (1.96*mc.result[mc.result$term=="scale(post_life_events)","std.error"]),
    mc.ci.95.2.LE = mc.result[mc.result$term=="scale(post_life_events)","estimate"] + (1.96*mc.result[mc.result$term=="scale(post_life_events)","std.error"]),
    mc.stat.LE    = mc.result[mc.result$term=="scale(post_life_events)","statistic"],
    mc.df.LE      = mc.result[mc.result$term=="scale(post_life_events)","df"],
    mc.p.LE       = mc.result[mc.result$term=="scale(post_life_events)","p.value"],
    stringsAsFactors = FALSE)

  resultPool <- rbind(resultPool, tablerow)

}


resultPool$p.fdr.CR <- p.adjust(resultPool$mc.p.CR, method = "fdr")
resultPool$p.fdr.PR <- p.adjust(resultPool$mc.p.PR, method = "fdr")
resultPool$p.fdr.IR <- p.adjust(resultPool$mc.p.IR, method = "fdr")
resultPool$p.fdr.DV <- p.adjust(resultPool$mc.p.DV, method = "fdr")
resultPool$p.fdr.LE <- p.adjust(resultPool$mc.p.LE, method = "fdr")
resultPool          <- resultPool[order(resultPool$mc.p.CR),]


###Add description to pathways
#replace dashes for dots to make naming the same
resultPool$mc <- gsub("\\.","-", resultPool$mc)                                                                          # the dashes version is how metacyc has it 
resultPool[resultPool$mc=="X1CMET2-PWY","mc"] <- "1CMET2-PWY"                                                            # apparently Xs were added to pathways starting with a number
resultPool[resultPool$mc=="X3-HYDROXYPHENYLACETATE-DEGRADATION-PWY","mc"] <- "3-HYDROXYPHENYLACETATE-DEGRADATION-PWY"    # apparently Xs were added to pathways starting with a number
resultPool[resultPool$mc=="ARG-POLYAMINE-SYN","mc"] <- "ARG+POLYAMINE-SYN"
#check
dim(resultPool) 
dim(mc_abun)   
all(resultPool$mc %in% mc_abun$pathway) 
#merge
resultPool <- merge(resultPool, mc_abun[,c("pathway","description")], by.x="mc", by.y="pathway", all.x=TRUE)

###Save
write.table(resultPool, file="func_enrichment_fit_table_M1_perstressor_230316.txt", col.names = TRUE, row.names = FALSE, sep = "\t", quote = F)

resultPool_metaCyc <- resultPool

save(resultPool_metaCyc, file="func_enrichment_fit_table_M1_perstressor_230316.RData")


resultPool          <- resultPool[order(resultPool$mc.p.CR),]
resultPool[1:10,]


resultPool          <- resultPool[order(resultPool$mc.p.PR),]
resultPool[1:10,]

resultPool          <- resultPool[order(resultPool$mc.p.IR),]
resultPool[1:10,]

resultPool          <- resultPool[order(resultPool$mc.p.DV),]
resultPool[1:10,]

resultPool          <- resultPool[order(resultPool$mc.p.LE),]
resultPool[1:10,]



##########
###Plot it
##########
library(ggmice)


### Correlational plots

#TRPSYN.PWY
cor.r <- format(round(cor.test(scale(imp30_sel$post_contextual_risk), imp30_sel$TRPSYN.PWY, method="spearman")$estimate[[1]],digits=2),nsmall=2)
cor.p <- signif(cor.test(scale(imp30_sel$post_contextual_risk), imp30_sel$TRPSYN.PWY, method="spearman")$p.value[[1]], digits=3)
plot(imp30_sel$post_contextual_risk, imp30_sel$TRPSYN.PWY, xlab="contextual risk", ylab="TRPSYN-PWY", pch=1, col="#2e4a85")
abline(lm(imp30_sel$TRPSYN.PWY ~ imp30_sel$post_contextual_risk), col="#f03043")
text(x=1, y=0.0095, pos=2, labels=bquote("Spearman's " ~ italic(r) ~ " = " ~ .(cor.r) ~ ", " ~ italic(p) ~ " = " ~ .(cor.p)))

#PWY.7234
cor.r <- format(round(cor.test(scale(imp30_sel$post_contextual_risk), imp30_sel$PWY.7234, method="spearman")$estimate[[1]],digits=2),nsmall=2)
cor.p <- format(signif(cor.test(scale(imp30_sel$post_contextual_risk), imp30_sel$PWY.7234, method="spearman")$p.value[[1]], digits=3),scientific=TRUE)
plot(imp30_sel$post_contextual_risk, imp30_sel$PWY.7234, xlab="contextual risk", ylab="PWY-7234", pch=1, col="#2e4a85")
abline(lm(imp30_sel$PWY.7234 ~ imp30_sel$post_contextual_risk), col="#f03043")
text(x=1, y=0.0069, pos=2, labels=bquote("Spearman's " ~ italic(r) ~ " = " ~ .(cor.r) ~ ", " ~ italic(p) ~ " = " ~ .(cor.p)))

#P125.PWY
cor.r <- format(round(cor.test(scale(imp30_sel$post_contextual_risk), imp30_sel$P125.PWY, method="spearman")$estimate[[1]],digits=2),nsmall=2)
cor.p <- signif(cor.test(scale(imp30_sel$post_contextual_risk), imp30_sel$P125.PWY, method="spearman")$p.value[[1]], digits=3)
plot(imp30_sel$post_contextual_risk, imp30_sel$P125.PWY, xlab="contextual risk", ylab="P125-PWY", pch=1, col="#2e4a85")
abline(lm(imp30_sel$P125.PWY ~ imp30_sel$post_contextual_risk), col="#f03043")
text(x=1, y=0.0027, pos=2, labels=bquote("Spearman's " ~ italic(r) ~ " = " ~ .(cor.r) ~ ", " ~ italic(p) ~ " = " ~ .(cor.p)))



### Linear regressions

#TRPSYN.PWY
fitfunc_enrich <- with(pheno_subvars_imp_sel, lm(scale(TRPSYN.PWY) ~ scale(post_life_events) + scale(post_contextual_risk) + scale(post_parental_risk) + scale(post_interpersonal_risk) + scale(post_direct_victimization) + 
                                                     sex_boy + agechild9_visit1 + C1 + C2 + C3 + C4 + C5 + TimeInMail + DNAIsolationBatch + SeqBatch_2cat + Season_Production + Number_of_Reads))

predm <- lapply(getfit(fitfunc_enrich), predict, se.fit = TRUE)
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
png("Plot_TRPSYN_PWY_230808.png", type="cairo", width=680, height=680)
ggmice(pred.df, ggplot2::aes(x=post_contextual_risk, y=fit)) + 
  ggplot2::geom_point(ggplot2::aes(y=pred.df$fit), color="#2e4a85") +   #, alpha=0.4
  ggplot2::geom_smooth(method="lm", level=0.95, color="#f03043") +
  ggplot2::ylim(-1, 1) +
  ggplot2::xlab("contextual risk") +
  ggplot2::ylab("TRPSYN-PWY") +
  theme(axis.text=element_text(size=20), axis.title=element_text(size=20))
dev.off()


#PWY.7234
fitfunc_enrich <- with(pheno_subvars_imp_sel, lm(scale(PWY.7234) ~ scale(post_life_events) + scale(post_contextual_risk) + scale(post_parental_risk) + scale(post_interpersonal_risk) + scale(post_direct_victimization) + 
                                                   sex_boy + agechild9_visit1 + C1 + C2 + C3 + C4 + C5 + TimeInMail + DNAIsolationBatch + SeqBatch_2cat + Season_Production + Number_of_Reads))

predm <- lapply(getfit(fitfunc_enrich), predict, se.fit = TRUE)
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
png("Plot_PWY_7234_230808.png", type="cairo", width=680, height=680)
ggmice(pred.df, ggplot2::aes(x=post_contextual_risk, y=fit)) + 
  ggplot2::geom_point(ggplot2::aes(y=pred.df$fit), color="#2e4a85") +   #, alpha=0.4
  ggplot2::geom_smooth(method="lm", level=0.95, color="#f03043") +
  ggplot2::ylim(-1, 1) +
  ggplot2::xlab("contextual risk") +
  ggplot2::ylab("PWY-7234") +
  theme(axis.text=element_text(size=20), axis.title=element_text(size=20))
dev.off()



#P125.PWY
fitfunc_enrich <- with(pheno_subvars_imp_sel, lm(scale(P125.PWY) ~ scale(post_life_events) + scale(post_contextual_risk) + scale(post_parental_risk) + scale(post_interpersonal_risk) + scale(post_direct_victimization) + 
                                                   sex_boy + agechild9_visit1 + C1 + C2 + C3 + C4 + C5 + TimeInMail + DNAIsolationBatch + SeqBatch_2cat + Season_Production + Number_of_Reads))

predm <- lapply(getfit(fitfunc_enrich), predict, se.fit = TRUE)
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
png("Plot_P125_PWY_230808.png", type="cairo", width=680, height=680)
ggmice(pred.df, ggplot2::aes(x=post_contextual_risk, y=fit)) + 
  ggplot2::geom_point(ggplot2::aes(y=pred.df$fit), color="#2e4a85") +   #, alpha=0.4
  ggplot2::geom_smooth(method="lm", level=0.95, color="#f03043") +
  ggplot2::ylim(-1, 1) +
  ggplot2::xlab("contextual risk") +
  ggplot2::ylab("P125-PWY") +
  theme(axis.text=element_text(size=20), axis.title=element_text(size=20))
dev.off()




