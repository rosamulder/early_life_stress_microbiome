####################################################################################
### ELS - microbiome              ###### ASV to genus level & CLR transformation ###
####################################################################################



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
library(zCompositions) 

############
###Load data
############
#ASVs
micro <- readRDS("GenR_phyloseq_TotalAbundance-SamplePrevalence-flt_tree_v138_ASV-IDs_07102021.rds")



###############
###ASV to genus
###############
micro_genus       <- tax_glom(micro, taxrank = "Genus", NArm = FALSE)


#check
micro_asvs   <- as.data.frame(micro@otu_table@.Data)
micro_genera <- as.data.frame(micro_genus@otu_table@.Data)

dim(micro_asvs)
# 2526 1578
dim(micro_genera)
# 2526  188

micro_asvs[1:4,1:6]
micro_genera[1:4,1:6]




#################
###Filter samples
#################
micro_asvs <- as.data.frame(micro@otu_table@.Data)     
no_reads   <- rowSums(micro_asvs)                            

no_reads_toosmall <- names(no_reads[which(no_reads<6000)])
length(no_reads_toosmall)

micro_meta         <- micro@sam_data
TimeInMail_toolong <- rownames(micro_meta[micro_meta$TimeInMail>5 & !is.na(micro_meta$TimeInMail),])
length(TimeInMail_toolong)

length(intersect(no_reads_toosmall, TimeInMail_toolong))


micro_genus_selpart <- prune_samples(!sample_names(micro_genus) %in% c(no_reads_toosmall, TimeInMail_toolong), micro_genus)



dim(as.data.frame(micro_genus@otu_table@.Data))
dim(as.data.frame(micro_genus_selpart@otu_table@.Data))




################
###Filter genera
################
#kopie Robert uit mail 04-01-2023

filter_abundance             <- sum(otu_table(micro_genus_selpart)) * 0.00005                       #krijg je ook als tekst met: summarize_phyloseq(micro_genus_sel)[[3]]
micro_genus_selpart_selgenus <- filter_taxa(micro_genus_selpart, function(x) sum(x) > filter_abundance, TRUE)
to_keep                      <- taxa_names(micro_genus_selpart_selgenus)[colSums(otu_table(micro_genus_selpart_selgenus) == 0)/dim(otu_table(micro_genus_selpart_selgenus))[1] < 0.9]
micro_genus_selpart_selgenus <- prune_taxa(taxa_names(micro_genus_selpart_selgenus) %in% to_keep, micro_genus_selpart_selgenus)


dim(as.data.frame(micro_genus_selpart@otu_table@.Data))
# 2336  188
dim(as.data.frame(micro_genus_selpart_selgenus@otu_table@.Data))
# 2336  104



###Save micro for genera
saveRDS(micro_genus_selpart_selgenus, "GenR_phyloseq_TotalAbundance-SamplePrevalence-flt_tree_v138_ASV-IDs_07102021_togenera_230105.rds")


#####################
###CLR transformation
#####################
micro_genera <- as.data.frame(micro_genus_selpart_selgenus@otu_table@.Data)

micro_genera.impzeros <- cmultRepl(micro_genera, label=0, method="CZM", output = "p-counts")


#compare
micro_genera[1:4,1:6]
micro_genera.impzeros[1:4,1:6]



micro_genera.clr  <- t(apply((micro_genera.impzeros), 1, function(x){log(x) - mean(log(x))}))
micro_genera.clr  <- data.frame(micro_genera.clr)

micro_genera.clr[1:4,1:6]




#######
###Save
#######
save(micro_genera.clr, file="micro_genera_clr_230105.RData")





