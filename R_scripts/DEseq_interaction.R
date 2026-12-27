library(DESeq2)
library(biomaRt)
library(dplyr)
library(pheatmap)
library(tidyverse)
library(tidyr)
source("DEseq2_interaction_functions.R")
##############################################################
norm_method='luciferase' #'cpm','luciferase',deseq2'
# infiles,outfiles
count_matrix_file="countsMatrix_rot20_no40S.txt"
metadata="conditions_no40S_rot20.txt"
#############################################################
out_all_results="DEresults_reference_no40_rot20_21jan26.csv"
total_pass_filter="total_rot20_vs_B_pass_21jan26.csv"
polysome_pass_filter="DEresults_pass_filter_rot20_21jan26.csv"
vst_trasformation_file="DEresults_vst_values_rot20_21jan26.csv"
relative_abundancy_file="relative_abundancy_rot20_B.csv"
#########################################################
#plots
plot1="polysome_pass_filter_heatmap.png"
plot2="relative_abundancy.png"
#DESeq2 thresholds
thresholds <- data.frame(threshold_set = "default", padj=0.05, log2FoldChange=1,baseMean=10)
########
genotypes=c("B","g20")
#######################################################################
countData <-read.table(file=count_matrix_file,header=T)
row.names(countData)<-countData$Gene
countData$Gene <-NULL 
# clean the countmatrix, keep only protein coding genes
counts_filt<-remove_non_coding_genes(countData)

colData <-read.table(file=metadata,header=T)
#######################################################################################
# run1: reference=total 
dds<-run_deseq2_model(counts_filt,colData,genotypes,c("TOTAL", "f80S", "LP", "HP"),norm_method)
results.n=resultsNames(dds)
###############################
#totalRNA
total_name=paste("genotype_",genotypes[2],"_",genotypes[1],"_total",sep="")
compare_totals=results(dds,name = results.n[2])
compare_totals<-clean_result(compare_totals)
row.names(compare_totals)<-compare_totals$Gene
compare_totals<-rename_header(compare_totals,total_name)

# 80S
comparison_name_1=paste(genotypes[2],"_80SvsTotal",sep="")
res_80S <- results(dds,name =results.n[6])
res_80S<-clean_result(res_80S)
row.names(res_80S)<-res_80S$Gene
res_80S<-rename_header(res_80S,comparison_name_1)
# LP
comparison_name_2=paste(genotypes[2],"_LPvsTotal",sep="")
res_LP<-results(dds, name = results.n[7])
res_LP<-clean_result(res_LP)
row.names(res_LP)<-res_LP$Gene
res_LP<-rename_header(res_LP,comparison_name_2)
#HP
comparison_name_3=paste(genotypes[2],"_HPvsTotal",sep="")
res_HP<-results(dds, name = results.n[8])
res_HP<-clean_result(res_HP)
row.names(res_HP)<-res_HP$Gene
res_HP<-rename_header(res_HP,comparison_name_3)
#
#
################################################
# running HP and LP against 80S (not against total)
################################################################
dds<-run_deseq2_model(counts_filt,colData,genotypes,c( "f80S", "LP", "HP","TOTAL"),norm_method)
results.n=resultsNames(dds)
#####
#LP vs 80S
comparison_name_4=paste(genotypes[2],"_LPvs80S",sep="")
res_LPvs80S<-results(dds, name = results.n[6])
res_LPvs80S<-clean_result(res_LPvs80S)
row.names(res_LPvs80S)<-res_LPvs80S$Gene
res_LPvs80S<-rename_header(res_LPvs80S,comparison_name_4)
#
#HP vs 80S
comparison_name_5=paste(genotypes[2],"_HPvs80S",sep="")
res_HPs80S<-results(dds, name = results.n[7])
res_HPs80S<-clean_result(res_HPs80S)
row.names(res_HPs80S)<-res_HPs80S$Gene
res_HPs80S<-rename_header(res_HPs80S,comparison_name_5)
####
# LP is the reference
# running HP and LP against 80S (not against total)
#########################################################
dds<-run_deseq2_model(counts_filt,colData,genotypes,c( "LP", "HP","TOTAL","f80S"),norm_method)
results.n=resultsNames(dds)
#resultsNames(dds)
##############
#HP vs LP
comparison_name_6=paste(genotypes[2],"_LPvsHP",sep="")
res_HPvsLP<-results(dds, name = results.n[6])
res_HPvsLP<-clean_result(res_HPvsLP)
row.names(res_HPvsLP)<-res_HPvsLP$Gene
res_HPvsLP<-rename_header(res_HPvsLP,comparison_name_6)
#
##################################################################################
# combine
raw_counts <- as.data.frame(counts(dds))
raw_counts$Gene <- rownames(raw_counts)
norm_counts <- as.data.frame(counts(dds, normalized = TRUE))
norm_counts$Gene <- rownames(norm_counts)
compare_totals$Gene <- rownames(compare_totals)
res_80S$Gene        <- rownames(res_80S)
res_LP$Gene         <- rownames(res_LP)
res_HP$Gene         <- rownames(res_HP)
res_LPvs80S$Gene    <- rownames(res_LPvs80S)
res_HPs80S$Gene    <- rownames(res_HPs80S)
res_HPvsLP$Gene     <- rownames(res_HPvsLP)

combined_df <- Reduce(
  function(x, y) full_join(x, y, by = "Gene"),
  list(
    raw_counts,
    norm_counts,
    compare_totals,
    res_80S,
    res_LP,
    res_HP,
    res_LPvs80S,
    res_HPs80S,
    res_HPvsLP
  )
)
write.csv(combined_df,file=out_all_results)
######################################################################################
#calculate the geomean per gene per condition
offset1=1
mean_counts<-data.frame(Gene=norm_counts$Gene)
mean_counts$total_b_mean <- apply(
  norm_counts[, grep("^TOTAL.B", colnames(norm_counts)), drop = FALSE],1, function(v) exp(mean(log(v + offset1))))
mean_counts$total_g20_mean <- apply(
  norm_counts[, grep("^TOTAL.20", colnames(norm_counts)), drop = FALSE],1, function(v) exp(mean(log(v + offset1))))
mean_counts$f80s_b_mean <- apply(
  norm_counts[, grep("^f80S.B", colnames(norm_counts)), drop = FALSE],1, function(v) exp(mean(log(v + offset1))))
mean_counts$f80s_g20_mean <- apply(
  norm_counts[, grep("^f80S.20", colnames(norm_counts)), drop = FALSE],1, function(v) exp(mean(log(v + offset1))))
mean_counts$lp_b_mean <- apply(
  norm_counts[, grep("^LP.B", colnames(norm_counts)), drop = FALSE],1, function(v) exp(mean(log(v + offset1))))
mean_counts$lp_g20_mean <- apply(
  norm_counts[, grep("^LP.20", colnames(norm_counts)), drop = FALSE],1, function(v) exp(mean(log(v + offset1))))
mean_counts$hp_b_mean <- apply(
  norm_counts[, grep("^HP.B", colnames(norm_counts)), drop = FALSE],1, function(v) exp(mean(log(v + offset1))))
mean_counts$hp_g20_mean <- apply(
  norm_counts[, grep("^HP.20", colnames(norm_counts)), drop = FALSE],1, function(v) exp(mean(log(v + offset1))))
write.csv(mean_counts,file="mean_counts_per_condition.csv")
######################################################################################
# generate file with pass filter results
#pass coloumns:
#"genotype_10FvsWT_total.pass"
#"g10F_80SvsTotal.pass" "g10F_LPvsTotal.pass" "g10F_HPvsTotal.pass"                  
# "res_10F_LPvs80s.pass" "res_10F_HPvs80s.pass" "res_10F_HPvsLP.pass"
col_name=paste(total_name,".pass",sep="")
DE_total=subset(combined_df,combined_df[[col_name]]=="yes")
write.csv(DE_total,file=total_pass_filter)
######################################
comparison_names <- c(
  comparison_name_1,
  comparison_name_2,
  comparison_name_3,
  comparison_name_4,
  comparison_name_5,
  comparison_name_6
)
col_names <- paste0(comparison_names, ".pass")

polysome_pass=subset(combined_df,combined_df[[col_names[1]]]=="yes" |
                       combined_df[[col_names[2]]]=="yes" |
                       combined_df[[col_names[3]]]=="yes" |
                       combined_df[[col_names[4]]]=="yes" |
                       combined_df[[col_names[5]]]=="yes" |
                       combined_df[[col_names[6]]]=="yes")
write.csv(polysome_pass,file=polysome_pass_filter)
###########################################################################
# calculate vst transformation
vsd <- vst(dds, blind = FALSE)
vsd_mat<-assay(vsd)
write.csv(vsd_mat,file=vst_trasformation_file) 
genes <- unique(as.character(polysome_pass$Gene))
# keep only genes that exist in the matrix rownames
genes_in_mat <- intersect(genes, rownames(vsd_mat))
mat_sub <- vsd_mat[genes_in_mat, , drop = FALSE]

#colnames(mat_sub)
#col_order <- c("TOTAL.B2_S86","TOTAL.B3_S87","TOTAL.B4_S127","f80S.B2_S93","f80S.B3_S94","f80S.B4_S129",
#               "LP.B2_S100","LP.B3_S101","LP.B4_S102", "HP.B2_S109","HP.B3_S110","HP.B4_S111",
#               "TOTAL.10F.1_S128","TOTAL.10F.2_S91","TOTAL.10F.3_S92",
#               "f80s.10f1_S97","f80s.10f2_S98" ,"f80s.10f3_S99",
#               "LP.10F.1_S106","LP.10F.2_S107","LP.10F.3_S108",
#               "HP.10F.1_S115","HP.10F.2_S116","HP.10F.3_S117" )
#mat_sub <- mat_sub[, col_order]
pheatmap(
  mat_sub,
  cluster_rows = TRUE,
  cluster_cols = FALSE,
  scale="row",
  show_rownames = FALSE,   # set TRUE if you want gene labels (can be crowded)
  fontsize_col = 10,
  filename = plot1,
  width = 6,
  height = 8
)

######################################################################################
norm_counts <- counts(dds, normalized = TRUE)
meta <- as.data.frame(colData(dds))
meta2 <- meta %>%
  rownames_to_column("sample_id")   

df_long <- as.data.frame(norm_counts) %>%
  rownames_to_column("Gene") %>%
  pivot_longer(-Gene, names_to = "sample_id", values_to = "count") %>%
  left_join(meta2, by = "sample_id")
########################################################
df_mean <- df_long %>%
  group_by(Gene, genotype, fraction) %>%
  summarise(mean_count = mean(count), .groups = "drop")
write.csv(df_mean,file="mean_per_fraction.csv")
###pseudo count
col_values <- levels(df_mean$genotype)   # c("B", "g20")
pc <- 1

ratio_wide <- df_mean %>%
  filter(Gene %in% genes) %>%
  select(Gene, genotype, fraction, mean_count) %>%
  tidyr::pivot_wider(names_from = genotype, values_from = mean_count) %>%
  dplyr::mutate(
    ratio = (.data[[col_values[2]]] + pc) / (.data[[col_values[1]]] + pc),
    log2_ratio = log2(ratio)
  ) %>%
  select(Gene, fraction, ratio, log2_ratio) %>%
  tidyr::pivot_wider(
    names_from = fraction,
    values_from = c(ratio, log2_ratio),
    names_sep = "__"
  )


my_matrix=ratio_wide[,6:9]
colnames(my_matrix)
col_order <- c( "log2_ratio__TOTAL","log2_ratio__f80S","log2_ratio__LP","log2_ratio__HP")
my_matrix <- my_matrix[, col_order]
colnames(my_matrix)<-c("total","f80S","LP","HP")
pheatmap(
  my_matrix,
  cluster_rows = TRUE,
  cluster_cols = FALSE,
  scale="row",
  show_rownames = FALSE,   # set TRUE if you want gene labels (can be crowded)
  fontsize_col = 10,
  filename = plot2,
  width = 6,
  height = 8
)
write.csv(ratio_wide,file=relative_abundancy_file)
###########################################################
