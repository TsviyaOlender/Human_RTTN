library(DESeq2)
library(biomaRt)
library(dplyr)
library(pheatmap)
library(tidyverse)
library(tidyr)
#######################################################################
#functions
#######################################################################
run_deseq2_model<-function(countMatrix,conditions,factors1,factors2,norm_method){
  conditions$genotype <- factor(colData$genotype,
                                levels = factors1)
  conditions$fraction <- factor(colData$fraction,
                                levels = factors2)
  dds <- DESeqDataSetFromMatrix(countData = countMatrix,
                                colData = conditions,
                                design =~genotype+fraction+genotype:fraction)
  #for cpm sum/1e6. For the spike we take the opposite
  if(norm_method=='luciferase'){
    geom_mean_luc <- exp(mean(log(colData$luciferase)))
    size_factors <- colData$luciferase / geom_mean_luc
    sizeFactors(dds) <- size_factors
  }else if(norm_method=='cpm'){
    ##############################################################
  # CPM normalization
    ##############################################################
    #calculate CPM
    total_counts <- colSums(counts(dds))
    sizeFactors(dds) <- total_counts / exp(mean(log(total_counts)))
  }
  dds <- dds[ rowSums(counts(dds)) > 20, ]
  dds <- DESeq(dds)
  return(dds)
}
clean_result<-function(res){
  res <- res %>%
    as.data.frame() %>%
    tibble::rownames_to_column(var = 'Gene') %>%
    dplyr::select(-lfcSE,-stat) %>%     mutate(pass = factor('no',levels=c('yes','no'))) %>%
    mutate(pass = replace(pass, which_pass(.,thresholds),'yes') ) %>%
    mutate(Direction = factor('up',levels=c("up","down"))) %>%
    mutate(Direction = replace(Direction, which(log2FoldChange<0), 'down' ) ) %>%
    mutate(Direction = replace(Direction, which(is.na(log2FoldChange)), NA ) ) %>%
    as.data.frame()
  
  return(res)
}
rename_header<-function(res_test,name){
  header=colnames(res_test)
  header=paste(name,".",header,sep="")
  colnames(res_test)<-header
  return(res_test)
}


which_pass <- function(res_df, thresholds) {
  pass <- (
    res_df$baseMean >= thresholds$baseMean &
      abs(res_df$log2FoldChange) >= thresholds$log2FoldChange &
      res_df$padj <= thresholds$padj &
      !is.na(res_df$padj)
  )
  
  which(pass)
}

remove_non_coding_genes<-function(countData){
  mart <- useMart("ensembl", dataset = "hsapiens_gene_ensembl")
  
  annot <- getBM(
    attributes = c(
      "hgnc_symbol",
      "gene_biotype"
    ),
    filters = "hgnc_symbol",
    values  = rownames(countData),
    mart    = mart
  )
  # map symbol -> biotype (deduplicate; keep first match)
  annot_u <- annot[annot$hgnc_symbol != "" & !is.na(annot$hgnc_symbol), ]
  annot_u <- annot_u[!duplicated(annot_u$hgnc_symbol), ]
  
  biotype_by_symbol <- setNames(annot_u$gene_biotype, annot_u$hgnc_symbol)
  
  # keep only protein_coding; anything missing from biomart becomes FALSE
  keep <- biotype_by_symbol[rownames(countData)] == "protein_coding"
  keep[is.na(keep)] <- FALSE
  
  my_counts_filt <- countData[keep, , drop = FALSE]
  return(my_counts_filt)
}
#######################################################################
#end functions
#######################################################################
