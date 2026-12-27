# Transcript length (5'UTR + CDS + 3'UTR) of up and down genes compared with
# all genes, one panel per polysome fraction.
library(ggplot2)
library(dplyr)
library(patchwork)
###############################################################
# Settings
###############################################################
# rot20
input_file="input_files/DEresults_reference_rot20_21jan26.csv"
line_name="g20"
# 10F
#input_file="results1_10F/DEresults_reference_no40_10F_12jan26.csv"
#line_name="g10F"

gene_info_file="input_files/gene_length.txt"
what_to_plot='gene_len'   # or 'CDS_len', 'UTR5_len', 'utr3_len'
###############################################################
# Functions
###############################################################
# Genes that pass the DESeq2 filter for one fraction ("80S", "LP" or "HP").
# Columns are found by name, for example g20_80SvsTotal.pass
select_genes<-function(data_f,fraction,direction){
  contrast=paste0(line_name,"_",fraction,"vsTotal")
  pass_col=paste0(contrast,".pass")
  direction_col=paste0(contrast,".Direction")
  if(!all(c(pass_col,direction_col) %in% names(data_f))){
    stop("Columns for ",contrast," not found in ",input_file)
  }
  subset(data_f,data_f[[pass_col]]=='yes' & data_f[[direction_col]]==direction)
}
make_plot<-function(fraction){
  plot_title=paste(fraction,"vs total")
  genes_up<-select_genes(data_f,fraction,"up")
  genes_down<-select_genes(data_f,fraction,"down")
  print(paste0(plot_title,": ",nrow(genes_up)," up, ",nrow(genes_down)," down"))
  
  res <-wilcox.test(gene_info[[what_to_plot]], genes_up[[what_to_plot]], paired =FALSE, alternative = "two.sided")
  print(paste("up vs genome:",res$p.value))
  res <-wilcox.test(gene_info[[what_to_plot]], genes_down[[what_to_plot]], paired =FALSE, alternative = "two.sided")
  print(paste("down vs genome:",res$p.value))
  
  len_genome <- log2(gene_info[[what_to_plot]])
  len_up <- log2(genes_up[[what_to_plot]])
  len_down <- log2(genes_down[[what_to_plot]])
  df <- data.frame(
    length = c(len_genome, len_up,len_down),
    group = c(rep("genome", length(len_genome)),
              rep("up", length(len_up)),
              rep("down",length(len_down)))
  )
  p1<-ggplot(df, aes(x = group, y = length, fill = group)) +
    geom_violin(trim = FALSE) +
    labs(title=plot_title,y = "length (log2)", x = "") +
    scale_fill_manual(values = c("#4E79A7", "#59A14F", "#F28E2B")) +
    theme_classic()+
    theme(plot.title = element_text(hjust = 0.5))
  return(p1)
}
###############################################################
# Read the input
###############################################################
data<-read.csv(file=input_file,header=T)
gene_info=read.table(file=gene_info_file,header=T)
gene_info$gene_len=gene_info$UTR5_len+gene_info$utr3_len+gene_info$CDS_len
# merge tables
data_f<- data %>%
  left_join(gene_info, by = c("Gene" = "gene"))
###############################################################
# Plot
###############################################################
my_p1<-make_plot("80S")
my_p2<-make_plot("LP")
my_p3<-make_plot("HP")
print(my_p1|my_p2|my_p3)
