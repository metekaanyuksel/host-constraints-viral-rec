
### Script to calculate minor allele frequencies for all sequences associated to particular host, segment
# eg: Rscript _MAF.R "/Users/meteyuksel/host-constraints-rec-paper/analysis/Anas platyrhynchos/_East/AlignedEastSegPB2_Anas platyrhynchos.fasta"

args <- commandArgs(trailingOnly = TRUE)

if (length(args) != 1) {
  stop("Usage: Rscript _MAFcalc.R <file_path>")
}

file_path <- args[1]
# print(file_path)

shhh <- suppressPackageStartupMessages

shhh(library(seqinr))
shhh(library(tidyverse))
shhh(library(foreach))

sequences <- read.alignment(file_path, format = "fasta")

if (! all(nchar(sequences$seq))){
  stop("Alignment issue: sequences do not have same length")
}

alignment_matrix <- do.call(rbind, strsplit(unlist(sequences$seq), split = ""))

SNP_caller <- function(i){
  if (length(unique(alignment_matrix[,i])) == 2 &
      all( alignment_matrix[,i] %in% c("a", "g", "c", "t") )
  ){
    return(i)
  } else{
    return(NA)
  }
}

SNP_locations <- do.call(rbind, foreach(i=1:ncol(alignment_matrix)) %do% SNP_caller(i))
SNP_locations <- SNP_locations[! is.na(SNP_locations)]

freq_calculator <- function(j){
  return(
    as.numeric(
      sort(table(alignment_matrix[,SNP_locations[j]]))/
      sum(table(alignment_matrix[,SNP_locations[j]]))
    )[1]
  )
}

mutation_type <- function(j){
  return(
    paste(
      names(sort(table(alignment_matrix[,SNP_locations[j]]))/
              sum(table(alignment_matrix[,SNP_locations[j]])) 
            )[2], 
      ">",
      names(sort(table(alignment_matrix[,SNP_locations[j]]))/
              sum(table(alignment_matrix[,SNP_locations[j]]))
            )[1], 
      sep = ""
      )
  )
}

minor_allele_freqs <- do.call(rbind, foreach(j=1:length(SNP_locations)) %do% freq_calculator(j))
mutation_types <- do.call(rbind, foreach(j=1:length(SNP_locations)) %do% mutation_type(j))
dat <- as.data.frame(cbind(locations = SNP_locations, 
                           freqs = as.numeric(minor_allele_freqs),
                           type = as.character(mutation_types)))

if (length(SNP_locations) > 0){
  
  dat
  
} else{
  
  NULL
  
}