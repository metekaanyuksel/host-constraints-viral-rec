### Script to change headers in fasta files for BEAST re-assortment analysis
# eg: Rscript _WriteHeadersForBEAST.R "/Users/meteyuksel/host-constraints-rec-paper-REVISION/scripts/beast/Anas platyrhynchos/_East/AlignedSubsampledHASequences_Anas platyrhynchos_DateEast2.fasta"

args <- commandArgs(trailingOnly = TRUE)

if (length(args) < 1) {
  stop("Usage: Rscript _WriteHeadersForBEAST.R
       <file_path>")
}

shhh <- suppressPackageStartupMessages

shhh(library(seqinr))
shhh(library(data.table))
shhh(library(tidyverse))
shhh(library(foreach))

file_path <- args[1]

read.alignment(file_path, format = "fasta") -> Alignment

for (i in 1:length(Alignment$seq)){
  
  ID <- str_split(Alignment$nam, "\\|")[[i]][3]
  flyway <- str_split(Alignment$nam, "\\|")[[i]][5]
  date <- str_split(Alignment$nam, "\\|")[[i]][6]
  
  Alignment$nam[i] <-
    paste(paste(ID, flyway, sep = "/"), date, sep = "|")
}

Alignment_matrix <- do.call(rbind, strsplit(unlist(Alignment$seq), split = ""))

IdentifyGoodSites <- function(i){
  if (
      all( Alignment_matrix[,i] %in% c("a", "g", "c", "t") )
  ){
    return(i)
  } else{
    return(NA)
  }
}

GoodSites <- do.call(rbind, foreach(i=1:ncol(Alignment_matrix)) %do% IdentifyGoodSites(i))
GoodSites <- GoodSites[! is.na(GoodSites)]

CleanAlignment <- Alignment_matrix[,GoodSites]

for (i in 1:length(Alignment$seq)) {
  cat(">", Alignment$nam[i], "\n", sep = "")
  cat(paste(CleanAlignment[i,], collapse = ""), "\n")
}
