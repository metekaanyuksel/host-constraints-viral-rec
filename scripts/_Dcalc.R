
### Script to calculate LD between all polymorphic sites associated to particular host, on different segments
# eg: Rscript _Dcalc.R "$directory/$name/_West/AlignedWestSegHA_$name.fasta" "$directory/$name/_West/AlignedWestSegNA_$name.fasta" "$directory/$name/_LDWest_HA_NA.txt"
# args= c("/Users/meteyuksel/host-constraints-rec-paper/analysis/Gallus gallus - poultry/_West/AlignedWestSegHA_Gallus gallus - poultry.fasta", "/Users/meteyuksel/host-constraints-rec-paper/analysis/Gallus gallus - poultry/_West/AlignedWestSegNA_Gallus gallus - poultry.fasta", "/Users/meteyuksel/host-constraints-rec-paper/analysis/Gallus gallus - poultry/_LDEWest_HA_NA.txt")

args <- commandArgs(trailingOnly = TRUE)

if (length(args) != 3) {
  stop("Usage: Rscript _Dcalc.R <file_path_seg1> <file_path_seg2> <output_file_name>")
}

file_path_seg1 <- args[1]
file_path_seg2 <- args[2]

shhh <- suppressPackageStartupMessages

shhh(library(seqinr))
shhh(library(data.table))
shhh(library(tidyverse))
shhh(library(foreach))

sequences_seg1 <- read.alignment(file_path_seg1, format = "fasta")
sequences_seg2 <- read.alignment(file_path_seg2, format = "fasta")

if (! all(nchar(sequences_seg1$seq))){
  stop("Alignment issue: segment 1 sequences do not have same length")
}

if (! all(nchar(sequences_seg2$seq))){
  stop("Alignment issue: segment 2 sequences do not have same length")
}

### can def make the following more efficient by calling MAFs obtained using _MAF.R, but this runs reasonably fast and was a bit easier to code

alignment_matrix_seg1 <- do.call(rbind, strsplit(unlist(sequences_seg1$seq), split = ""))
alignment_matrix_seg2 <- do.call(rbind, strsplit(unlist(sequences_seg2$seq), split = ""))

SNP_caller1 <- function(i){
  if (length(unique(alignment_matrix_seg1[,i])) == 2 &
      all( alignment_matrix_seg1[,i] %in% c("a", "g", "c", "t") )
  ){
    return(i)
  } else{
    return(NA)
  }
}

SNP_caller2 <- function(i){
  if (length(unique(alignment_matrix_seg2[,i])) == 2 &
      all( alignment_matrix_seg2[,i] %in% c("a", "g", "c", "t") )
  ){
    return(i)
  } else{
    return(NA)
  }
}

SNP_locations_seg1 <- do.call(rbind, foreach(i=1:ncol(alignment_matrix_seg1)) %do% SNP_caller1(i))
SNP_locations_seg2 <- do.call(rbind, foreach(i=1:ncol(alignment_matrix_seg2)) %do% SNP_caller2(i))

SNP_locations_seg1 <- SNP_locations_seg1[! is.na(SNP_locations_seg1)]
SNP_locations_seg2 <- SNP_locations_seg2[! is.na(SNP_locations_seg2)]

### minor allele filtering

minor_allele_freq_cutoff <- 0.05 # 2/(dim(alignment_matrix_seg1)[1])

freq_calculator_seg1 <- function(j){
  return(
    ifelse(
    as.numeric(
      sort(table(alignment_matrix_seg1[,SNP_locations_seg1[j]]))/
        sum(table(alignment_matrix_seg1[,SNP_locations_seg1[j]]))
    )[1] > minor_allele_freq_cutoff,
    SNP_locations_seg1[j], NA
  )
  )
}

freq_calculator_seg2 <- function(j){
  return(
    ifelse(
      as.numeric(
        sort(table(alignment_matrix_seg2[,SNP_locations_seg2[j]]))/
          sum(table(alignment_matrix_seg2[,SNP_locations_seg2[j]]))
      )[1] > minor_allele_freq_cutoff,
      SNP_locations_seg2[j], NA
    )
  )
}

minor_alleles_to_keep_seg1 <- do.call(rbind, foreach(j=1:length(SNP_locations_seg1)) %do% 
                                        freq_calculator_seg1(j))
minor_alleles_to_keep_seg1 <- minor_alleles_to_keep_seg1[! is.na(minor_alleles_to_keep_seg1)]

minor_alleles_to_keep_seg2 <- do.call(rbind, foreach(j=1:length(SNP_locations_seg2)) %do% 
                                        freq_calculator_seg2(j))
minor_alleles_to_keep_seg2 <- minor_alleles_to_keep_seg2[! is.na(minor_alleles_to_keep_seg2)]

CombinedAlignment <- cbind(alignment_matrix_seg1, alignment_matrix_seg2)

D_calculator <- function(j){
  
  locations <- as.numeric(pairs_mutations[j,])
  
  p1 <- as.numeric(sort(table(CombinedAlignment[,locations[1]]))/
                     sum(table(CombinedAlignment[,locations[1]])))[1]
  minor_allele_seg1 <- names(sort(table(CombinedAlignment[,locations[1]])))[1]
  
  p2 <- as.numeric(sort(table(CombinedAlignment[,locations[2]]))/
                     sum(table(CombinedAlignment[,locations[2]])))[1]
  minor_allele_seg2 <- names(sort(table(CombinedAlignment[,locations[2]])))[1]
  
  genotype <- as.data.frame(CombinedAlignment[,locations])
  colnames(genotype) <- c("site1","site2")
  
  genotype |> subset(site1 == minor_allele_seg1 & site2 == minor_allele_seg2) |> nrow() -> genotype_num
  genotype_num/nrow(genotype) -> x11
  
  genotype |> subset(site1 != minor_allele_seg1 & site2 != minor_allele_seg2) |> nrow() -> genotype_num_x00
  genotype_num_x00/nrow(genotype) -> x00
  
  genotype |> subset(site1 == minor_allele_seg1 & site2 != minor_allele_seg2) |> nrow() -> genotype_num_x10
  genotype_num_x10/nrow(genotype) -> x10
  
  x01 = 1-x00-x11-x10
  
  LD <- x11-p1*p2
  
  if (LD < 0){
    maxD <- min( p1*p2, (1-p1)*(1-p2) )
  } else{
    maxD <- min( p1*(1-p2), (1-p1)*p2 )
  }
  
  cbind(LD, 
        r2 = (LD^2)/(p1*p2*(1-p1)*(1-p2)), 
        LDprime = LD/maxD,
        Lambda = (x00*x11*x10*x01)/(p1*p2*(1-p1)*(1-p2))^2
  ) -> LDstats
  
  # Lambda in Good LE paper, minus the square in the numerator
  
  return(LDstats)
}

if (length(minor_alleles_to_keep_seg1)*length(minor_alleles_to_keep_seg2) > 0){
  
pairs_mutations <- 
  expand.grid(location_seg1 = minor_alleles_to_keep_seg1,
              location_seg2 = dim(alignment_matrix_seg1)[2]+minor_alleles_to_keep_seg2)

# pairs_mutations <- pairs_mutations[sample(1:nrow(pairs_mutations), size = 100,
#                                           replace = T),]

LDPairsMutations <- do.call(rbind, foreach(j=1:nrow(pairs_mutations)) %do% D_calculator(j))

fwrite(as.data.frame(cbind(pairs_mutations, LDPairsMutations)), args[3])

} else{
  
fwrite(data.frame(location_seg1 = NA, location_seg2 = NA, 
                  LD = NA, r2 = NA, LDprime = NA, 
                  Lambda = NA), args[3])

}
