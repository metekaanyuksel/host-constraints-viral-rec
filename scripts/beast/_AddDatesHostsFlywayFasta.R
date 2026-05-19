### Script to modify Fasta files by adding hosts and dates
# eg: Rscript _AddDatesHostsFlywayFasta args[1] args[2] args[3] args[4] args[5]

# args = c("/Users/meteyuksel/host-constraints-rec-paper-REVISION/data/_gisaid_epiflu_sequence.fasta",
#           "/Users/meteyuksel/host-constraints-rec-paper-REVISION/analysis/cleanIDs.txt",
#           "/Users/meteyuksel/host-constraints-rec-paper-REVISION/analysis/cleanSamplingTimes.txt",
#           "/Users/meteyuksel/host-constraints-rec-paper-REVISION/analysis/CleanTaxaNames_Scientific.txt",
#           "/Users/meteyuksel/host-constraints-rec-paper-REVISION/analysis/Flyways.txt")

args <- commandArgs(trailingOnly = TRUE)

if (length(args) != 5) {
  stop("Usage: Rscript _AddDatesFasta.R
       <$directory/host-constraints-rec-paper-REVISION/analysis/_gisaid_epiflu_sequence.fasta>  
       <$directory/host-constraints-rec-paper-REVISION/analysis/cleanIDs.txt> 
       <$directory/host-constraints-rec-paper-REVISION/analysis/cleanSamplingTimes.txt>
       <$directory/host-constraints-rec-paper-REVISION/analysis/CleanTaxaNames_Scientific.txt>
       <$directory/host-constraints-rec-paper-REVISION/analysis/Flyways.txt>"
       )
}

file_path <- args[1]
cleanIDs <- args[2]
sampling_times <- args[3]
taxa_names <- args[4]
flyways <- args[5]

shhh <- suppressPackageStartupMessages

shhh(library(seqinr))
shhh(library(data.table))
shhh(library(tidyverse))
shhh(library(foreach))

sequences <- read.alignment(file_path, format = "fasta")
cleanIDs <- read.table(cleanIDs)
names(cleanIDs) <- "ID"
sampling_times <- as.character(readLines(sampling_times))
taxa_names <- as.character(read.csv(taxa_names, header = F)[,1])
flyways <- as.character(read.csv(flyways, header = F)[,1])

# length(sampling_times)
# length(flyways)
# length(taxa_names)
# length(cleanIDs$ID)

which(do.call(rbind, str_split(sequences$nam, "\\|"))[,3] %in% as.character(cleanIDs$ID)) -> 
  SequencesToKeep

sequences$nam[SequencesToKeep] -> sequencesNAMESNew
sequences$seq[SequencesToKeep] -> sequencesNEW

j <- 1
NewNames_Seg <- NULL
Sequences_Seg <- NULL
BadDates <- NULL

for (seg in c("HA", "NA", "NP", "NS", "PA", "MP", "PB1", "PB2")){
  which(do.call(rbind, str_split(sequencesNAMESNew, "\\|"))[,1] == seg) -> Seg_IDs
  sequencesNAMESNew[Seg_IDs] -> Names_Seg
  NewNames_Seg[[j]] <- paste(Names_Seg, "|", 
                             taxa_names, "|",
                             flyways, "|",
                             sampling_times,
                             sep = "")
  Sequences_Seg[[j]] <- sequencesNEW[Seg_IDs]
  
  ## remove bad dates
  NewNames_Seg[[j]] <- NewNames_Seg[[j]][str_detect(NewNames_Seg[[j]], "\\|\\d{4}-\\d{1,2}-\\d{2}$")]
  Sequences_Seg[[j]] <- Sequences_Seg[[j]][
    which(str_detect(NewNames_Seg[[j]], "\\d{4}-\\d{1,2}-\\d{2}"))]
  
  j <- j+1
}

for (i in seq_along(unlist(NewNames_Seg))) {
  cat(">", unlist(NewNames_Seg)[i], "\n", sep = "")
  cat(unlist(Sequences_Seg)[[i]], "\n")
}
