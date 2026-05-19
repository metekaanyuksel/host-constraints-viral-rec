### Script to write BEAST XML files for reassortment analysis (CoalRe; HKY model) using template
# use: Rscript "$scripts_directory/beast/_GenerateXMLs.R" "Anas platyrhynchos" "East" "NA/NP" 100 10

args <- commandArgs(trailingOnly = TRUE)

if (length(args) < 5) {
  stop("Usage: Rscript _GenerateXMLs.R 
       <host>
       <flyway>
       <segment-pair>
       <chain-length>
       <store-every>")
}

template_path <- "/Users/meteyuksel/host-constraints-rec-paper-REVISION/XMLs/Template-HKY.xml"
host <- args[1]
flyway <- args[2]
seg_pair <- args[3]
ChainLength <- as.integer(args[4])
StoreEvery <- as.integer(args[5])

shhh <- suppressPackageStartupMessages

shhh(library(seqinr))
shhh(library(data.table))
shhh(library(tidyverse))
shhh(library(foreach))
shhh(library(xml2))
shhh(library(XML))

seg1 <- str_split(seg_pair, "/")[[1]][1]
seg2 <- str_split(seg_pair, "/")[[1]][2]

####

directory_path <- file.path("/Users/meteyuksel/host-constraints-rec-paper-REVISION/XMLs", 
                            paste0(host, "_", flyway, seg1, seg2, sep = "")
                            )

dir.create(directory_path, recursive = TRUE)

###

replace_strings_Template <- function(Template) {

  replacements <- c("{seg1}" = seg1,
                    "{seg2}" = seg2,
                    "$Length" = ChainLength,
                    "$Store" = StoreEvery
  )

  tryCatch({
    lines <- readLines(Template, warn = FALSE)

    for (find_str in names(replacements)) {
      lines <- gsub(find_str, replacements[find_str], lines, fixed = TRUE)
    }

    writeLines(lines, con = file.path(directory_path,
                                      paste0("Template_HKY", "_", seg1, "_", seg2, ".xml")
                                      )
               )
  },
  error = function(e) {
    cat("Error:", e$message, "\n")
  })
}

replace_strings_Template("/Users/meteyuksel/host-constraints-rec-paper-REVISION/XMLs/Template-HKY-Without-Seg-Names.xml")

###

host_flyway_dir <- paste0("/Users/meteyuksel/host-constraints-rec-paper-REVISION/analysis/all-beast-stuff/",
                          host, "/_", flyway)

file_path_seg1 <- file.path(host_flyway_dir, "SeqsForBEAST", 
                            paste0(seg1, "SequencesForBeast.fasta")
                            )

file_path_seg2 <- file.path(host_flyway_dir, "SeqsForBEAST", 
                            paste0(seg2, "SequencesForBeast.fasta")
                            )

seg1_alignment <- read.alignment(file_path_seg1, format = "fasta")
seg2_alignment <- read.alignment(file_path_seg2, format = "fasta")

Names <- c(seg1_alignment$nam, seg2_alignment$nam)
Sequences <- c(seg1_alignment$seq, seg2_alignment$seq)

### now add extra sequences to xml!

file_to_repopulate_path <- file.path(
  directory_path, paste0("Template_HKY", "_", seg1, "_", seg2, ".xml")
)

add_more_lines_for_seqs <- function(xml_to_repopulate = readLines(file_to_repopulate_path), 
                                    num_seqs_to_have = length(Sequences)/2
                                    ){
  
  indices <- grep('<sequence id="seq', xml_to_repopulate)
  
  xml_to_repopulate[indices] <- gsub(
    'value="[^"]*"',
    'value="SOMETHING"',
    xml_to_repopulate[indices]
  )
  
  xml_to_repopulate[indices] <- gsub(
    'sequence id="[^"]*"',
    'sequence id="IDDDDD"',
    xml_to_repopulate[indices]
  )
  
  xml_to_repopulate[indices] <- gsub(
    'taxon="[^"]*"',
    'taxon="TAXONN"',
    xml_to_repopulate[indices]
  )
  
  line_to_copy <- xml_to_repopulate[7]
  new_lines <- rep(line_to_copy, num_seqs_to_have-1)
  
  xml_to_repopulate <- xml_to_repopulate[-setdiff(indices, c(7, 60))]
  
  loc1 <- grep('SOMETHING', xml_to_repopulate)[1]
  loc2 <- grep('SOMETHING', xml_to_repopulate)[2] + length(new_lines)
  
  xml_to_repopulate <- append(xml_to_repopulate, new_lines, after = loc1)
  xml_to_repopulate <- append(xml_to_repopulate, new_lines, after = loc2)
  
  writeLines(xml_to_repopulate, file_to_repopulate_path)
  
  ###
  
  indices <- grep('value="EPI', xml_to_repopulate)
  
  xml_to_repopulate[indices] <- gsub(
    'value="[^"]*"',
    'value="DATES"',
    xml_to_repopulate[indices]
  )
  
  writeLines(xml_to_repopulate, file_to_repopulate_path)
  
}

add_more_lines_for_seqs()

###

xml_to_repopulate = readLines(file_to_repopulate_path)
indices <- grep('<sequence id="IDDDDD', xml_to_repopulate)

for (i in seq_along(indices)) {

  # replace IDDDDD with seq_seg#_Names[i]
  
  if (i <= length(indices)/2){
  xml_to_repopulate[indices[i]] <- gsub(
    "IDDDDD",
    paste0("seq_", "seg1_", Names[i]),
    xml_to_repopulate[indices[i]]
  )
  }
  
  if (i > length(indices)/2){
    xml_to_repopulate[indices[i]] <- gsub(
      "IDDDDD",
      paste0("seq_", "seg2_", Names[i]),
      xml_to_repopulate[indices[i]]
    )
  }
  
  # replace TAXONN with Names[i]
  xml_to_repopulate[indices[i]] <- gsub(
    "TAXONN",
    Names[i],
    xml_to_repopulate[indices[i]]
  )
  
  # replace SOMETHING with trimmed Sequences[i]
  xml_to_repopulate[indices[i]] <- gsub(
    "SOMETHING",
    str_trim(Sequences[i]),
    xml_to_repopulate[indices[i]]
  )
}

writeLines(xml_to_repopulate, file_to_repopulate_path)

###

split_entries1 <- str_split(seg1_alignment$nam, "\\|")
dates1 <- sapply(split_entries1, function(x) x[[2]])
IDsFlyway1 <- sapply(split_entries1, function(x) x[[1]])

split_entries2 <- str_split(seg2_alignment$nam, "\\|")
dates2 <- sapply(split_entries2, function(x) x[[2]])
IDsFlyway2 <- sapply(split_entries2, function(x) x[[1]])

DatesCommas <- c(
  paste(paste0(IDsFlyway1, "|", dates1, "=", dates1), collapse = ",", sep = ""),
  paste(paste0(IDsFlyway2, "|", dates2, "=", dates2), collapse = ",", sep = "")
  )

pattern <- 'spec="beast\\.base\\.evolution\\.tree\\.TraitSet" dateFormat="yyyy-M-dd" traitname="date"'

doesLineMatchPattern <- function(K){
  as.numeric(grepl(pattern, xml_to_repopulate[K], perl = TRUE))
}

if (do.call(rbind,
            foreach(K=1:length(as.character(xml_to_repopulate))) %do% 
            doesLineMatchPattern(K)) |> sum() == 2){
  
  # print("we are groovy!")
  
  which(do.call(rbind, foreach(K=1:length(as.character(xml_to_repopulate))) %do% 
                  doesLineMatchPattern(K)) == 1) -> lines_to_change
} else{
  break
}

xml_to_repopulate[lines_to_change[1]] <- gsub(
  "DATES",
  DatesCommas[1],
  xml_to_repopulate[lines_to_change[1]]
)

xml_to_repopulate[lines_to_change[2]] <- gsub(
  "DATES",
  DatesCommas[2],
  xml_to_repopulate[lines_to_change[2]]
)

writeLines(xml_to_repopulate, file_to_repopulate_path)

invisible(file.rename(file_to_repopulate_path, file.path(directory_path, "Template.xml")))