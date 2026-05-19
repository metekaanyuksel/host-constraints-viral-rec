args <- commandArgs(trailingOnly = TRUE)

if (length(args) != 2) {
  stop("Error: indices i and j are out of bounds or invalid.")
}

i <- as.integer(args[1])
j <- as.integer(args[2])

library(parallel)

paths <- readLines("/scratch/myuksel/XMLs/_BEAST_XML_Paths.txt")

run_beast <- function(path) {
  setwd(path)
  system("beast -threads 4 Template.xml")
}

mclapply(paths[i:j], run_beast, 
         mc.cores = detectCores()
         )