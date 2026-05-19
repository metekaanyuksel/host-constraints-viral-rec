library(parallel)

subdirs <- 
  list.dirs(file.path(getwd(), "XMLs"), 
            full.names = TRUE, 
            recursive = FALSE)

compress_network_trees <- function(dir){
  dirname <- basename(dir)
  network_trees_file <- file.path(dir, "Template.network.trees")
  
  tail(readLines(network_trees_file))
  
  renamed_networktrees <- file.path(dir, paste0(dirname, ".network.trees"))
  file.rename(network_trees_file, renamed_networktrees)
  
  tail(readLines(renamed_networktrees))
  
  oldwd <- getwd()
  setwd(dir)
  
  system(sprintf(
    "zip %s.zip %s",
    shQuote(basename(renamed_networktrees)),
    shQuote(basename(renamed_networktrees))
  ))
  
  system(sprintf(
    "mv %s.zip %s",
    shQuote(paste0(dirname, ".network.trees")),
    shQuote(file.path(Sys.getenv("SCRATCH"), "XMLs"))
  ))
}

mclapply(subdirs, compress_network_trees, 
         mc.cores = detectCores()
)