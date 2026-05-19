require(parallel)

set.seed(45226)

if (dir.exists("XMLs/subsampled_networks")) {
  unlink("XMLs/subsampled_networks", recursive = TRUE)
}

dir.create("XMLs/subsampled_networks")

wd <- getwd()
burn_in <- 0.5
num_samples <- 10000

subset_big_network_file <- function(path){
  network <- readLines(
    list.files(path = paste0(wd, "/", path), 
               pattern = "\\.network\\.trees$", 
               full.names = TRUE)
  )
  
  sampled_networks <- sample(round(length(network)*burn_in+2):(length(network)-1), 
                             num_samples, 
                             replace = F)
  
  new_network <- c(
    network[1:2],
    network[sampled_networks],
    network[length(network)]
  )
  
  out_file <- file.path(
    wd,
    "XMLs/subsampled_networks",
    paste0("subset_", basename(path), "network.trees")
  )
  
  writeLines(new_network, con = out_file)
}

mclapply(readLines("XMLs/_BEAST_XML_Paths.txt"),
         subset_big_network_file,
         mc.cores = detectCores()
)