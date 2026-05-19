library(parallel)

subdirs <- 
  list.dirs(file.path(getwd(), "XMLs"), 
            full.names = TRUE, 
            recursive = FALSE)

compress_logs <- function(dir){
    dirname <- basename(dir)
    log_file <- file.path(dir, "Template.log")
    
    # tail(readLines(log_file))
    
    renamed_log <- file.path(dir, paste0(dirname, ".log"))
    file.rename(log_file, renamed_log)
    
    # tail(readLines(renamed_log))
    
    ziped_file_loc <- file.path(getwd(), "XMLs", paste0(dirname, "log.zip"))
    
    zip(ziped_file_loc, renamed_log)
}

mclapply(subdirs, compress_logs, 
         mc.cores = detectCores()
)