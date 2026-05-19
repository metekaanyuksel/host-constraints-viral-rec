require(tracerer)
require(parallel)
require(tidyverse)
require(data.table)

base_path <- "/scratch/myuksel/XMLs"
setwd(base_path)

dirs <- list.dirs(
  path = base_path,
  recursive = FALSE,
  full.names = TRUE
)

results <- mclapply(
  dirs,
  function(dir) {
    
    print(dir)
    
    log_file <- list.files(
      dir,
      pattern = "\\.log$",
      full.names = TRUE
    )
    
    beast_log_full <- parse_beast_tracelog_file(log_file)
    beast_log <- remove_burn_ins(beast_log_full, burn_in_fraction = 0.3)
    esses <- calc_esses(beast_log, sample_interval = 1000)
    
    colnames(esses) <- paste0("ess_", colnames(esses))
    
    return(
      beast_log |> 
      as.data.frame() |> 
      mutate(file_info = dir) |>
      cbind(esses)
    )
  },
  mc.cores = detectCores()
)

save(results, file = "results.Rdata")

###

colnames_all <- lapply(results, colnames)

results_copy <- results
new_colnames <- paste0("param", 1:58)

for (i in 1:length(results_copy)) {
  colnames(results_copy[[i]]) <- new_colnames
}

results_combined <- do.call(rbind, results_copy)

paste0("param", which(colnames(results[[1]]) == "file_info")) # 30
paste0("param", which(colnames(results[[1]]) == "reassortmentRateCwR.alltrees")) # 25

results_combined |>
  mutate(folder = basename(param30)) |>
  extract(
    folder,
    into = c("host", "flyway", "seg_pair"),
    regex = paste0(
      "(.+)_",  
      "(East|West)",
      "(.+)"
    ),
    remove = TRUE
  ) -> results_df_cleaned

df_summarized <- results_df_cleaned |>
  group_by(host, flyway, seg_pair) |>
  summarise(
    mean_rec_rate = mean(param25),
    number_posterior_draws = n(),
    across(param31:param58, ~mean(.x)),
    .groups = "keep"
  ) |>
  as.data.frame()

# colnames(results[[1]])
new_col_names <- c("ess_posterior",
                   "ess_likelihood",
                   "ess_prior",
                   "ess_treeLikelihood.seg1SequencesForBEAST",
                   "ess_treeLikelihood.seg2SequencesForBEAST",
                   "ess_Tree.seg1SequencesForBEAST.height",
                   "ess_Tree.seg1SequencesForBEAST.treeLength",
                   "ess_Tree.seg2SequencesForBEAST.height",
                   "ess_Tree.seg2SequencesForBEAST.treeLength",
                   "ess_clockRate.seg1SequencesForBEAST",
                   "ess_clockRate.seg2SequencesForBEAST",
                   "ess_gammaShape.seg1SequencesForBEAST",  
                   "ess_gammaShape.seg2SequencesForBEAST",
                   "ess_kappa.seg1SequencesForBEAST",
                   "ess_kappa.seg2SequencesForBEAST",
                   "ess_freqParameter.seg1SequencesForBEAST.1",
                   "ess_freqParameter.seg1SequencesForBEAST.2",
                   "ess_freqParameter.seg1SequencesForBEAST.3",
                   "ess_freqParameter.seg1SequencesForBEAST.4",
                   "ess_freqParameter.seg2SequencesForBEAST.1",
                   "ess_freqParameter.seg2SequencesForBEAST.2",
                   "ess_freqParameter.seg2SequencesForBEAST.3",
                   "ess_freqParameter.seg2SequencesForBEAST.4",
                   "ess_reassortmentRateCwR.alltrees",
                   "ess_popSizeCwR.alltrees",
                   "ess_networkCwR.alltrees.height",
                   "ess_networkCwR.alltrees.totalLength",
                   "ess_networkCwR.alltrees.reassortmentNodeCount"
)

colnames(df_summarized) <- c(colnames(df_summarized)[1:5],
                             new_col_names)

fwrite(df_summarized, "results.csv")