require(parallel)
require(ggret)
require(tidyverse)
require(patchwork)
require(ggtext)
require(cowplot)

setwd("~/host-constraints-rec-paper-REVISION/beast-network-files")

networks <- list.files()

MCC_networks <- function(network_to_summarize){
  path <- paste0(getwd(),"/",network_to_summarize)
  unzip(path)
  
  file.rename(sub("\\.zip$", "", path), gsub(" ", "_", sub("\\.zip$", "", path)))
  
  input_file <- gsub(" ", "_", sub("\\.zip$", "", path))
  
  output_file <- file.path(
    dirname(input_file),
    paste0("mcc", basename(input_file))
  )
  
  cmd <- paste(
    shQuote("/Applications/BEAST 2.7.6/bin/applauncher"),
    "ReassortmentNetworkSummarizer",
    shQuote(input_file),
    shQuote(paste0(output_file))
  )
  
  system(cmd)
  
  unlink(path)
  unlink(input_file)
}

# start.time <- Sys.time()
# 
# mclapply(networks, 
#          MCC_networks, 
#          mc.cores = detectCores()-2
#          )
# 
# end.time <- Sys.time()
# 
# time.taken <- end.time - start.time
# time.taken

### about 10min/summary - makes scaling up infeasable

# unlink(file.path(getwd(),"subsampled_networks.txt"))

networks <- list.files()

MCC_networks_subset <- function(network_to_summarize){
  path <- paste0(getwd(),"/",network_to_summarize)
  input_file <- gsub(" ", "_", path)

  file.rename(path, input_file)
  
  output_file <- file.path(
    dirname(input_file),
    paste0("mcc", basename(input_file))
  )
  
  cmd <- paste(
    shQuote("/Applications/BEAST 2.7.6/bin/applauncher"),
    "ReassortmentNetworkSummarizer",
    shQuote(input_file),
    shQuote(paste0(output_file))
  )
  
  system(cmd)
}

start.time <- Sys.time()

mclapply(networks, 
         MCC_networks_subset, 
         mc.cores = detectCores()-2
)

end.time <- Sys.time()

time.taken <- end.time - start.time
time.taken

###

setwd("~/host-constraints-rec-paper-REVISION/beast-network-files")

visualize_networks <- function(network_to_viz){
  tryCatch(
    {
      file <- readLines(network_to_viz)
      network <- 
        ape::read.evonet(
          text = grep("^tree", file, value = TRUE)
          )
      print("yipppe - reassortment!")
      return(network)
    },
    error = function(e) {
      print("no retriculations! :O")
      file <- readLines(network_to_viz)
      network <- ape::read.tree(text = grep("^tree", file, value = TRUE))
      return(network)
    }
  )
}

mcc_networks <- list.files(pattern = "^mcc")
all_networks_to_viz <- NULL

for (i in 1:length(mcc_networks)){
  visualize_networks(mcc_networks[i]) -> all_networks_to_viz[[i]]
}

segments <- c("PB1", "PB2", "PA", "HA", "NP", "NA", "MP", "NS")

split_segments <- function(x) {
  matches <- unlist(
    regmatches(
      x,
      gregexpr(paste(segments, collapse = "|"), x)
    )
  )
  paste(matches, collapse = "+")
}

networks_to_plot <- 
  tibble(
  mcc_networks = mcc_networks,
  network = all_networks_to_viz
  ) |>
  mutate(
    host = str_replace_all(
      str_extract(mcc_networks, "(?<=mccsubset_).*?(?=_East|_West)"),
      "_", " "
    ),
    flyway = str_extract(mcc_networks, "East|West"),
    segment_pair = str_match(mcc_networks, "(?:East|West)(.*?)network\\.trees")[,2],
    segment_pair_plus = map_chr(segment_pair, split_segments)
  )

networks_to_plot <- networks_to_plot |>
  mutate(
    NetworkType = purrr::map_chr(
      network,
      function(x) {
        if ("evonet" %in% class(x)) "evonet" else "phylo"
      }
    )
  )

plotz <- networks_to_plot |>
  mutate(
    plot = map2(
      network, 
      NetworkType, 
      ~ if (.y == "phylo") {
        ggtree(.x, ignore.negative.edge=TRUE)
      } else {
        ggret(.x, retcol = "blue", retlinetype = 1)
      }
    )
  )

# plots_nested <- plotz |>
#   mutate(host_flyway = paste0(host, " -- ", flyway)) |>
#   arrange(host_flyway, segment_pair_plus) |>
#   group_by(segment_pair_plus) |>
#   group_split() |>
#   map(~ wrap_plots(.x$plot, ncol = length(unique(.x$host_flyway))))
# 
# final_plot <- wrap_plots(plots_nested, ncol = 1)

make_grid_from_plotz <- function(
    plotz,
    col_title_size = 9,
    row_title_size = 9,
    row_title_angle = 90
    ) {
  
  plotz2 <- plotz |>
    mutate(
      host_flyway = paste0(str_remove(host, " - poultry"), " -- ", flyway)
    ) |>
    arrange(host_flyway, segment_pair_plus)
  
  row_titles <- unique(plotz2$host_flyway)
  col_titles <- unique(plotz2$segment_pair_plus)
  
  plots <- plotz2 |>
    group_by(host_flyway, segment_pair_plus) |>
    group_split() |>
    map(~ .x$plot[[1]])
  
  ## column headers
  col_plots <- lapply(col_titles, function(title) {
    ggplot() +
      geom_text(
        aes(0.5, 0.5, label = title),
        size = col_title_size, 
        fontface = "bold"
      ) +
      theme_void() +
      theme(plot.margin = margin(0, 0, 0, 0))
  })
  
  ## row headers
  row_plots <- lapply(row_titles, function(title) {
    
    host_part   <- str_split(title, " -- ")[[1]][1]
    flyway_part <- str_split(title, " -- ")[[1]][2]
    
    label <- paste0(
      "<b><i>", host_part, "</i></b>",
      "<b> -- ", flyway_part, "</b>"
    )
    
    ggplot() +
      geom_richtext(
        aes(0.5, 0.5, label = label),
        size = row_title_size,
        angle = row_title_angle,
        fill = NA,
        label.color = NA
      ) +
      theme_void() +
      theme(plot.margin = margin(0, 0, 0, 0))
  })
  
  ## assemble layout
  layout_list <- list(ggplot() + theme_void())
  layout_list <- c(layout_list, col_plots)
  
  ncol <- length(col_titles) + 1
  
  for (row_i in seq_along(row_titles)) {
    layout_list <- c(layout_list, row_plots[[row_i]])
    
    for (col_i in seq_along(col_titles)) {
      plot_index <- (row_i - 1) * length(col_titles) + col_i
      layout_list <- c(layout_list, plots[[plot_index]])
    }
  }
  
  wrap_plots(layout_list, ncol = ncol) +
    plot_layout(
      widths  = c(1, rep(5, length(col_titles))),
      heights = c(1, rep(5, length(row_titles)))
    )
}

final_plot <- make_grid_from_plotz(plotz)

ggsave(
  filename = "MCCnetworks.pdf",
  plot = final_plot,
  width = 80, 
  height = 100,
  units = "in",
  dpi = 300,
  limitsize = F
)