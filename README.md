## GitHub repository for "Elevated viral recombination in short-lived hosts"

Recombination (including reassortment) is a salient force in viral evolution and has been implicated in the emergence of several zoonotic pathogens in humans. Viral recombination occurs during simultaneous infection of an individual host with multiple genotypes (co-infection). Thus, processes which affect the incidence of a disease in the host population affect how often viral genotypes recombine. We investigate whether and how host traits affect the realized rate of viral recombination using a mathematical model that makes feedbacks between viral evolution and host ecology (in particular, lifespan) explicit. Our main result is that viruses of host species that are short-lived tend to recombine more frequently than those of relatively long-lived hosts. This is because of differences in population density and, thus, the prevalence of (co-)infection at equilibrium. Using highly pathogenic avian influenza sequence data, we test the prediction that recombination is elevated in short-lived hosts. In agreement with this prediction, the magnitude of statistical associations between mutations on different segments of the flu genome increases with host body size, a proxy for lifespan. Similarly, estimates of the reassortment rate from phylogenetic network analyses decrease with body size. We discuss the implications of these findings for disease emergence.

### Project structure

```
.
├── scripts/
│   ├── _pipeline.bash
│   ├── _Dcalc.R
│   ├── _MAFcalc.R
│   ├── _MSFigs.Rmd
│   └── beast/
│       ├── _beast_pipeline.bash
│       ├── _GenerateXMLs.R
│       ├── _MakeFastaForBEAST.R
│       ├── _AddDatesHostsFlywayFasta.R
│       ├── ARGs_*.sh
│       ├── ARGs.R
│       ├── BeastAnalysis.sh
│       ├── BeastAnalysis.R
│       ├── SubsetNetworks.sh
│       ├── SubsetNetworks.R
│       ├── SummarizeNetworksLocally.R
│       ├── ZipLogs.sh
│       ├── ZipLogs.R
│       ├── ZipNetworks.sh
│       └── ZipNetworks.R
├── data/
│   ├── _gisaid_epiflu_sequence.fasta
│   ├── _gisaid_epiflu_isolates.xls
│   ├── _metadata.txt
│   ├── _LHNorthAmericanBirds.csv
│   ├── _SpeciesNames.txt
│   ├── _SpeciesNames.xls
│   └── _distinct_seg_pairs.txt
├── beast-log-files/
│   └── results.csv
├── analysis/
├── figures/
├── XMLs/
├── beast-network-files/
├── README.md
└── .gitignore
```

- `~/scripts/_MSFigs.Rmd` reproduces all figures and tables from the manuscript.

- Raw sequence (meta)data are from GISAID and stored in `~/data`. Some of these files are not included in this repository and must be retrieved directly from [GISAID](https://www.gisaid.org). 

- `~/scripts/_pipeline.bash` calculates minor allele frequencies and LD for various combinations of host species, flyway, and influenza segment pair (e.g., HA+NA in bald eagles East of the Rocky Mountains). The pipeline uses custom R scripts `_Dcalc.R` and `_MAFcalc.R`.

- Results obtained by running `bash ~/scripts/_pipeline.bash` are stored in `~/analysis`.

- `bash ~/scripts/beast/_beast_pipeline.bash` generates BEAST (CoalRe) XML files for various combinations of host species, flyway, and influenza segment pair. The pipeline uses custom R scripts `_GenerateXMLs.R`, `_MakeFastaForBEAST.R`, and `_AddDatesHostsFlywayFasta.R`.

- BEAST XMLs were run (`~/scripts/beast/ARGs.*.sh`) on the Trillium supercomputer at the SciNet HPC Consortium. Results from these analyses were summarized using `~/scripts/beast/BeastAnalysis.sh` and other scripts. Log and network files were transferred to a local machine (`~/beast-log-files`, `~/beast-network-files`). Maximum clade credibility networks were generated (`~/scripts/beast/SummarizeNetworksLocally.R`) using the Reassortment Network Annotator (Müller et al. 2020) in the Bayesian Evolutionary Analysis Utility graphical user interface.

### Software requirements

- seqkit v. 2.8.0
- mafft v. 7.526
- coreutils v. 9.5
- BEAST2 v. 2.7.6
- CoalRe v. 1.0.4

<details>
  <summary>R Session Info</summary>

```
> sessionInfo()
R version 4.5.1 (2025-06-13)
Platform: x86_64-apple-darwin20
Running under: macOS Sequoia 15.4.1

Matrix products: default
BLAS:   /System/Library/Frameworks/Accelerate.framework/Versions/A/Frameworks/vecLib.framework/Versions/A/libBLAS.dylib 
LAPACK: /Library/Frameworks/R.framework/Versions/4.5-x86_64/Resources/lib/libRlapack.dylib;  LAPACK version 3.12.1

locale:
[1] en_US.UTF-8/en_US.UTF-8/en_US.UTF-8/C/en_US.UTF-8/en_US.UTF-8

time zone: America/Toronto
tzcode source: internal

attached base packages:
[1] parallel  stats     graphics  grDevices utils     datasets  methods   base     

other attached packages:
 [1] rootSolve_1.8.2.4   deSolve_1.40        scales_1.4.0        ggret_1.0.0         ggtree_4.0.1       
 [6] ggtext_0.1.2        lhs_1.2.0           xtable_1.8-4        foreach_1.5.2       data.table_1.17.8  
[11] cowplot_1.2.0       patchwork_1.3.2     lubridate_1.9.4     forcats_1.0.1       stringr_1.6.0      
[16] dplyr_1.1.4         purrr_1.2.0         readr_2.1.5         tidyr_1.3.1         tibble_3.3.0       
[21] ggplot2_4.0.1       tidyverse_2.0.0     Biostatistics_1.0.4 tracerer_2.2.3      XML_3.99-0.19      
[26] xml2_1.4.0          seqinr_4.2-36      

loaded via a namespace (and not attached):
 [1] ggiraph_0.9.2           ade4_1.7-23             tidyselect_1.2.1        farver_2.1.2           
 [5] S7_0.2.1                fastmap_1.2.0           lazyeval_0.2.2          fontquiver_0.2.1       
 [9] digest_0.6.39           timechange_0.3.0        lifecycle_1.0.4         tidytree_0.4.6         
[13] magrittr_2.0.4          compiler_4.5.1          rlang_1.1.6             tools_4.5.1            
[17] yaml_2.3.12             knitr_1.50              htmlwidgets_1.6.4       RColorBrewer_1.1-3     
[21] aplot_0.2.9             rsconnect_1.5.1         withr_3.0.2             grid_4.5.1             
[25] gdtools_0.4.4           iterators_1.0.14        MASS_7.3-65             cli_3.6.5              
[29] rmarkdown_2.30          treeio_1.34.0           generics_0.1.4          rstudioapi_0.17.1      
[33] tzdb_0.5.0              ape_5.8-1               ggplotify_0.1.3         yulab.utils_0.2.3      
[37] vctrs_0.6.5             jsonlite_2.0.0          fontBitstreamVera_0.1.1 gridGraphics_0.5-1     
[41] hms_1.1.3               systemfonts_1.3.1       glue_1.8.0              codetools_0.2-20       
[45] stringi_1.8.7           gtable_0.3.6            pillar_1.11.1           rappdirs_0.3.3         
[49] htmltools_0.5.9         R6_2.6.1                evaluate_1.0.5          lattice_0.22-7         
[53] gridtext_0.1.5          ggfun_0.2.0             fontLiberation_0.1.0    Rcpp_1.1.0             
[57] nlme_3.1-168            xfun_0.55               fs_1.6.6                pkgconfig_2.0.3        
```

</details>