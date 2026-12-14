# NordicSeas_37F
R scripts reproducing the analysis and plots of the manuscript entitled :

"Assessing the passive dispersal of benthic foraminifera through environmental DNA" (2025). Limnol. Oceanogr. DOI: 10.1002/lno.70294

Raw amplicon sequences of 18S-37F rRNA were deposited in NCBI SRA under the bioproject accession number: PRJNA1044761. All R scripts and other supplementary materials (Table S1 and S2) are available at https://github.com/loinguyeniopan/NordicSeas_37F.

## Analysis scripts

The `analysis-plotting/` directory contains the figure and supporting-analysis scripts.

- `02_Fig02.R` — Figure 2: sample-layer composition, ASV overlap, accumulation curves, and Shannon diversity.
- `03_Fig03.R` — Figure 3: benthic-foraminiferal taxonomic composition and richness summaries.
- `04_Fig04.R` — Figure 4: community structure, beta diversity, and environmental patterns.
- `05_Fig05.R` — Figure 5: spatial dispersal-distance analyses for shared benthic ASVs.
- `06_Fig06.R` — Figure 6: high-similarity benthic-ASV taxonomic patterns and supporting distance summaries.

## Requirements

Package requirements are declared in each script. Across the repository, the scripts use `vegan`, `metagenomeSeq`, `tidyverse`, `dplyr`, `tidyr`, `tibble`, `ggplot2`, `ggpubr`, `ggrepel`, `VennDiagram`, `ComplexHeatmap`, `circlize`, `dendextend`, `geosphere`, `gridExtra`, `Hmisc`, `forcats`, `RColorBrewer`, `ape`, `data.table`, `devtools`, `gtools`, `psych`, `scales`, `stringr`, `viridis`, `plotly`, `hrbrthemes`, and `webr`.

## License

This repository is licensed under the [GNU Affero General Public License v3.0](LICENSE).
