# Nordic Seas Benthic Foraminifera eDNA

R scripts and supporting tables for the analyses and figures in:

> Nguyen, N.-L., Pawłowska, J., Szymańska, N., Zajaczkowski, M., Weiner, A. K. M., De Schepper, S., & Pawłowski, J. (2026). *Assessing the passive dispersal of benthic foraminifera through environmental DNA*. *Limnology and Oceanography*, 71, e70294. https://doi.org/10.1002/lno.70294

## About

This repository accompanies a study of passive dispersal of benthic foraminifera in the Nordic Seas using 18S-37F eDNA metabarcoding of water-column and sediment samples. The scripts reproduce the figure-specific community, taxonomic, diversity, environmental, and dispersal-distance analyses reported in the paper.

## Data availability

Raw 18S-37F amplicon sequences are available from the NCBI Sequence Read Archive under BioProject [PRJNA1044761](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1044761). The processed ASV tables, metadata, taxonomic assignments, and intermediate tables required by the scripts are provided in `analysis-plotting/`. Supporting Tables S1 and S2 are included in `NEEDED_foram_table_s1_s2.xlsx`.

## Analysis scripts

The `analysis-plotting/` directory contains the figure and supporting-analysis scripts. Script numbers follow the figure order in the paper.

- `02_Fig02.R` — Figure 2: sample-layer composition, ASV overlap, accumulation curves, and Shannon diversity.
- `03_Fig03.R` — Figure 3: benthic-foraminiferal taxonomic composition and richness summaries.
- `04_Fig04.R` — Figure 4: community structure, beta diversity, and environmental patterns.
- `05_Fig05.R` — Figure 5: spatial dispersal-distance analyses for shared benthic ASVs.
- `06_Fig06.R` — Figure 6: high-similarity benthic-ASV taxonomic patterns and supporting distance summaries.

## Requirements

Package requirements are declared in the individual scripts. The analyses use common R packages for ecological analysis, data manipulation, visualisation, heatmaps, spatial distance calculations, and statistical summaries, including `vegan`, `metagenomeSeq`, `tidyverse`, `ggplot2`, `ComplexHeatmap`, `geosphere`, and `Hmisc`.

## License

This repository is licensed under the [GNU Affero General Public License v3.0](LICENSE).
