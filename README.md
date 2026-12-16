# Canopy structure influences vertical microclimate of old-growth and second-growth trees in a temperate montane forest

This repository contains the analysis code accompanying the manuscript [ADD TITLE and DOI]. It includes R code for processing, modeling, and visualizing vertical microclimate patterns from understory to canopy across old-growth and second-growth Douglas fir trees at the H.J. Andrews Experimental Forest.

**This repository contains code only** See [Data Availability](#data-availability) below for data download links.

---

## Citation

If you use this code, please cite the associated manuscript and database:

> Manuscript Citation: Ferrari, N.C., Fleishman, E., Schulze, M., Bell, D.M., & Betts, M.G. 2026. Canopy structure influences vertical microclimate of old-growth and second-growth trees in a temperate montane forest. Agriculture and Forest Meterology. [DOI]

> Data Citaion: Ferrari, N.C. and M.G. Betts. 2026. Vertical temperature, relative humidity, and LiDAR of trees in the H.J. Andrews Experimental Forest, 2022-2024 ver 2. Environmental Data Initiative. https://doi.org/10.6073/pasta/2500a8ed625569a0dd33ee493bd2d071.

---

## Authors & Contact

| Role | Name | Affiliation |
|---|---|---|
| Corresponding author | Nina C. Ferrari | Oregon State University |
| Co-author | Erica Fleishman | Oregon State University |
| Co-author | Mark Schulze | Oregon State University |
| Co-author | David M. Bell | USDA Forest Service Pacific Northwest Research Station |
| Co-author | Matthew G. Betts | Oregon State University |

**Contact:** nina.ferrari@oregonstate.edu; ninaferrari94@gmail.com

**ORCID:** [https://orcid.org/0000-0003-4205-9708](https://orcid.org/0000-0003-4205-9708)


---

## Data Availability

Data are **not included in this repository** and must be downloaded separately from the sources below before running the code.

### Vertical microclimate & LiDAR data

| Entity| File Name | Description |
|---|---|---|
| MV01001 |MV01001_v1.csv| Vertical microclimate data  |
| MV01002 |MV01002_v1.csv| LiDAR data | 
| MV01003 |MV01003_v1.csv| Tree metadata|

Data are archived at the [H.J. Andrews Data Portal](https://andrewsforest.oregonstate.edu/data/datacatalog/MV010#section-entities) and the [EDI Repository](https://doi.org/10.6073/pasta/2500a8ed625569a0dd33ee493bd2d071). 

License: **[CC0 / CC-BY 4.0 — confirm on package page]**.

### Meteorological Station Data (H.J. Andrews Data Portal)

**CENMET** (central reference station — represents ambient conditions):
https://andrewsforest.oregonstate.edu/sites/default/files/lter/data/weather/portal/CENMET/data/index.html
- `cenmet_234_a_5min_2022.csv`
- `cenmet_234_a_5min_2023.csv`
- `cenmet_234_a_5min_2024.csv`

**VANMET** (secondary reference station — used for QA/QC of CENMET data):
https://andrewsforest.oregonstate.edu/sites/default/files/lter/data/weather/portal/VANMET/data/index.html
- `vanmet_231_a_5min_2022.csv`
- `vanmet_241_a_5min_2023.csv`
- `vanmet_241_a_5min_2024.csv`

---

## Repository Structure

```
├── README.md
├── LICENSE
└── microclimate_analysis.R
```

---

## Requirements

- **R version used:** R version 4.5.1 (2025-06-13 ucrt)
- **Required packages:**

```r
install.packages(c(
  "broom.mixed", "cowplot", "dplyr", "hms", "emmeans", "ggcorrplot",
  "ggplot2", "gt", "lubridate", "lme4", "nlme", "patchwork", "purrr",
  "readr", "scales", "suncalc", "tidyverse", "zoo", "rlang"
))
```

---

## Usage

1. **Set up your project folder.** All data files must be placed in the same folder as the script (no subfolders) — paths in the script are relative (e.g. `"./MV01001_v1.csv"`).

2. **Download the data files** listed above in [Data Availability](#data-availability) and save them into that folder.

3. **Set your working directory** to that folder, e.g.:
   ```r
   setwd("C:/Users/yourname/Documents/microclimate_analysis")
   ```

4. **Run the script sections in order.** See section headers in the script for structure.

---

## License

- **Code** in this repository is licensed under the [MIT License](LICENSE).
- **Data** referenced above are licensed separately by their respective sources (see [Data Availability](#data-availability)) — the code license does *not* apply to the data.

---

## Acknowledgments

The authors acknowledge funding from the National Science Foundation Long Term Ecological Research (LTER) program, administered cooperatively by Oregon State University, the US Department of Agriculture Forest Service Pacific Northwest Research Station, and the Willamette National Forest. This material is based on work supported by the National Science Foundation under the grant LTER8 DEB2025755.

This research was conducted at the H.J. Andrews Experimental Forest, part of the Long-Term Ecological Research (LTER) Network.
