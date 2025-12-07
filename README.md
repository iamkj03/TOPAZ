# TOPAZ 💎
**Tissue Organization identification using sPAtial proteomics**
[![Shiny App](https://img.shields.io/badge/Shiny-Live%20App-blue?style=for-the-badge&logo=RStudio)](https://chunglab.bmi.osumc.edu/TOPAZ/)

TOPAZ is an R Shiny application designed to automate the classification of cell and gland types in prostate cancer histology using spatial proteomics data. It bridges the gap between H&E histology and molecular data to understand the Tumor Microenvironment (TME).

## Live Demo
You can try the web application without installation here:
 **[https://chunglab.bmi.osumc.edu/TOPAZ/](https://chunglab.bmi.osumc.edu/TOPAZ/)**

## Key Features
- **Multi-modal Integration:** Integrates H&E images with Spatial Proteomics.
- **Automated Classification:** Utilizes Gaussian Mixture Models (GMM) and Principal Curve Estimation.
- **Reproducible Analysis:** Includes scripts to reproduce manuscript figures and statistics for your data.
## Interface
![TOPAZ Interface](https://iamkj03.github.io/assets/img/topaz_capture.png)

## Prerequisites
Ensure you have R installed. This project uses **`renv`** to manage package versions.

Run the following code in your R console to set up the environment:
```r
# 1. Install renv if not already installed
if (!require("renv")) install.packages("renv")

# 2. Initialize and Restore the environment
# This reads 'renv.lock' and installs the correct package versions
renv::consent(provided = TRUE) # Agree to renv policies
renv::restore()

# [Optional] Manual Installation (Only if renv fails)
# install.packages(c("shiny", "shinyBS", "tidyverse", "tidygraph", "ggraph", 
#                    "ggplotify", "grid", "data.table", "rhandsontable", 
#                    "gridExtra", "ggplot2", "patchwork", "tiff", "princurve", 
#                    "jpeg", "stringr", "ggpubr", "igraph", "sp", "mixtools"))
```
## How to Run TOPAZ
1. Clone this repository.

2. Open ui.R or server.R in RStudio.

3. Click the 'Run App' button.

## Paper Analysis & Reproducibility
The paper_analysis/ folder contains the R scripts used to generate the figures and statistics reported in our manuscript.

* Note on Data Availability: Due to privacy restrictions prior to publication, the full raw dataset used for the analysis is not included in this repository.

The scripts are provided for reference and transparency.

Users can adapt TOPAZ_paper_analysis.R to their own datasets by matching the column names.

For access to the original dataset used in the paper, please contact the corresponding author.

## Citation
If you use TOPAZ in your research, please cite:

Jung KJ, et al. "Annotation-Free Prediction of Cancer Cells and Glands and Spatial Analysis of Immune Cells." PLOS Computational Biology (Under Review).

## Contact
For questions or collaboration, please contact: jung.759@osu.edu