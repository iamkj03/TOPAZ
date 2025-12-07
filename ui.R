# ==============================================================================
# Application: TOPAZ (Tissue Organization identification using sPAtial proteomics)
# File: ui.R
# Author: Kyeong Joo Jung
# Description: User Interface definition. Handles file uploads, parameter inputs,
#              and visualization layouts.
# ==============================================================================

# 1. Load Environment & Libraries ----------------------------------------------
if (file.exists("renv/activate.R")) {
  source("renv/activate.R")
}
suppressPackageStartupMessages({
  library(shiny)
  library(shinyBS)
  library(tidyverse)
  library(tidygraph)
  library(ggraph)
  library(ggplotify)
  library(grid)
  library(data.table)
  library(rhandsontable)
  library(gridExtra)
  library(ggplot2)
  library(patchwork)
  library(tiff)
  library(princurve)
  library(jpeg)
  library(stringr)
  library(ggpubr)
  library(igraph)
  library(sp)
  library(mixtools)
})

# 2. Define UI -----------------------------------------------------------------
shinyUI(fluidPage(
  
  # Application Title
  titlePanel("TOPAZ: Tissue Organization identification using sPAtial proteomics"),
  
  sidebarLayout(
    
    # --- Sidebar: Inputs and Controls ---
    sidebarPanel(
      # Section 1: Data Loading
      shiny::h4("Step 1: Load data (coordinates must be 'X' and 'Y')"),
      fileInput("file", "Upload CSV, XLSX, or RData File", accept = c(".csv", ".RData", "xlsx")),
      
      # Demo Data Button
      actionButton("load_tumor_demo", "Load Tumor Demo Dataset"),
      uiOutput("demo_guide"), 
      
      shiny::hr(), # Divider
      
      # Section 2: Variable Selection & Image Upload
      shiny::h4("Step 2: Choose Variables of interest"),
      actionButton("variables", "Check file requirements and select variables"),  
      rHandsontableOutput("variable_names"),          
      uiOutput("column_dropdown"),
      uiOutput("raw_id_dropdown"),
      
      fileInput("he_zip", "Upload H&E Images (Zip only)", accept = c(".zip")),
      uiOutput("he_error"),
      
      fileInput("mask_zip", "Upload Mask Images (Zip only)", accept = c(".zip")),
      uiOutput("mask_error"),
      
      shiny::hr(),
      
      # Section 3: Gaussian Mixture Model (GMM)
      shiny::h4("Step 3: Run GMM"),
      actionButton("histo", "See histogram and choose K for GMM"),
      shiny::uiOutput("dynamic_sliders"), 
      
      actionButton("run", "Find positive threshold value"),
      uiOutput("model_plots"),
      
      shiny::hr(),
      
      # Section 4: Thresholding & Prediction
      shiny::h4("Step 4: Input positive threshold values"),
      uiOutput("expression_values"),
      actionButton("gmm_pred", "Predict cell context"),
      
      shiny::hr(),
      
      # Section 5: Morphology Analysis
      shiny::h4("Step 5: Process cell shapes"),
      actionButton("process", "Predict cell shape")
    ),
    
    # --- Main Panel: Visualizations ---
    mainPanel(
      tabsetPanel(
        id = "tabs",
        
        # Tab 1: Histograms
        tabPanel("Histograms", uiOutput("histogram_container")),
        
        # Tab 2: Intersection Points
        tabPanel("Biomarker Intersection Points", uiOutput("testing")),
        
        # Tab 3: Context Analysis Results
        tabPanel("Cell Type Context", 
                 uiOutput("ss_dropdown"),
                 plotOutput("ss_plot"),
                 downloadButton("download_overlap_image", "Download Context Image"),
                 downloadButton("download_full_df", "Download Context Table (csv)")
        ),
        
        # Tab 4: Shape Analysis Results
        tabPanel("Cell Type Shape", 
                 uiOutput("final_dropdown"),
                 plotOutput("final_plot"),
                 downloadButton("download_overlap_image_shape", "Download Shape Image"),
                 downloadButton("download_spot_spatial", "Download Shape Table (csv)")
        )
      )
    )
  ),
  
  # --- Custom CSS Styling ---
  tags$head(tags$style(HTML("
    .error {
      color: red;
      font-weight: bold;
    }
    .plot-container {
      margin-bottom: 100px;
      text-align: left;
      border: 1px solid #eee;
      padding: 10px;
      border-radius: 5px;
    }
    .shiny-image-output {
      max-height: 100%;
      max-width: 100%;
    }
    #demo_guide_panel {
      background-color: #f5f5f5;
      border: 1px solid #e3e3e3;
      padding: 15px;
      margin-top: 10px;
      border-radius: 4px;
    }
  ")))
))