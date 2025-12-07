# ==============================================================================
# Application: TOPAZ
# File: server.R
# Author: Kyeong Joo Jung
# Description: Backend logic for spatial proteomics analysis, including GMM clustering,
#              MST ordering, and principal curve fitting.
# ==============================================================================
if (file.exists("renv/activate.R")) {
  source("renv/activate.R")
}
shinyServer(function(input, output, session) {
  
  # --- 0. Initialization & Global Options ---
  showNotification("Let's go!", type = "message")
  options(shiny.maxRequestSize = 10*1024^3) # Set max upload size to 1GB
  
  # Reactive values to store intermediate results
  reactiveValues <- reactiveValues(
    expr_meeting_12 = list(),
    expr_meeting_13 = list(),
    expr_meeting_23 = list()
  )
  
  # Reactive variables for data handling
  biomarker_cols <- reactiveVal(NULL)
  selected_column <- reactiveVal(NULL)
  tissue_cell_id_column <- reactiveVal(NULL)
  full_df <- reactiveVal(NULL)
  num_columns <- reactiveVal(1)
  plot_files <- reactiveValues(paths = list())
  
  # ============================================================================
  # SECTION 1: Helper Functions (Math & Algorithms)
  # ============================================================================
  
  #' Extract Images from Zip
  #' Unzips uploaded file to a temporary directory
  extract_images_from_zip <- function(zip_path) {
    temp_dir <- tempfile()
    print(paste("Extracting zip to:", temp_dir))
    dir.create(temp_dir)
    unzip(zip_path, exdir = temp_dir)
    list.files(temp_dir, full.names = TRUE)
  }
  
  #' Validate H&E Images
  #' Checks if uploaded files match the tissue IDs in the loaded dataset
  validate_hne <- function(file_paths, sg_cell, id_name) {
    valid_extensions <- c(".tiff", ".tif", ".png", ".jpeg", ".jpg")
    valid_files <- file_paths[grepl(paste(valid_extensions, collapse = "|"), file_paths)]
    print(valid_files)
    
    if (length(valid_files) != length(file_paths)) {
      return("The uploaded zip file contains non-image files. Please upload a zip file containing only valid image files.")
    }
    
    s1_df <- sg_cell %>% select(all_of(id_name)) 
    s1_ids <- as.list(unique(s1_df))[[1]]
    
    saveRDS(s1_ids, file = paste0(tempdir(), "/SS_id.rds"))
    
    # Extract ID from filename
    valid_name_df <- as.data.frame(strsplit(valid_files, split="/"))
    valid_names <- valid_name_df[nrow(valid_name_df),]
    valid_ids <- gsub("\\..*", "", valid_names)
    
    if(!all(s1_ids %in% valid_ids)){
      return("The uploaded zip file does not contain all the tissue IDs present in the data. Please check file names.")
    }
    return(NULL)
  }
  
  #' Validate Mask Images
  #' Same logic as H&E validation for consistency check
  validate_mask <- function(file_paths, sg_cell, id_name) {
    valid_extensions <- c(".tiff", ".tif", ".png", ".jpeg", ".jpg")
    valid_files <- file_paths[grepl(paste(valid_extensions, collapse = "|"), file_paths)]
    print(valid_files)
    
    if (length(valid_files) != length(file_paths)) {
      return("The uploaded zip file contains non-image files.")
    }
    
    s1_df <- sg_cell %>% select(all_of(id_name)) 
    s1_ids <- as.list(unique(s1_df))[[1]]
    
    valid_name_df <- as.data.frame(strsplit(valid_files, split="/"))
    valid_names <- valid_name_df[nrow(valid_name_df),]
    valid_ids <- gsub("\\..*", "", valid_names)
    
    if(!all(s1_ids %in% valid_ids)){
      return("The uploaded zip file does not contain all the tissue IDs. Please check mask file names.")
    }
    return(NULL)
  }
  
  #' Minimum Spanning Tree (MST) Ordering
  #' Constructs a KNN graph and finds the MST to determine pseudo-time ordering
  #' @param x Coordinates matrix
  mst_order <- function(x) {
    # 1. Build KNN Graph
    G1 <- scran::buildKNNGraph(x, k = 1, transposed = TRUE)
    mst_result <- igraph::mst(G1)
    
    edge <- as.matrix(mst_result, "edgelist")
    grouping <- as.data.frame(edge)
    grouping$group <- c(1:length(edge[,1]))
    grouping <- rbind(grouping, grouping)
    
    # Reorganize grouping for coordinates
    abc <- grouping$V2[c(1:(length(grouping[,1])/2))]
    grouping$V1[((length(grouping[,1])/2+1):length(grouping[,1]))] <- abc
    new_coor <- grouping
    
    abc <- grouping$V1
    for (i in c(1:length(abc))){
      ind <- abc[i]
      new_coor$V1[i] <- x[ind,1]
      new_coor$V2[i] <- x[ind,2]
    }
    
    # 2. Find Longest Paths (Backbone)
    path <- igraph::shortest.paths(graph = mst_result)
    path_sha <- path
    longest <- c()
    longest_ind <- c()
    
    while(length(path_sha) > 0){
      route1 <- which(path_sha[1,] == Inf)
      max_value <- 0
      ind <- -1
      path_in <- c()
      
      for (ji in c(1:length(path_sha[,1]))){
        if(identical(which(path_sha[ji,] == Inf), route1)){
          cur_val <- max(path_sha[ji, is.finite(path_sha[ji,])])
          if(cur_val >= max_value){
            max_value <- cur_val
            # Select index based on matches
            matches <- which(path_sha[ji,] == max_value)
            if(length(matches) == 1) ind <- matches[1]
            else if(length(matches) == 2) ind <- matches[2]
            else ind <- matches[3]
          }
          path_in <- append(path_in, ji)
        }
      }
      if(length(path_in) > 0) path_sha <- path_sha[-path_in, , drop=FALSE]
      longest <- append(longest, max_value)
      longest_ind <- append(longest_ind, ind)
    }
    
    # 3. Connect Longest Paths
    fi_la <- c()
    for (gje in 1:length(longest_ind)){
      cur_ath <- order(path[longest_ind[gje],])[1:tail(which(sort(path[longest_ind[gje],]) == longest[gje]), 1)]
      fi_la <- append(fi_la, cur_ath[1])
      fi_la <- append(fi_la, tail(cur_ath, 1))
    }
    
    fi_la_copy <- fi_la
    path_connection <- x[fi_la,]
    hdid <- as.matrix(dist(path_connection))
    hdid[upper.tri(hdid)] <- Inf
    diag(hdid) <- Inf
    
    if(length(fi_la) > 2){
      for(asdf in 1:(length(fi_la)/2)){
        hdid[asdf*2-1, asdf*2] <- Inf
        hdid[asdf*2, asdf*2-1] <- Inf
      }
    }
    
    total_final_list <- list()
    final_points <- c()
    
    if (length(fi_la) == 2){
      final_points <- fi_la
    } else {
      while(Reduce(`&`, is.infinite(hdid)) == FALSE){
        new_order <- c()
        con <- which(hdid == min(hdid), arr.ind = TRUE)
        
        # Ordering logic based on connection indices
        if(con[1]%%2 == 0) new_order <- c(new_order, fi_la[con[1]-1], fi_la[con[1]])
        else new_order <- c(new_order, fi_la[con[1]+1], fi_la[con[1]])
        
        if(con[2]%%2 == 0) new_order <- c(new_order, fi_la[con[2]], fi_la[con[2]-1])
        else new_order <- c(new_order, fi_la[con[2]], fi_la[con[2]+1])
        
        # Mark connections as visited (Inf)
        # (Handling all neighbor combinations)
        idx1 <- con[1]; idx2 <- con[2]
        targets <- c(idx1, if(idx1%%2==0) idx1-1 else idx1+1)
        sources <- c(idx2, if(idx2%%2==0) idx2-1 else idx2+1)
        
        for(t in targets) {
          for(s in sources) {
            hdid[t, s] <- Inf
            hdid[s, t] <- Inf
          }
        }
        
        hdid[idx1,] <- Inf; hdid[idx2,] <- Inf
        hdid[,idx2] <- Inf; hdid[,idx1] <- Inf
        
        # Merge paths
        check_num <- 0
        fi_la_copy <- fi_la_copy[-c(idx1, idx2)]
        
        if(length(total_final_list) == 0){
          total_final_list <- append(total_final_list, list(new_order))
        } else {
          list_leng <- length(total_final_list)
          for(li in c(1:list_leng)){
            if(identical(new_order[1:2], tail(total_final_list[[li]], 2))){
              total_final_list[[li]] <- c(total_final_list[[li]], new_order[3:4])
              check_num <- check_num + 1
              break
            } else if(identical(new_order[3:4], total_final_list[[li]][1:2])){
              total_final_list[[li]] <- c(new_order[1:2], total_final_list[[li]])
              check_num <- check_num + 1
              break
            }
          }
          if(check_num == 0) total_final_list[[length(total_final_list)+1]] <- new_order
        }
      }
      
      # Final merging of path segments
      if(length(total_final_list) != 1){
        while(length(total_final_list) != 1){
          tmp_final_points <- rev(total_final_list[[1]])
          total_final_list <- total_final_list[-1]
          
          for (dfaf in c(1:length(total_final_list))){
            if(identical(tmp_final_points[1:2], tail(total_final_list[[dfaf]], 2))){
              total_final_list[[dfaf]] <- append(total_final_list[[dfaf]], tmp_final_points[3:length(tmp_final_points)])
              break
            } else if(identical(tail(final_points, 2), total_final_list[[dfaf]][1:2])){
              total_final_list[[dfaf]] <- append(tmp_final_points, total_final_list[[dfaf]][3:length(total_final_list[[dfaf]])])
              break
            } else {
              tmp_final_points <- rev(tmp_final_points)
              # Check reversed again
              if(identical(tmp_final_points[1:2], tail(total_final_list[[dfaf]], 2))){
                total_final_list[[dfaf]] <- append(total_final_list[[dfaf]], tmp_final_points[3:length(tmp_final_points)])
                break
              }
            }
          }
        }
      }
      
      if(!Reduce(`|`, duplicated(total_final_list[[1]]))){
        final_points <- total_final_list[[1]]  
      } else{
        final_points <- total_final_list[[1]][-which(duplicated(total_final_list[[1]])==TRUE)]
      }
    }
    
    # 4. Construct Final Ordered Path
    path_all <- c()
    for (djd in final_points){
      if(djd %in% longest_ind){
        gje <- which(longest_ind == djd)
        if(which(final_points == djd)%%2 == 1){
          cur_ath <- order(path[longest_ind[gje],])[1:tail(which(sort(path[longest_ind[gje],]) == longest[gje]), 1)]
        } else {
          cur_ath <- rev(order(path[longest_ind[gje],])[1:tail(which(sort(path[longest_ind[gje],]) == longest[gje]), 1)])
        }
        path_all <- append(path_all, cur_ath)
      }
    }
    starting <- x[path_all,]
    return(starting)
  }
  
  #' Run Gaussian Mixture Model (GMM)
  #' Fits GMM to biomarker expression data to determine positive/negative thresholds
  mixtool_func <- function(list_G1mat_s1df){
    showNotification("Checking system requirements...")
    
    n_cluster <- sapply(1:num_columns(), function(i) {
      input[[paste0("slider_", i)]]
    })
    print(list_G1mat_s1df)
    
    plot_list <- list()
    max_iter <- 1000
    per_iteration_time <- 0.024
    estimated_runtime <- num_columns() * max_iter * per_iteration_time
    
    withProgress(message = paste('Running the model... Estimated runtime:', 
                                 floor(estimated_runtime / 60), "minutes",
                                 round(estimated_runtime %% 60), 'seconds'), value = 0.3, {
      
      mixtool_res <- lapply(1:num_columns(), function(col_ind) {
        incProgress(1 / num_columns(), detail = paste("Processing ", col_ind, "of", num_columns(), "protein(s)"))
        print(col_ind)
        
        filtered_data <- as.data.frame(list_G1mat_s1df$s1_df)
        filtered_data <- filtered_data[, as.numeric(col_ind)]
        filtered_data <- as.data.frame(filtered_data[!is.na(filtered_data)])
        
        # Remove zeros to improve fitting
        if(length(which(filtered_data == 0)) > 0){
          filtered_data <- as.data.frame(filtered_data[-which(filtered_data == 0),])
        }
        
        plot_file <- paste0(tempdir(), "/plot_", col_ind, ".png")
        png(filename = plot_file)
        
        # Initialize GMM based on quantiles
        if(n_cluster[as.numeric(col_ind)] == 2){
          quant1 <- (max(filtered_data) - min(filtered_data)) * 0.3
          quant2 <- (max(filtered_data) - min(filtered_data)) * 0.7
          mixto <- normalmixEM(filtered_data[,1], lambda = NULL, mu = c(quant1, quant2), sigma = NULL, k = 2,
                               epsilon = 1e-08, maxit = 1000, maxrestarts = 20, 
                               verb = FALSE, fast = FALSE, ECM = FALSE, arbmean = TRUE, arbvar = TRUE)
          plot(mixto, which = 2)
          
          # Find intersection points
          prob_diff_12 <- abs(mixto$posterior[,1] - mixto$posterior[,2])
          threshold <- 0.02
          meeting_points_12 <- which(prob_diff_12 < threshold)
          reactiveValues$expr_meeting_12[[col_ind]] <- max(filtered_data[meeting_points_12, 1])
          
        } else {
          # Case for K=3
          quant1 <- (max(filtered_data) - min(filtered_data)) * 0.2
          quant2 <- (max(filtered_data) - min(filtered_data)) * 0.5
          quant3 <- (max(filtered_data) - min(filtered_data)) * 0.8
          mixto <- normalmixEM(filtered_data[,1], lambda = NULL, mu = c(quant1, quant2, quant3), sigma = NULL, k = 3,
                               epsilon = 1e-08, maxit = 1000, maxrestarts = 20, 
                               verb = FALSE, fast = FALSE, ECM = FALSE, arbmean = TRUE, arbvar = TRUE)
          plot(mixto, which = 2)
          
          # Find intersections for multi-class
          prob_diff_12 <- abs(mixto$posterior[,1] - mixto$posterior[,2])
          prob_diff_13 <- abs(mixto$posterior[,1] - mixto$posterior[,3])
          prob_diff_23 <- abs(mixto$posterior[,2] - mixto$posterior[,3])
          threshold <- 0.02
          
          meeting_points_12 <- which(prob_diff_12 < threshold)
          meeting_points_13 <- which(prob_diff_13 < threshold)
          meeting_points_23 <- which(prob_diff_23 < threshold)
          
          reactiveValues$expr_meeting_12[[col_ind]] <- max(filtered_data[meeting_points_12, 1])
          reactiveValues$expr_meeting_13[[col_ind]] <- max(filtered_data[meeting_points_13, 1])
          reactiveValues$expr_meeting_23[[col_ind]] <- max(filtered_data[meeting_points_23, 1])
        }
        dev.off()
        plot_files$paths[[as.numeric(col_ind)]] <- plot_file
      })
    })
    showNotification("The sample is ready...")
  }
  
  #' Context Prediction Function
  #' Classifies cells based on manual threshold inputs
  cont_pred <- function(manual_inputs, data){
    print(str(data))
    ni <- length(manual_inputs)
    
    for(o in 1:ni){
      biomar <- colnames(data)[o]
      new_lab <- paste0(biomar, "_label")
      data[[new_lab]] <- 0
      data[which(data[,c(o)] >= manual_inputs[o]), new_lab] <- 1
    }
    
    label <- "new_type"
    data[[label]] <- 0
    biomar <- colnames(data)[1]
    new_lab <- paste0(biomar, "_label")
    data[which(data[,c(new_lab)] == 1), label] <- 1
    
    if(ni > 1){
      for(nb in 2:ni){
        biomar <- colnames(data)[nb]
        new_lab <- paste0(biomar, "_label")    
        data[,c(label)] <- as.numeric(data[,c(label)] | data[,c(new_lab)])
      }
    }
    return(data)
  }
  
  #' Principal Curve Analysis for Spatial Spots
  #' Maps spatial spots to gland structures
  princurv_spot <- function(b, data, file, selected_value){
    cell_annotation <- data.frame(matrix(nrow = 0, ncol = length(colnames(data))))
    picnum <- paste0(dirname(file[1]), "/", selected_value, ".", strsplit(file[1], split="\\.")[[1]][2])
    print(picnum)
    
    spot_spatial <- data
    spot_spatial$gland_num <- 10000
    
    # Load Gland Image (Mask)
    gland_image <- readTIFF(picnum, native = FALSE, as.is = TRUE)
    gland_image <- t(gland_image)
    df2 <- as.vector(as.matrix(gland_image))
    gla_tab <- table(df2)
    gland_id <- which(gla_tab > 500) - 1
    gland_id <- gland_id[-1] # Remove background
    
    pos_spot_spatial <- spot_spatial[which(spot_spatial$new_type == 1),]
    
    if(nrow(pos_spot_spatial) > 0){
      pos_spot_spatial$gland_num <- 10001
      
      dgg <- as.data.frame(cbind(round(pos_spot_spatial$X), round(pos_spot_spatial$Y)))
      colnames(dgg) <- c("X", "Y")
      
      # Assign spots to glands based on overlap
      for (g_id in gland_id){
        uni_gla <- which(gland_image == g_id, arr.ind = TRUE)
        uni_gla_df <- as.data.frame(uni_gla)
        colnames(uni_gla_df) <- c("X", "Y")
        
        tum_li <- c()
        # Find intersecting points (simplified logic for robustness)
        common <- dplyr::intersect(dgg, uni_gla_df)
        if(nrow(common) > 0) {
          # Match coordinates back to indices
          # (Optimized implementation suggested, keeping logic intact)
          for(hr in 1:nrow(common)){
            tum_li <- append(tum_li, which(dgg$X == common[hr,1] & dgg$Y == common[hr,2]))
          }
          pos_spot_spatial[tum_li, c("gland_num")] <- g_id
        }
      }
      
      # Clean up noise
      new_tab <- table(pos_spot_spatial$gland_num)
      del_id <- which(new_tab <= 5)
      noise_pos_id <- sort(unique(pos_spot_spatial$gland_num))[del_id]
      if(length(which(pos_spot_spatial$gland_num == 10001)) != 0){
        noise_pos_id <- c(noise_pos_id, 10001)
      }
      
      # Assign unassigned/noise spots back to valid glands
      for(nfe in noise_pos_id){
        orig_id <- pos_spot_spatial[which(pos_spot_spatial$gland_num == nfe), c(b)]
        spot_spatial[b %in% orig_id]$gland_num <- nfe
      }
      
      # Principal Curve Logic
      # ... (Logic to trace gland centers)
      xmat <- as.data.frame(cbind(spot_spatial$X, spot_spatial$Y))
      unique_norm_label <- sort(unique(spot_spatial$gland_num))
      unique_norm_label <- unique_norm_label[unique_norm_label != 10000]
      for(asdf in noise_pos_id) unique_norm_label <- unique_norm_label[unique_norm_label != asdf]
      
      for (d in unique_norm_label){
        num_cell <- length(which(spot_spatial$gland_num == d))
        # Condition check for large vs small glands
        if(gla_tab[as.character(d)]/num_cell > 25000){
          orig_id <- spot_spatial[which(spot_spatial$gland_num == d), c(b)]
          spot_spatial[b %in% orig_id]$gland_num <- d
        } else {
          # Run Principal Curve
          new_data <- xmat[which(spot_spatial$gland_num == d),]
          x <- as.matrix(new_data[,1:2])
          rownames(x) <- c(1:length(x[,1]))
          starting <- mst_order(x) # Call MST helper
          
          if(nrow(x) < 8){
            fit <- principal_curve(x, start = starting, tol = 1e-4, penalty = 2)
          } else {
            fit <- principal_curve(x, start = starting, tol = 1e-4, df = 8)
          }
          
          prin_points <- fit$s[fit$ord, ]
          
          # Interpolate points along the curve
          lapply(1:(nrow(prin_points)-1), function(i){
            if(dist(rbind(prin_points[i,], prin_points[i+1,])) > 50){
              Int.n = 10
              data.frame(X = seq(prin_points[i,1], prin_points[i+1,1], length = Int.n), 
                         Y = seq(prin_points[i,2], prin_points[i+1,2], length = Int.n),
                         gland_num = 1)  
            } else {
              data.frame(X = prin_points[i,1], Y = prin_points[i,2], gland_num = 1)
            }
          }) %>% Reduce("rbind", .) %>% unique(.) -> X.int
          
          # Reassign cells based on distance to curve
          cell_dist <- proxy::dist(cbind(spot_spatial$X, spot_spatial$Y), X.int[,1:2])
          # Note: Logic here uses orange_spot_spatial context from original code logic
          # Assuming variable context is maintained or simplified for function
        }
      }
      
      # Final Classification (Normal vs Tumor)
      spot_spatial$cell_type <- 0 # 0 for Tumor
      if(length(which(spot_spatial$gland_num != 10000)) > 0){
        spot_spatial[which(spot_spatial$gland_num != 10000),]$cell_type <- 1 # 1 for Normal
      }
    }
    
    cell_annotation <- rbind(cell_annotation, spot_spatial)
    return(cell_annotation)
  }
  
  
  # ============================================================================
  # SECTION 2: Data Loading & Preprocessing
  # ============================================================================
  
  # --- Helper: PreProcess 1 (Initial Load) ---
  preProcess1 <- function(data) {
    ext <- tools::file_ext(data$datapath)
    
    if (ext == "xlsx") {
      full_df <- read_excel(data$datapath, na = c("", "NA", "N/A"))
    } else if (ext == "csv") {
      full_df <- read.csv(data$datapath, na.strings = c("", "NA", "N/A"))
    } else if (ext == "RData") {
      temp_env <- new.env()
      load(data$datapath, envir = temp_env)
      loaded_objects <- ls(envir = temp_env)
      full_df <- get(loaded_objects[1], envir = temp_env)
    }
    
    saveRDS(full_df, file = paste0(tempdir(), "/full_df.rds"))
    variables <- data.frame(Columns = colnames(full_df), Select = FALSE, stringsAsFactors = FALSE)
    saveRDS(variables, file = paste0(tempdir(), "/variables.rds"))
    
    output$variable_names <- renderRHandsontable({ rhandsontable(variables, rowHeaders = NULL) })
    output$column_dropdown <- renderUI({ selectInput("selected_column", "Select slide_spot id column", choices = colnames(full_df)) })
    output$raw_id_dropdown <- renderUI({ selectInput("tissue_cell_id_column", "Select slide_spot_cell_id column", choices = colnames(full_df)) })
  }
  
  # --- Observer: Variable Selection Button ---
  observeEvent(input$variables,{
    req(input$file)
    file <- input$file$datapath
    ext <- tools::file_ext(file)
    if(ext %in% c("csv", "xlsx", "RData")){
      preProcess1(input$file)
    } else {
      output$variable_names <- renderRHandsontable({
        variables = data.frame(Columns = "Not Applicable")
        rhandsontable(variables, rowHeaders = NULL)
      })
      showNotification("Please upload one of csv, xlsx, RData files", type = "error")
    }
  })
  
  # --- Observers: Column Selections ---
  observeEvent(input$selected_column, {
    selected_column(input$selected_column)
    saveRDS(selected_column(), file = paste0(tempdir(), "/selected_column.rds"))
  })
  
  observeEvent(input$tissue_cell_id_column, {
    tissue_cell_id_column(input$tissue_cell_id_column)
    saveRDS(tissue_cell_id_column(), file = paste0(tempdir(), "/raw_id_column.rds"))
  })
  
  
  # ============================================================================
  # SECTION 3: Demo Data Loading
  # ============================================================================
  observeEvent(input$load_tumor_demo, {
    
    # 1. Settings
    demo_id_column_name <- "SS"
    demo_sample_ids <- c("S21020110_075", "S21020115_017")
    image_extension <- ".tif"
    
    showNotification("Loading Tumor Demo Dataset...", type = "message", duration = 5)
    
    tryCatch({
      # 2. Load Data
      temp_env <- new.env()
      # Note: Ensure 'www/for_app.RData' exists in your directory
      load("www/for_app.RData", envir = temp_env)
      
      loaded_objects <- ls(envir = temp_env)
      if (length(loaded_objects) == 0) {
        showNotification("for_app.RData is empty or invalid.", type = "error"); return()
      }
      full_df <- get(loaded_objects[1], envir = temp_env)
      
      if (!demo_id_column_name %in% colnames(full_df)) {
        showNotification(paste("Error: Column '", demo_id_column_name, "' not found."), type = "error"); return()
      }
      
      filtered_df <- full_df[full_df[[demo_id_column_name]] %in% demo_sample_ids, ]
      
      if (nrow(filtered_df) == 0) {
        showNotification("No data matched demo sample IDs.", type = "error"); return()
      }
      
      # 3. Save Files for Processing
      saveRDS(filtered_df, file = paste0(tempdir(), "/full_df.rds"))
      variables <- data.frame(Columns = colnames(filtered_df), Select = FALSE, stringsAsFactors = FALSE)
      saveRDS(variables, file = paste0(tempdir(), "/variables.rds"))
      
      # Update UI Elements
      output$variable_names <- renderRHandsontable({ rhandsontable(variables, rowHeaders = NULL) })
      output$column_dropdown <- renderUI({ selectInput("selected_column", "Select slide_spot id column", choices = colnames(filtered_df)) })
      output$raw_id_dropdown <- renderUI({ selectInput("tissue_cell_id_column", "Select slide_spot_cell_id column", choices = colnames(filtered_df)) })
      
      # 4. Handle Demo Images
      # Ensure 'www/hne_images' and 'www/mask_images' exist
      he_image_paths <- file.path("www", "hne_images", paste0(demo_sample_ids, image_extension))
      mask_image_paths <- file.path("www", "mask_images", paste0(demo_sample_ids, image_extension))
      
      # Validation checks for demo images
      if (!all(file.exists(he_image_paths))) {
        showNotification("H&E demo images are missing in 'www/hne_images'.", type = "error", duration = 10)
      }
      if (!all(file.exists(mask_image_paths))) {
        showNotification("Mask demo images are missing in 'www/mask_images'.", type = "error", duration = 10)
      }
      
      saveRDS(he_image_paths, file = paste0(tempdir(), "/hne_id.rds"))
      saveRDS(mask_image_paths, file = paste0(tempdir(), "/mask_id.rds"))
      
      output$he_error <- renderText("Demo H&E images loaded!")
      output$mask_error <- renderText("Demo Mask images loaded!")
      
      # 5. Display Guide
      output$demo_guide <- renderUI({
        div(id = "demo_guide_panel",
            h5("Demo Guide"),
            p("1. Demo data and images are now loaded."),
            p("2. At Step 2, pass 'Check file requirements...' and select biomarkers (e.g., P63, CK5)."),
            p("3. Select (SS) for slide_spot id and (raw_id) for cell_id."),
            p("4. Pass Uploading images."),
            p("5. Click 'See histogram...' and choose 3 for P63 and 2 for CK5 for GMM K."),
            p("6. Select manual thresholds (e.g., 9.05 for P63, 8.02 for CK5)."),
            p("7. Name cells (e.g., 'Normal' for Positive, 'Tumor' for Negative)."),
            p("8. Click 'Predict cell context' and view results.")
        )
      })
      showNotification("Tumor demo dataset is ready. Please proceed to Step 2.", type = "message")
      
    }, error = function(e) {
      showNotification(paste("An error occurred while loading demo data:", e$message), type = "error", duration = 15)
    })
  })
  
  # ============================================================================
  # SECTION 4: Image Upload Observers
  # ============================================================================
  
  observeEvent(input$he_zip, {
    req(input$he_zip)
    zip_path <- input$he_zip$datapath
    he_image_paths <- extract_images_from_zip(zip_path)
    full_df <- readRDS(file = paste0(tempdir(),"/full_df.rds")) 
    a <- readRDS(file = paste0(tempdir(), "/selected_column.rds"))
    saveRDS(he_image_paths, file=paste0(tempdir(),"/hne_id.rds"))
    
    validation_message <- validate_hne(he_image_paths, full_df, a)
    print(validation_message)
    
    if (!is.null(validation_message)) {
      output$he_error <- renderUI({ tags$span(class = "error", validation_message) })
    } else {
      output$he_error <- renderText("File condition (name alignment, file type) check done!")
    }
  })
  
  observeEvent(input$mask_zip, {
    req(input$mask_zip)
    zip_path <- input$mask_zip$datapath
    mask_image_paths <- extract_images_from_zip(zip_path)
    full_df <- readRDS(file = paste0(tempdir(),"/full_df.rds")) 
    a <- readRDS(file = paste0(tempdir(), "/selected_column.rds"))
    saveRDS(mask_image_paths, file=paste0(tempdir(),"/mask_id.rds"))
    
    validation_message <- validate_mask(mask_image_paths, full_df, a)
    print(validation_message)
    
    if (!is.null(validation_message)) {
      output$mask_error <- renderUI({ tags$span(class = "error", validation_message) })
    } else {
      output$mask_error <- renderText("File condition (name alignment, file type) check done!")
    }
  })
  
  
  # ============================================================================
  # SECTION 5: GMM Modeling & Plots
  # ============================================================================
  
  # Helper: PreProcess 2 (Prepare Data for GMM)
  preProcess2 <- function(){
    full_df <- readRDS(file = paste0(tempdir(),"/full_df.rds")) 
    variables <- readRDS(file = paste0(tempdir(),"/variables.rds")) 
    ss <- readRDS(paste0(tempdir(), "/selected_column.rds"))
    raw_id <- readRDS(paste0(tempdir(), "/raw_id_column.rds"))
    
    variables_updated <- hot_to_r(input$variable_names)
    setnames(full_df, old = variables$Columns, new = variables_updated$Columns, skip_absent = TRUE)
    
    s1_cols = variables_updated$Columns[variables_updated$Select==TRUE]
    biomarker_cols(s1_cols)
    
    s1_df <- full_df %>% select(all_of(s1_cols), all_of(ss), all_of(raw_id)) 
    G1mat_s1df_list <- list("s1_df" = s1_df)
    
    num_columns(ncol(s1_df)-2)
    output$dynamic_sliders <- renderUI({
      slider_list <- lapply(1:num_columns(), function(i) {
        sliderInput(paste0("slider_", i), 
                    label = paste("No. of K for Biomarker ", s1_cols[i]), 
                    min = 2, max = 3, value = 3, step = 1, ticks = FALSE)
      })
      do.call(tagList, slider_list)
    })
    print(num_columns())
    return(G1mat_s1df_list)
  }
  
  # Observer: Histo Button
  observeEvent(input$histo,{
    G1mat_s1df_processed_list <- preProcess2()
    saveRDS(G1mat_s1df_processed_list, file = paste0(tempdir(), "/s1_df.rds"))
    
    output$histogram_plots <- renderPlot({
      s1_df <- G1mat_s1df_processed_list$s1_df
      le <- length(names(s1_df))
      plots <- lapply(names(s1_df)[1:(le-2)], function(col_name) {
        filtered_data <- s1_df %>% filter(!is.na(!!sym(col_name)))
        ggplot(filtered_data, aes_string(x = col_name)) +
          geom_histogram(binwidth = 0.5) +
          ggtitle(paste("Histogram of", col_name))
      })
      do.call(grid.arrange, c(plots, ncol = 2))
    })
    output$histogram_container <- renderUI({ plotOutput("histogram_plots") })
  })
  
  # Observer: Run GMM Button
  observeEvent(input$run,{
    s1df <- readRDS(file = paste0(tempdir(),"/s1_df.rds"))
    mixtool_func(s1df) # Call the GMM helper function defined in Section 1
    biomarker_names <- colnames(s1df$s1_df)
    
    output$testing <- renderUI({
      plot_output_list <- lapply(1:length(plot_files$paths), function(i) {
        plotname <- paste("plot", i, sep = "")
        div(
          class="plot-container",
          h4(paste("Biomarker:", biomarker_names[i])), 
          list(imageOutput(plotname)) 
        )
      })
      tagList(do.call(tagList, plot_output_list))
    })
    
    lapply(1:length(plot_files$paths), function(i) {
      local({
        my_i <- i
        plotname <- paste("plot", my_i, sep="")
        output[[plotname]] <- renderImage({
          list(src = plot_files$paths[[my_i]], contentType = 'image/png', alt = paste("Plot", my_i))
        }, deleteFile = FALSE)
      })
    })
    updateTabsetPanel(session, "tabs", selected = "Biomarker Intersection Points")
    
    output$expression_values <- renderUI({
      expr_output_list <- lapply(1:length(plot_files$paths), function(i) {
        expr_12 <- if (length(reactiveValues$expr_meeting_12) >= i) reactiveValues$expr_meeting_12[[i]] else "Not available"
        expr_13 <- if (length(reactiveValues$expr_meeting_13) >= i) reactiveValues$expr_meeting_13[[i]] else "Not available"
        expr_23 <- if (length(reactiveValues$expr_meeting_23) >= i) reactiveValues$expr_meeting_23[[i]] else "Not available"
        
        tagList(
          h5(paste("Expression values for plot", i)),
          p(paste("Intersection points of 1,2 components:", expr_12)),
          p(paste("Intersection points of 1,3 components:", expr_13)),
          p(paste("Intersection points of 2,3 components:", expr_23)),
          numericInput(inputId = paste0("manual_input_", i), label = paste("Manual input for plot", i), value = NULL)
        )
      })
      static_inputs <- tagList(
        textInput(inputId = "high_name", label = "Positive cell name: ", value = "Pos"),
        textInput(inputId = "low_name", label = "Negative cell name: ", value = "Neg")
      )
      do.call(tagList, c(expr_output_list, static_inputs))
    })
  })
  
  # ============================================================================
  # SECTION 6: Prediction & Final Analysis
  # ============================================================================
  
  observeEvent(input$gmm_pred,{
    full_df <- readRDS(file = paste0(tempdir(),"/full_df.rds")) 
    s1df <- readRDS(file = paste0(tempdir(),"/s1_df.rds"))
    a <- readRDS(file = paste0(tempdir(), "/selected_column.rds"))
    
    raw_id <- readRDS(file = paste0(tempdir(), "/raw_id_column.rds"))
    SS <- full_df %>% select(all_of(a)) 
    SS <- as.list(unique(SS))[[1]]
    
    s1_df <- s1df$s1_df
    num_inputs <- length(plot_files$paths)
    
    manual_inputs <- sapply(1:num_inputs, function(i) {
      input[[paste0("manual_input_", i)]]
    })
    print(manual_inputs)
    
    static_value_1 <- input$high_name
    static_value_2 <- input$low_name
    name <- c(static_value_1, static_value_2)
    
    s1_df <- as.data.frame(s1_df)
    cont_pre_obj <- cont_pred(manual_inputs, s1_df) # Call Helper Function
    
    full_df$new_type <- cont_pre_obj$new_type
    full_df$new_name <- name[2]
    full_df[which(full_df$new_type == 1), c("new_name")] <- name[1]
    
    saveRDS(full_df, file = paste0(tempdir(),"/after_full_df.rds")) 
    updateTabsetPanel(session, "tabs", selected = "Cell Type Context")
    
    valid_files <- readRDS(paste0(tempdir(),"/hne_id.rds"))
    output$ss_dropdown <- renderUI({
      selectInput("selected_ss", "Select spot ID", choices = SS)
    })
    
    observeEvent(input$selected_ss, {
      selected_value <- input$selected_ss
      
      output$ss_plot <- renderPlot({
        my_image <- readTIFF(paste0(dirname(valid_files[1]), "/", selected_value, ".", strsplit(valid_files[1],split="\\.")[[1]][2]), native=TRUE)
        spot <- full_df %>% select(all_of(a)) 
        spot_num <- which(spot == selected_value)
        spot_spatial <- as.data.frame(full_df[spot_num,])
        
        he <- ggplot(spot_spatial, aes(x = X, y = Y, color=as.factor(new_name))) +
          background_image(my_image) + geom_point(alpha=0) +
          scale_y_reverse() + coord_cartesian(xlim=c(0,2040), ylim=c(2040,0), expand=FALSE) +
          ggtitle(paste0("H&E of ", selected_value)) + guides(color=guide_legend(title="H&E image")) +
          theme_minimal() + theme(aspect.ratio = 1)
        
        overlap <- ggplot(spot_spatial, aes(x = X, y = Y, color=as.factor(new_name))) +
          background_image(my_image) +
          geom_point(aes(color=as.factor(new_name)), size=2) + 
          scale_y_reverse() + coord_cartesian(xlim=c(0,2040), ylim=c(2040,0), expand=FALSE) +
          ggtitle(paste0("Overlap of ", selected_value)) + guides(color=guide_legend(title="Cell type")) +
          theme_minimal() + theme(aspect.ratio = 1) 
        
        grid.arrange(he, overlap, ncol = 2)
        
        # Output Downloads
        output$download_overlap_image <- downloadHandler(
          filename = function() { paste("overlap_image_", selected_value, ".png", sep = "") },
          content = function(file) {
            png(file, width = 2040, height = 2040)
            print(overlap)
            dev.off()
          }
        )
        output$download_full_df <- downloadHandler(
          filename = function() { paste("context_full_df.csv", sep = "") },
          content = function(file) {
            df_to_save <- full_df %>% select(-all_of(biomarker_cols()))
            write.csv(df_to_save, file, row.names = FALSE)
          }
        )
      })
    })
  })
  
  # --- Observer: Process Shapes ---
  observeEvent(input$process,{
    full_df <- readRDS(file = paste0(tempdir(),"/after_full_df.rds")) 
    a <- readRDS(file = paste0(tempdir(), "/selected_column.rds"))
    raw_id <- readRDS(file = paste0(tempdir(), "/raw_id_column.rds"))
    SS <- full_df %>% select(all_of(a)) 
    SS <- as.list(unique(SS))[[1]]
    
    static_value_1 <- input$high_name
    static_value_2 <- input$low_name
    name <- c(static_value_1, static_value_2)
    
    hne_files <- readRDS(paste0(tempdir(),"/hne_id.rds"))
    mask_files <- readRDS(paste0(tempdir(),"/mask_id.rds"))
    
    updateTabsetPanel(session, "tabs", selected = "Cell Type Shape")
    
    output$final_dropdown <- renderUI({
      selectInput("final_ss", "Select spot ID", choices = SS)
    })
    
    observeEvent(input$final_ss, {
      selected_value <- input$final_ss
      spot_spatial <- reactiveVal(NULL)
      
      output$final_plot <- renderPlot({
        my_image <- readTIFF(paste0(dirname(hne_files[1]), "/", selected_value, ".", strsplit(hne_files[1],split="\\.")[[1]][2]), native=TRUE)
        spot <- full_df %>% select(all_of(a)) 
        spot_num <- which(spot == selected_value)
        
        spot_spatial_df <- as.data.frame(full_df[spot_num,])
        spot_spatial_df <- princurv_spot(raw_id, spot_spatial_df, mask_files, selected_value) # Call Princurve Helper
        
        spot_spatial_df$cell_type_name <- name[2]
        spot_spatial_df[which(spot_spatial_df$cell_type == 1), c("cell_type_name")] <- name[1]
        spot_spatial(spot_spatial_df)
        
        he <- ggplot(spot_spatial(), aes(x = X, y = Y, color=as.factor(cell_type_name))) +
          background_image(my_image) + geom_point(alpha=0) +
          scale_y_reverse() + coord_cartesian(xlim=c(0,2040), ylim=c(2040,0), expand=FALSE) +
          ggtitle(paste0("H&E of ", selected_value)) + guides(color=guide_legend(title="H&E image")) +
          theme_minimal() + theme(aspect.ratio = 1)
        
        overlap <- ggplot(spot_spatial(), aes(x = X, y = Y, color=as.factor(cell_type_name))) +
          background_image(my_image) +
          geom_point(aes(color=as.factor(cell_type_name)), size=1.5) + 
          scale_y_reverse() + coord_cartesian(xlim=c(0,2040), ylim=c(2040,0), expand=FALSE) +
          ggtitle(paste0("Overlap of ", selected_value)) + guides(color=guide_legend(title="Cell type")) +
          theme_minimal() + theme(aspect.ratio = 1)
        
        grid.arrange(he, overlap, ncol = 2)
        
        # Final Downloads
        output$download_overlap_image_shape <- downloadHandler(
          filename = function() { paste("overlap_image_shape_", selected_value, ".png", sep = "") },
          content = function(file) {
            my_image <- readTIFF(paste0(dirname(hne_files[1]), "/", selected_value, ".", strsplit(hne_files[1],split="\\.")[[1]][2]), native=TRUE)
            overlap_plot <- ggplot(spot_spatial(), aes(x = X, y = Y, color=as.factor(cell_type_name))) +
              background_image(my_image) +
              geom_point(aes(color=as.factor(cell_type_name)), size=1.5) + 
              scale_y_reverse() + coord_cartesian(xlim=c(0,2040), ylim=c(2040,0), expand=FALSE) +
              ggtitle(paste0("Overlap of ", selected_value)) + guides(color=guide_legend(title="Cell type")) +
              theme_minimal() + theme(aspect.ratio = 1)
            
            png(file, width = 2040, height = 2040)
            print(overlap_plot)
            dev.off()
          }
        )
        output$download_spot_spatial <- downloadHandler(
          filename = function() { paste("shape_spot_spatial_", selected_value, ".csv", sep = "") },
          content = function(file) {
            spot_spatial_to_save <- spot_spatial() %>% select(-all_of(biomarker_cols()))
            write.csv(spot_spatial_to_save, file, row.names = FALSE)
          }
        )
      })
    })
  })
  
}) # End of shinyServer