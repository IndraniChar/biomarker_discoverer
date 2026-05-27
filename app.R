# app.R
# Multi-Omics Biomarker Discoverer - Complete Working Application

library(shiny)
library(shinydashboard)
library(tidyverse)
library(ggplot2)
library(plotly)
library(DT)
library(pheatmap)
library(RColorBrewer)
library(glmnet)
library(pROC)

# ============================================
# DATA GENERATION FUNCTION
# ============================================

generate_omics_data <- function(n_patients = 100, n_genes = 200, n_proteins = 100, seed = 42) {
  
  set.seed(seed)
  
  cat("Generating synthetic multi-omics dataset...\n")
  
  # Clinical data
  clinical <- data.frame(
    patient_id = paste0("P", sprintf("%03d", 1:n_patients)),
    age = round(runif(n_patients, 18, 85)),
    sex = factor(sample(c("M", "F"), n_patients, replace = TRUE)),
    bmi = round(runif(n_patients, 18.5, 40), 1),
    disease_stage = factor(sample(c("I", "II", "III", "IV"), n_patients, 
                                  replace = TRUE, prob = c(0.15, 0.35, 0.35, 0.15))),
    treatment = factor(sample(c("DrugA", "DrugB", "Placebo"), n_patients, 
                              replace = TRUE, prob = c(0.4, 0.4, 0.2))),
    response = factor(sample(c("Responder", "Non-Responder"), n_patients,
                             replace = TRUE, prob = c(0.4, 0.6))),
    survival_months = round(rexp(n_patients, rate = 0.1), 1),
    stringsAsFactors = FALSE
  )
  
  # Create latent factors
  latent_factors <- matrix(rnorm(n_patients * 5), nrow = n_patients, ncol = 5)
  
  # Transcriptomics
  transcriptomics <- matrix(0, nrow = n_patients, ncol = n_genes)
  colnames(transcriptomics) <- paste0("GENE_", sprintf("%03d", 1:n_genes))
  rownames(transcriptomics) <- clinical$patient_id
  
  for(i in 1:n_genes) {
    base_expr <- rnorm(n_patients, mean = 6, sd = 1.5)
    factor_weights <- runif(5, -0.3, 0.3)
    factor_contribution <- latent_factors %*% factor_weights
    response_effect <- ifelse(clinical$response == "Responder", 
                              rnorm(1, 0.8, 0.3), 
                              rnorm(1, -0.4, 0.3))
    
    expression <- base_expr + factor_contribution + response_effect + 
      rnorm(n_patients, 0, 0.5)
    transcriptomics[, i] <- expression
  }
  
  # Proteomics
  proteomics <- matrix(0, nrow = n_patients, ncol = n_proteins)
  colnames(proteomics) <- paste0("PROT_", sprintf("%03d", 1:n_proteins))
  rownames(proteomics) <- clinical$patient_id
  
  for(i in 1:n_proteins) {
    base_abundance <- rnorm(n_patients, mean = 8, sd = 1.2)
    factor_weights <- runif(5, -0.3, 0.3)
    factor_contribution <- latent_factors %*% factor_weights
    response_effect <- ifelse(clinical$response == "Responder", 
                              rnorm(1, 0.6, 0.25), 
                              rnorm(1, -0.3, 0.25))
    
    abundance <- base_abundance + factor_contribution + response_effect + 
      rnorm(n_patients, 0, 0.4)
    proteomics[, i] <- abundance
  }
  
  # Inject known biomarkers
  true_biomarkers <- list(
    transcriptomic = sample(colnames(transcriptomics), 10),
    proteomic = sample(colnames(proteomics), 5)
  )
  
  for(gene in true_biomarkers$transcriptomic) {
    col_idx <- which(colnames(transcriptomics) == gene)
    transcriptomics[, col_idx] <- transcriptomics[, col_idx] + 
      ifelse(clinical$response == "Responder", 1.5, -0.8)
  }
  
  for(protein in true_biomarkers$proteomic) {
    col_idx <- which(colnames(proteomics) == protein)
    proteomics[, col_idx] <- proteomics[, col_idx] + 
      ifelse(clinical$response == "Responder", 1.2, -0.6)
  }
  
  return(list(
    clinical = clinical,
    transcriptomics = transcriptomics,
    proteomics = proteomics,
    metadata = list(
      n_patients = n_patients,
      n_genes = n_genes,
      n_proteins = n_proteins,
      true_biomarkers = true_biomarkers
    )
  ))
}

# ============================================
# PREPROCESSING FUNCTION
# ============================================

preprocess_omics <- function(omics_data, variance_filter = 0.3) {
  
  cat("Starting preprocessing...\n")
  
  clinical_clean <- omics_data$clinical
  trans_clean <- as.matrix(omics_data$transcriptomics)
  prot_clean <- as.matrix(omics_data$proteomics)
  
  # Z-score normalization
  cat("  Normalizing data...\n")
  trans_norm <- scale(trans_clean)
  prot_norm <- scale(prot_clean)
  
  # Handle potential issues
  if(any(is.na(trans_norm))) trans_norm[is.na(trans_norm)] <- 0
  if(any(is.na(prot_norm))) prot_norm[is.na(prot_norm)] <- 0
  
  # Filter by variance
  cat(paste("  Filtering to top", variance_filter*100, "% features...\n"))
  
  trans_vars <- apply(trans_norm, 2, var, na.rm = TRUE)
  prot_vars <- apply(prot_norm, 2, var, na.rm = TRUE)
  
  if(all(trans_vars == 0)) trans_vars <- rep(1, length(trans_vars))
  if(all(prot_vars == 0)) prot_vars <- rep(1, length(prot_vars))
  
  trans_cutoff <- quantile(trans_vars, 1 - variance_filter, na.rm = TRUE)
  prot_cutoff <- quantile(prot_vars, 1 - variance_filter, na.rm = TRUE)
  
  trans_filtered <- trans_norm[, trans_vars >= trans_cutoff, drop = FALSE]
  prot_filtered <- prot_norm[, prot_vars >= prot_cutoff, drop = FALSE]
  
  # Ensure we have at least some features
  if(ncol(trans_filtered) < 5) trans_filtered <- trans_norm[, 1:min(5, ncol(trans_norm)), drop = FALSE]
  if(ncol(prot_filtered) < 5) prot_filtered <- prot_norm[, 1:min(5, ncol(prot_norm)), drop = FALSE]
  
  processed <- list(
    clinical = clinical_clean,
    transcriptomics = trans_filtered,
    proteomics = prot_filtered
  )
  
  cat("  Preprocessing complete!\n")
  return(processed)
}

# ============================================
# FEATURE SELECTION FUNCTION
# ============================================

run_elastic_net <- function(features, response, alpha = 0.5, n_folds = 5) {
  
  if(is.factor(response)) {
    y <- as.numeric(response) - 1
  } else {
    y <- response
  }
  
  x <- as.matrix(features)
  
  if(nrow(x) < 5 || length(unique(y)) < 2) {
    return(list(coefficients = data.frame(), auc = NA))
  }
  
  n_folds_actual <- min(n_folds, min(table(y)))
  if(n_folds_actual < 2) n_folds_actual <- 2
  
  cv_fit <- tryCatch({
    cv.glmnet(x = x, y = y, alpha = alpha, family = "binomial", 
              nfolds = n_folds_actual, type.measure = "deviance")
  }, error = function(e) return(NULL))
  
  if(is.null(cv_fit)) {
    return(list(coefficients = data.frame(), auc = NA))
  }
  
  coef_matrix <- as.matrix(coef(cv_fit, s = "lambda.min"))
  
  if(nrow(coef_matrix) <= 1) {
    return(list(coefficients = data.frame(), auc = NA))
  }
  
  coef_df <- data.frame(
    feature = rownames(coef_matrix)[-1],
    coefficient = as.numeric(coef_matrix[-1, 1])
  )
  
  coef_df <- coef_df[abs(coef_df$coefficient) > 1e-6, , drop = FALSE]
  
  if(nrow(coef_df) > 0) {
    coef_df$abs_coef <- abs(coef_df$coefficient)
    coef_df$importance <- coef_df$abs_coef / max(coef_df$abs_coef)
    coef_df <- coef_df[order(-coef_df$abs_coef), ]
    coef_df$rank <- 1:nrow(coef_df)
  }
  
  auc_value <- NA
  tryCatch({
    predictions <- predict(cv_fit, newx = x, s = "lambda.min", type = "response")
    roc_obj <- roc(y, as.numeric(predictions), quiet = TRUE)
    auc_value <- as.numeric(auc(roc_obj))
  }, error = function(e) {})
  
  return(list(coefficients = coef_df, auc = auc_value))
}

# ============================================
# LOAD OR GENERATE DATA
# ============================================

if(!dir.exists("data")) dir.create("data")

if(file.exists("data/omics_data.rds")) {
  omics_data <- readRDS("data/omics_data.rds")
  cat("Loaded existing data\n")
} else {
  cat("Generating new dataset...\n")
  omics_data <- generate_omics_data(n_patients = 100, n_genes = 200, n_proteins = 100)
  saveRDS(omics_data, "data/omics_data.rds")
  cat("Data saved\n")
}

# ============================================
# SHINY UI
# ============================================

ui <- dashboardPage(
  dashboardHeader(title = "Multi-Omics Biomarker Discoverer"),
  
  dashboardSidebar(
    sidebarMenu(
      menuItem("Overview", tabName = "overview", icon = icon("database")),
      menuItem("Feature Selection", tabName = "selection", icon = icon("chart-line")),
      menuItem("Biomarkers", tabName = "biomarkers", icon = icon("dna")),
      menuItem("Visualizations", tabName = "viz", icon = icon("chart-bar"))
    )
  ),
  
  dashboardBody(
    tags$head(
      tags$style(HTML("
        .content-wrapper, .right-side { background-color: #f4f4f4; }
        .box { border-radius: 10px; }
      "))
    ),
    
    tabItems(
      tabItem(tabName = "overview",
              fluidRow(
                valueBoxOutput("n_patients"),
                valueBoxOutput("n_genes"),
                valueBoxOutput("n_proteins")
              ),
              fluidRow(
                box(title = "Clinical Data", status = "primary", solidHeader = TRUE, width = 12,
                    DTOutput("clinical_table"))
              ),
              fluidRow(
                box(title = "Response Distribution", status = "info", width = 6,
                    plotlyOutput("response_plot")),
                box(title = "Treatment Distribution", status = "info", width = 6,
                    plotlyOutput("treatment_plot"))
              )
      ),
      
      tabItem(tabName = "selection",
              fluidRow(
                box(title = "Parameters", status = "warning", width = 4,
                    sliderInput("alpha", "Alpha (0=Ridge, 1=Lasso)", 
                                min = 0, max = 1, value = 0.5, step = 0.1),
                    numericInput("nfolds", "CV Folds", min = 3, max = 10, value = 5),
                    actionButton("run_selection", "Run Feature Selection", 
                                 class = "btn-primary", icon = icon("play")),
                    br(), br(),
                    helpText("Click to identify predictive biomarkers.")),
                box(title = "Results", status = "success", width = 8,
                    verbatimTextOutput("selection_summary"))
              ),
              fluidRow(
                box(title = "Top Features", status = "primary", width = 12,
                    DTOutput("top_features_table"))
              )
      ),
      
      tabItem(tabName = "biomarkers",
              fluidRow(
                box(title = "Biomarker Heatmap", status = "primary", width = 12,
                    plotOutput("biomarker_heatmap", height = "550px"))
              ),
              fluidRow(
                box(title = "Biomarker Expression", status = "info", width = 12,
                    selectInput("selected_biomarker", "Select Biomarker:", choices = NULL, width = "50%"),
                    plotlyOutput("biomarker_boxplot"))
              )
      ),
      
      tabItem(tabName = "viz",
              fluidRow(
                box(title = "PCA Plot", status = "primary", width = 12,
                    plotlyOutput("pca_plot", height = "500px"))
              ),
              fluidRow(
                box(title = "Volcano Plot", status = "info", width = 12,
                    plotlyOutput("volcano_plot", height = "500px"))
              )
      )
    )
  )
)

# ============================================
# SHINY SERVER
# ============================================

server <- function(input, output, session) {
  
  values <- reactiveValues(
    processed = NULL,
    trans_result = NULL,
    prot_result = NULL
  )
  
  observe({
    cat("Processing data...\n")
    values$processed <- preprocess_omics(omics_data, variance_filter = 0.3)
    
    all_features <- c(
      colnames(values$processed$transcriptomics),
      colnames(values$processed$proteomics)
    )
    updateSelectInput(session, "selected_biomarker", choices = all_features)
  })
  
  output$n_patients <- renderValueBox({
    valueBox(nrow(omics_data$clinical), "Patients", icon = icon("users"), color = "blue")
  })
  
  output$n_genes <- renderValueBox({
    valueBox(ncol(omics_data$transcriptomics), "Genes", icon = icon("dna"), color = "green")
  })
  
  output$n_proteins <- renderValueBox({
    valueBox(ncol(omics_data$proteomics), "Proteins", icon = icon("cube"), color = "purple")
  })
  
  output$clinical_table <- renderDT({
    datatable(omics_data$clinical[, 1:7], options = list(pageLength = 10, scrollX = TRUE))
  })
  
  output$response_plot <- renderPlotly({
    plot_ly(omics_data$clinical, x = ~response, type = 'histogram',
            marker = list(color = c("#2E8B57", "#CD5C5C"))) %>%
      layout(title = "Response Distribution", xaxis = list(title = ""))
  })
  
  output$treatment_plot <- renderPlotly({
    plot_ly(omics_data$clinical, x = ~treatment, type = 'histogram',
            marker = list(color = c("#FF6B6B", "#4ECDC4", "#95A5A6"))) %>%
      layout(title = "Treatment Distribution", xaxis = list(title = ""))
  })
  
  observeEvent(input$run_selection, {
    req(values$processed)
    
    withProgress(message = 'Running Elastic Net...', {
      incProgress(0.3, detail = "Transcriptomics")
      values$trans_result <- run_elastic_net(
        features = values$processed$transcriptomics,
        response = values$processed$clinical$response,
        alpha = input$alpha,
        n_folds = input$nfolds
      )
      
      incProgress(0.7, detail = "Proteomics")
      values$prot_result <- run_elastic_net(
        features = values$processed$proteomics,
        response = values$processed$clinical$response,
        alpha = input$alpha,
        n_folds = input$nfolds
      )
    })
    
    cat("Feature selection complete!\n")
  })
  
  output$selection_summary <- renderPrint({
    if(is.null(values$trans_result)) {
      cat("Click 'Run Feature Selection' to identify biomarkers\n")
    } else {
      cat("━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━\n")
      cat("TRANSCRIPTOMICS\n")
      cat("━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━\n")
      cat("Features selected:", nrow(values$trans_result$coefficients), "\n")
      cat("AUC:", ifelse(is.na(values$trans_result$auc), "N/A", round(values$trans_result$auc, 3)), "\n\n")
      
      cat("━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━\n")
      cat("PROTEOMICS\n")
      cat("━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━\n")
      cat("Features selected:", nrow(values$prot_result$coefficients), "\n")
      cat("AUC:", ifelse(is.na(values$prot_result$auc), "N/A", round(values$prot_result$auc, 3)), "\n")
    }
  })
  
  output$top_features_table <- renderDT({
    if(is.null(values$trans_result) || nrow(values$trans_result$coefficients) == 0) {
      return(datatable(data.frame(Message = "Run feature selection to see results")))
    }
    
    combined <- bind_rows(
      if(nrow(values$trans_result$coefficients) > 0) 
        values$trans_result$coefficients %>% mutate(Omics = "RNA") else NULL,
      if(nrow(values$prot_result$coefficients) > 0) 
        values$prot_result$coefficients %>% mutate(Omics = "Protein") else NULL
    )
    
    if(is.null(combined) || nrow(combined) == 0) {
      return(datatable(data.frame(Message = "No features selected")))
    }
    
    combined <- combined %>%
      arrange(desc(importance)) %>%
      select(Rank = rank, Feature = feature, Coefficient = coefficient, 
             Importance = importance, Type = Omics)
    
    datatable(combined[1:min(20, nrow(combined)), ], 
              options = list(pageLength = 15, scrollX = TRUE))
  })
  
  output$biomarker_heatmap <- renderPlot({
    req(values$processed)
    
    if(!is.null(values$trans_result) && nrow(values$trans_result$coefficients) > 0) {
      top_features <- head(values$trans_result$coefficients$feature, 15)
    } else {
      top_features <- colnames(values$processed$transcriptomics)[1:min(15, ncol(values$processed$transcriptomics))]
    }
    
    expr_mat <- values$processed$transcriptomics[, 
                                                 intersect(top_features, colnames(values$processed$transcriptomics)), 
                                                 drop = FALSE]
    
    if(ncol(expr_mat) < 2) {
      plot.new()
      text(0.5, 0.5, "Need at least 2 features for heatmap", cex = 1.2)
      return()
    }
    
    annotation_col <- data.frame(Response = values$processed$clinical$response)
    rownames(annotation_col) <- rownames(values$processed$transcriptomics)
    
    pheatmap(t(expr_mat),
             annotation_col = annotation_col,
             main = "Top Biomarker Expression",
             fontsize_row = 9,
             show_colnames = FALSE,
             color = colorRampPalette(c("navy", "white", "darkred"))(50))
  })
  
  output$biomarker_boxplot <- renderPlotly({
    req(input$selected_biomarker, values$processed)
    
    if(input$selected_biomarker %in% colnames(values$processed$transcriptomics)) {
      expr <- values$processed$transcriptomics[, input$selected_biomarker]
      type <- "Gene Expression"
    } else {
      expr <- values$processed$proteomics[, input$selected_biomarker]
      type <- "Protein Abundance"
    }
    
    plot_df <- data.frame(
      Expression = as.numeric(expr),
      Response = values$processed$clinical$response
    )
    
    p <- ggplot(plot_df, aes(x = Response, y = Expression, fill = Response)) +
      geom_boxplot(alpha = 0.7) +
      geom_jitter(width = 0.2, alpha = 0.5) +
      scale_fill_manual(values = c("Responder" = "#2E8B57", "Non-Responder" = "#CD5C5C")) +
      theme_minimal() +
      labs(title = input$selected_biomarker, subtitle = type, y = "Normalized Expression")
    
    ggplotly(p)
  })
  
  output$pca_plot <- renderPlotly({
    req(values$processed)
    
    n_features <- min(30, ncol(values$processed$transcriptomics))
    combined <- values$processed$transcriptomics[, 1:n_features, drop = FALSE]
    
    pca_result <- prcomp(combined, center = TRUE, scale. = TRUE)
    
    pca_df <- data.frame(
      PC1 = pca_result$x[, 1],
      PC2 = pca_result$x[, 2],
      Response = values$processed$clinical$response
    )
    
    plot_ly(pca_df, x = ~PC1, y = ~PC2, color = ~Response,
            colors = c("#2E8B57", "#CD5C5C"), type = 'scatter', mode = 'markers') %>%
      layout(title = "PCA Plot", xaxis = list(title = "PC1"), yaxis = list(title = "PC2"))
  })
  
  output$volcano_plot <- renderPlotly({
    req(values$processed)
    
    features <- colnames(values$processed$transcriptomics)[1:min(100, ncol(values$processed$transcriptomics))]
    pvals <- numeric(length(features))
    fc <- numeric(length(features))
    
    for(i in 1:length(features)) {
      resp <- values$processed$transcriptomics[values$processed$clinical$response == "Responder", features[i]]
      nonresp <- values$processed$transcriptomics[values$processed$clinical$response == "Non-Responder", features[i]]
      if(length(resp) > 1 && length(nonresp) > 1) {
        test <- t.test(resp, nonresp)
        pvals[i] <- test$p.value
        fc[i] <- mean(resp) - mean(nonresp)
      }
    }
    
    volc_df <- data.frame(Feature = features, logFC = fc, pval = -log10(pvals + 1e-10))
    
    p <- ggplot(volc_df, aes(x = logFC, y = pval, text = Feature)) +
      geom_point(alpha = 0.6) + theme_minimal() +
      labs(title = "Volcano Plot", x = "Log Fold Change", y = "-Log10 P-value")
    
    ggplotly(p, tooltip = "text")
  })
}

# ============================================
# RUN THE APP
# ============================================

shinyApp(ui = ui, server = server)