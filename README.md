# 🧬 Multi-Omics Biomarker Discoverer

[![R Version](https://img.shields.io/badge/R-4.5.2-blue)](https://www.r-project.org/)
[![Shiny](https://img.shields.io/badge/Shiny-1.8.0-green)](https://shiny.rstudio.com/)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)

## 🌐 **LIVE DEMO**
### 👉 [https://indranichar.shinyapps.io/biomarker_discoverer/](https://indranichar.shinyapps.io/biomarker_discoverer/) 👈

> **No installation needed!** Click the link above to try the app in your browser.

---

## 📊 What This App Does

This AI-powered platform identifies **predictive biomarkers** from multi-omics data (genes + proteins) to determine which patients will respond to treatment.

### Key Features:
- ✅ **Multi-omics integration** - Analyzes both transcriptomics and proteomics
- ✅ **Elastic Net feature selection** - State-of-the-art AI for high-dimensional data
- ✅ **Interactive visualizations** - PCA plots, volcano plots, biomarker heatmaps
- ✅ **Clinical data integration** - Patient demographics and treatment outcomes

---

## 🎯 For Pharma & Biotech

This tool addresses critical industry needs:
- **Target identification** - Find druggable targets from omics data
- **Patient stratification** - Identify responder vs non-responder biomarkers
- **Drug repurposing** - Discover new indications for existing compounds

---

## 🚀 Run Locally

```r
# Clone the repository
git clone https://github.com/IndraniChar/biomarker_discoverer.git

# Open R and run:
shiny::runApp("app.R")
