# Spatial Transcriptomics Analysis of Neuroinflammatory Astrocytes (GSE165098)

This repository contains a **reproducible Seurat-based workflow** for analyzing **10x Visium spatial transcriptomics data** from the study:

> **Neuroinflammatory astrocyte subtypes in the mouse brain**
> *Spatial transcriptomics of saline- and LPS-injected Aldh1l1-eGFP mice, 24h post-injection*

Dataset: **GSE165098**

---

## 📌 Overview

This pipeline:

* Organizes raw GEO files into a Seurat-compatible Visium structure
* Loads and QC-filters multiple spatial samples
* Performs **SCTransform normalization**
* Integrates samples across **control vs LPS** conditions
* Identifies **condition-specific** and **cluster-specific** gene signatures
* Visualizes spatial gene expression across samples

Designed for **cross-sample spatial comparison** while preserving tissue context.

---

## 🧪 Experimental Design

| Condition | Description             |
| --------- | ----------------------- |
| Control   | Saline-injected mice    |
| LPS       | LPS-injected mice (24h) |

Metadata (condition, run ID, sample ID) is parsed from **SraRunTable.csv** and appended to each Seurat object.

---

## ⚙️ Workflow Summary

### 1️⃣ Data Organization

* Automatically detects and extracts:

  * expression matrix
  * tissue images
  * spot coordinates
  * scale factors
* Converts GEO downloads into **10x Visium-compatible folders**

---

### 2️⃣ Loading Spatial Data

```r
Load10X_Spatial()
```

* Each sample loaded independently
* Metadata added:

  * `sample_id`
  * `run_id`
  * `condition`

---

### 3️⃣ Quality Control

Metrics per spot:

* `nCount_Spatial`
* `nFeature_Spatial`
* `percent.mt`

Filtering applied:

```r
nCount_Spatial > 500
percent.mt < 20
```

QC distributions are visualized **per sample** using violin plots.

---

### 4️⃣ Normalization (SCTransform)

```r
SCTransform(assay = "Spatial")
```

* Variance-stabilized normalization
* Conserves memory for large Visium datasets

---

### 5️⃣ Cross-Sample Integration

Integration is performed **only for comparative analyses**:

```r
SelectIntegrationFeatures()
PrepSCTIntegration()
FindIntegrationAnchors()
IntegrateData()
---

### 6️⃣ Dimensional Reduction & Clustering

* PCA
* UMAP
* Graph-based clustering

```r
RunPCA()
RunUMAP()
FindClusters(resolution = 0.5)
```

Clusters are visualized by **condition** and **cluster ID**.

---

### 7️⃣ Spatial Visualization

Gene expression is visualized **per sample**:

```r
SpatialFeaturePlot()
```

Used for:

* Known astrocyte / inflammatory markers
* Top DE genes
* Cluster-specific signatures

---

### 8️⃣ Condition-wise Differential Expression

```r
FindMarkers(
  ident.1 = "LPS",
  ident.2 = "control"
)
```

* SCT-corrected DE analysis
* Significant genes filtered using:

  * `adj p < 0.05`
  * `|log2FC| > 0.5`

Top genes are visualized spatially across all samples.

---

### 9️⃣ Cluster-wise Marker Discovery

```r
FindMarkers(cluster vs rest)
```

* Identifies spatially restricted transcriptional programs
* Enables interpretation of **astrocyte subtypes** in tissue context

---

## 📊 Outputs

* Integrated Seurat object
* QC summary tables
* UMAP and spatial plots
* Condition-specific DE gene lists
* Cluster-specific spatial markers

---

## 🔧 Requirements

* R (≥ 4.2)
* Seurat (≥ 4.3)
* ggplot2
* patchwork
* future
* R.utils

