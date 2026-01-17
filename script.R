#GSE165098
#Neuroinflammatory astrocyte subtypes in the mouse brain
#Spatial transcriptomics of saline- and LPS-injected Aldh1l1egfp mice 24 h after injection


setwd("E:/spatial")


library(Seurat)
library(ggplot2)
library(patchwork)
library(R.utils)

raw_dir <- "GSE165098_RAW"
out_dir <- "GSE165098_Seurat"

dir.create(out_dir, showWarnings = FALSE)

files <- list.files(raw_dir, pattern = "_filtered_feature_bc_matrix.h5$", full.names = FALSE)
samples <- sub("_filtered_feature_bc_matrix.h5$", "", files)

for (s in samples) {
  
  message("Processing ", s)
  
  gsm_id <- sub("_S[0-9]+$", "", s)
  
  sample_dir <- file.path(out_dir, s)
  spatial_dir <- file.path(sample_dir, "spatial")
  
  dir.create(spatial_dir, recursive = TRUE, showWarnings = FALSE)
  
  ## Expression
  file.copy(
    file.path(raw_dir, paste0(s, "_filtered_feature_bc_matrix.h5")),
    file.path(sample_dir, "filtered_feature_bc_matrix.h5"),
    overwrite = TRUE
  )
  
  ## Helper to find spatial file safely
  find_file <- function(pattern) {
    f <- list.files(raw_dir, pattern = paste0("^", gsm_id, ".*", pattern), full.names = TRUE)
    if (length(f) == 0) stop("❌ Missing: ", pattern, " for ", gsm_id)
    f[1]
  }
  
  ## Spatial files (auto-detected)
  gunzip(find_file("tissue_positions_list.csv.gz"),
         file.path(spatial_dir, "tissue_positions_list.csv"),
         overwrite = TRUE)
  
  gunzip(find_file("scalefactors_json.json.gz"),
         file.path(spatial_dir, "scalefactors_json.json"),
         overwrite = TRUE)
  
  gunzip(find_file("tissue_hires_image.png.gz"),
         file.path(spatial_dir, "tissue_hires_image.png"),
         overwrite = TRUE)
  
  gunzip(find_file("tissue_lowres_image.png.gz"),
         file.path(spatial_dir, "tissue_lowres_image.png"),
         overwrite = TRUE)
}

message("✅ All Visium samples organized successfully")

base_dir <- "E:/spatial/GSE165098_Seurat"

#-------------------------------
# 1. Sample metadata (from SraRunTable.csv)
#-------------------------------

# Read SRA metadata
sra_meta <- read.csv("SraRunTable.csv", stringsAsFactors = FALSE)

# Inspect key columns
# Common useful columns: Run, GSM, Sample_Name, source_name, characteristics_ch1
head(colnames(sra_meta))

samples <- data.frame(
  sample_id = sra_meta$Sample.Name,   # e.g. GSM5729897
  run_id    = sra_meta$Experiment,           # e.g. SRRxxxxx
  disease_group = sra_meta$stimulation
)

# Keep one row per sample_id
samples <- samples[!duplicated(samples$sample_id), ]

table(samples$sample_id)


#Derive condition 

samples$condition <- NA_character_

samples$condition[grepl("Saline", samples$disease_group, ignore.case = TRUE)] <- "control"
samples$condition[grepl("LPS", samples$disease_group, ignore.case = TRUE)]    <- "LPS"

# Convert to factor
samples$condition <- factor(
  samples$condition,
  levels = c("control", "LPS")
)

# Check
table(samples$disease_group, samples$condition)

samples

#-------------------------------
# 2. Load each spatial sample
#-------------------------------

base_dir <- "E:/spatial/GSE165098_Seurat"

sample_dirs <- list.dirs(base_dir, recursive = FALSE)
names(sample_dirs) <- basename(sample_dirs)

spatial_list <- list()

for (folder in names(sample_dirs)) {
  
  message("Loading ", folder)
  
  #Extract GSM ID from folder name
  gsm_id <- sub("_S[0-9]+$", "", folder)
  
  #Match metadata
  row <- samples[samples$sample_id == gsm_id, ]
  stopifnot(nrow(row) == 1)
  
  obj <- Load10X_Spatial(
    data.dir = sample_dirs[[folder]],
    filename = "filtered_feature_bc_matrix.h5",
    filter.matrix = TRUE,
    assay = "Spatial",
    slice = folder
  )
  
  # Add metadata
  obj$sample_id      <- row$sample_id
  obj$sample_folder  <- folder
  obj$run_id         <- row$run_id
  obj$disease_group  <- row$disease_group
  obj$condition      <- row$condition
  
  spatial_list[[folder]] <- obj
}

length(spatial_list)

table(sapply(spatial_list, function(x) unique(x$condition)))
table(sapply(spatial_list, function(x) unique(x$sample_id)))

SpatialDimPlot(spatial_list[[1]])

  
  
length(spatial_list)

spatial_list[[2]]
SpatialDimPlot(spatial_list[[2]])
 

#-------------------------------
# 3. QC visualization (per sample)
#-------------------------------
spatial_list <- lapply(spatial_list, function(obj) {
  obj[["percent.mt"]] <- PercentageFeatureSet(
    obj,
    pattern = "^MT-|^mt-"
  )
  obj
})
head(colnames(spatial_list[[1]]@meta.data))


library(ggplot2)

qc_df_all <- do.call(
  rbind,
  lapply(names(spatial_list), function(sid) {
    
    obj <- spatial_list[[sid]]
    
    data.frame(
      sample        = sid,
      nCount        = obj@meta.data$nCount_Spatial,
      nFeature      = obj@meta.data$nFeature_Spatial,
      percent.mt    = obj@meta.data$percent.mt
    )
  })
)
head(qc_df_all)

qc_df_all <- reshape2::melt(
  qc_df_all,
  id.vars = "sample",
  variable.name = "metric",
  value.name = "value"
)


ggplot(qc_df_all, aes(x = metric, y = value)) +
  geom_violin(fill = "blue", scale = "width", trim = TRUE) +
  facet_wrap(~ sample, scales = "free_y") +
  theme_bw() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    strip.text = element_text(size = 9)
  ) +
  labs(x = NULL, y = "Value")



qc_summary <- data.frame(
  sample = names(spatial_list),
  spots_before = sapply(spatial_list, ncol)
)

spatial_list <- lapply(spatial_list, function(obj) {
  subset(obj, subset = nCount_Spatial > 500 & percent.mt < 20)
})

qc_summary$spots_after <- sapply(spatial_list, ncol)
qc_summary

#-------------------------------
# 4. SCTransform normalization 
#-------------------------------

spatial_list <- lapply(spatial_list, function(obj) {
  SCTransform(obj, assay = "Spatial", verbose = FALSE, return.only.var.genes = FALSE, conserve.memory = TRUE)
})


#-------------------------------
# 5. Integration across samples 
#-------------------------------
# Select features
features <- SelectIntegrationFeatures(
  object.list = spatial_list,
  nfeatures = 3000
)

library(future)

plan(sequential)
options(future.globals.maxSize = Inf)
options(future.apply.future = FALSE)

# Prep the SCT list for integration
spatial_list <- PrepSCTIntegration(
  object.list = spatial_list,
  anchor.features = features, 
  verbose = FALSE
)

anchors <- FindIntegrationAnchors(
  object.list = spatial_list,
  normalization.method = "SCT",
  anchor.features = features
)

spatial_integrated <- IntegrateData(
  anchorset = anchors,
  normalization.method = "SCT",
  verbose = FALSE
)

View(spatial_integrated@meta.data)

#-------------------------------
# 6. Dimensional reduction & clustering
#-------------------------------
DefaultAssay(spatial_integrated) <- "integrated"

spatial_integrated <- RunPCA(spatial_integrated)
spatial_integrated <- RunUMAP(spatial_integrated, dims = 1:30)
spatial_integrated <- FindNeighbors(spatial_integrated, dims = 1:30)
spatial_integrated <- FindClusters(spatial_integrated, resolution = 0.5)

DimPlot(spatial_integrated, group.by = "condition")
DimPlot(spatial_integrated, label = TRUE)


#-------------------------------
# 7. Spatial visualization (per sample)
#-------------------------------

library(Seurat)
library(patchwork)
library(ggplot2)

plots <- Map(
  function(obj, name) {
    SpatialFeaturePlot(
      obj,
      features = "Slc32a1",
      image.alpha = 0.6
    ) +
      ggtitle(name)
  },
  spatial_list,
  names(spatial_list)
)

wrap_plots(plots, ncol = 3)


#-------------------------------
# 8. Condition-wise comparison
#-------------------------------
spatial_integrated <- PrepSCTFindMarkers(spatial_integrated)
DefaultAssay(spatial_integrated) <- "SCT"

Idents(spatial_integrated) <- "condition"
markers_LPS_vs_control <- FindMarkers(
  spatial_integrated,
  ident.1 = "LPS",
  ident.2 = "control",
  assay = "SCT",
  logfc.threshold = 0.25,
  min.pct = 0.1
)

head(markers_LPS_vs_control[order(markers_LPS_vs_control$p_val_adj), ])

#Filter significant genes
sig_genes <- subset(
  markers_LPS_vs_control,
  p_val_adj < 0.05 & abs(avg_log2FC) > 0.5
)

# Get top 2 genes (by adjusted p-value)
top2_genes <- rownames(
  markers_LPS_vs_control[order(markers_LPS_vs_control$p_val_adj), ]
)[1:2]

top2_genes

library(patchwork)
library(ggplot2)

plots <- lapply(top2_genes, function(gene) {
  
  Map(
    function(obj, name) {
      SpatialFeaturePlot(
        obj,
        features = gene,
        image.alpha = 0.6
      ) +
        ggtitle(paste(name, "|", gene)) +
        theme(
          plot.title = element_text(size = 10, face = "bold", hjust = 0.5)
        )
    },
    spatial_list,
    names(spatial_list)
  ) |> 
    wrap_plots(ncol = 3)
})

# Stack genes vertically
wrap_plots(plots, ncol = 1)


#-------------------------------
# 9. Cluster-wise comparison (Spatial)
#-------------------------------

#-------------------------------
# spot-level DE #pseudoreplication #exploratory
#-------------------------------           
#Set identities to clusters
Idents(spatial_integrated) <- "seurat_clusters"
levels(Idents(spatial_integrated))

#Markers for cluster 3
markers_cluster3_vs_rest <- FindMarkers(
  spatial_integrated,
  ident.1 = "3",
  ident.2 = NULL,           # vs all other clusters
  assay = "SCT",
  logfc.threshold = 0.25,
  min.pct = 0.1
)

#Inspect top markers
head(
  markers_cluster3_vs_rest[
    order(markers_cluster3_vs_rest$p_val_adj),
  ]
)
#Filter significant genes
sig_genes_cluster3 <- subset(
  markers_cluster3_vs_rest,
  p_val_adj < 0.05 & abs(avg_log2FC) > 0.5
)

#Select top 2 cluster-specific genes
top2_genes <- rownames(
  sig_genes_cluster3[
    order(sig_genes_cluster3$p_val_adj),
  ]
)[1:2]

top2_genes

#Spatial visualization of top cluster markers
library(patchwork)
library(ggplot2)

plots <- lapply(top2_genes, function(gene) {
  
  Map(
    function(obj, name) {
      SpatialFeaturePlot(
        obj,
        features = gene,
        image.alpha = 0.6
      ) +
        ggtitle(paste("Cluster 3 |", name, "|", gene)) +
        theme(
          plot.title = element_text(
            size = 10,
            face = "bold",
            hjust = 0.5
          )
        )
    },
    spatial_list,
    names(spatial_list)
  ) |>
    wrap_plots(ncol = 3)
})

# Stack genes vertically (one row per gene)
wrap_plots(plots, ncol = 1)


#====================================================
# Per-sample DE + Meta-analysis (Fisher)
# Spatial transcriptomics (Visium) – SCT normalized
#====================================================

#----------------------------------------------------
# 1. Prepare each sample for SCT-based DE
#    (Required when multiple SCT models exist)
#----------------------------------------------------
spatial_list <- lapply(spatial_list, function(obj) {
  PrepSCTFindMarkers(obj)
})


#----------------------------------------------------
# 2. Function: Run DE for one sample vs
#    all samples from the opposite condition
#----------------------------------------------------
library(dplyr)

run_sample_DE <- function(sample_name, spatial_list) {
  
  # Extract the current sample
  obj <- spatial_list[[sample_name]]
  
  # Identify the condition of this sample (control or LPS)
  cond <- unique(obj$condition)
  
  # Select samples from the opposite condition
  other_objs <- spatial_list[
    sapply(spatial_list, function(x) unique(x$condition) != cond)
  ]
  
  # Merge current sample with opposite-condition samples
  merged <- merge(obj, y = other_objs)
  
  # Use SCT assay for DE
  DefaultAssay(merged) <- "SCT"
  
  # Set identities to condition
  Idents(merged) <- "condition"
  
  # Differential expression:
  # current sample condition vs opposite condition
  markers <- FindMarkers(
    merged,
    ident.1 = cond,
    ident.2 = setdiff(c("control", "LPS"), cond),
    assay = "SCT",
    slot = "data",
    logfc.threshold = 0,
    min.pct = 0
  )
  
  # Add gene and sample identifiers
  markers$gene   <- rownames(markers)
  markers$sample <- sample_name
  
  return(markers)
}


#----------------------------------------------------
# 3. Run per-sample DE for all spatial samples
#----------------------------------------------------
de_list <- lapply(
  names(spatial_list),
  run_sample_DE,
  spatial_list = spatial_list
)

# Combine all DE results into one table
de_all <- bind_rows(de_list)


#----------------------------------------------------
# 4. Meta-analysis across samples using Fisher’s method
#----------------------------------------------------
meta_results <- de_all %>%
  group_by(gene) %>%
  summarise(
    # Number of samples contributing to this gene
    n_samples = n(),
    
    # Fisher's combined test statistic
    fisher_stat = -2 * sum(log(pmax(p_val, 1e-300))),
    
    # Fisher's combined p-value
    fisher_p = pchisq(
      fisher_stat,
      df = 2 * n_samples,
      lower.tail = FALSE
    ),
    
    # Average log2 fold change across samples
    mean_logFC = mean(avg_log2FC),
    
    # Direction of regulation
    direction = ifelse(mean_logFC > 0, "LPS_up", "Control_up")
  ) %>%
  ungroup() %>%
  
  # Multiple testing correction
  mutate(p_adj = p.adjust(fisher_p, method = "BH"))


#----------------------------------------------------
# 5. Select significant meta-analysis genes
#----------------------------------------------------
sig_meta_genes <- meta_results %>%
  filter(
    p_adj < 0.05,
    abs(mean_logFC) > 0.5
  ) %>%
  arrange(p_adj)


#----------------------------------------------------
# 6. Inspect results
#----------------------------------------------------

# Top significant genes
head(sig_meta_genes)

# Directionality summary
table(sig_meta_genes$direction)

# Top LPS-upregulated genes
head(sig_meta_genes[sig_meta_genes$direction == "LPS_up", ])

#====================================================
# Pseudobulk differential expression
# Spatial transcriptomics (Visium) – SCT normalized
#====================================================

library(Seurat)
library(dplyr)

#----------------------------------------------------
# 1. Aggregate spots → sample-level expression
#    (Removes spatial pseudoreplication)
#----------------------------------------------------
pseudo_bulk <- AggregateExpression(
  spatial_integrated,
  group.by = c("sample_id", "condition"),
  assays = "SCT"
)

#----------------------------------------------------
# 2. Create a Seurat object from pseudobulk matrix
#----------------------------------------------------
pb_mat <- pseudo_bulk$SCT

pb_seurat <- CreateSeuratObject(pb_mat)

#----------------------------------------------------
# 3. Reconstruct metadata from column names
#    (Format: sampleID_condition)
#----------------------------------------------------
pb_seurat$sample_id <- sub("_(control|LPS)$", "", colnames(pb_seurat))
pb_seurat$condition <- sub("^.*_", "", colnames(pb_seurat))

# Ensure correct factor ordering
pb_seurat$condition <- factor(
  pb_seurat$condition,
  levels = c("control", "LPS")
)

# Sanity check
table(pb_seurat$condition)

#----------------------------------------------------
# 4. Differential expression: LPS vs control
#    (Sample-level replication)
#----------------------------------------------------
Idents(pb_seurat) <- "condition"

markers_LPS_vs_control_pb <- FindMarkers(
  pb_seurat,
  ident.1 = "LPS",
  ident.2 = "control",
  logfc.threshold = 0.25,
  min.pct = 0.1,
  test.use = "wilcox"
)

#----------------------------------------------------
# 5. Filter significant genes
#----------------------------------------------------
sig_pb_genes <- subset(
  markers_LPS_vs_control_pb,
  p_val_adj < 0.05 & abs(avg_log2FC) > 0.5
)

# Inspect results
head(sig_pb_genes[order(sig_pb_genes$p_val_adj), ])

