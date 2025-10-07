##### library #####
library(dplyr)
library(DESeq2)
library(clusterProfiler)
library(stringr)
library(tidyr)
library(ggplot2)
library(parallel)

root_wd = dirname(rstudioapi::getSourceEditorContext()$path)
root_wd = str_remove(root_wd,'/script')
setwd(root_wd)

if (!dir.exists('results')) {
  dir.create('results')
}

##### data cleansing #######
# metadata of RNA-seq
{
  setwd(paste0(root_wd,'/data_collection'))
  PRJNA_ID = c("PRJNA283843", "PRJNA227275", "PRJNA287623", "PRJNA355638", "PRJNA719412", 
               "PRJNA720621", "PRJNA1114883", "PRJNA163279")
  
  ### PRJNA720621 do not have SraRunTable. Need to do individually
  file_list = list.files(path = ".")
  file_list = file_list[str_detect(file_list, paste(PRJNA_ID, collapse = "|"))]
  
  file_list = file_list[str_detect(file_list, 'SraRunTable')]
  
  library(readr)
  library(dplyr)
  library(purrr)
  
  # Read all files into a list of data frames
  df_list <- file_list %>%
    map(~ read_csv(.x, show_col_types = FALSE))  # read_csv is fast and handles headers
  
  # Merge them, filling missing columns with NA
  merged_df <- bind_rows(df_list)
  metadata_all = merged_df
  write.csv(metadata_all, 'metadata_all.csv')
  metadata_all = read.csv("metadata_all.csv")
  metadata_all = read.csv("metadata_all copy.csv")
  
  table(metadata_all$BioProject)
  table(metadata_all$Cell_type)
  
  metadata_all_tissue = metadata_all[is.na(metadata_all$Cell_type),]
}

# reads table of RNA-seq
setwd(paste0(root_wd,'/data_collection'))
{
  setwd(paste0(root_wd,'/data_collection'))
  PRJNA_ID = c("PRJNA283843", "PRJNA163279")
  
  # reads table for PRJNA720621
  {
    setwd(paste0(root_wd,'/data_collection/GSE171702_RAW_PRJNA720621'))
    
    library(data.table)
    
    # List all .tsv.gz files
    files <- list.files(pattern = "\\.tsv\\.gz$")
    
    # Initialize a list to collect all samples
    expr_list <- list()
    
    for (file in files) {
      # Read only the relevant columns
      dt <- fread(file, select = c(3, 4, 5), col.names = c("Symbol", "IntensityNormal", "IntensityTumor"))
      
      # Remove rows with empty Symbol
      dt <- dt[nzchar(Symbol)]
      
      # Merge duplicate Symbols by summing
      dt_sum <- dt[, .(IntensityNormal = sum(IntensityNormal, na.rm = TRUE),
                       IntensityTumor = sum(IntensityTumor, na.rm = TRUE)),
                   by = Symbol]
      
      # Use file name as prefix
      sample_name <- sub("\\.tsv\\.gz$", "", file)
      
      # Create two named vectors: one for tumor, one for normal
      tumor_expr <- setNames(dt_sum$IntensityTumor, dt_sum$Symbol)
      normal_expr <- setNames(dt_sum$IntensityNormal, dt_sum$Symbol)
      
      # Add them to the list with proper names
      expr_list[[paste0(sample_name, "_tumor")]] <- tumor_expr
      expr_list[[paste0(sample_name, "_normal")]] <- normal_expr
    }
    
    # Combine all vectors into a single data frame
    df <- as.data.frame(do.call(cbind, expr_list))
    
    # Order rows by gene names (optional)
    df <- df[order(rownames(df)), ]
    
    # Add a quote prefix to gene names to prevent Excel date conversion
    safe_rownames <- paste0("'", rownames(df))
    
    # Convert data to characters
    df_export <- data.frame(lapply(df, as.character), stringsAsFactors = FALSE)
    
    # Combine with the modified gene names
    df_export <- cbind(Gene = safe_rownames, df_export)
    
    setwd(paste0(root_wd,'/data_collection/'))
    write.csv(df_export, file = "reads_table_PRJNA720621.csv", row.names = FALSE, quote = TRUE)
    
  }
  
  # reads table for PRJNA227275
  {
    data <- read.table(gzfile("GSE52248_Normalized_read_counts_genes_PRJNA227275.txt.gz"), header = TRUE, sep = "\t")
    data$ID = paste0("'",data$ID)
    write.csv(data, 'reads_table_PRJNA227275.csv')
  }
  
  # reads table for PRJNA287623
  {
    data <- read.table(gzfile("GSE70089_all_gene_raw_readcounts_PRJNA287623.txt.gz"), header = TRUE, sep = "\t")
    
    #data$ID = paste0("'",data$ID)
    write.csv(data, 'reads_table_PRJNA287623.csv')
  }
  
  # reads table for PRJNA355638
  {
    library(readxl)
    # Set file paths
    gz_file <- "GSE90728_All_Counts.lung_cancer_PRJNA355638.xlsx.gz"
    temp_xlsx <- tempfile(fileext = ".xlsx")
    
    # Decompress the .gz file to a temp .xlsx file
    gz_con <- gzfile(gz_file, "rb")
    writeBin(readBin(gz_con, what = "raw", n = 1e7), temp_xlsx)
    close(gz_con)
    
    # Read the xlsx file
    data <- read_excel(temp_xlsx)
    
    # Optionally delete the temporary file after reading
    unlink(temp_xlsx)
    data$Feature_name = paste0("'",data$Feature_name)
    write.csv(data, 'reads_table_PRJNA355638.csv')
  }
  
  # reads table for PRJNA719412
  {
    data <- read.table(gzfile("GSE171415_Sherlock_35tumors_RSEM_TPM_PRJNA719412.txt.gz"), header = TRUE, sep = "\t")
    
    #data$ID = paste0("'",data$ID)
    write.csv(data, 'reads_table_PRJNA719412.csv')
  }
  
  # reads table for PRJNA1114883
  {
    setwd(paste0(root_wd,'/data_collection/GSE268175_RAW_PRJNA1114883_C_is_tumor'))
    
    library(data.table)
    
    # List all .tsv.gz files
    files <- list.files(pattern = "\\.txt\\.gz$")
    
    # Initialize a list to collect all samples
    expr_list <- list()
    
    for (file in files) {
      # Read only the relevant columns
      dt <- fread(file)
      
      # Remove rows with empty Symbol
      dt <- dt[nzchar(gene_id)]
      
      # Use file name as prefix
      sample_name <- sub("\\.txt\\.gz$", "", file)
      
      # Add them to the list with proper names
      expr_list[[sample_name]] <- dt
    }
    
    # Merge all data frames by 'gene_id'
    df_merged <- Reduce(function(x, y) merge(x, y, by = "gene_id"), expr_list)
    
    setwd(paste0(root_wd,'/data_collection/'))
    write.csv(df_merged, file = "reads_table_PRJNA1114883.csv", row.names = FALSE, quote = TRUE)
    
  }
  
  # reads table for PRJNA283843
  {
    setwd(paste0(root_wd,'/data_collection/GEO_PRJNA283843'))
    
    # List all .tsv.gz files
    files <- list.files(pattern = ".xlsx")
    dt_1 <- read_excel("GSE68795_NSCLC-Epi.xlsx")
    dt_2 <- read_excel("GSE68795_NSCLC-IMMC.xlsx")
    dt_3 <- read_excel("GSE68795_NSCLC-Neu.xlsx")
    colnames(dt_1)[1] = 'gene_id';colnames(dt_2)[1] = 'gene_id';colnames(dt_3)[1] = 'gene_id'
    
    merged_df <- merge(dt_1, dt_2, by = "gene_id", all = TRUE)
    merged_df <- merge(merged_df, dt_3, by = "gene_id", all = TRUE)
    merged_df[is.na(merged_df)] <- 0
    
    setwd(paste0(root_wd,'/data_collection/'))
    merged_df$gene_id = paste0("`",merged_df$gene_id)
    write.csv(merged_df, file = "reads_table_PRJNA283843.csv", row.names = F, quote = TRUE)
    
  }
  
}

# metadata and reads table for single-cell seq
{
  # PRJNA545296 
  {
    # run on server
    {
      # linux script !!!
      {
        #!/bin/bash
        
        # Input file
        INPUT="GSE131907_Lung_Cancer_raw_UMI_matrix.txt"
        PREFIX="split_col"
        COLS_PER_FILE=1000
        
        # Get total number of columns (including gene name column)
        total_cols=$(head -n 1 "$INPUT" | awk -F'\t' '{print NF}')
        # Exclude first column (gene names)
        expr_cols=$((total_cols - 1))
        # Calculate number of chunks
        num_chunks=$(( (expr_cols + COLS_PER_FILE - 1) / COLS_PER_FILE ))
        
        echo "Splitting into $num_chunks files of $COLS_PER_FILE columns..."
        
        # Get header line (first row)
        header=$(head -n 1 "$INPUT")
        
        # Loop over each chunk
        for ((i=0; i<num_chunks; i++)); do
        start=$((i * COLS_PER_FILE + 2))  # +2: skip gene name (1-based)
        end=$(( (i + 1) * COLS_PER_FILE + 1 ))
        if [ "$end" -gt "$total_cols" ]; then
        end=$total_cols
        fi
        
        # Output file
        outfile="${PREFIX}_$((i + 1)).txt"
        
        echo "Creating $outfile with columns $start to $end (plus gene names)"
        
        # Use cut to extract columns: gene names (1) and this chunk
        cut -f1,"$start"-"$end" "$INPUT" > "$outfile"
        done
        
      }
      # merge samples in each split files
      {
        library(dplyr)
        library(stringr)
        library(parallel)
        
        # Load metadata files once
        metadata <- read.table(gzfile("GSE131907_Lung_Cancer_cell_annotation.txt.gz"), header = TRUE, sep = "\t")
        metadata_patient <- read.csv("GSE131907_Lung_Cancer_Feature_Summary.csv")
        metadata <- metadata[metadata$Sample %in% metadata_patient$Samples, ]
        rownames(metadata) <- metadata$Index
        metadata$Patient.id <- metadata_patient$Patient.id[match(metadata$Sample, metadata_patient$Samples)]
        
        # Get all files to process
        file_list <- list.files(pattern = "^split_col_\\d+\\.txt$")
        
        # Define processing function
        process_file <- function(file_name) {
          cat("Processing", file_name, "...\n")
          
          reads_table <- read.table(file_name, header = TRUE)
          colnames(reads_table) <- str_replace_all(colnames(reads_table), "_LN_", "_LUNG_")
          reads_table <- reads_table[, colnames(reads_table) %in% metadata$Index]
          
          if (ncol(reads_table) == 0) {
            warning(paste("No matching columns in", file_name))
            return(NULL)
          }
          
          metadata_grouping <- metadata[colnames(reads_table), ]
          metadata_grouping$Group <- paste(
            metadata_grouping$Patient.id,
            metadata_grouping$Sample_Origin,
            metadata_grouping$Cell_type.refined,
            sep = "_"
          )
          
          reads_t <- t(as.matrix(reads_table))
          gene_names <- rownames(reads_table)
          reads_df <- as.data.frame(reads_t)
          reads_df$Group <- metadata_grouping$Group
          
          grouped_reads <- reads_df %>%
            group_by(Group) %>%
            summarise(across(where(is.numeric), sum), .groups = "drop")
          
          grouped_reads_df <- as.data.frame(grouped_reads)
          rownames(grouped_reads_df) <- grouped_reads_df$Group
          grouped_reads_df$Group <- NULL
          
          grouped_reads_matrix <- t(as.matrix(grouped_reads_df))
          colnames(grouped_reads_matrix) <- rownames(grouped_reads_df)
          rownames(grouped_reads_matrix) <- gene_names
          
          group_parts <- strsplit(colnames(grouped_reads_matrix), "_")
          new_metadata <- data.frame(
            Group = colnames(grouped_reads_matrix),
            Patient.id = sapply(group_parts, `[`, 1),
            Sample_Origin = sapply(group_parts, `[`, 2),
            Cell_type.refined = sapply(group_parts, `[`, 3),
            stringsAsFactors = FALSE
          )
          rownames(new_metadata) <- new_metadata$Group
          
          # Save output
          output_prefix <- sub("\\.txt$", "", file_name)
          write.csv(grouped_reads_matrix, paste0(output_prefix, "_merged_reads_table.csv"))
          write.csv(new_metadata, paste0(output_prefix, "_merged_metadata.csv"))
          
          return(TRUE)
        }
        
        # Run in parallel (detectCores() - 1 threads)
        mclapply(file_list, process_file, mc.cores = detectCores() - 1)
      }
      
      # merge all files
      {
        library(dplyr)
        library(tibble)
        
        # Step 1: List all merged read tables
        read_files <- list.files(pattern = "_merged_reads_table\\.csv$")
        meta_files <- list.files(pattern = "_merged_metadata\\.csv$")
        
        # Step 2: Load and store all matrices
        reads_list <- lapply(read_files, function(file) {
          df <- read.csv(file, row.names = 1, check.names = FALSE)
          as.matrix(df)
        })
        
        # Step 3: Standardize gene names (row order) across all matrices
        all_genes <- Reduce(union, lapply(reads_list, rownames))
        reads_list_aligned <- lapply(reads_list, function(mat) {
          mat_full <- matrix(0, nrow = length(all_genes), ncol = ncol(mat),
                             dimnames = list(all_genes, colnames(mat)))
          mat_full[rownames(mat), colnames(mat)] <- mat
          return(mat_full)
        })
        
        # Step 4: Merge all matrices by column
        combined_reads <- do.call(cbind, reads_list_aligned)
        
        # Step 5
        # Convert to matrix (if not already)
        mat <- as.matrix(combined_reads)
        # Sum columns with the same name
        merged_mat <- sapply(unique(colnames(mat)), function(nm) {
          cols <- mat[, colnames(mat) == nm, drop = FALSE]
          if (ncol(cols) > 1) rowSums(cols) else cols[, 1]
        })
        # Convert back to dataframe (optional)
        merged_df <- as.data.frame(merged_mat)
        
        # Step 6: Merge metadata
        metadata_list <- lapply(meta_files, function(file) {
          read.csv(file, row.names = 1, check.names = FALSE)
        })
        combined_metadata <- bind_rows(metadata_list) %>%
          distinct(Group, .keep_all = TRUE)
        
        # Step 7: Keep only metadata rows matching combined matrix
        combined_metadata <- combined_metadata[match(colnames(merged_df), combined_metadata$Group), ]
        
        # Step 8: Save
        write.csv(merged_df, "all_combined_grouped_reads.csv")
        write.csv(combined_metadata, "all_combined_metadata.csv")
        
      }
    }
    
  }
  
  # PRJNA387726
  {
    setwd(paste0(root_wd,'/data_collection/GEO_PRJNA387726'))
    metadata = read.csv('41591_2018_45_MOESM4_ESM.csv', header = T)
    metadata_patient = read.csv('41591_2018_45_MOESM3_ESM.csv', header = T)
    metadata_patient = metadata_patient[metadata_patient$Age.Sex != '',]
    metadata$Cell.Name = str_replace_all(metadata$Cell.Name, '-','\\.')
    
    reads_table <- read.table(gzfile("GSE99254_NSCLC.TCell.S12346.count.txt.gz"), header = TRUE, sep = "\t")
    gene_names = reads_table$symbol
    reads_table$geneID = NULL; reads_table$symbol = NULL
    
    reads_table = reads_table[,colnames(reads_table) %in% metadata$Cell.Name]
    metadata = metadata[metadata$Cell.Name %in% colnames(reads_table),]
    reads_table = reads_table[metadata$Cell.Name]
    
    metadata$Tumor = substr(metadata$Cell.Name, 1, 3) 
    metadata$Cell_type = metadata$Tumor
    
    metadata$Tumor[substr(metadata$Tumor, 1, 1) == 'T'] = 'Tumor'
    metadata$Tumor[substr(metadata$Tumor, 1, 1) == 'N'] = 'Normal'
    
    metadata$Cell_type[substr(metadata$Cell_type, 2, 3) == 'TC'] = 'CD8+ cytotoxic T cells'
    metadata$Cell_type[substr(metadata$Cell_type, 2, 3) == 'TH'] = 'CD4+CD25low cells'
    metadata$Cell_type[substr(metadata$Cell_type, 2, 3) == 'TR'] = 'CD4+CD25high cells'
    metadata$Cell_type[substr(metadata$Cell_type, 2, 3) == 'TY'] = 'CD4+CD25int cells'
    
    keep = substr(metadata$Cell_type, 2, 3) != 'TS' & 
      metadata$Tumor %in% c('Tumor', 'Normal') &
      !is.na(metadata$Cell_type) & 
      !is.na(metadata$Tumor); sum(keep)
    metadata = metadata[keep,]; reads_table = reads_table[,keep]
    
    {
      row.names(metadata) = metadata$Cell.Name
      metadata_grouping <- metadata[colnames(reads_table), ]
      metadata_grouping$Group <- paste(
        metadata_grouping$Patient,
        metadata_grouping$Tumor,
        metadata_grouping$Cell_type,
        sep = "_"
      )
      
      reads_t <- t(as.matrix(reads_table))
      reads_df <- as.data.frame(reads_t)
      reads_df$Group <- metadata_grouping$Group
      
      grouped_reads <- reads_df %>%
        group_by(Group) %>%
        summarise(across(where(is.numeric), sum), .groups = "drop")
      
      grouped_reads_df <- as.data.frame(grouped_reads)
      rownames(grouped_reads_df) <- grouped_reads_df$Group
      grouped_reads_df$Group <- NULL
      
      grouped_reads_matrix <- t(as.matrix(grouped_reads_df))
      colnames(grouped_reads_matrix) <- rownames(grouped_reads_df)
      grouped_reads_matrix = cbind(gene_names, grouped_reads_matrix)
      grouped_reads_matrix = as.data.frame(grouped_reads_matrix)
      grouped_reads_matrix$gene_names = paste0("\'", grouped_reads_matrix$gene_names)
      
      group_parts <- strsplit(colnames(grouped_reads_matrix), "_")
      new_metadata <- data.frame(
        Group = colnames(grouped_reads_matrix),
        Patient = sapply(group_parts, `[`, 1),
        Tumor = sapply(group_parts, `[`, 2),
        Cell_type = sapply(group_parts, `[`, 3),
        stringsAsFactors = FALSE
      )
      rownames(new_metadata) <- new_metadata$Group
      
      colnames(metadata_patient)[colnames(metadata_patient) == "Patient.ID"] = 'Patient'
      new_metadata_2 = merge(new_metadata, metadata_patient, 'Patient')
      
      setwd(paste0(root_wd,'/data_collection'))
      # Save output
      write.csv(grouped_reads_matrix, "reads_table_PRJNA387726.csv")
      write.csv(new_metadata_2, "metadata_PRJNA387726.csv")
    }
  }
  
  # PRJNA482529
  {
    library(Seurat)
    library(SingleR)
    library(celldex)  # for reference datasets
    # get reads table
    {
      setwd(paste0(root_wd,'/data_collection/GEO_PRJNA482529'))
      
      library(data.table)
      
      # List all .tsv.gz files
      files <- list.files(pattern = "\\.txt\\.gz$")
      
      # Initialize a list to collect all samples
      expr_list <- list()
      
      for (file in files) {
        # Read only the relevant columns
        dt <- fread(file)
        colnames(dt)[1] = 'gene_id'
        
        # Remove rows with empty Symbol
        dt <- dt[nzchar(gene_id)]
        
        # Use file name as prefix
        sample_name <- sub("\\.txt\\.gz$", "", file)
        colnames(dt) = paste0(sample_name, '_', colnames(dt))
        
        colnames(dt)[1] = 'gene_id'
        
        # Add them to the list with proper names
        expr_list[[sample_name]] <- dt
      }
      
      # Merge all data frames by 'gene_id'
      df_merged <- Reduce(function(x, y) merge(x, y, by = "gene_id"), expr_list)
      gene_names = df_merged$gene_id; df_merged$gene_id = NULL 
    }
    
    # identify cell type
    {
      rownames(df_merged) = gene_names
      # Step 1: Standardize gene names to uppercase for compatibility
      rownames(df_merged) <- toupper(rownames(df_merged))
      
      # Step 2: Load reference dataset
      ref <- celldex::HumanPrimaryCellAtlasData()
      rownames(ref) <- toupper(rownames(ref))  # Make reference gene names uppercase too
      
      # Optional: Check gene overlap
      cat("Number of overlapping genes:", length(intersect(rownames(ref), rownames(df_merged))), "\n")
      
      # Step 3: Create Seurat object from raw UMI counts
      seurat_obj <- CreateSeuratObject(counts = df_merged)
      
      # Step 4: Normalize and run basic processing
      seurat_obj <- NormalizeData(seurat_obj)
      seurat_obj <- FindVariableFeatures(seurat_obj)
      seurat_obj <- ScaleData(seurat_obj)
      seurat_obj <- RunPCA(seurat_obj)
      seurat_obj <- FindNeighbors(seurat_obj, dims = 1:10)
      seurat_obj <- FindClusters(seurat_obj, resolution = 0.5)
      seurat_obj <- RunUMAP(seurat_obj, dims = 1:10)
      
      # Step 5: Use SingleR to assign cell types
      singleR_results <- SingleR(
        test = GetAssayData(seurat_obj, slot = "data"),
        ref = ref,
        labels = ref$label.main
      )
      
      table(singleR_results$pruned.labels)
      
      seurat_obj$SingleR.cluster_ori <- singleR_results$pruned.labels
      p <- DimPlot(seurat_obj, group.by = "SingleR.cluster_ori", label = TRUE, repel = TRUE)+
        ggtitle("SingleR Cell Type Annotation")
      ggsave("SingleR_CellType_UMAP_ori.pdf", plot = p, width = 10, height = 6)
      
      # pred_cluster <- SingleR(test = GetAssayData(seurat_obj, slot = "data"),
      #                        ref = ref,
      #                        labels = ref$label.main,
      #                        clusters = seurat_obj$seurat_clusters)
      #
      # seurat_obj$SingleR.cluster <- pred_cluster$labels[seurat_obj$seurat_clusters]
      # table(seurat_obj$SingleR.cluster)
      
      # p <- DimPlot(seurat_obj, group.by = "SingleR.cluster", label = TRUE, repel = TRUE)+
      #   ggtitle("SingleR Cell Type Annotation")
      # ggsave("SingleR_CellType_UMAP.pdf", plot = p, width = 8, height = 6)
      
      #singleR_results$SingleR.cluster = pred_cluster$labels[seurat_obj$seurat_clusters]
      #singleR_results$SingleR.cluster = NULL
      #write.csv(singleR_results, "SingleR_celltype_predictions.csv")
    }
    
    # get metadata and reads table
    {
      metadata = as.data.frame(singleR_results) 
      
      # Step 1: Count number of samples per pruned label
      label_counts <- table(metadata$pruned.labels)
      
      # Step 2: Identify labels with at least 50 samples
      #labels_to_keep <- names(label_counts[label_counts >= 100])
      
      # Step 3: Subset metadata to keep only samples with those labels
      #metadata_filtered <- metadata[metadata$pruned.labels %in% labels_to_keep, ]
      metadata_filtered = metadata
      metadata_filtered$Patient <- sapply(strsplit(row.names(metadata_filtered), "_"), `[`, 2)
      table(metadata_filtered$Patient)
      colnames(metadata_filtered)[colnames(metadata_filtered) == 'pruned.labels'] = "Cell_type"
      metadata_filtered$Tumor <- sapply(strsplit(row.names(metadata_filtered), "_"), `[`, 3)
      table(metadata_filtered$Tumor)
      write.csv(metadata_filtered, "SingleR_celltype_predictions.csv")
      
      keep = colnames(df_merged) %in% row.names(metadata_filtered)
      df_merged = as.data.frame(df_merged)
      reads_table = df_merged[,keep]
      reads_table = reads_table[row.names(metadata_filtered)]
    }
    
    # merge by patient and cell type
    {
      metadata_grouping <- metadata_filtered[colnames(reads_table), ]
      metadata_grouping$Group <- paste(
        metadata_grouping$Patient,
        metadata_grouping$Tumor,
        metadata_grouping$Cell_type,
        sep = "_"
      )
      
      reads_t <- t(as.matrix(reads_table))
      reads_df <- as.data.frame(reads_t)
      reads_df$Group <- metadata_grouping$Group
      
      grouped_reads <- reads_df %>%
        group_by(Group) %>%
        summarise(across(where(is.numeric), sum), .groups = "drop")
      
      grouped_reads_df <- as.data.frame(grouped_reads)
      rownames(grouped_reads_df) <- grouped_reads_df$Group
      grouped_reads_df$Group <- NULL
      
      grouped_reads_matrix <- t(as.matrix(grouped_reads_df))
      colnames(grouped_reads_matrix) <- rownames(grouped_reads_df)
      rownames(grouped_reads_matrix) <- gene_names
      
      group_parts <- strsplit(colnames(grouped_reads_matrix), "_")
      new_metadata <- data.frame(
        Group = colnames(grouped_reads_matrix),
        Patient = sapply(group_parts, `[`, 1),
        Tumor = sapply(group_parts, `[`, 2),
        Cell_type = sapply(group_parts, function(x) paste(x[3:length(x)], collapse = "_")),
        stringsAsFactors = FALSE
      )
      rownames(new_metadata) <- new_metadata$Group
      
      metadata_patient = read.csv('SraRunTable.csv')
      # colnames(metadata_patient)[colnames(metadata_patient) == "Patient.ID"] = 'Patient'
      new_metadata_2 = merge(new_metadata, metadata_patient, 'Patient')
      
      setwd(paste0(root_wd,'/data_collection'))
      # Save output
      grouped_reads_matrix = cbind(paste0("\'",gene_names), grouped_reads_matrix)
      
      write.csv(grouped_reads_matrix, "reads_table_PRJNA482529.csv", row.names = F)
      write.csv(new_metadata_2, "metadata_PRJNA482529.csv")
    }
    
  }
  
  # PRJNA490686
  {
    
    setwd(paste0(root_wd,'/data_collection/GEO_PRJNA490686'))
    
    df_merged <- read.table(gzfile("GSE119911_All_Merge_umi_tpm_gene.txt.gz"), header = TRUE, sep = "\t")
    gene_names = df_merged$Gene; sum(duplicated(gene_names))
    row.names(df_merged) = gene_names; df_merged$Gene = NULL
    metadata = data.frame(Sample = colnames(df_merged))
    metadata$Patient <- sapply(strsplit(metadata$Sample, "_"), `[`, 2)
    metadata$Tumor <- metadata$Sample
    keep = str_detect(metadata$Tumor, '_N_|_Nt_')
    metadata$Tumor[keep] = 'normal'; metadata$Tumor[!keep] = 'tumor';
    
    # identify cell type
    {
      library(Seurat)
      library(SingleR)
      library(celldex)  # for reference datasets
      
      rownames(df_merged) = gene_names
      # Step 1: Standardize gene names to uppercase for compatibility
      rownames(df_merged) <- toupper(rownames(df_merged))
      
      # Step 2: Load reference dataset
      ref <- celldex::HumanPrimaryCellAtlasData()
      rownames(ref) <- toupper(rownames(ref))  # Make reference gene names uppercase too
      
      # Optional: Check gene overlap
      cat("Number of overlapping genes:", length(intersect(rownames(ref), rownames(df_merged))), "\n")
      
      # Step 3: Create Seurat object from raw UMI counts
      seurat_obj <- CreateSeuratObject(counts = df_merged)
      
      # Step 4: Normalize and run basic processing
      seurat_obj <- NormalizeData(seurat_obj)
      seurat_obj <- FindVariableFeatures(seurat_obj)
      seurat_obj <- ScaleData(seurat_obj)
      seurat_obj <- RunPCA(seurat_obj)
      seurat_obj <- FindNeighbors(seurat_obj, dims = 1:10)
      seurat_obj <- FindClusters(seurat_obj, resolution = 0.5)
      seurat_obj <- RunUMAP(seurat_obj, dims = 1:10)
      
      # Step 5: Use SingleR to assign cell types
      singleR_results <- SingleR(
        test = GetAssayData(seurat_obj, slot = "data"),
        ref = ref,
        labels = ref$label.main
      )
      
      table(singleR_results$pruned.labels)
      
      seurat_obj$SingleR.cluster_ori <- singleR_results$pruned.labels
      p <- DimPlot(seurat_obj, group.by = "SingleR.cluster_ori", label = TRUE, repel = TRUE)+
        ggtitle("SingleR Cell Type Annotation")
      ggsave("SingleR_CellType_UMAP_ori.pdf", plot = p, width = 10, height = 6)
      
      metadata$Cell_type = singleR_results$pruned.labels
      write.csv(singleR_results, "SingleR_celltype_predictions.csv")
      # pred_cluster <- SingleR(test = GetAssayData(seurat_obj, slot = "data"),
      #                        ref = ref,
      #                        labels = ref$label.main,
      #                        clusters = seurat_obj$seurat_clusters)
      #
      # seurat_obj$SingleR.cluster <- pred_cluster$labels[seurat_obj$seurat_clusters]
      # table(seurat_obj$SingleR.cluster)
      
      # p <- DimPlot(seurat_obj, group.by = "SingleR.cluster", label = TRUE, repel = TRUE)+
      #   ggtitle("SingleR Cell Type Annotation")
      # ggsave("SingleR_CellType_UMAP.pdf", plot = p, width = 8, height = 6)
      
      #singleR_results$SingleR.cluster = pred_cluster$labels[seurat_obj$seurat_clusters]
      # singleR_results$SingleR.cluster = NULL
      #write.csv(singleR_results, "SingleR_celltype_predictions.csv")
    }
    
    # merge by patient and cell type
    {
      row.names(metadata) = metadata$Sample
      
      # remove those cell types with less than 100 cells
      {
        label_counts <- table(metadata$Cell_type)
        #labels_to_keep <- names(label_counts[label_counts >= 100])
        #metadata_filtered <- metadata[metadata$Cell_type %in% labels_to_keep, ]
        metadata_filtered <- metadata
        
        keep = colnames(df_merged) %in% row.names(metadata_filtered)
        df_merged = as.data.frame(df_merged[,keep])
        df_merged = df_merged[row.names(metadata_filtered)]
      }
      
      metadata_grouping <- metadata[colnames(df_merged), ]
      metadata_grouping$Group <- paste(
        metadata_grouping$Patient,
        metadata_grouping$Tumor,
        metadata_grouping$Cell_type,
        sep = "_"
      )
      
      reads_t <- t(as.matrix(df_merged))
      reads_df <- as.data.frame(reads_t)
      reads_df$Group <- metadata_grouping$Group
      
      grouped_reads <- reads_df %>%
        group_by(Group) %>%
        summarise(across(where(is.numeric), sum), .groups = "drop")
      
      grouped_reads_df <- as.data.frame(grouped_reads)
      rownames(grouped_reads_df) <- grouped_reads_df$Group
      grouped_reads_df$Group <- NULL
      
      grouped_reads_matrix <- t(as.matrix(grouped_reads_df))
      colnames(grouped_reads_matrix) <- rownames(grouped_reads_df)
      rownames(grouped_reads_matrix) <- gene_names
      
      group_parts <- strsplit(colnames(grouped_reads_matrix), "_")
      new_metadata <- data.frame(
        Group = colnames(grouped_reads_matrix),
        Patient = sapply(group_parts, `[`, 1),
        Tumor = sapply(group_parts, `[`, 2),
        Cell_type = sapply(group_parts, function(x) paste(x[3:length(x)], collapse = "_")),
        stringsAsFactors = FALSE
      )
      rownames(new_metadata) <- new_metadata$Group
      
      #metadata_patient = read.csv('SraRunTable.csv')
      # colnames(metadata_patient)[colnames(metadata_patient) == "Patient.ID"] = 'Patient'
      #new_metadata_2 = merge(new_metadata, metadata_patient, 'Patient')
      
      setwd(paste0(root_wd,'/data_collection'))
      # Save output
      grouped_reads_matrix = cbind(paste0("\'",gene_names), grouped_reads_matrix)
      write.csv(grouped_reads_matrix, "reads_table_PRJNA490686.csv", row.names = F)
      write.csv(new_metadata, "metadata_PRJNA490686.csv")
    }
  }
  
}

##### pre-treatment #######
setwd(root_wd)
# refine the metadata & merge all reads
{
  library(readxl)
  metadata_all = read_excel("metadata_all.xlsx", sheet = 1)
  setwd(paste0(root_wd,'/data_collection'))
  
  # refine the metadata
  {
    metadata_all <- metadata_all %>%
      mutate(Sex = case_when(
        str_to_lower(Sex) %in% c("female", "f") ~ "Female",
        str_to_lower(Sex) %in% c("male", "m")   ~ "Male",
        TRUE                                    ~ Sex  # keep original if no match
      ))
    
    metadata_all <- metadata_all %>%
      mutate(Smoker = case_when(
        str_to_lower(Smoker) %in% c("cur", "y") ~ "Current smoker",
        str_to_lower(Smoker) %in% c("ex", "former", "former smoker") ~ "Former smoker",
        str_to_lower(Smoker) %in% c("n", "never", "non-smoker") ~ "Not current smoker",
        TRUE ~ Smoker  # keep original if no match
      ))
    
    colnames(metadata_all)[colnames(metadata_all) == 'STAGE'] = 'Stage'
    metadata_all$Stage_2 = metadata_all$Stage
    metadata_all$Stage_2[!metadata_all$Stage_2 %in% c('IA','IB')] = 'NA'
    
    metadata_all <- metadata_all %>%
      mutate(Stage = case_when(
        str_to_lower(Stage) %in% c("i", "ia", "ib", "ia3") ~ "I",
        str_to_lower(Stage) %in% c("ii", "iia", "iia-b", 'iib') ~ "II",
        str_to_lower(Stage) %in% c("iii", "iiia") ~ "III",
        TRUE ~ Stage  # keep original if no match
      ))
  }
  
  # merge and reads table
  {
    library(dplyr)
    # List all CSV files with the pattern
    file_list <- list.files(pattern = "^reads_table_.*\\.csv$")
    
    # Read files without setting row.names, and keep gene names as a column
    reads_tables <- lapply(file_list, function(file) {
      df <- read.csv(file, check.names = FALSE)
      colnames(df)[1] <- "Gene"  # Ensure the first column is named "Gene"
      
      # convert ensembl to gene official gene symbol
      if (sum(str_detect(df$Gene, 'ENSG')) > 100) {
        library(biomaRt)
        
        # Connect to Ensembl (use "hsapiens_gene_ensembl" for human)
        mart <- useMart("ensembl", dataset = "hsapiens_gene_ensembl")
        
        # Your input vector
        ensembl_ids <- df$Gene
        
        # Remove version numbers (e.g., .14)
        ensembl_ids_clean <- sub("\\.\\d+$", "", ensembl_ids)
        
        # Query to get gene symbols
        results <- getBM(
          attributes = c("ensembl_gene_id", "hgnc_symbol"),
          filters = "ensembl_gene_id",
          values = ensembl_ids_clean,
          mart = mart
        )
        
        df$Gene = str_remove_all(df$Gene, "\\..*")
        
        library(dplyr)
        df <- df %>%
          mutate(ensembl_gene_id = sub("\\.\\d+$", "", Gene))
        
        # 2. Remove duplicates in results (keep first match per Ensembl ID)
        results_unique <- results %>%
          distinct(ensembl_gene_id, .keep_all = TRUE)
        
        # 3. Join and replace Gene
        df <- df %>%
          left_join(results_unique, by = "ensembl_gene_id") %>%
          mutate(Gene = ifelse(!is.na(hgnc_symbol), hgnc_symbol, Gene)) %>%
          dplyr::select(-ensembl_gene_id, -hgnc_symbol)
        
        df = df[df$Gene != '' & !str_detect(df$Gene, 'ENSG'),]
      }
      
      df$Gene = str_remove_all(df$Gene, "'|\\\\|`")
      df$Gene = str_remove_all(df$Gene, "-.*")
      
      library(data.table)
      # Convert to data.table
      dt <- as.data.table(df)
      # Group by Gene and sum across all other columns
      df <- dt[, lapply(.SD, sum, na.rm = TRUE), by = Gene]
      
      return(df)
    })
    
    # merge all reads table
    merged_reads_table <- Reduce(function(x, y) {
      merge(x, y, by = "Gene", all = TRUE)
    }, reads_tables)
    
    # Replace NAs with 0 if needed and others
    merged_reads_table[is.na(merged_reads_table)] <- 0
    Gene = merged_reads_table$Gene
    merged_reads_table[-1] <- lapply(merged_reads_table[-1], function(x) as.numeric(as.character(x)))
    merged_reads_table$Gene = Gene
    merged_reads_table[is.na(merged_reads_table)] <- 0
    
    # Set Gene as rownames and remove it as a column
    merged_reads_table <- as.data.frame(merged_reads_table)
    merged_reads_table$Gene = paste0("'",merged_reads_table$Gene)
    
    rm(reads_tables, dt)
  }
  
}

# re-categorize cell types, 
# filter out samples with low-quality or do not have paired samples
# merge reads by participant
# merge reads by cell type & remove cell types with less than 10 samples
{
  setwd(root_wd)
  library(readxl)
  setwd(paste0(root_wd,'/data_collection'))
  
  merged_reads_table$Gene = str_remove_all(merged_reads_table$Gene, "'")
  row.names(merged_reads_table) = merged_reads_table$Gene; merged_reads_table$Gene = NULL
  sum(merged_reads_table <0)
  #metadata_all$Sample_name = str_replace_all(metadata_all$Sample_name, '-','\\.')
  
  x = colnames(merged_reads_table)[!colnames(merged_reads_table) %in% metadata_all$Sample_name]
  merged_reads_table = merged_reads_table[,colnames(merged_reads_table) %in% metadata_all$Sample_name]
  metadata_all = metadata_all[metadata_all$Sample_name %in% colnames(merged_reads_table),]
  metadata_all = metadata_all[!duplicated(metadata_all$Sample_name),]
  merged_reads_table = merged_reads_table[metadata_all$Sample_name]
  
  keep = rowSums(merged_reads_table > 0) > (ncol(merged_reads_table) * 0.10); sum(keep)  # genes detected in at least 10% of samples
  merged_reads_table = merged_reads_table[keep,]
  merged_reads_table = merged_reads_table[metadata_all$Sample_name]
  
  table(metadata_all$Tissue)
  metadata_all$individual = paste0(metadata_all$BioProject,"_", metadata_all$individual)
  
  # re-catergorize cell types
  {
    x = as.data.frame(table(metadata_all$Cell_type))
    write.csv(x,'temp.csv')
    
    library(dplyr)
    
    simplified_map <- c(
      "Astrocyte" = "Neural cells",
      "Neurons" = "Neural cells",
      "Neuroepithelial_cell" = "Neural cells",
      "B lymphocytes" = "B cells",
      "B_cell" = "B cells",
      "Pre-B_cell_CD34-" = "B cells",
      "Pro-B_cell_CD34+" = "B cells",
      "T_cells" = "T cells",
      "CD4+CD25high cells" = "T cells",
      "CD4+CD25int cells" = "T cells",
      "CD4+CD25low cells" = "T cells",
      "CD8+ cytotoxic T cells" = "T cells",
      "T/NK cells" = "T/NK cells",
      "NK_cell" = "NK cells",
      "Monocyte" = "Myeloid cells",
      "Macrophage" = "Myeloid cells",
      "Myeloid cells" = "Myeloid cells",
      "Myelocyte" = "Myeloid cells",
      "Pro-Myelocyte" = "Myeloid cells",
      "Neutrophils" = "Neutrophils",
      "CD11b+CD33-,neutrophils (Neu)" = "Neutrophils",
      "CD11b+CD33+,immature monocytic myeloid cells (IMMCs)" = "Immature myeloid cells",
      "DC" = "Dendritic cells",
      "Epithelial cells" = "Epithelial cells",
      "Epithelial_cells" = "Epithelial cells",
      "Epicam+CD11b-,epithelial cells (Epi)" = "Epithelial cells",
      "Keratinocytes" = "Epithelial cells",
      "Endothelial cells" = "Endothelial cells",
      "Endothelial_cells" = "Endothelial cells",
      "Fibroblasts" = "Fibroblasts",
      "Smooth_muscle_cells" = "Muscle cells",
      "Hepatocytes" = "Liver cells",
      "Embryonic_stem_cells" = "Stem cells",
      "iPS_cells" = "Stem cells",
      "HSC_-G-CSF" = "Hematopoietic stem cells",
      "HSC_CD34+" = "Hematopoietic stem cells",
      "Tissue_stem_cells" = "Hematopoietic stem cells",
      "CMP" = "Progenitor cells",
      "GMP" = "Progenitor cells",
      "MEP" = "Progenitor cells",
      "BM" = "Progenitor cells",
      "BM & Prog." = "Progenitor cells",
      "MSC" = "Mesenchymal stem cells",
      "Erythroblast" = "Erythroid lineage",
      "MAST cells" = "Mast cells",
      "Chondrocytes" = "Cartilage cells",
      "Gametocytes" = "Germline cells",
      "NA" = "Unknown"
    )
    
    # Apply the mapping to your dataframe
    metadata_all <- metadata_all %>%
      mutate(Cell_type_simplified = recode(Cell_type, !!!simplified_map))
    
    metadata_all$Cell_type = metadata_all$Cell_type_simplified; metadata_all$Cell_type_simplified = NULL
    metadata_all$Cell_type[metadata_all$BioProject %in% c("PRJNA283843", 'PRJNA227275','PRJNA719412', 'PRJNA720621', 'PRJNA1114883')] = 'Mixed'
    x = as.data.frame(table(metadata_all$Cell_type))
  }
  
  # merger reads with the same cell type and tumor status
  {
    library(dplyr)
    
    # Step 1: Create Group_ID in metadata
    metadata_all <- metadata_all %>%
      mutate(Group_ID = paste(individual, Tissue, Cell_type, sep = "_"))
    
    # Step 2: Transpose merged_reads_table: samples become rows
    reads_long <- as.data.frame(t(merged_reads_table))
    reads_long$Sample_name <- rownames(reads_long)
    
    # Step 3: Join metadata to assign Group_ID to each sample
    reads_long_joined <- reads_long %>%
      left_join(metadata_all[, c("Sample_name", "Group_ID")], by = "Sample_name")
    
    # Step 4: Group by Group_ID and sum gene counts
    merged_by_group <- reads_long_joined %>%
      dplyr::select(-Sample_name) %>%
      group_by(Group_ID) %>%
      summarise(across(everything(), sum, na.rm = TRUE), .groups = "drop") %>%
      as.data.frame()
    
    # Step 5: Transpose back: genes in rows
    rownames(merged_by_group) <- merged_by_group$Group_ID
    merged_by_group <- merged_by_group[, -1]
    merged_reads_table <- as.data.frame(t(merged_by_group))
    
    # Step 6: Create new metadata for the merged groups
    metadata_all = metadata_all[!duplicated(metadata_all$Group_ID),]
    merged_reads_table = merged_reads_table[metadata_all$Group_ID]
    metadata_all$Sample_name = metadata_all$Group_ID; metadata_all$Group_ID = NULL
  }
  
  # remove unpaired samples
  {
    # Step 1: Identify individual + Cell_type combinations with both Tumor and Normal
    paired_individuals <- metadata_all %>%
      group_by(individual, Cell_type) %>%
      summarise(has_tumor = any(Tissue == "Tumor"),
                has_normal = any(Tissue == "Normal"),
                .groups = "drop") %>%
      filter(has_tumor & has_normal)
    write.csv(paired_individuals, 'paired_individuals.csv', row.names = F)
    
    # Step 2: Keep only matching samples in metadata_all
    metadata_all <- metadata_all %>%
      semi_join(paired_individuals, by = c("individual", "Cell_type"))
    
    merged_reads_table = merged_reads_table[,colnames(merged_reads_table) %in% metadata_all$Sample_name]
    merged_reads_table = merged_reads_table[metadata_all$Sample_name]
    
    reads_table_all = merged_reads_table
  }
  
  # merger reads with the same participant and tumor status
  {
    library(dplyr)
    
    # Step 1: Create Group_ID in metadata
    metadata_all_participant <- metadata_all %>%
      mutate(Group_ID = paste(individual, Tissue, sep = "_"))
    
    # Step 2: Transpose merged_reads_table: samples become rows
    reads_long <- as.data.frame(t(merged_reads_table))
    reads_long$Sample_name <- rownames(reads_long)
    
    # Step 3: Join metadata to assign Group_ID to each sample
    reads_long_joined <- reads_long %>%
      left_join(metadata_all_participant[, c("Sample_name", "Group_ID")], by = "Sample_name")
    
    # Step 4: Group by Group_ID and sum gene counts
    merged_by_group <- reads_long_joined %>%
      dplyr::select(-Sample_name) %>%
      group_by(Group_ID) %>%
      summarise(across(everything(), sum, na.rm = TRUE), .groups = "drop") %>%
      as.data.frame()
    
    # Step 5: Transpose back: genes in rows
    rownames(merged_by_group) <- merged_by_group$Group_ID
    merged_by_group <- merged_by_group[, -1]
    merged_reads_table <- as.data.frame(t(merged_by_group))
    
    # Step 6: Create new metadata for the merged groups
    metadata_all_participant = metadata_all_participant[!duplicated(metadata_all_participant$Group_ID),]
    merged_reads_table = merged_reads_table[metadata_all_participant$Group_ID]
    reads_table_all_participant = merged_reads_table
    metadata_all_participant$Sample_name = metadata_all_participant$Group_ID; metadata_all_participant$Group_ID = NULL
    reads_table_all_participant = reads_table_all_participant[metadata_all_participant$Sample_name]
    
    ### keep = !metadata_all_participant$BioProject %in% c("PRJNA387726") # PRJNA387726 only has T-cells and removed
    ### reads_table_all_participant = reads_table_all_participant[,keep]; metadata_all_participant = metadata_all_participant[keep,]
    metadata_all_participant$Cell_type = NULL
  }
  
  rm(ensembl, metadata, merged_reads_table, result,x, Gene, file_list, keep, paired_individuals, reads_long_joined, reads_long, merged_by_group)
  
  # prepare data for single cell sequencing data
  {
    keep = metadata_all$BioProject %in% c("PRJNA545296", "PRJNA387726", "PRJNA482529", "PRJNA490686")
    metadata_all = metadata_all[keep,]
    reads_table_all = reads_table_all[,keep]
  }
  
  # remove cell types with less than 10 samples
  label_counts <- table(metadata_all$Cell_type)
  labels_to_keep <- names(label_counts[label_counts >= 10])
  keep = metadata_all$Cell_type %in% labels_to_keep; sum(keep)
  metadata_all <- metadata_all[keep, ]; reads_table_all = reads_table_all[,keep]
  
  metadata_all <- metadata_all %>%
    arrange(individual, Cell_type, Tissue)
  reads_table_all = reads_table_all[metadata_all$Sample_name]
  
  reads_table_all_single_cell = reads_table_all; metadata_all_single_cell = metadata_all
  
  rm(keep, label_counts, labels_to_keep, simplified_map, reads_table_all, metadata_all)
  
  colnames(metadata_all_participant)[colnames(metadata_all_participant) == 'AGE'] = 'Age'
  colnames(metadata_all_participant)[colnames(metadata_all_participant) == 'Disease'] = 'Lung_cancer_type'
  colnames(metadata_all_participant)[colnames(metadata_all_participant) == 'individual'] = 'Participant_ID'
  colnames(metadata_all_participant)[colnames(metadata_all_participant) == 'Sample_name'] = 'Sample_ID'
  colnames(metadata_all_participant)[colnames(metadata_all_participant) == 'treatment'] = 'Treatment'
  colnames(metadata_all_participant)[colnames(metadata_all_participant) == 'Stage_2'] = 'Stage_I'
  metadata_all_participant$Cell_type = NULL
  
  colnames(metadata_all_single_cell)[colnames(metadata_all_single_cell) == 'AGE'] = 'Age'
  colnames(metadata_all_single_cell)[colnames(metadata_all_single_cell) == 'Disease'] = 'Lung_cancer_type'
  colnames(metadata_all_single_cell)[colnames(metadata_all_single_cell) == 'individual'] = 'Participant_ID'
  colnames(metadata_all_single_cell)[colnames(metadata_all_single_cell) == 'Sample_name'] = 'Sample_ID'
  colnames(metadata_all_single_cell)[colnames(metadata_all_single_cell) == 'treatment'] = 'Treatment'
  colnames(metadata_all_single_cell)[colnames(metadata_all_single_cell) == 'Stage_2'] = 'Stage_I'
  
  metadata_all_participant[metadata_all_participant == 'NA'] = NA
  metadata_all_single_cell[metadata_all_single_cell == 'NA'] = NA
  metadata_all_single_cell$Run = NULL
  
  metadata_all_participant$Run = NULL; metadata_all_participant$Cell_type = NULL
  metadata_all_participant = as.data.frame(metadata_all_participant)
  save.image("save1_get_reads_table_metadata.RData")
}




##### add additional datasets #####
{
  setwd(paste0(root_wd))
  load("save1_get_reads_table_metadata.RData")
}

# add additional datasets from TCGA
{
  # TCGA LUAD
  {
    load("TCGA_LUAD.RData")
    metadata_case_PA$Tissue = 'Tumor'; metadata_control_PA$Tissue = 'Normal'
    colnames(reads_table_mRNA_case_PA) = paste0(colnames(reads_table_mRNA_case_PA), '_tumor')
    colnames(reads_table_mRNA_control_PA) = paste0(colnames(reads_table_mRNA_control_PA), '_normal')
    metadata_case_PA$Sample_ID = paste0(metadata_case_PA$PATIENT_ID, '_tumor')
    metadata_control_PA$Sample_ID = paste0(metadata_control_PA$PATIENT_ID, '_normal')
    
    keep = metadata_case_PA$PATIENT_ID[metadata_case_PA$PATIENT_ID %in% metadata_control_PA$PATIENT_ID]
    keep_2 = metadata_case_PA$PATIENT_ID %in% keep
    reads_table_mRNA_case_PA = reads_table_mRNA_case_PA[,keep_2]; metadata_case_PA = metadata_case_PA[keep_2,]
    
    keep_2 = metadata_control_PA$PATIENT_ID %in% keep
    reads_table_mRNA_control_PA = reads_table_mRNA_control_PA[,keep_2]; metadata_control_PA = metadata_control_PA[keep_2,]
    
    metadata = rbind(metadata_control_PA, metadata_case_PA)
    
    write.csv(metadata_all_participant, 'metadata_all_participant_v1.csv')
    write.csv(metadata, 'metadata.csv')
    
    # merge reads table
    {
      library(dplyr)
      library(tibble)
      library(purrr)
      
      # helper function
      prep <- function(df){
        df2 <- as.data.frame(df)
        if (!"Gene" %in% colnames(df2)) {
          df2 <- rownames_to_column(df2, var = "Gene")
        }
        return(df2)
      }
      
      df1 <- prep(reads_table_all_participant)
      df2 <- prep(reads_table_mRNA_case_PA)
      df3 <- prep(reads_table_mRNA_control_PA)
      
      merged <- Reduce(function(x, y) merge(x, y, by = "Gene", all = TRUE),
                       list(df1, df2, df3))
      merged[is.na(merged)] <- 0
      merged_matrix <- as.data.frame(merged)
      row.names(merged_matrix) = merged_matrix$Gene; merged_matrix$Gene = NULL
      
      reads_table_all_participant = merged_matrix
    }
  }
  
  # GSE32863
  {
    metadata_all_participant = read.csv('metadata_all_participant_v4.csv')
    
    setwd(paste0(root_wd,'/data_collection'))
    data <- read.table(gzfile("GSE32863_non-normalized.txt.gz"), header = TRUE, sep = "\t")
    
    # convert HumanWG-6 ID into gene symbol
    {
      # install.packages("BiocManager"); BiocManager::install("GEOquery")
      library(GEOquery)
      library(dplyr)
      library(tidyr)
      
      # 1) download platform annotation (one-time)
      gpl <- getGEO("GPL6884")         # HumanWG-6 v3 (check platform accession if different)
      gpl_tab <- Table(gpl)
      
      # Inspect columns to find the probe ID and symbol columns
      colnames(gpl_tab)
      # Typical useful columns: ID, SYMBOL, Gene_Symbol, RefSeq_ID, GenBank, Definition
      
      library(dplyr)
      
      data_annot <- data %>%
        left_join(dplyr::select(gpl_tab, ID, Symbol),
                  by = c("ID_REF" = "ID"))
      
      data$ID_REF = data_annot$Symbol
      
      library(data.table)
      dt <- as.data.table(data)
      data_merged <- dt[, lapply(.SD, sum, na.rm = TRUE), by = ID_REF]
      data_merged = data_merged[data_merged$ID_REF != "",]
      sum(colnames(data_merged) %in% metadata_all_participant$Sample_ID)
      y = data_merged$ID_REF
      
      data_merged = as.data.frame(data_merged)
      row.names(data_merged) = data_merged$ID_REF
      data_merged$ID_REF = NULL
      
      keep = colnames(data_merged) %in% metadata_all_participant$Sample_ID; sum(keep)
      data_merged = data_merged[,keep]
      
      # merge reads table
      {
        library(dplyr)
        library(tibble)
        library(purrr)
        
        # helper function
        prep <- function(df){
          df2 <- as.data.frame(df)
          if (!"Gene" %in% colnames(df2)) {
            df2 <- rownames_to_column(df2, var = "Gene")
          }
          return(df2)
        }
        
        df1 <- prep(reads_table_all_participant)
        df2 <- prep(data_merged)
        
        merged <- Reduce(function(x, y) merge(x, y, by = "Gene", all = TRUE),
                         list(df1, df2))
        merged[is.na(merged)] <- 0
        merged_matrix <- as.data.frame(merged)
        row.names(merged_matrix) = merged_matrix$Gene; merged_matrix$Gene = NULL
        
        sum(metadata_all_participant$Sample_ID %in% colnames(merged_matrix))
        reads_table_all_participant = merged_matrix
        
        metadata_all_participant = metadata_all_participant[metadata_all_participant$Sample_ID %in% colnames(merged_matrix),]
        reads_table_all_participant = reads_table_all_participant[metadata_all_participant$Sample_ID]
      }
      summary(colSums(reads_table_all_participant))
    }
    
  }
  
  # GSE81089
  {
    setwd(paste0(root_wd))
    metadata_all_participant = read.csv('metadata_all_participant_v4.csv')
    
    setwd(paste0(root_wd,'/data_collection'))
    data <- read.table(gzfile("GSE81089_readcounts_featurecounts.tsv.gz"), header = TRUE, sep = "\t")
    
    # convert Ensembl Gene ID into gene symbol
    {
      library(biomaRt)
      
      # connect to Ensembl
      mart <- useMart("ensembl", dataset = "hsapiens_gene_ensembl")
      
      # example list of Ensembl IDs
      ensembl_ids <- data$Ensembl_gene_id
      
      # map to gene symbols
      mapping <- getBM(
        attributes = c("ensembl_gene_id", "hgnc_symbol"),
        filters = "ensembl_gene_id",
        values = ensembl_ids,
        mart = mart
      )
      
      data = data[data$Ensembl_gene_id %in% mapping$ensembl_gene_id,]
      mapping = mapping[mapping$ensembl_gene_id %in% data$Ensembl_gene_id,]
      mapping = mapping[!duplicated(mapping$ensembl_gene_id),]
      
      mapping = mapping[match(data$Ensembl_gene_id, mapping$ensembl_gene_id),]
      data$Ensembl_gene_id = mapping$hgnc_symbol
      x = data$Ensembl_gene_id
      
      library(data.table)
      dt <- as.data.table(data)
      data_merged <- dt[, lapply(.SD, sum, na.rm = TRUE), by = Ensembl_gene_id]
      data_merged = data_merged[data_merged$Ensembl_gene_id != "",]
      sum(colnames(data_merged) %in% metadata_all_participant$Sample_ID)
      y = data_merged$Ensembl_gene_id
      
      data_merged = as.data.frame(data_merged)
      row.names(data_merged) = data_merged$Ensembl_gene_id
      data_merged$Ensembl_gene_id = NULL
      
      keep = colnames(data_merged) %in% metadata_all_participant$Sample_ID; sum(keep)
      data_merged = data_merged[,keep]
      
      # merge reads table
      {
        library(dplyr)
        library(tibble)
        library(purrr)
        
        # helper function
        prep <- function(df){
          df2 <- as.data.frame(df)
          if (!"Gene" %in% colnames(df2)) {
            df2 <- rownames_to_column(df2, var = "Gene")
          }
          return(df2)
        }
        
        df1 <- prep(reads_table_all_participant)
        df2 <- prep(data_merged)
        
        merged <- Reduce(function(x, y) merge(x, y, by = "Gene", all = TRUE),
                         list(df1, df2))
        merged[is.na(merged)] <- 0
        merged_matrix <- as.data.frame(merged)
        row.names(merged_matrix) = merged_matrix$Gene; merged_matrix$Gene = NULL
        
        sum(metadata_all_participant$Sample_ID %in% colnames(merged_matrix))
        reads_table_all_participant = merged_matrix
        
        metadata_all_participant = metadata_all_participant[metadata_all_participant$Sample_ID %in% colnames(merged_matrix),]
        reads_table_all_participant = reads_table_all_participant[metadata_all_participant$Sample_ID]
      }
      
    }
    summary(colSums(reads_table_all_participant))
  }
  
  # GSE101929
  {
    setwd(paste0(root_wd))
    metadata_all_participant = read.csv('metadata_all_participant_v4.csv')
    
    setwd(paste0(root_wd,'/data_collection/GSE101929_RAW/'))
    
    # get reads table
    {
      library(oligo)
      
      # Set folder containing CEL.gz files
      cel_files <- list.files(paste0(root_wd,'/data_collection/GSE101929_RAW/'),
                              pattern = "\\.CEL.gz$", full.names = TRUE, ignore.case = TRUE)
      
      # Read all CEL.gz files
      raw_data <- read.celfiles(cel_files)
      
      # Normalize (RMA = Robust Multi-array Average)
      eset <- rma(raw_data)
      
      # Extract expression matrix
      expr_matrix <- exprs(eset)
      
      # Convert to dataframe
      expr_df <- as.data.frame(expr_matrix)
      
      # Check dimensions
      dim(expr_df)   # rows = probes/genes, cols = samples
      head(expr_df[,1:5])
      
    }
    
    # convert to gene symbol & merge rows with the same names
    {
      library(hgu133plus2.db)
      library(AnnotationDbi)
      
      # Suppose your expression matrix is expr_df
      probe_ids <- rownames(expr_df)
      
      # Map probes to gene symbols
      gene_symbols <- mapIds(
        hgu133plus2.db,
        keys = probe_ids,
        column = "SYMBOL",
        keytype = "PROBEID",
        multiVals = "first"
      )
      
      # Add gene symbols as a new column
      expr_df$GeneSymbol <- gene_symbols
    }
    
    # merge rows
    {
      library(data.table)
      dt <- as.data.table(expr_df)
      data_merged <- dt[, lapply(.SD, sum, na.rm = TRUE), by = GeneSymbol]
      data_merged = data_merged[data_merged$GeneSymbol != "",]
      sum(colnames(data_merged) %in% metadata_all_participant$Sample_ID)
      y = data_merged$GeneSymbol
      
      data_merged = as.data.frame(data_merged)
      row.names(data_merged) = data_merged$GeneSymbol
      data_merged$GeneSymbol = NULL
      
      ID = colnames(data_merged)
      ID = str_remove_all(ID, '_.*')
      colnames(data_merged) = ID
      
      keep = colnames(data_merged) %in% metadata_all_participant$Sample_ID; sum(keep)
      data_merged = data_merged[,keep]
    }
    
    # merge reads table
    {
      library(dplyr)
      library(tibble)
      library(purrr)
      
      # helper function
      prep <- function(df){
        df2 <- as.data.frame(df)
        if (!"Gene" %in% colnames(df2)) {
          df2 <- rownames_to_column(df2, var = "Gene")
        }
        return(df2)
      }
      
      df1 <- prep(reads_table_all_participant)
      df2 <- prep(data_merged)
      
      merged <- Reduce(function(x, y) merge(x, y, by = "Gene", all = TRUE),
                       list(df1, df2))
      merged[is.na(merged)] <- 0
      merged_matrix <- as.data.frame(merged)
      row.names(merged_matrix) = merged_matrix$Gene; merged_matrix$Gene = NULL
      
      sum(metadata_all_participant$Sample_ID %in% colnames(merged_matrix))
      reads_table_all_participant = merged_matrix
      
      metadata_all_participant = metadata_all_participant[metadata_all_participant$Sample_ID %in% colnames(merged_matrix),]
      reads_table_all_participant = reads_table_all_participant[metadata_all_participant$Sample_ID]
    }
    
    summary(colSums(reads_table_all_participant))
  }
  
  # additional alignment
  {
    reads_table_all_participant = reads_table_all_participant[,colnames(reads_table_all_participant) %in% metadata_all_participant$Sample_ID]
    metadata_all_participant = metadata_all_participant[metadata_all_participant$Sample_ID %in% colnames(reads_table_all_participant),]
    reads_table_all_participant = reads_table_all_participant[metadata_all_participant$Sample_ID]
    
    sum(rowSums(reads_table_all_participant == 0) < ncol(reads_table_all_participant) /1.5)
    reads_table_all_participant = reads_table_all_participant[rowSums(reads_table_all_participant == 0) < ncol(reads_table_all_participant) /1.5,]
    
    # Check which columns are all integers
    sapply(reads_table_all_participant, function(col) all(floor(col) == col & !is.na(col)))
    sum(sapply(reads_table_all_participant, function(col) all(floor(col) == col & !is.na(col))))
    x = reads_table_all_participant[,!sapply(reads_table_all_participant, function(col) all(floor(col) == col & !is.na(col)))]
    apply(x, 2, max, na.rm = TRUE) < 1000
    x = x[,apply(x, 2, max, na.rm = TRUE) < 1000]
    
    # convert CEL data into a pseudo reads
    {
      # expr_gene = your gene-level expression matrix (rows = genes, columns = samples)
      expr_gene_mat <- as.data.frame(x)  # ensure it’s a dataframe
      
      total_reads <- 10000000  # total reads per sample
      
      # Ensure numeric matrix
      expr_gene_numeric <- as.matrix(expr_gene_mat)
      
      # Scale each column to sum = total_reads
      expr_counts <- sweep(expr_gene_numeric, 2, colSums(expr_gene_numeric), FUN = "/") * total_reads
      expr_counts = as.data.frame(expr_counts)
      
      reads_table_all_participant = reads_table_all_participant[,!colnames(reads_table_all_participant) %in% colnames(expr_counts)]
      reads_table_all_participant = cbind(reads_table_all_participant, expr_counts)
      
      metadata_all_participant = metadata_all_participant[order(metadata_all_participant$Participant_ID),]
      metadata_all_participant = metadata_all_participant[order(metadata_all_participant$BioProject),]
      reads_table_all_participant = reads_table_all_participant[metadata_all_participant$Sample_ID] 
    }
    row.names(metadata_all_participant) = metadata_all_participant$Sample_ID
    
    x = as.data.frame(table(metadata_all_participant$Participant_ID))
    metadata_all_participant = metadata_all_participant[metadata_all_participant$Participant_ID %in% x$Var1[x$Freq ==2],]
    reads_table_all_participant = reads_table_all_participant[,colnames(reads_table_all_participant) %in% metadata_all_participant$Sample_ID]
    sum(colnames(reads_table_all_participant) != metadata_all_participant$Sample_ID)
    
    summary(colSums(reads_table_all_participant))
    summary(rowSums(reads_table_all_participant))
  }
  
  # remove useless variables
  {
    # define objects you want to keep
    objs_keep <- c(
      "reads_table_all_participant",
      "metadata_all_participant",
      "reads_table_all_single_cell",
      "metadata_all_single_cell",
      "root_wd"
    )
    
    # get all objects in the environment
    all_objs <- ls(envir = .GlobalEnv)
    
    # identify functions so they won't be deleted
    fun_objs <- all_objs[sapply(all_objs, function(x) is.function(get(x)))]
    
    # final list to keep: the 4 data objects + all functions
    objs_keep <- c(objs_keep, fun_objs)
    
    # remove everything else
    rm(list = setdiff(all_objs, objs_keep), envir = .GlobalEnv)
  }
  
}
save.image("save2_reads_table_metadata_collected.RData")

##### reads and metadata profile pre-processing #################
load("save2_reads_table_metadata_collected.RData")
setwd(paste0(root_wd,'/results'))
{
  if (!dir.exists('overall_profiles')) {
    dir.create('overall_profiles')
  }
  setwd(paste0(root_wd,'/results/overall_profiles'))
}

# color code
{
  
  library(RColorBrewer)
  brewer_colors = c("#81AABC", "#E97991", "#8CBCA6", "#DFAD92", "#AF99C8", "#C8CF2D","#8DD3C7","#FCCDE5",
                    "#4DAF4A", "#FDB462", "#E41A1C", "#CCEBC5", "#D9D9D9", "#A65628", "#B3DE69")
  # remove one singcle cell sequencing cohorts because there are immune cells only
  {
    # keep = !metadata_all_participant$BioProject %in% c("PRJNA490686","PRJNA387726"); sum(keep)
    
    keep = !metadata_all_participant$BioProject %in% c("PRJNA387726"); sum(keep)
    metadata_all_participant = metadata_all_participant[keep,]
    reads_table_all_participant = reads_table_all_participant[,keep]
  }
  
  # colors
  {
    mycolors = list()
    for (a in 1:ncol(metadata_all_participant)) {
      data <- brewer_colors[c(1:length(unique(metadata_all_participant[!is.na(metadata_all_participant[,a]),a])))]
      names(data) <- sort(unique((metadata_all_participant[!is.na(metadata_all_participant[,a]),a])))
      mycolors[[a]] = data
    }
    names(mycolors) = colnames(metadata_all_participant)
    
    metadata = metadata_all_participant
    metadata[is.na(metadata)] = 'Unknown'
    
    mycolors_2 = list()
    for (a in 1:ncol(metadata)) {
      data <- brewer_colors[c(1:length(unique(metadata[,a])))]
      names(data) <- sort(unique((metadata[,a])))
      mycolors_2[[a]] = data
    }
    names(mycolors_2) = colnames(metadata)
    
    target_names <- c("Sex", "Smoker", "Stage_I", "Stage", "Treatment")
    
    mycolors_2[names(mycolors_2) %in% target_names] <- lapply(
      mycolors_2[names(mycolors_2) %in% target_names],
      function(vec) {
        if (length(vec) > 0) {
          vec[length(vec)] <- "grey"
        }
        return(vec)
      }
    )
    
  }
  
}


# batch effect removal, normalization of all data and check cell type annotation
{
  setwd(paste0(root_wd,'/results/overall_profiles'))
  {
    table(metadata_all_participant$BioProject)
    
    # batch effect removal 
    {
      reads_table_all_participant[] = lapply(reads_table_all_participant, function(x) as.integer(as.character(x)))
      min(reads_table_all_participant); max(reads_table_all_participant); sum(is.na(reads_table_all_participant))
      
      # test - ComBat
      {
        library(sva)
        expr_mat <- as.matrix(reads_table_all_participant)
        
        # Optional: remove genes with all zeros
        expr_mat <- expr_mat[rowSums(expr_mat) > 0, ]
        batch <- as.factor(metadata_all_participant$BioProject)
        
        # preserve biological effects
        mod <- model.matrix(~ Tissue, data = metadata_all_participant) 
        
        expr_combat <- ComBat(dat = expr_mat, 
                              batch = batch, 
                              mod = mod, 
                              par.prior = TRUE,   # empirical Bayes
                              prior.plots = FALSE)
        
        expr_combat[expr_combat <0] =0
        expr_combat = as.data.frame(expr_combat)
        expr_combat[] = lapply(expr_combat, function(x) as.integer(as.character(x)))
        
      }
      
      reads_table_all_participant_batch_rm = as.data.frame(expr_combat)
      
      summary(colSums(reads_table_all_participant_batch_rm))
      summary(rowSums(reads_table_all_participant_batch_rm))
    }
    
    # compare by t-SNE
    {
      tsne <- Rtsne(as.matrix(t(reads_table_all_participant_batch_rm)), dims = 2, perplexity=50, verbose=TRUE, max_iter = 2000)
      pic <- tsne$Y
      pic <- data.frame(pic,metadata_all_participant)
      colnames(pic)[1:2] <- c('X1','X2')
      
      ggplot(pic, aes(X1, X2,color = Tissue))  +
        geom_point(size=0.8, alpha = 0.8) + 
        scale_color_manual(values= mycolors[[2]]) +
        xlab(paste0("t-SNE1")) +
        ylab(paste0("t-SNE2"))+
        stat_ellipse(type = "t") + 
        coord_fixed()+ 
        theme(
          axis.title.x = element_text( size=7),
          axis.title.y = element_text( size=7),
          legend.text = element_text(size=7),
          legend.title = element_text(size=7),
          plot.title = element_text(hjust = 0.5, size = 7)
        ) + theme_bw()
      ggsave('t_SNE_tissue_after_batch.pdf', width=4, height=3)
      
      ggplot(pic, aes(X1, X2,color = BioProject))  +
        geom_point(size=1.5, alpha = 0.8) + 
        scale_color_manual(values= mycolors[[1]]) +
        xlab(paste0("t-SNE1")) +
        ylab(paste0("t-SNE2"))+
        stat_ellipse(type = "t") + 
        coord_fixed()+ 
        theme(
          axis.title.x = element_text( size=7),
          axis.title.y = element_text( size=7),
          legend.text = element_text(size=7),
          legend.title = element_text(size=7),
          plot.title = element_text(hjust = 0.5, size = 7)
        ) + theme_bw()
      ggsave('t_SNE_BioProject_after_batch.pdf', width=8, height=5)
      
      ggplot(pic, aes(X1, X2,color = BioProject, shape = Tissue))  +
        geom_point(size=1.5, alpha = 0.8) + 
        scale_color_manual(values= mycolors[[1]]) +
        xlab(paste0("t-SNE1")) +
        ylab(paste0("t-SNE2"))+
        coord_fixed()+ 
        theme(
          axis.title.x = element_text( size=7),
          axis.title.y = element_text( size=7),
          legend.text = element_text(size=7),
          legend.title = element_text(size=7),
          plot.title = element_text(hjust = 0.5, size = 7)
        ) + theme_bw()
      ggsave('t_SNE_BioProject_after_batch_2.pdf', width=8, height=5)
      
      
      # before
      {
        tsne <- Rtsne(as.matrix(t(expr_mat)), dims = 2, perplexity=50, verbose=TRUE, max_iter = 2000)
        pic_2 <- tsne$Y
        pic_2 <- data.frame(pic_2,metadata_all_participant)
        colnames(pic_2)[1:2] <- c('X1','X2')
        
        ggplot(pic_2, aes(X1, X2,color = Tissue))  +
          geom_point(size=1.5, alpha = 0.8) + 
          scale_color_manual(values= mycolors[[2]]) +
          xlab(paste0("t-SNE1")) +
          ylab(paste0("t-SNE2"))+
          stat_ellipse(type = "t") + 
          coord_fixed()+ 
          theme(
            axis.title.x = element_text( size=7),
            axis.title.y = element_text( size=7),
            legend.text = element_text(size=7),
            legend.title = element_text(size=7),
            plot.title = element_text(hjust = 0.5, size = 7)
          ) + theme_bw()
        ggsave('t_SNE_tissue_before_batch.pdf', width=8, height=5)
        
        ggplot(pic_2, aes(X1, X2,color = BioProject))  +
          geom_point(size=1.5, alpha = 0.8) + 
          scale_color_manual(values= mycolors[[1]]) +
          xlab(paste0("t-SNE1")) +
          ylab(paste0("t-SNE2"))+
          stat_ellipse(type = "t") + 
          coord_fixed()+ 
          theme(
            axis.title.x = element_text( size=7),
            axis.title.y = element_text( size=7),
            legend.text = element_text(size=7),
            legend.title = element_text(size=7),
            plot.title = element_text(hjust = 0.5, size = 7)
          ) + theme_bw()
        ggsave('t_SNE_BioProject_before_batch.pdf', width=8, height=5)
        
        ggplot(pic_2, aes(X1, X2,color = BioProject, shape = Tissue))  +
          geom_point(size=1.5, alpha = 0.8) + 
          scale_color_manual(values= mycolors[[1]]) +
          xlab(paste0("t-SNE1")) +
          ylab(paste0("t-SNE2"))+
          coord_fixed()+ 
          theme(
            axis.title.x = element_text( size=7),
            axis.title.y = element_text( size=7),
            legend.text = element_text(size=7),
            legend.title = element_text(size=7),
            plot.title = element_text(hjust = 0.5, size = 7)
          ) + theme_bw()
        ggsave('t_SNE_BioProject_before_batch_2.pdf', width=8, height=5)
      }
    }
    
    # compare by NMDS
    {
      # plot after
      {
        Bray_Curtis <- as.matrix(vegdist(t(expr_combat), method = "bray", binary=FALSE))
        Bray_Curtis <- as.data.frame(Bray_Curtis)
        NMDS <-
          metaMDS(Bray_Curtis,
                  distance = "bray",
                  k = 2,
                  maxit = 999, 
                  trymax = 20,
                  wascores = TRUE)
        
        mds_data <- as.data.frame(NMDS$points)
        mds_data$BioProject <- metadata_all_participant$BioProject
        mds_data$Tissue <- metadata_all_participant$Tissue
        
        ggplot(mds_data, aes(x = MDS1, y = MDS2, 
                             colour = BioProject, 
                             #shape = Tissue,    # shape by Tissue
                             fill = BioProject)) +
          geom_point(size = 1, alpha = 0.8) +
          stat_ellipse(type = "t")+
          scale_fill_manual(values = mycolors[[1]]) +
          scale_color_manual(values = mycolors[[1]]) +
          labs(title = "After Batch Correction",
               x = "NMDS1", y = "NMDS2") +
          theme_bw()
        ggsave('batch_removal_after.pdf', width = 6, height = 5)
      }
      
      # before
      {
        Bray_Curtis <- as.matrix(vegdist(t(expr_mat), method = "bray", binary=FALSE))
        Bray_Curtis <- as.data.frame(Bray_Curtis)
        NMDS <-
          metaMDS(Bray_Curtis,
                  distance = "bray",
                  k = 2,
                  maxit = 999, 
                  trymax = 20,
                  wascores = TRUE)
        
        mds_data_2 <- as.data.frame(NMDS$points)
        mds_data_2$BioProject <- metadata_all_participant$BioProject
        mds_data_2$Tissue <- metadata_all_participant$Tissue
        
        ggplot(mds_data_2, aes(x = MDS1, y = MDS2, 
                               colour = BioProject, 
                               #shape = Tissue,    # shape by Tissue
                               fill = BioProject)) +
          geom_point(size = 1, alpha = 0.8) +
          stat_ellipse(type = "t")+
          scale_fill_manual(values = mycolors[[1]]) +
          scale_color_manual(values = mycolors[[1]]) +
          labs(title = "Before Batch Correction",
               x = "NMDS1", y = "NMDS2") +
          theme_bw()
        ggsave('batch_removal_before.pdf', width = 6, height = 5)
      }
    }
  }
  
  metadata_all_participant[is.na(metadata_all_participant) | metadata_all_participant == "NA"] = NA
  metadata_all_participant[metadata_all_participant == 'Unknown'] = NA
  metadata_all_participant$X=NULL
  
  # convert all numeric values to numeric format
  {
    # Step 1: Identify columns that are numeric (or can be coerced to numeric) except for NAs
    numeric_like_cols <- sapply(metadata_all_participant, function(x) {
      all(is.na(x) | !is.na(suppressWarnings(as.numeric(x))))
    })
    # only age 
    
    # Step 2: Convert those columns to numeric
    metadata_all_participant[numeric_like_cols] <- lapply(metadata_all_participant[numeric_like_cols], function(x) as.numeric(as.character(x)))
    
    metadata_all_participant$Smoker[metadata_all_participant$Smoker == "Never_smoke"] = "Never smoke"
    metadata_all_participant$Sex[metadata_all_participant$Sex == "female"] = "Female"
    metadata_all_participant$Sex[metadata_all_participant$Sex == "male"] = "Male"
    
    colnames(metadata_all_participant)[colnames(metadata_all_participant) == "Sex"] ="Gender"
  }
  
  # metadata profiles
  {
    metadata = metadata_all_participant
    metadata[is.na(metadata)] = 'Unknown'
    metadata$Age[metadata$Age == 'Unknown'] = NA
    
    # Step 1: Identify columns that are numeric (or can be coerced to numeric) except for NAs
    numeric_like_cols <- sapply(metadata, function(x) {
      all(is.na(x) | !is.na(suppressWarnings(as.numeric(x))))
    })
    # only age 
    
    # Step 2: Convert those columns to numeric
    metadata[numeric_like_cols] <- lapply(metadata[numeric_like_cols], function(x) as.numeric(as.character(x)))
    
    
    x = colnames(metadata)
    for (a in 1:length(x)) {
      if (length(unique(metadata[,a])) <=1) {next}
      
      if (length(unique(metadata[,a])) > 15) {
        if (sum(is.numeric(metadata[,a]) & !is.na(metadata[,a])) < 15) {
          next
        } else {
          y = as.data.frame(metadata[,a])
          colnames(y) = 'aaa'
          ggplot(y, aes(x= aaa)) +
            geom_density(fill="#81AABC", color="#e9ecef", alpha=0.8) + 
            xlab(x[a]) + theme_bw() + labs(title = paste0('Case number = ', sum(!is.na(y$aaa))), y = 'Density')
          ggsave(paste0('Metadata_profile_', x[a],'.pdf'), width = 3, height = 2)
        }
      } else {
        data <- as.data.frame(table(metadata[,a]))
        data = data[order(data$Var1),]
        ggplot(data, aes(x="", y=Freq, fill=Var1)) +
          geom_bar(stat="identity", width=1, color="white") + 
          coord_polar("y", start=0) +
          theme_void() + 
          scale_fill_manual(values= mycolors_2[[a]], name = paste0(x[a])) 
        ggsave(paste0('Metadata_profile_', x[a],'.pdf'), width = 6, height = 4)
      }
    }
  }
  
  # remove useless variables
  {
    # define objects you want to keep
    objs_keep <- c(
      "reads_table_all_participant",
      "reads_table_all_participant_batch_rm",
      "metadata_all_participant",
      "reads_table_all_single_cell",
      "metadata_all_single_cell",
      "root_wd", "pic", "mycolors","mycolors_2"
    )
    
    # get all objects in the environment
    all_objs <- ls(envir = .GlobalEnv)
    
    # identify functions so they won't be deleted
    fun_objs <- all_objs[sapply(all_objs, function(x) is.function(get(x)))]
    
    # final list to keep: the 4 data objects + all functions
    objs_keep <- c(objs_keep, fun_objs)
    
    # remove everything else
    rm(list = setdiff(all_objs, objs_keep), envir = .GlobalEnv)
  }
  
}
save.image("save3_after_batch_effect_removal.RData")

# table
{
  metadata = metadata_all_participant
  metadata[is.na(metadata)] = 'Unknown'
  metadata$Age[metadata$Age == 'Unknown'] = NA
  metadata$Age = as.numeric(as.character(metadata$Age))
  
  subset_df <- metadata
  subset_df <- metadata %>%
    select(BioProject, Tissue, Age, Gender, Smoker, Stage, Treatment, Lung_cancer_type)
  
  str(subset_df)
  
  # Helper function to check if a vector is numeric-like (only digits, "-", ".", NA allowed)
  is_numeric_like <- function(x) {
    # Remove NA first
    x_no_na <- x[!is.na(x)]
    # Return TRUE if all values match pattern for numbers
    all(grepl("^[-]?[0-9]*\\.?[0-9]+$", x_no_na))
  }
  
  subset_df <- subset_df %>%
    mutate(across(where(is.factor), as.character)) %>% 
    mutate(across(where(is.character), ~ if(is_numeric_like(.x)) as.numeric(.x) else .x))
  
  str(subset_df)
  
  library(gtsummary)
  library(sass)
  vars_continuous <- c("Age")
  
  vars_categorical <- setdiff(names(subset_df), vars_continuous)
  
  subset_df <- subset_df %>%
    mutate(across(where(is.character), ~ gsub("_", " ", .)))
  
  vars_categorical = vars_categorical[vars_categorical != "Tissue"]
  
  tbl_summary(
    data = subset_df,
    by = Tissue,
    include = c(vars_categorical, vars_continuous),
    type = list(
      all_of(vars_categorical) ~ "categorical",
      all_of(vars_continuous) ~ "continuous"
    ),
    statistic = list(
      all_continuous() ~ "{mean} ({sd})",
      all_categorical() ~ "{n} ({p}%)"
    )
  ) 
  
}

# Adonis marginal
{
  metadata = metadata_all_participant[, !colnames(metadata_all_participant) %in% c('Participant_ID', 'Sample_ID')]
  reads_table = reads_table_all_participant_batch_rm
  
  metadata$Age_group <- with(metadata, ifelse(
    is.na(Age), NA,
    ifelse(Age < 55, "Low",
           ifelse(Age <= 69, "Medium", "High"))
  ))
  
  # Optional: Convert to factor with defined order
  metadata$Age_group <- factor(metadata$Age_group, levels = c("Low", "Medium", "High"))
  metadata$Age = metadata$Age_group; metadata$Age_group = NULL
  
  metadata[] <- lapply(metadata, function(x) {
    if (is.factor(x) || is.character(x)) {
      x <- as.character(x)  # ensures factors become characters
      x[is.na(x)] <- "Unknown"
    }
    return(x)  # numeric columns are unchanged
  })
  metadata$Cell_type = NULL
  
  bray_dist <- vegdist(as.matrix(t(reads_table)), method = "bray")
  
  pvalue <- adonis2(bray_dist ~ ., data = metadata, permutations = 999, parallel = 8, by = 'margin')
  x = as.data.frame(pvalue)
  x = x[order(x$`Pr(>F)`),]
  write.csv(x,'Adonis_marginal.csv')
  
}

# remove useless variables
{
  # define objects you want to keep
  objs_keep <- c(
    "reads_table_all_participant",
    "reads_table_all_participant_batch_rm",
    "metadata_all_participant",
    "reads_table_all_single_cell",
    "metadata_all_single_cell",
    "root_wd", "pic", "mycolors","mycolors_2"
  )
  
  # get all objects in the environment
  all_objs <- ls(envir = .GlobalEnv)
  
  # identify functions so they won't be deleted
  fun_objs <- all_objs[sapply(all_objs, function(x) is.function(get(x)))]
  
  # final list to keep: the 4 data objects + all functions
  objs_keep <- c(objs_keep, fun_objs)
  
  # remove everything else
  rm(list = setdiff(all_objs, objs_keep), envir = .GlobalEnv)
}

##### DEG #####
{
  load("save3_after_batch_effect_removal.RData")
  setwd(paste0(root_wd,'/results/'))
  if (!dir.exists('DEG')) {
    dir.create('DEG')
  }
  setwd(paste0(root_wd,'/results/DEG'))
  
  # all samples
  {
    if (!dir.exists('DEG')) {
      dir.create('DEG')
    }
    setwd(paste0(root_wd,'/results/DEG/DEG'))
    
    library(DESeq2)
    
    dds <- DESeqDataSetFromMatrix(countData = reads_table_all_participant_batch_rm,
                                  colData = metadata_all_participant,
                                  design= ~ Tissue)  
    table(metadata_all_participant$Tissue)
    
    dds$Tissue <- relevel(dds$Tissue, ref = 'Normal')   
    
    dds <- DESeq(dds, parallel = T)
    
    res=resultsNames(dds) 
    
    res2 = as.data.frame(results(dds, name=res[2]))
    res2$Gene = row.names(res2)
    
    res2$Gene = paste0("'", res2$Gene)
    write.csv(res2,"DEG_Tissue_Tumor_vs_Normal.csv")
    write.csv(res2[res2$log2FoldChange >=1 & res2$padj <= 0.05,],"DEG_Tissue_Tumor_vs_Normal_up.csv")
    write.csv(res2[res2$log2FoldChange <=-1 & res2$padj <= 0.05,],"DEG_Tissue_Tumor_vs_Normal_down.csv")
    
    # functional enrichment
    {
      library(dplyr)
      library(tidyr)
      library(tibble)
      library(tidyverse)
      library(biomaRt)
      library(clusterProfiler)
      library(org.Hs.eg.db)
      library(pheatmap)
      
      # KEGG
      {
        data = res2
        data$Gene = str_remove_all(data$Gene, "'")
        gene_map <- bitr(
          data$Gene,
          fromType = "SYMBOL",
          toType = "ENTREZID",
          OrgDb = org.Hs.eg.db
        )
        colnames(gene_map)[1] = 'Gene'
        
        data = merge(data, gene_map, 'Gene')
        
        x = list()
        x[[1]] = data$ENTREZID[data$log2FoldChange >=1 & data$padj <= 0.05]
        x[[2]] = data$ENTREZID[data$log2FoldChange <=-1 & data$padj <= 0.05]
        names(x) = c("Up", "Down")
        
        go_compare <- compareCluster(
          geneCluster = x,
          fun = "enrichKEGG",
          keyType = "kegg",  # or remove if ENTREZID
          pAdjustMethod = "BH",
          pvalueCutoff = 0.05,
          organism = "hsa"  # KEGG species code for human
        )
        
        data = go_compare@compareClusterResult
        
        # annotate gene_symbol
        {
          data$gene_symbol = NA
          gene_list = list()
          for (a in seq(nrow(data))) {
            # Example string with ENTREZ IDs separated by "/"
            x <- data$geneID[a]
            
            # Step 1: Split the string into individual ENTREZ IDs
            entrez_ids <- unlist(strsplit(x, "/"))
            
            # Step 2: Convert ENTREZID to SYMBOL using bitr()
            gene_symbols <- bitr(
              entrez_ids,
              fromType = "ENTREZID",
              toType = "SYMBOL",
              OrgDb = org.Hs.eg.db
            )
            
            # Step 3: Extract the SYMBOLs in the original order
            symbol_vector <- gene_symbols$SYMBOL[match(entrez_ids, gene_symbols$ENTREZID)]
            
            # Convert to a named vector (remove names if needed)
            data$gene_symbol[a] <- paste0(symbol_vector, collapse = '/')
            gene_list[[a]] = symbol_vector
          }
          write.csv(data,'KEGG_Enrichment_Analysis.csv',row.names = F)
          names(gene_list) = data$ID
        }
        
        # cluster pathways
        {
          
          # significance of overlap: Fisher exact test
          {
            gene_universe <- unique(unlist(gene_list))
            N <- length(gene_universe)
            
            fisher_overlap_test <- function(set1, set2, universe) {
              A <- length(intersect(set1, set2))  # overlap
              B <- length(set1) - A              # in set1 but not in set2
              C <- length(set2) - A              # in set2 but not in set1
              D <- length(universe) - A - B - C  # not in set1 or set2
              
              matrix_test <- matrix(c(A, B, C, D), nrow = 2)
              fisher.test(matrix_test, alternative = "greater")$p.value
            }
            
            # Initialize empty matrix
            gene_names <- names(gene_list)
            if (is.null(gene_names)) gene_names <- as.character(seq_along(gene_list))
            
            pval_matrix <- matrix(NA, nrow = length(gene_list), ncol = length(gene_list),
                                  dimnames = list(gene_names, gene_names))
            
            # Compute pairwise p-values
            for (i in seq_along(gene_list)) {
              for (j in seq_along(gene_list)) {
                pval_matrix[i, j] <- fisher_overlap_test(gene_list[[i]], gene_list[[j]], gene_universe)
              }
            }
            
            keep = pval_matrix <=0.05
            pval_matrix[keep] = 1; pval_matrix[!keep] = 0
            
          }
          
          # Function to compute Jaccard similarity
          jaccard_index <- function(set1, set2) {
            length(intersect(set1, set2)) / length(union(set1, set2))
          }
          
          # Create similarity matrix
          n <- length(gene_list)
          sim_matrix <- matrix(0, n, n)
          rownames(sim_matrix) <- colnames(sim_matrix) <- names(gene_list)
          
          for (i in 1:n) {
            for (j in 1:n) {
              sim_matrix[i, j] <- jaccard_index(gene_list[[i]], gene_list[[j]])
            }
          }
          
          sim_matrix = sim_matrix*pval_matrix
          
          write.csv(sim_matrix,'KEGG_Enrichment_Analysis_pathway_sim_matrix.csv',row.names = F)
          
          {
            dist_matrix = 1-sim_matrix
            dist_vec <- as.numeric(unlist(dist_matrix))
            dist_vec <- dist_vec[dist_vec != 0]
            
            x_df <- data.frame(x = dist_vec)
            
            ggplot(x_df, aes(x = x)) +
              geom_density(fill = "skyblue", alpha = 0.5) +   # smooth density curve with fill
              theme_minimal() +
              labs(title = "Density plot of x", x = "Value", y = "Density")
            
            ggsave('sim_matrix_KEGG.pdf',width = 4, height = 3)
          }
          
          # data$Pathway_cluster = NULL
          # colnames(data)[2] = "Cluster"
          
          # Hierarchical clustering
          hc <- hclust(as.dist(dist_matrix), method = "ward.D")  
          
          # Plot dendrogram
          pdf("KEGG_Enrichment_Analysis_pathway_clustering.pdf", width = 4, height = 4)  # Adjust width/height as needed
          plot(hc, main = "Pathway Clustering", xlab = "", sub = "", cex = 0.5)
          dev.off()
          
          # plot 
          {
            # Install if needed
            # install.packages("ggdendro")
            library(ggplot2)
            library(ggdendro)
            
            # Convert hclust to dendrogram data
            dend_data <- dendro_data(hc)
            x = data
            x = x[match(dend_data[["labels"]][["label"]], x$ID),]
            dend_data[["labels"]][["label"]] = x$Description
            write.csv(x$Description, 'KEGG_Enrichment_Analysis_pathway_clustering_2.csv')
            
            # Flip: swap x<->y and xend<->yend
            ggplot() +
              geom_segment(data = segment(dend_data),
                           aes(x = y, y = x, xend = yend, yend = xend)) +
              labs(x = "Clustering Jaccard dissimilarity",
                   y = "") +
              theme_minimal(base_size = 12) +
              theme(
                axis.text.y = element_blank(),   # hide numeric y axis (replaced by labels)
                axis.ticks.y = element_blank()
              )
            
            ggsave("KEGG_Enrichment_Analysis_pathway_clustering_2.pdf", width =2.5, height = 15)
            
          }
          
          cluster_assignments <- cutree(hc, h= 1.5)  # `k` = number of clusters
          
          cluster_results <- data.frame(
            ID = names(cluster_assignments),  # Or row names of your original data
            Cluster = cluster_assignments
          )
          
          data = merge(data, cluster_results, 'ID')
          colnames(data)[colnames(data) == "Cluster.x"] = 'Expression'; colnames(data)[colnames(data) == "Cluster.y"] = 'Pathway_cluster'
          write.csv(data,'KEGG_Enrichment_Analysis.csv',row.names = F)
        }
        
        # plot
        {
          data3= as.data.frame(data[data$p.adjust <= 10e-3,])
          data3$p.adjust = as.numeric(data3$p.adjust)
          data3$p.adjust <- -log(as.numeric(as.character(data3$p.adjust)),10)
          data3$p.adjust[data3$p.adjust > 30 ] = 30
          
          pie_radius = 0.2
          pie_x_position <- as.integer(max(data3$p.adjust))+2
          data3$pie[1:dim(data3)[1]] <- pie_x_position
          data3$pie <- as.numeric(data3$pie)
          data3$radius[1:dim(data3)[1]] <- pie_radius
          data3$ord[1:dim(data3)[1]] <- (1:dim(data3)[1])
          
          #data3_2 = sapply(2:ncol(data3), function(j) (data3[,j] = as.numeric(as.character(data3[,j]))))
          #data3[,2:ncol(data3)] = data3_2
          
          data3$Pathway_cluster = factor(data3$Pathway_cluster)
          
          # Step 1: Rank clusters by the *earliest* pvalue of any pathway within the cluster
          cluster_order <- data3 %>%
            group_by(Pathway_cluster) %>%
            summarise(max_pvalue = max(p.adjust)) %>%
            arrange(max_pvalue) %>%
            mutate(cluster_rank = row_number())
          
          # Step 2: Join this ranking back to your data
          data3_sorted <- data3 %>%
            left_join(cluster_order, by = "Pathway_cluster") %>%
            arrange(cluster_rank, p.adjust)
          
          # Step 3: Set factor levels for Pathway based on this order
          data3_sorted$Description <- factor(data3_sorted$Description, levels = unique(data3_sorted$Description))
          data3_sorted$Expression <- factor(data3_sorted$Expression, levels = c("Up", "Down"))
          
          # Step 4: Plot
          p <- ggplot(data3_sorted, aes(
            x = p.adjust,
            y = Description,
            size = FoldEnrichment,
            color = Pathway_cluster,
            shape = Expression         # map shape to Expression
          )) +
            geom_point(fill = "white", stroke = 1.2) +  # use fill for triangle shapes (24–25)
            scale_color_manual(values= as.character(mycolors[[4]])[-11][1:length(unique(data3_sorted$Pathway_cluster))]) +
            theme(text = element_text(size = 9)) +
            labs(
              x = "-Log10(FDR)",
              y = "KEGG pathway",
              size = "Fold enrichment",
              color = "Cluster",
              shape = "Expression"
            ) +
            scale_shape_manual(values = c("Up" = 17, "Down" = 6)) +  # custom shapes
            theme_bw()
          
          pdf("KEGG_Enrichment_Analysis.pdf", width = 8, height = 0.5+nrow(data3)/7)
          print(p)
          dev.off()
          
        }
        
      }
      
      # GO
      {
        data = res2
        data$Gene = str_remove_all(data$Gene, "'")
        gene_map <- bitr(
          data$Gene,
          fromType = "SYMBOL",
          toType = "ENTREZID",
          OrgDb = org.Hs.eg.db
        )
        colnames(gene_map)[1] = 'Gene'
        
        data = merge(data, gene_map, 'Gene')
        
        x = list()
        x[[1]] = data$ENTREZID[data$log2FoldChange >=1 & data$padj <= 0.05]
        x[[2]] = data$ENTREZID[data$log2FoldChange <=-1 & data$padj <= 0.05]
        names(x) = c("Up", "Down")
        
        go_compare <- compareCluster(
          geneCluster = x,
          fun = "enrichGO",
          OrgDb = org.Hs.eg.db,
          keyType = "ENTREZID",
          ont = "BP",  # "MF" for Molecular Function, "CC" for Cellular Component
          pAdjustMethod = "BH",
          pvalueCutoff = 0.05
        )
        
        data = go_compare@compareClusterResult
        
        # annotate gene_symbol
        {
          data$gene_symbol = NA
          gene_list = list()
          for (a in seq(nrow(data))) {
            # Example string with ENTREZ IDs separated by "/"
            x <- data$geneID[a]
            
            # Step 1: Split the string into individual ENTREZ IDs
            entrez_ids <- unlist(strsplit(x, "/"))
            
            # Step 2: Convert ENTREZID to SYMBOL using bitr()
            gene_symbols <- bitr(
              entrez_ids,
              fromType = "ENTREZID",
              toType = "SYMBOL",
              OrgDb = org.Hs.eg.db
            )
            
            # Step 3: Extract the SYMBOLs in the original order
            symbol_vector <- gene_symbols$SYMBOL[match(entrez_ids, gene_symbols$ENTREZID)]
            
            # Convert to a named vector (remove names if needed)
            data$gene_symbol[a] <- paste0(symbol_vector, collapse = '/')
            gene_list[[a]] = symbol_vector
          }
          write.csv(data,'GO_Enrichment_Analysis.csv',row.names = F)
          names(gene_list) = data$ID
        }
        
        # cluster pathways
        {
          # significance of overlap: Fisher exact test
          {
            gene_universe <- unique(unlist(gene_list))
            N <- length(gene_universe)
            
            fisher_overlap_test <- function(set1, set2, universe) {
              A <- length(intersect(set1, set2))  # overlap
              B <- length(set1) - A              # in set1 but not in set2
              C <- length(set2) - A              # in set2 but not in set1
              D <- length(universe) - A - B - C  # not in set1 or set2
              
              matrix_test <- matrix(c(A, B, C, D), nrow = 2)
              fisher.test(matrix_test, alternative = "greater")$p.value
            }
            
            # Initialize empty matrix
            gene_names <- names(gene_list)
            if (is.null(gene_names)) gene_names <- as.character(seq_along(gene_list))
            
            pval_matrix <- matrix(NA, nrow = length(gene_list), ncol = length(gene_list),
                                  dimnames = list(gene_names, gene_names))
            
            # Compute pairwise p-values
            for (i in seq_along(gene_list)) {
              for (j in seq_along(gene_list)) {
                pval_matrix[i, j] <- fisher_overlap_test(gene_list[[i]], gene_list[[j]], gene_universe)
              }
            }
            
            keep = pval_matrix <=0.05
            pval_matrix[keep] = 1; pval_matrix[!keep] = 0
            
          }
          
          # Function to compute Jaccard similarity
          jaccard_index <- function(set1, set2) {
            length(intersect(set1, set2)) / length(union(set1, set2))
          }
          
          # Create similarity matrix
          n <- length(gene_list)
          sim_matrix <- matrix(0, n, n)
          rownames(sim_matrix) <- colnames(sim_matrix) <- names(gene_list)
          
          for (i in 1:n) {
            for (j in 1:n) {
              sim_matrix[i, j] <- jaccard_index(gene_list[[i]], gene_list[[j]])
            }
          }
          
          sim_matrix = sim_matrix*pval_matrix
          write.csv(sim_matrix,'GO_Enrichment_Analysis_pathway_sim_matrix.csv',row.names = F)
          
          {
            dist_matrix = 1-sim_matrix
            dist_vec <- as.numeric(unlist(dist_matrix))
            dist_vec <- dist_vec[dist_vec != 0]
            
            x_df <- data.frame(x = dist_vec)
            
            ggplot(x_df, aes(x = x)) +
              geom_density(fill = "skyblue", alpha = 0.5) +   # smooth density curve with fill
              theme_minimal() +
              labs(title = "Density plot of x", x = "Value", y = "Density")
            
            ggsave('sim_matrix_GO.pdf',width = 4, height = 3)
          }
          
          # data$Pathway_cluster = NULL
          # colnames(data)[2] = "Cluster"
          
          # Hierarchical clustering
          hc <- hclust(as.dist(dist_matrix), method = "ward.D")  
          
          # Plot dendrogram
          pdf("GO_Enrichment_Analysis_pathway_clustering.pdf", width = 4, height = 4)  # Adjust width/height as needed
          plot(hc, main = "Pathway Clustering", xlab = "", sub = "", cex = 0.1)
          dev.off()
          
          cluster_assignments <- cutree(hc, k = 20)  # `k` = number of clusters
          cluster_results <- data.frame(
            ID = names(cluster_assignments),  # Or row names of your original data
            Cluster = cluster_assignments
          )
          
          data = merge(data, cluster_results, 'ID')
          colnames(data)[colnames(data) == "Cluster.x"] = 'Expression'; colnames(data)[colnames(data) == "Cluster.y"] = 'Pathway_cluster'
          write.csv(data,'GO_Enrichment_Analysis.csv',row.names = F)
        }
        
        # plot
        {
          data3= as.data.frame(data[data$p.adjust <= 10e-5,])
          data3$p.adjust = as.numeric(data3$p.adjust)
          data3$p.adjust <- -log(as.numeric(as.character(data3$p.adjust)),10)
          data3$p.adjust[data3$p.adjust > 30 ] = 30
          
          pie_radius = 0.2
          pie_x_position <- as.integer(max(data3$p.adjust))+2
          data3$pie[1:dim(data3)[1]] <- pie_x_position
          data3$pie <- as.numeric(data3$pie)
          data3$radius[1:dim(data3)[1]] <- pie_radius
          data3$ord[1:dim(data3)[1]] <- (1:dim(data3)[1])
          
          #data3_2 = sapply(2:ncol(data3), function(j) (data3[,j] = as.numeric(as.character(data3[,j]))))
          #data3[,2:ncol(data3)] = data3_2
          
          data3$Pathway_cluster = factor(data3$Pathway_cluster)
          
          # Step 1: Rank clusters by the *earliest* pvalue of any pathway within the cluster
          cluster_order <- data3 %>%
            group_by(Pathway_cluster) %>%
            summarise(max_pvalue = max(p.adjust)) %>%
            arrange(max_pvalue) %>%
            mutate(cluster_rank = row_number())
          
          # Step 2: Join this ranking back to your data
          data3_sorted <- data3 %>%
            left_join(cluster_order, by = "Pathway_cluster") %>%
            arrange(cluster_rank, p.adjust)
          
          # Step 3: Set factor levels for Pathway based on this order
          data3_sorted$Description <- factor(data3_sorted$Description, levels = unique(data3_sorted$Description))
          data3_sorted$Expression <- factor(data3_sorted$Expression, levels = c("Up", "Down"))
          
          # Step 4: Plot
          p <- ggplot(data3_sorted, aes(
            x = p.adjust,
            y = Description,
            size = FoldEnrichment,
            color = Pathway_cluster,
            shape = Expression         # map shape to Expression
          )) +
            geom_point(fill = "white") +  # use fill for triangle shapes (24–25)
            theme(text = element_text(size = 9)) +
            labs(
              x = "-Log10(FDR)",
              y = "Go biological process",
              size = "Fold enrichment",
              color = "Cluster",
              shape = "Expression"
            ) +
            scale_shape_manual(values = c("Up" = 17, "Down" = 6)) +  # custom shapes
            theme_bw()
          
          pdf("GO_Enrichment_Analysis.pdf", width = 12, height = 0.5+nrow(data3)/8)
          print(p)
          dev.off()
          
        }
        
      }
      
    }
    
  }
  
  # subgroups
  {
    setwd(paste0(root_wd,'/results/DEG'))
    if (!dir.exists('subgroup_heatmap')) {
      dir.create('subgroup_heatmap')
    }
    setwd(paste0(root_wd,'/results/DEG/subgroup_heatmap'))
    
    # pretreat
    {
      reads_table = reads_table_all_participant_batch_rm
      metadata = metadata_all_participant
      rownames(metadata) = metadata$Sample_ID
      metadata$Stage[!is.na(metadata$Stage)] = metadata$Stage_I[!is.na(metadata$Stage)]
      metadata$Stage[metadata$Stage != 'IA' & metadata$Stage != 'IB'] = "II-IV"
      #metadata$Stage[metadata$Stage == "I"] = NA
      table(metadata$Stage)
      
      metadata = metadata[,-c(1,3,4,9,10, 11)]
      
      metadata$Age_group <- with(metadata, ifelse(
        is.na(Age), NA,
        ifelse(Age < 50, "<50",
               ifelse(Age < 60, "50-59",
                      ifelse(Age < 70, "60-69", ">70")))
      ))
      
      # Optional: Convert to factor with defined order
      metadata$Age_group <- factor(metadata$Age_group, levels = c(">70", "60-69", "50-59","<50"))
      
      x = as.data.frame(table(metadata$Age_group, metadata$Gender))
      metadata$Age = NULL
      
      metadata$Smoker <- factor(metadata$Smoker, levels = c("Never smoke", "Former smoker", "Current smoker"))
    }
    
    # DEG
    {
      # Load required libraries
      library(DESeq2)
      library(dplyr)
      
      # Ensure sample names match between metadata and reads table
      stopifnot(all(colnames(reads_table) %in% rownames(metadata)))
      metadata <- metadata[colnames(reads_table), ]
      
      # Define function to run DESeq2 in each subgroup
      run_deseq2_by_subgroup <- function(counts, meta, group_var) {
        results_list <- list()
        
        for (level in unique(na.omit(meta[[group_var]]))) {
          message("Running DESeq2 for ", group_var, " = ", level)
          
          # Subset metadata and counts for this subgroup
          sub_meta <- meta %>%
            filter(!!sym(group_var) == level & Tissue %in% c("Normal", "Tumor"))
          
          # Ensure both Tissue groups are present
          if (length(unique(sub_meta$Tissue)) < 2) {
            warning("Skipping ", group_var, " = ", level, " (not enough tissue groups)")
            next
          }
          
          # Subset counts to match sub_meta
          sub_counts <- counts[, rownames(sub_meta)]
          
          # DESeq2 analysis
          dds <- DESeqDataSetFromMatrix(countData = sub_counts,
                                        colData = sub_meta,
                                        design = ~ Tissue)
          
          dds <- DESeq(dds)
          res <- results(dds, contrast = c("Tissue", "Tumor", "Normal"))
          
          # Add to result list
          results_list[[paste0(group_var, "_", level)]] <- res
        }
        
        return(results_list)
      }
      
      # Run DESeq2 by all subgrouping variables
      
      # Choose metadata variables to split by:
      group_vars <- c("Gender", "Smoker", "Stage", "Age_group")
      
      # Create a list to hold all results
      all_results <- list()
      
      for (group_var in group_vars) {
        message("\n=== Running for group: ", group_var, " ===")
        res_list <- run_deseq2_by_subgroup(reads_table, metadata, group_var)
        all_results[[group_var]] <- res_list
      }
      
      # Save results for each subgroup as CSVs
      output_dir <- "DESeq2_subgroup_results"
      dir.create(output_dir, showWarnings = FALSE)
      
      for (group_var in names(all_results)) {
        for (subgroup in names(all_results[[group_var]])) {
          res_df <- as.data.frame(all_results[[group_var]][[subgroup]])
          out_file <- file.path(output_dir, paste0("DESeq2_", subgroup, ".csv"))
          write.csv(res_df, out_file)
        }
      }
      
      # Create a list to hold all annotated results
      merged_results <- list()
      
      # Loop through all subgroup results
      for (group_var in names(all_results)) {
        for (subgroup in names(all_results[[group_var]])) {
          
          res_df <- as.data.frame(all_results[[group_var]][[subgroup]])
          res_df$Gene <- rownames(res_df)
          
          # Add columns to indicate subgroup info
          res_df$Grouping_Variable <- group_var
          res_df$Subgroup <- subgroup
          
          # Store in merged list
          merged_results[[paste0(group_var, "_", subgroup)]] <- res_df
        }
      }
      
      # Combine all into one dataframe
      merged_df <- do.call(rbind, merged_results)
      write.csv(merged_df, 'DEG_subgroup_merged.csv')
      merged_df_sig <- merged_df[merged_df$padj <=0.05 & abs(merged_df$log2FoldChange) >=1,]
      write.csv(merged_df_sig, 'DEG_subgroup_merged_sig.csv')
    }
    
    # Identify which DEGs are shared or unique across subgroups under a given grouping variable.
    {
      # Organize DEGs per subgroup
      {
        # Threshold for significance
        padj_cutoff <- 0.05
        log2fc_cutoff <- 1
        
        # DEG list: one list per Grouping_Variable
        deg_sets <- list()
        
        for (group_var in names(all_results)) {
          subgroup_list <- list()
          
          for (subgroup in names(all_results[[group_var]])) {
            res <- as.data.frame(all_results[[group_var]][[subgroup]])
            
            # Filter for significant DEGs
            degs <- rownames(res[!is.na(res$padj) & res$padj < padj_cutoff & abs(res$log2FoldChange) >= log2fc_cutoff, ])
            
            subgroup_list[[subgroup]] <- degs
          }
          
          deg_sets[[group_var]] <- subgroup_list
        }
      }
      
      # Export DEG overlaps per group variable
      {
        library(dplyr)
        
        export_deg_comparisons <- function(deg_list, group_name) {
          all_genes <- unique(unlist(deg_list))
          compare_df <- data.frame(Gene = all_genes)
          
          for (subgroup in names(deg_list)) {
            compare_df[[subgroup]] <- ifelse(compare_df$Gene %in% deg_list[[subgroup]], 1, 0)
          }
          
          # Save to CSV
          write.csv(compare_df, paste0("DEG_comparison_", group_name, ".csv"), row.names = FALSE)
          
          return(compare_df)
        }
        
        # Run for each group variable
        deg_comparison_tables <- list()
        for (group_var in names(deg_sets)) {
          deg_comparison_tables[[group_var]] <- export_deg_comparisons(deg_sets[[group_var]], group_var)
        }
        
      }
      
      # Plot DEG overlaps
      {
        library(ggVennDiagram)
        ggVennDiagram(deg_sets[["Gender"]],
                      label = "count",
                      label_alpha = 0) +
          scale_fill_gradient(low = "white", high = mycolors[[1]][1]) +
          theme(
            axis.text = element_blank(),
            axis.title = element_blank(),
            axis.ticks = element_blank(),
            axis.line = element_blank()
          )
        ggsave("Venn_Gender.pdf", height =5, width = 5)
        
        ggVennDiagram(deg_sets[["Smoker"]],
                      label = "count",
                      label_alpha = 0) +
          scale_fill_gradient(low = "white", high = mycolors[[1]][1]) +
          theme(
            axis.text = element_blank(),
            axis.title = element_blank(),
            axis.ticks = element_blank(),
            axis.line = element_blank()
          )
        ggsave("Venn_Smoker.pdf", height =5, width = 5)
        
        ggVennDiagram(deg_sets[["Stage"]],
                      label = "count",
                      label_alpha = 0) +
          scale_fill_gradient(low = "white", high = mycolors[[1]][1]) +
          theme(
            axis.text = element_blank(),
            axis.title = element_blank(),
            axis.ticks = element_blank(),
            axis.line = element_blank()
          )
        ggsave("Venn_Stage.pdf", height =5, width = 5)
        
        deg_sets[["Age_group"]] <- factor(
          deg_sets[["Age_group"]],
          levels = c("Age_group_<50", "Age_group_50-59", "Age_group_60-69","Age_group_>70")  # <-- set desired order here
        )
        
        # desired order of the sets
        desired_order <- c("Age_group_<50", "Age_group_50-59", "Age_group_60-69","Age_group_>70")
        
        # safety: keep only names that actually exist
        desired_order <- intersect(desired_order, names(deg_sets[["Age_group"]]))
        
        # reorder the sublist
        deg_sets[["Age_group"]] <- deg_sets[["Age_group"]][desired_order]
        
        ggVennDiagram(deg_sets[["Age_group"]],
                      label = "count",
                      label_alpha = 0) +
          scale_fill_gradient(low = "white", high = mycolors[[1]][1]) +
          theme(
            axis.text = element_blank(),
            axis.title = element_blank(),
            axis.ticks = element_blank(),
            axis.line = element_blank()
          )
        ggsave("Venn_Age_group.pdf", height =5, width = 5)
      }
      
      # heatmap age group
      {
        library(pheatmap)
        library(dplyr)
        
        # Load CSV of DEG comparison
        deg_Age_group_df <- read.csv("DEG_comparison_Age_group.csv")
        deg_Age_group_df = deg_Age_group_df[!(deg_Age_group_df$Age_group_high == 1 & deg_Age_group_df$Age_group_low ==1),]
        # This works by selecting all columns *except* "Gene"
        selected_genes <- deg_Age_group_df %>%
          filter(rowSums(across(-Gene)) > 0) %>%
          pull(Gene)
        
        
        # Subset reads_table to keep only selected genes
        expr_mat = reads_table
        # expr_mat <- reads_table[rownames(reads_table) %in% selected_genes, ]
        
        {
          library(DESeq2)
          
          # Create a temporary metadata frame for DESeq2 (only needs sample names)
          # Make sure column names of expr_mat are sample names
          temp_coldata <- data.frame(row.names = colnames(expr_mat), Tissue = metadata[colnames(expr_mat), "Tissue"])
          
          # Create DESeq2 object (design is irrelevant for VST)
          dds_vst <- DESeqDataSetFromMatrix(countData = expr_mat,
                                            colData = temp_coldata,
                                            design = ~1)  # no design needed for VST
          
          # Perform variance stabilizing transformation
          expr_mat_vst <- vst(dds_vst, blind = TRUE)
          
          # Extract VST-transformed expression matrix
          expr_mat_vst_matrix <- assay(expr_mat_vst)
          expr_mat_vst_matrix <- expr_mat_vst_matrix[rownames(expr_mat_vst_matrix) %in% selected_genes, ]
        }
        
        {
          # Prepare sample annotation
          annotation_col <- metadata[colnames(expr_mat_vst_matrix), c("Tissue", "Age_group")]
          
          # Get non-NA samples for the selected subgroup
          subgroup_var <- "Age_group"  # or "Stage", "Gender", etc.
          valid_samples <- rownames(metadata[!is.na(metadata[[subgroup_var]]), ])
          
          # Subset VST expression matrix
          expr_mat_vst_filtered <- expr_mat_vst_matrix[, colnames(expr_mat_vst_matrix) %in% valid_samples]
          
          # Subset metadata to match
          annotation_col <- metadata[colnames(expr_mat_vst_filtered), c("Tissue", "Age_group")]
          
          # Plot heatmap
          p = pheatmap(expr_mat_vst_filtered,
                       scale = "row",
                       annotation_col = annotation_col,
                       show_rownames = FALSE,
                       show_colnames = FALSE,
                       cluster_rows = T,
                       cluster_cols = T,
                       fontsize = 6,
                       main = "VST Expression of DEGs by age group")
          
          # Cut column and row clusters
          col_clusters <- cutree(p$tree_col, k = 4)
          annotation_col$Cluster <- factor(col_clusters)
          annotation_col$Cohort = str_remove_all(row.names(annotation_col), '_.*')
          
          # Run Fisher's Exact Test
          fisher.test(table(annotation_col$Cluster, annotation_col$Cohort))
          
          {
            library(nnet)
            # Ensure all variables are factors
            annotation_col_2 = annotation_col
            annotation_col_2$Tissue <- as.factor(annotation_col_2$Tissue)
            annotation_col_2$Age_group <- as.factor(annotation_col_2$Age_group)
            annotation_col_2$Cohort <- as.factor(annotation_col_2$Cohort)
            annotation_col_2$Cluster <- as.factor(annotation_col_2$Cluster)
            
            # Run multinomial logistic regression
            model <- multinom(Cluster ~ Tissue + Age_group + Cohort, data = annotation_col_2)
            
            # Summary of the model
            summary(model)
            
            # Get p-values using z-test
            z <- summary(model)$coefficients / summary(model)$standard.errors
            p_2 <- 2 * (1 - pnorm(abs(z)))
            print(p_2)
            
            model_null <- multinom(Cluster ~ 1, data = annotation_col_2)
            
            # Compare full vs null model
            anova(model_null, model, test = "Chisq")
            
            
            full_model <- multinom(Cluster ~ Tissue + Age_group + Cohort, data = annotation_col_2)
            
            # Reduced models, removing one factor at a time
            model_no_tissue <- multinom(Cluster ~ Age_group + Cohort, data = annotation_col_2)
            model_no_age <- multinom(Cluster ~ Tissue + Cohort, data = annotation_col_2)
            model_no_cohort <- multinom(Cluster ~ Tissue + Age_group, data = annotation_col_2)
            
            # Compare with full model using Likelihood Ratio Test
            anova(model_no_tissue, full_model, test = "Chisq")  # p-value for Tissue
            anova(model_no_age, full_model, test = "Chisq")     # p-value for Age_group
            anova(model_no_cohort, full_model, test = "Chisq")  # p-value for Cohort
            
          }
          write.csv(annotation_col_2, "column_clusters.csv", row.names = T)
          
          row_clusters <- cutree(p$tree_row, k = 9)
          row_cluster_df <- data.frame(Gene = names(row_clusters), Cluster = row_clusters)
          write.csv(row_cluster_df, "row_clusters.csv", row.names = FALSE)
          
          # Create row annotation dataframe
          annotation_row <- data.frame(Cluster = factor(row_clusters))
          rownames(annotation_row) <- names(row_clusters)
          
          # Create color palette for row clusters (10 clusters)
          n_row_clusters <- length(unique(row_clusters))
          cluster_colors_row <- setNames(
            brewer.pal(min(n_row_clusters, 12), "Set3"),
            levels(annotation_row$Cluster)
          )
          
          # Create color palette for column clusters (4 clusters)
          cluster_colors_col <- setNames(
            brewer.pal(length(unique(col_clusters)), "Set3"),
            levels(annotation_col$Cluster)
          )
          
          # Combine all annotation colors
          ann_colors <- list(
            Cluster = cluster_colors_col,          # for columns
            Tissue = c(Tumor = "#d62728", Normal = "#1f77b4"),
            Age_group = c(low = "#66c2a5", high = "#fc8d62"),
            Cluster_row = cluster_colors_row       # for rows; key matches annotation_row col name
          )
          
          # Note: the key name "Cluster_row" must match your annotation_row col name "Cluster",
          # so rename the key in ann_colors or rename annotation_row column to match
          
          # Fix: Rename annotation_row column to "Cluster_row"
          colnames(annotation_row) <- "Cluster_row"
          
          # Update ann_colors key to match:
          ann_colors <- list(
            Cluster = cluster_colors_col,
            Tissue = c(Tumor = "#d62728", Normal = "#1f77b4"),
            Age_group = c(low = "#66c2a5", high = "#fc8d62"),
            Cluster_row = cluster_colors_row
          )
          
          # Define custom color scale for heatmap
          data_scaled <- t(scale(t(expr_mat_vst_filtered)))  # scale by row
          #custom_breaks <- seq(min(data_scaled, na.rm=TRUE), max(data_scaled, na.rm=TRUE), length.out = 100)
          custom_breaks <- seq(0, 2, length.out = 100)
          my_colors <- colorRampPalette(c("white", "#cb328a"))(length(custom_breaks) - 1)
          
          # Plot heatmap with row and column annotations and colors
          p_2 <- pheatmap(expr_mat_vst_filtered,
                          scale = "row",
                          annotation_col = annotation_col,
                          #annotation_row = annotation_row,
                          annotation_colors = ann_colors,
                          color = my_colors,
                          breaks = custom_breaks,
                          show_rownames = FALSE,
                          show_colnames = FALSE,
                          cluster_rows = TRUE,
                          cluster_cols = TRUE,
                          fontsize = 6,
                          main = "VST Expression of DEGs by age group")
          
          # Save heatmap PDF (assuming you have this function defined)
          save_heatmap_pdf(p_2, 'DEG_comparison_Age_group_heatmap.pdf', width = 4, height = 4)
        }
      }
      
      # heatmap stage
      {
        library(pheatmap)
        library(dplyr)
        
        # Load CSV of DEG comparison
        deg_Stage_df <- read.csv("DEG_comparison_Stage.csv")
        deg_Stage_df = deg_Stage_df[!(deg_Stage_df$Stage_IA == 1 & deg_Stage_df$Stage_II.III ==1 & deg_Stage_df$Stage_IB ==1),]
        
        # This works by selecting all columns *except* "Gene"
        selected_genes <- deg_Stage_df %>%
          filter(rowSums(across(-Gene)) > 0) %>%
          pull(Gene)
        
        
        # Subset reads_table to keep only selected genes
        expr_mat = reads_table
        # expr_mat <- reads_table[rownames(reads_table) %in% selected_genes, ]
        
        {
          library(DESeq2)
          
          # Create a temporary metadata frame for DESeq2 (only needs sample names)
          # Make sure column names of expr_mat are sample names
          temp_coldata <- data.frame(row.names = colnames(expr_mat), Tissue = metadata[colnames(expr_mat), "Tissue"])
          
          # Create DESeq2 object (design is irrelevant for VST)
          dds_vst <- DESeqDataSetFromMatrix(countData = expr_mat,
                                            colData = temp_coldata,
                                            design = ~1)  # no design needed for VST
          
          # Perform variance stabilizing transformation
          expr_mat_vst <- vst(dds_vst, blind = TRUE)
          
          # Extract VST-transformed expression matrix
          expr_mat_vst_matrix <- assay(expr_mat_vst)
          expr_mat_vst_matrix <- expr_mat_vst_matrix[rownames(expr_mat_vst_matrix) %in% selected_genes, ]
        }
        
        # Prepare sample annotation
        annotation_col <- metadata[colnames(expr_mat_vst_matrix), c("Tissue", "Stage")]
        
        # Get non-NA samples for the selected subgroup
        subgroup_var <- "Stage"  # or "Stage", "Gender", etc.
        valid_samples <- rownames(metadata[!is.na(metadata[[subgroup_var]]), ])
        
        # Subset VST expression matrix
        expr_mat_vst_filtered <- expr_mat_vst_matrix[, colnames(expr_mat_vst_matrix) %in% valid_samples]
        
        # Subset metadata to match
        annotation_col <- metadata[colnames(expr_mat_vst_filtered), c("Tissue", "Stage")]
        
        # Plot heatmap
        p = pheatmap(expr_mat_vst_filtered,
                     scale = "row",
                     annotation_col = annotation_col,
                     show_rownames = FALSE,
                     show_colnames = FALSE,
                     cluster_rows = T,
                     cluster_cols = T,
                     fontsize = 6,
                     main = "VST Expression of DEGs by age group")
        
        # Cut the column dendrogram into 4 clusters
        col_clusters <- cutree(p$tree_col, k = 4)
        
        # Add this to the column annotation
        annotation_col$Cluster <- factor(col_clusters)
        annotation_col$Cohort = str_remove_all(row.names(annotation_col), "_.*")
        {
          library(nnet)
          # Ensure all variables are factors
          annotation_col_2 = annotation_col
          annotation_col_2$Tissue <- as.factor(annotation_col_2$Tissue)
          annotation_col_2$Stage <- as.factor(annotation_col_2$Stage)
          annotation_col_2$Cohort <- as.factor(annotation_col_2$Cohort)
          annotation_col_2$Cluster <- as.factor(annotation_col_2$Cluster)
          
          # Run multinomial logistic regression
          model <- multinom(Cluster ~ Tissue + Stage + Cohort, data = annotation_col_2)
          
          # Summary of the model
          summary(model)
          
          # Get p-values using z-test
          z <- summary(model)$coefficients / summary(model)$standard.errors
          p_2 <- 2 * (1 - pnorm(abs(z)))
          print(p_2)
          
          model_null <- multinom(Cluster ~ 1, data = annotation_col_2)
          # Compare full vs null model
          anova(model_null, model, test = "Chisq")
          
          
          full_model <- multinom(Cluster ~ Tissue + Stage + Cohort, data = annotation_col_2)
          
          # Reduced models, removing one factor at a time
          model_no_tissue <- multinom(Cluster ~ Stage + Cohort, data = annotation_col_2)
          model_no_age <- multinom(Cluster ~ Tissue + Cohort, data = annotation_col_2)
          model_no_cohort <- multinom(Cluster ~ Tissue + Stage, data = annotation_col_2)
          
          # Compare with full model using Likelihood Ratio Test
          anova(model_no_tissue, full_model, test = "Chisq")  # p-value for Tissue
          anova(model_no_age, full_model, test = "Chisq")     # p-value for Stage
          anova(model_no_cohort, full_model, test = "Chisq")  # p-value for Cohort
          
        }
        
        # Define colors for the 4 clusters
        cluster_colors <- setNames(RColorBrewer::brewer.pal(4, "Set3"), levels(annotation_col$Cluster))
        
        ann_colors <- list(
          Cluster = cluster_colors,
          Tissue = c(Tumor = "#d62728", Normal = "#1f77b4"),
          Stage = c(IA = "#66c2a5", IB = "#fc8d62", "II-III" = "#b164ff")
        )
        
        {
          # Find the max value after row scaling
          data_scaled <- t(scale(t(expr_mat_vst_filtered)))  # scale by row
          # Create breaks from 0 to max value (e.g., 100 evenly spaced points)
          custom_breaks <- seq(0, 2, length.out = 100)
          library(RColorBrewer)
          my_colors <- colorRampPalette(c("white", "#cb328a"))(length(custom_breaks) - 1)
        }
        
        p_2 =pheatmap(expr_mat_vst_filtered,
                      scale = "row",
                      annotation_col = annotation_col,
                      color = my_colors,
                      annotation_colors = ann_colors,
                      breaks = custom_breaks,
                      show_rownames = FALSE,
                      show_colnames = FALSE,
                      cluster_rows = TRUE,
                      cluster_cols = TRUE,
                      fontsize = 6,
                      main = "VST Expression of DEGs by stage")
        
        save_heatmap_pdf(p_2, 'DEG_comparison_Stage_heatmap.pdf', width=4, height=4)
        
      }
      
      # heatmap Gender
      {
        library(pheatmap)
        library(dplyr)
        
        # Load CSV of DEG comparison
        deg_Gender_df <- read.csv("DEG_comparison_Gender.csv")
        deg_Gender_df = deg_Gender_df[!(deg_Gender_df$Gender_Female == 1 & deg_Gender_df$Gender_Male ==1),]
        
        # This works by selecting all columns *except* "Gene"
        selected_genes <- deg_Gender_df %>%
          filter(rowSums(across(-Gene)) > 0) %>%
          pull(Gene)
        
        
        # Subset reads_table to keep only selected genes
        expr_mat = reads_table
        # expr_mat <- reads_table[rownames(reads_table) %in% selected_genes, ]
        
        {
          library(DESeq2)
          
          # Create a temporary metadata frame for DESeq2 (only needs sample names)
          # Make sure column names of expr_mat are sample names
          temp_coldata <- data.frame(row.names = colnames(expr_mat), Tissue = metadata[colnames(expr_mat), "Tissue"])
          
          # Create DESeq2 object (design is irrelevant for VST)
          dds_vst <- DESeqDataSetFromMatrix(countData = expr_mat,
                                            colData = temp_coldata,
                                            design = ~1)  # no design needed for VST
          
          # Perform variance stabilizing transformation
          expr_mat_vst <- vst(dds_vst, blind = TRUE)
          
          # Extract VST-transformed expression matrix
          expr_mat_vst_matrix <- assay(expr_mat_vst)
          expr_mat_vst_matrix <- expr_mat_vst_matrix[rownames(expr_mat_vst_matrix) %in% selected_genes, ]
        }
        
        # Prepare sample annotation
        annotation_col <- metadata[colnames(expr_mat_vst_matrix), c("Tissue", "Gender")]
        
        # Get non-NA samples for the selected subgroup
        subgroup_var <- "Gender"  # or "Gender", "Gender", etc.
        valid_samples <- rownames(metadata[!is.na(metadata[[subgroup_var]]), ])
        
        # Subset VST expression matrix
        expr_mat_vst_filtered <- expr_mat_vst_matrix[, colnames(expr_mat_vst_matrix) %in% valid_samples]
        
        # Subset metadata to match
        annotation_col <- metadata[colnames(expr_mat_vst_filtered), c("Tissue", "Gender")]
        
        # Plot heatmap
        p = pheatmap(expr_mat_vst_filtered,
                     scale = "row",
                     annotation_col = annotation_col,
                     show_rownames = FALSE,
                     show_colnames = FALSE,
                     cluster_rows = T,
                     cluster_cols = T,
                     fontsize = 6,
                     main = "VST Expression of DEGs by age group")
        
        # Cut the column dendrogram into 4 clusters
        col_clusters <- cutree(p$tree_col, k = 4)
        
        # Add this to the column annotation
        annotation_col$Cluster <- factor(col_clusters)
        annotation_col$Cohort = str_remove_all(row.names(annotation_col), "_.*")
        {
          library(nnet)
          # Ensure all variables are factors
          annotation_col_2 = annotation_col
          annotation_col_2$Tissue <- as.factor(annotation_col_2$Tissue)
          annotation_col_2$Gender <- as.factor(annotation_col_2$Gender)
          annotation_col_2$Cohort <- as.factor(annotation_col_2$Cohort)
          annotation_col_2$Cluster <- as.factor(annotation_col_2$Cluster)
          
          # Run multinomial logistic regression
          model <- multinom(Cluster ~ Tissue + Gender + Cohort, data = annotation_col_2)
          
          # Summary of the model
          summary(model)
          
          # Get p-values using z-test
          z <- summary(model)$coefficients / summary(model)$standard.errors
          p_2 <- 2 * (1 - pnorm(abs(z)))
          print(p_2)
          
          model_null <- multinom(Cluster ~ 1, data = annotation_col_2)
          # Compare full vs null model
          anova(model_null, model, test = "Chisq")
          
          
          full_model <- multinom(Cluster ~ Tissue + Gender + Cohort, data = annotation_col_2)
          
          # Reduced models, removing one factor at a time
          model_no_tissue <- multinom(Cluster ~ Gender + Cohort, data = annotation_col_2)
          model_no_age <- multinom(Cluster ~ Tissue + Cohort, data = annotation_col_2)
          model_no_cohort <- multinom(Cluster ~ Tissue + Gender, data = annotation_col_2)
          
          # Compare with full model using Likelihood Ratio Test
          anova(model_no_tissue, full_model, test = "Chisq")  # p-value for Tissue
          anova(model_no_age, full_model, test = "Chisq")     # p-value for Gender
          anova(model_no_cohort, full_model, test = "Chisq")  # p-value for Cohort
          
        }
        
        # Define colors for the 4 clusters
        cluster_colors <- setNames(RColorBrewer::brewer.pal(4, "Set3"), levels(annotation_col$Cluster))
        
        ann_colors <- list(
          Cluster = cluster_colors,
          Tissue = c(Tumor = "#d62728", Normal = "#1f77b4"),
          Gender = c(Female = "#66c2a5", Male = "#fc8d62")
        )
        
        {
          # Find the max value after row scaling
          data_scaled <- t(scale(t(expr_mat_vst_filtered)))  # scale by row
          # Create breaks from 0 to max value (e.g., 100 evenly spaced points)
          custom_breaks <- seq(0, 2, length.out = 100)
          library(RColorBrewer)
          my_colors <- colorRampPalette(c("white", "#cb328a"))(length(custom_breaks) - 1)
        }
        
        p_2 =pheatmap(expr_mat_vst_filtered,
                      scale = "row",
                      annotation_col = annotation_col,
                      color = my_colors,
                      annotation_colors = ann_colors,
                      breaks = custom_breaks,
                      show_rownames = FALSE,
                      show_colnames = FALSE,
                      cluster_rows = TRUE,
                      cluster_cols = TRUE,
                      fontsize = 6,
                      main = "VST Expression of DEGs by Gender")
        
        save_heatmap_pdf(p_2, 'DEG_comparison_Gender_heatmap.pdf', width=4, height=4)
        
      }
    }
    
  }
  
  # characterize the 244 DEGs
  {
    DEG = read.csv(paste0(root_wd,'/results/DEG/DEG/DEG_Tissue_Tumor_vs_Normal.csv'))
    DEG_1 = DEG$X[DEG$padj <=0.05 & abs(DEG$log2FoldChange) >=1]
    DEG_2 = DEG$X[DEG$padj <=0.001 & abs(DEG$log2FoldChange) >=3]
    
    # KEGG
    {
      library(dplyr)
      library(tidyr)
      library(tibble)
      library(tidyverse)
      library(biomaRt)
      library(clusterProfiler)
      library(org.Hs.eg.db)
      
      gene_map <- bitr(
        DEG_2,
        fromType = "SYMBOL",
        toType = "ENTREZID",
        OrgDb = org.Hs.eg.db
      )
      colnames(gene_map)[1] = 'Gene'
      
      x = gene_map$ENTREZID
      x = x[x != '' & !is.na(x)]
      y = list()
      y[[1]] = x
      names(y) = 'X'
      
      go_compare <- compareCluster(
        geneCluster = y,
        fun = "enrichKEGG",
        # keyType = "kegg",  # or remove if ENTREZID
        pAdjustMethod = "BH",
        pvalueCutoff = 0.05,
        organism = "hsa"  # KEGG species code for human
      )
      
      data = go_compare@compareClusterResult
      
      # annotate gene_symbol
      {
        data$gene_symbol = NA
        gene_list = list()
        for (a in seq(nrow(data))) {
          # Example string with ENTREZ IDs separated by "/"
          x <- data$geneID[a]
          
          # Step 1: Split the string into individual ENTREZ IDs
          entrez_ids <- unlist(strsplit(x, "/"))
          
          # Step 2: Convert ENTREZID to SYMBOL using bitr()
          gene_symbols <- bitr(
            entrez_ids,
            fromType = "ENTREZID",
            toType = "SYMBOL",
            OrgDb = org.Hs.eg.db
          )
          
          # Step 3: Extract the SYMBOLs in the original order
          symbol_vector <- gene_symbols$SYMBOL[match(entrez_ids, gene_symbols$ENTREZID)]
          
          # Convert to a named vector (remove names if needed)
          data$gene_symbol[a] <- paste0(symbol_vector, collapse = '/')
          gene_list[[a]] = symbol_vector
        }
        write.csv(data,'DEG224_KEGG_Enrichment_Analysis.csv',row.names = F)
        names(gene_list) = data$ID
      }
      
      # cluster pathways
      {
        # significance of overlap: Fisher exact test
        {
          gene_universe <- unique(unlist(gene_list))
          N <- length(gene_universe)
          
          fisher_overlap_test <- function(set1, set2, universe) {
            A <- length(intersect(set1, set2))  # overlap
            B <- length(set1) - A              # in set1 but not in set2
            C <- length(set2) - A              # in set2 but not in set1
            D <- length(universe) - A - B - C  # not in set1 or set2
            
            matrix_test <- matrix(c(A, B, C, D), nrow = 2)
            fisher.test(matrix_test, alternative = "greater")$p.value
          }
          
          # Initialize empty matrix
          gene_names <- names(gene_list)
          if (is.null(gene_names)) gene_names <- as.character(seq_along(gene_list))
          
          pval_matrix <- matrix(NA, nrow = length(gene_list), ncol = length(gene_list),
                                dimnames = list(gene_names, gene_names))
          
          # Compute pairwise p-values
          for (i in seq_along(gene_list)) {
            for (j in seq_along(gene_list)) {
              pval_matrix[i, j] <- fisher_overlap_test(gene_list[[i]], gene_list[[j]], gene_universe)
            }
          }
          
          keep = pval_matrix <=0.05
          pval_matrix[keep] = 1; pval_matrix[!keep] = 0
          
        }
        
        # Function to compute Jaccard similarity
        jaccard_index <- function(set1, set2) {
          length(intersect(set1, set2)) / length(union(set1, set2))
        }
        
        # Create similarity matrix
        n <- length(gene_list)
        sim_matrix <- matrix(0, n, n)
        rownames(sim_matrix) <- colnames(sim_matrix) <- names(gene_list)
        
        for (i in 1:n) {
          for (j in 1:n) {
            sim_matrix[i, j] <- jaccard_index(gene_list[[i]], gene_list[[j]])
          }
        }
        
        sim_matrix = sim_matrix*pval_matrix
        
        write.csv(sim_matrix,'DEG_224_interaction_results_2_Gender_GO_KEGG_Enrichment_Analysis_pathway_sim_matrix.csv',row.names = F)
        
        {
          dist_matrix = 1-sim_matrix
          dist_vec <- as.numeric(unlist(dist_matrix))
          dist_vec <- dist_vec[dist_vec != 0]
          
          x_df <- data.frame(x = dist_vec)
          
          ggplot(x_df, aes(x = x)) +
            geom_density(fill = "skyblue", alpha = 0.5) +   # smooth density curve with fill
            theme_minimal() +
            labs(title = "Density plot of x", x = "Value", y = "Density")
          
          ggsave('DEG_224_interaction_results_2_Gender_GO_sim_matrix_KEGG.pdf',width = 4, height = 3)
        }
        
        # data$Pathway_cluster = NULL
        # colnames(data)[2] = "Cluster"
        
        # Hierarchical clustering
        hc <- hclust(as.dist(dist_matrix), method = "ward.D")  
        
        # Plot dendrogram
        pdf("DEG_224_interaction_results_2_Gender_GO_KEGG_Enrichment_Analysis_pathway_clustering.pdf", width = 4, height = 4)  # Adjust width/height as needed
        plot(hc, main = "Pathway Clustering", xlab = "", sub = "", cex = 0.1)
        dev.off()
        
        cluster_assignments <- cutree(hc, k = 3)  # `k` = number of clusters
        cluster_results <- data.frame(
          ID = names(cluster_assignments),  # Or row names of your original data
          Cluster = cluster_assignments
        )
        
        data = merge(data, cluster_results, 'ID')
        colnames(data)[colnames(data) == "Cluster.x"] = 'Expression'; colnames(data)[colnames(data) == "Cluster.y"] = 'Pathway_cluster'
        write.csv(data,'DEG_224_interaction_results_2_Gender_GO_KEGG_Enrichment_Analysis.csv',row.names = F)
      }
      
      # plot
      {
        data3= as.data.frame(data[data$p.adjust <= 0.05,])
        data3$p.adjust = as.numeric(data3$p.adjust)
        data3$p.adjust <- -log(as.numeric(as.character(data3$p.adjust)),10)
        data3$p.adjust[data3$p.adjust > 30 ] = 30
        
        pie_radius = 0.2
        pie_x_position <- as.integer(max(data3$p.adjust))+2
        data3$pie[1:dim(data3)[1]] <- pie_x_position
        data3$pie <- as.numeric(data3$pie)
        data3$radius[1:dim(data3)[1]] <- pie_radius
        data3$ord[1:dim(data3)[1]] <- (1:dim(data3)[1])
        
        #data3_2 = sapply(2:ncol(data3), function(j) (data3[,j] = as.numeric(as.character(data3[,j]))))
        #data3[,2:ncol(data3)] = data3_2
        
        data3$Pathway_cluster = factor(data3$Pathway_cluster)
        
        # Step 1: Rank clusters by the *earliest* pvalue of any pathway within the cluster
        cluster_order <- data3 %>%
          group_by(Pathway_cluster) %>%
          summarise(max_pvalue = max(p.adjust)) %>%
          arrange(max_pvalue) %>%
          mutate(cluster_rank = row_number())
        
        # Step 2: Join this ranking back to your data
        data3_sorted <- data3 %>%
          left_join(cluster_order, by = "Pathway_cluster") %>%
          arrange(cluster_rank, p.adjust)
        
        # Step 3: Set factor levels for Pathway based on this order
        data3_sorted$Description <- factor(data3_sorted$Description, levels = unique(data3_sorted$Description))
        data3_sorted$Expression <- factor(data3_sorted$Expression, levels = unique(data3_sorted$Expression))
        
        # Step 4: Plot
        p <- ggplot(data3_sorted, aes(
          x = p.adjust,
          y = Description,
          size = FoldEnrichment,
          color = Pathway_cluster,
          shape = Expression         # map shape to Expression
        )) +
          geom_point(fill = "white") +  # use fill for triangle shapes (24–25)
          scale_color_manual(values= as.character(mycolors[[4]])[-11][1:length(unique(data3_sorted$Pathway_cluster))]) +
          theme(text = element_text(size = 9)) +
          labs(
            x = "-Log10(FDR)",
            y = "KEGG pathway",
            size = "Fold enrichment",
            color = "Cluster",
            shape = "Expression"
          ) +
          theme_bw()
        
        pdf("DEG_224_interaction_results_2_Gender_GO_KEGG_Enrichment_Analysis.pdf", width = 6, height = 0.5+nrow(data3)/6)
        print(p)
        dev.off()
        
      }
      
    }
  }
}

##### ML and initial test #####
load("save3_after_batch_effect_removal.RData")
setwd(paste0(root_wd,'/results/'))
if (!dir.exists('ML')) {
  dir.create('ML')
}
setwd(paste0(root_wd,'/results/ML'))

# prepare data
{
  library(pROC)
  library(doSNOW)
  library(parallel)
  library(matrixStats)
  library(stringr)
  library(ggplot2)
  library(randomForest)
  library(forestError)
  
  library(caret)
  library(tidyr) # for 'gather'
  
  cl <- makeSOCKcluster(detectCores())
  registerDoSNOW(cl)
  
  library(DESeq2)
  #  dds <- DESeqDataSetFromMatrix(countData = reads_table_all_participant_batch_rm,
  #                                colData = metadata_all_participant,
  #                                design = ~ Tissue)
  #  dds <- DESeq(dds)
  #  normalized_counts <- counts(dds, normalized = TRUE)
  
  keep = metadata_all_participant$BioProject != 'PRJNA490686'
  reads_table = reads_table_all_participant[,keep]; metadata = metadata_all_participant[keep,]
  
  #normalized_counts <- varianceStabilizingTransformation(as.matrix(reads_table_all_participant), blind = TRUE, fitType = "parametric")
  normalized_counts <- varianceStabilizingTransformation(as.matrix(reads_table), blind = TRUE, fitType = "parametric")
  
  # Step 4: Convert to data frame if needed
  normalized_df <- as.data.frame(normalized_counts)
  colnames(normalized_df) = str_replace_all(colnames(normalized_df), '-', "_")
  row.names(normalized_df) = str_replace_all(row.names(normalized_df), '-', "_")
  
  save.image("save4_ML.RData")
  
  input_all = as.data.frame(t(normalized_df))
  DEG = read.csv(paste0(root_wd,'/results/DEG/DEG/DEG_Tissue_Tumor_vs_Normal.csv'))
  input_all = input_all[,colnames(input_all) %in% DEG$X[DEG$padj <=0.001 & abs(DEG$log2FoldChange) >=3]]
  input_all = as.data.frame(scale(input_all))
  
  output_all = metadata$Tissue
  output_all = as.factor(output_all)
  
}

# ML cv
{
  # preparing input and output
  {
    data = as.data.frame(cbind(output_all, as.data.frame(input_all)))
    data$output_all <- as.factor(data$output_all)
  }
  
  # Between-Models
  {
    all_model_info <- getModelInfo()
    all_model_names <- names(all_model_info)
    
    set.seed(2025)
    
    fitControl <- trainControl(
      method = "cv",
      number = 10,
      classProbs = TRUE,       # Needed for ROC
      summaryFunction = twoClassSummary  # Optional: use if metric is "ROC"
    )
    
    {
      cl <- makeSOCKcluster(detectCores())
      registerDoSNOW(cl)
      
      model_rf <- train(
        output_all ~ .,
        data = data,
        method = "rf",
        keep.inbag = TRUE,
        trControl = fitControl,
        metric = "ROC"   # or "ROC" if using twoClassSummary
      )
      model_rf$results
      x = varImp(model_rf); y = x$importance; y$Variable = row.names(y)
      importance_list = y; importance_list$Model = 'rf'
      
      model_svm <- train(
        output_all ~ .,
        data = data,
        method = "svmRadial",
        trControl = fitControl,
        metric = "ROC",
        preProcess = c("center", "scale"),
        tuneLength = 5
      )
      
      model_knn <- train(
        output_all ~ .,
        data = data,
        method = "knn",
        trControl = fitControl,
        metric = "ROC",
        preProcess = c("center", "scale"),
        tuneLength = 5
      )
      
      model_nb <- train(
        output_all ~ .,
        data = data,
        method = "naive_bayes",
        trControl = fitControl,
        metric = "ROC",
        tuneLength = 5
      )
      
      write.csv(importance_list, 'importance_list.csv', row.names = F)
      
      model_rf$results
      model_svm$results
      model_knn$results
      model_nb$results
    }
    
  }
}

# 2/3 modeling and 1/3 testing
{
  # Load required packages
  library(ggplot2)
  library(pROC)
  library(caret)
  library(randomForest)
  
  set.seed(123)  # for reproducibility
  
  # Combine input and output into one data frame
  data_all <- cbind(input_all, output_all)
  colnames(data_all)[ncol(data_all)] <- "label"
  
  # Ensure the label is a factor (required for classification)
  data_all$label <- as.factor(data_all$label)
  
  # Split: 2/3 train, 1/3 test
  train_index <- createDataPartition(data_all$label, p = 2/3, list = FALSE)
  train_data <- data_all[train_index, ]
  test_data <- data_all[-train_index, ]
  
  # Train random forest model
  rf_model <- randomForest(label ~ ., data = train_data, ntree = as.integer(nrow(train_data)/2), importance = TRUE)
  
  # Predict class probabilities on the test set
  rf_prob <- predict(rf_model, newdata = test_data, type = "prob")[, 2]  # probability of class 1
  true_label <- test_data$label
  
  # Compute ROC
  roc_obj <- roc(response = true_label, predictor = rf_prob)
  
  # Prepare data for ggplot2
  roc_df <- data.frame(
    specificity = rev(roc_obj$specificities),
    sensitivity = rev(roc_obj$sensitivities)
  )
  
  p = formatC(roc_obj$auc, format = "f", digits = 3) 
  # Plot ROC curve with ggplot2
  ggplot(roc_df, aes(x = 1 - specificity, y = sensitivity)) +
    geom_line(color = "black", size = 0.5) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "gray") +
    labs(
      title = paste("AUC = ",as.numeric(as.character(p))),
      x = "1 - Specificity (False Positive Rate)",
      y = "Sensitivity (True Positive Rate)"
    ) +
    theme_minimal() +
    theme(
      text = element_text(size = 9),              # base text size
      axis.title = element_text(size = 9),
      axis.text = element_text(size = 9),
      plot.title = element_text(size = 9),
      legend.text = element_text(size = 9),
      legend.title = element_text(size = 9)
    )
  ggsave('ML_1_3_test.pdf', width = 2.5, height = 2.3)
  
  # Create a data frame of predictions and true labels
  df_pred <- data.frame(
    true_label     = true_label,
    predicted_prob = rf_prob
  )
  
  # Make sure true_label is a factor with meaningful levels
  df_pred$true_label <- as.factor(df_pred$true_label)
  
  p = wilcox.test(predicted_prob~true_label, data = df_pred)
  p = formatC(p$p.value, format = "e", digits = 2)
  
  # Plot predicted probabilities by true label
  ggplot(df_pred, aes(x = true_label, y = predicted_prob, fill = true_label)) +
    geom_violin(trim=T, aes(fill=true_label), lwd = 0.3)+
    geom_jitter(size = 1, alpha= 0.3)+theme_bw()+
    scale_fill_manual(values= mycolors[[2]]) +
    labs(
      title = paste0("p-value = ", p),
      x = "True Class Label",
      y = "Predicted Probability"
    ) +
    theme_minimal() +
    theme(
      text = element_text(size = 9),
      axis.title = element_text(size = 9),
      axis.text = element_text(size = 9),
      legend.position = "none",
      plot.title = element_text(size = 9)
    )
  ggsave('ML_1_3_test_box.pdf', width = 2, height = 2.3)
}

# others modeling and TCGA testing 244 DEG set
{
  # Load required packages
  library(ggplot2)
  library(pROC)
  library(caret)
  library(randomForest)
  
  set.seed(123)  # for reproducibility
  
  # Combine input and output into one data frame
  data_all <- cbind(input_all, output_all)
  colnames(data_all)[ncol(data_all)] <- "label"
  
  # Ensure the label is a factor (required for classification)
  data_all$label <- as.factor(data_all$label)
  colnames(data_all) = str_replace_all(colnames(data_all), '-', "_")
  {
    # 
    keep = metadata_all_participant$BioProject != "TCGA_PanCancer_Atlas"; sum(keep); sum(!keep)
    train_data <- data_all[keep, ]
    test_data <- data_all[!keep, ]
    
    # Train random forest model
    rf_model <- randomForest(label ~ ., data = train_data, ntree = as.integer(nrow(train_data)/2), importance = TRUE)
    
    # Predict class probabilities on the test set
    rf_prob <- predict(rf_model, newdata = test_data, type = "prob")[, 2]  # probability of class 1
    true_label <- test_data$label
    
    {
      ML_data = data.frame(PATIENT_ID = row.names(test_data), Predicted_score = as.numeric(as.character(rf_prob)), 
                           True_label = true_label)
      
      library(dplyr)
      library(tidyr)
      ML_data$PATIENT_ID = str_remove_all(ML_data$PATIENT_ID, '_.*')
      ML_data_wide <- ML_data %>%
        pivot_wider(
          id_cols = PATIENT_ID,
          names_from = True_label,
          values_from = Predicted_score
        )
      
    }
    
    # Compute ROC
    roc_obj <- roc(response = true_label, predictor = rf_prob)
    
    # Prepare data for ggplot2
    roc_df <- data.frame(
      specificity = rev(roc_obj$specificities),
      sensitivity = rev(roc_obj$sensitivities)
    )
    
    p = formatC(roc_obj$auc, format = "f", digits = 2) 
    # Plot ROC curve with ggplot2
    ggplot(roc_df, aes(x = 1 - specificity, y = sensitivity)) +
      geom_line(color = "black", size = 0.5) +
      geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "gray") +
      labs(
        title = paste("AUC = ",as.numeric(as.character(p))),
        x = "1 - Specificity (False Positive Rate)",
        y = "Sensitivity (True Positive Rate)"
      ) +
      theme_minimal() +
      theme(
        text = element_text(size = 9),              # base text size
        axis.title = element_text(size = 9),
        axis.text = element_text(size = 9),
        plot.title = element_text(size = 9),
        legend.text = element_text(size = 9),
        legend.title = element_text(size = 9)
      )
    ggsave('ML_TCGA_test.pdf', width = 2.5, height = 2.3)
    
    # Create a data frame of predictions and true labels
    df_pred <- data.frame(
      true_label     = true_label,
      predicted_prob = rf_prob
    )
    
    # Make sure true_label is a factor with meaningful levels
    df_pred$true_label <- as.factor(df_pred$true_label)
    df_pred = df_pred[!is.na(df_pred$true_label),]
    
    p = wilcox.test(predicted_prob~true_label, data = df_pred)
    p = formatC(p$p.value, format = "e", digits = 2)
    
    # Plot predicted probabilities by true label
    ggplot(df_pred, aes(x = true_label, y = predicted_prob, fill = true_label)) +
      geom_violin(trim=T, aes(fill=true_label), lwd = 0.3)+
      geom_boxplot(fill='white', color="black", outlier.shape=NA, width=0.1) +
      geom_jitter(size = 1, alpha= 0.3)+theme_bw()+
      scale_fill_manual(values= mycolors[[2]]) +
      labs(
        title = paste0("p-value = ", p),
        x = "True Class Label",
        y = "Predicted Probability"
      ) +
      theme_minimal() +
      theme(
        text = element_text(size = 9),
        axis.title = element_text(size = 9),
        axis.text = element_text(size = 9),
        legend.position = "none",
        plot.title = element_text(size = 9)
      )
    ggsave('ML_TCGA_test_box.pdf', width = 2, height = 2.3)
  }
  
}

# RNA-seq modeling and single cell sequencing testing 244 gene set
{
  # Load required packages
  library(ggplot2)
  library(pROC)
  library(caret)
  library(randomForest)
  
  set.seed(123)  # for reproducibility
  
  # Combine input and output into one data frame
  data_all <- cbind(input_all, output_all)
  colnames(data_all)[ncol(data_all)] <- "label"
  
  # Ensure the label is a factor (required for classification)
  data_all$label <- as.factor(data_all$label)
  
  # PRJNA545296
  {
    # 
    keep = metadata_all_participant$BioProject != "PRJNA545296" & metadata_all_participant$BioProject != "PRJNA490686"
    train_data <- data_all[keep, ]
    
    keep = metadata_all_participant$BioProject == "PRJNA545296"
    test_data <- data_all[keep, ]
    
    # Train random forest model
    rf_model <- randomForest(label ~ ., data = train_data, ntree = as.integer(nrow(train_data)/2), importance = TRUE)
    
    # Predict class probabilities on the test set
    rf_prob <- predict(rf_model, newdata = test_data, type = "prob")[, 2]  # probability of class 1
    true_label <- test_data$label
    
    # Compute ROC
    roc_obj <- roc(response = true_label, predictor = rf_prob)
    
    # Prepare data for ggplot2
    roc_df <- data.frame(
      specificity = rev(roc_obj$specificities),
      sensitivity = rev(roc_obj$sensitivities)
    )
    
    p = formatC(roc_obj$auc, format = "f", digits = 2) 
    
    # Plot ROC curve with ggplot2
    ggplot(roc_df, aes(x = 1 - specificity, y = sensitivity)) +
      geom_line(color = "black", size = 0.5) +
      geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "gray") +
      labs(
        title = paste("AUC = ",as.numeric(as.character(p))),
        x = "1 - Specificity (False Positive Rate)",
        y = "Sensitivity (True Positive Rate)"
      ) +
      theme_minimal() +
      theme(
        text = element_text(size = 9),              # base text size
        axis.title = element_text(size = 9),
        axis.text = element_text(size = 9),
        plot.title = element_text(size = 9),
        legend.text = element_text(size = 9),
        legend.title = element_text(size = 9)
      )
    ggsave('ML_PRJNA545296_test.pdf', width = 2.5, height = 2.3)
    
    # Create a data frame of predictions and true labels
    df_pred <- data.frame(
      true_label     = true_label,
      predicted_prob = rf_prob
    )
    
    # Make sure true_label is a factor with meaningful levels
    df_pred$true_label <- as.factor(df_pred$true_label)
    
    p = wilcox.test(predicted_prob~true_label, data = df_pred)
    p = formatC(p$p.value, format = "e", digits = 2)
    
    # Plot predicted probabilities by true label
    ggplot(df_pred, aes(x = true_label, y = predicted_prob, fill = true_label)) +
      geom_violin(trim=T, aes(fill=true_label), lwd = 0.3)+
      geom_boxplot(fill='white', color="black", outlier.shape=NA, width=0.1) +
      geom_jitter(size = 1, alpha= 0.3)+theme_bw()+
      scale_fill_manual(values= mycolors[[2]]) +
      labs(
        title = paste0("p-value = ", p),
        x = "True Class Label",
        y = "Predicted Probability"
      ) +
      theme_minimal() +
      theme(
        text = element_text(size = 9),
        axis.title = element_text(size = 9),
        axis.text = element_text(size = 9),
        legend.position = "none",
        plot.title = element_text(size = 9)
      )
    ggsave('ML_PRJNA545296_test_box.pdf', width = 2, height = 2.3)
  }
  
  # PRJNA490686
  {
    DEG = read.csv(paste0(root_wd,'/results/DEG/DEG/DEG_Tissue_Tumor_vs_Normal.csv'))
    input_all_2 = as.data.frame(t(normalized_df))
    input_all_2 = input_all_2[,colnames(input_all_2) %in% DEG$X[DEG$padj <=0.001 & abs(DEG$log2FoldChange) >=3]]
    input_all_2 = as.data.frame(scale(input_all_2))
    
    output_all = metadata_all_participant$Tissue
    output_all = as.factor(output_all)
    
    # Combine input and output into one data frame
    data_all_2 <- cbind(input_all_2, output_all)
    colnames(data_all_2)[ncol(data_all_2)] <- "label"
    
    # 
    keep = metadata_all_participant$BioProject != "PRJNA545296" & metadata_all_participant$BioProject != "PRJNA490686"
    train_data <- data_all_2[keep, ]
    
    keep = metadata_all_participant$BioProject == "PRJNA490686"
    test_data <- data_all_2[keep, ]
    
    # Train random forest model
    rf_model <- randomForest(label ~ ., data = train_data, ntree = as.integer(nrow(train_data)/2), importance = TRUE)
    
    # Predict class probabilities on the test set
    rf_prob <- predict(rf_model, newdata = test_data, type = "prob")[, 2]  # probability of class 1
    true_label <- test_data$label
    
    # Compute ROC
    roc_obj <- roc(response = true_label, predictor = rf_prob)
    
    # Prepare data for ggplot2
    roc_df <- data.frame(
      specificity = rev(roc_obj$specificities),
      sensitivity = rev(roc_obj$sensitivities)
    )
    
    p = formatC(roc_obj$auc, format = "f", digits = 2) 
    
    # Plot ROC curve with ggplot2
    ggplot(roc_df, aes(x = 1 - specificity, y = sensitivity)) +
      geom_line(color = "black", size = 0.5) +
      geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "gray") +
      labs(
        title = paste("AUC = ",as.numeric(as.character(p))),
        x = "1 - Specificity (False Positive Rate)",
        y = "Sensitivity (True Positive Rate)"
      ) +
      theme_minimal() +
      theme(
        text = element_text(size = 9),              # base text size
        axis.title = element_text(size = 9),
        axis.text = element_text(size = 9),
        plot.title = element_text(size = 9),
        legend.text = element_text(size = 9),
        legend.title = element_text(size = 9)
      )
    ggsave('ML_PRJNA490686_test.pdf', width = 2.5, height = 2.3)
    
    # Create a data frame of predictions and true labels
    df_pred <- data.frame(
      true_label     = true_label,
      predicted_prob = 1-rf_prob
    )
    
    # Make sure true_label is a factor with meaningful levels
    df_pred$true_label <- as.factor(df_pred$true_label)
    
    p= wilcox.test(predicted_prob~true_label, data = df_pred)
    p = formatC(p$p.value, format = "e", digits = 2)
    # Plot predicted probabilities by true label
    ggplot(df_pred, aes(x = true_label, y = predicted_prob, fill = true_label)) +
      geom_violin(trim=T, aes(fill=true_label), lwd = 0.3)+
      geom_boxplot(fill='white', color="black", outlier.shape=NA, width=0.1) +
      geom_jitter(size = 0.5, alpha= 0.3)+theme_bw()+
      scale_fill_manual(values= mycolors[[2]]) +
      labs(
        title = paste0("p-value = ", p),
        x = "True Class Label",
        y = "Predicted Probability"
      ) +
      theme_minimal() +
      theme(
        text = element_text(size = 9),
        axis.title = element_text(size = 9),
        axis.text = element_text(size = 9),
        legend.position = "none",
        plot.title = element_text(size = 9)
      )
    ggsave('ML_PRJNA490686_test_box.pdf', width = 2, height = 2.3)
  }
}

# Recursive Feature Elimination (RFE) using other datasets to establish model and TCGA to test
{
  # Load required packages
  library(ggplot2)
  library(pROC)
  library(caret)
  library(randomForest)
  
  set.seed(123)  # for reproducibility
  
  # Combine input and output into one data frame
  data_all <- cbind(input_all, output_all)
  colnames(data_all)[ncol(data_all)] <- "label"
  
  # Ensure the label is a factor (required for classification)
  data_all$label <- as.factor(data_all$label)
  
  keep = metadata_all_participant$BioProject != "TCGA_PanCancer_Atlas"
  train_data <- data_all[keep, ]
  test_data <- data_all[!keep, ]
  train_output = train_data$label
  train_data$label = NULL
  test_output = test_data$label
  test_data$label = NULL
  
  ctrl <- rfeControl(functions = rfFuncs, method = "cv", number = 5, verbose = FALSE)
  
  selected_genes_all = vector()
  n = sample(1:1000, 100)
  for (x in n) {
    set.seed(x)
    
    # Step 2: Run RFE to select < 90 genes
    rfe_result <- rfe(
      x = train_data,
      y = train_output,
      sizes = seq(2, 50, by = 2),  # Try feature subsets of size 10 to 90
      rfeControl = ctrl
    )
    selected_genes_all <- c(selected_genes_all, predictors(rfe_result))
    
  }
  
  selected_genes_all = as.data.frame(table(selected_genes_all))
  write.csv(selected_genes_all, "selected_genes.csv", row.names = F, col.names = F)
  selected_genes_all = read.csv( "selected_genes.csv")
  selected_genes = selected_genes_all$selected_genes_all[selected_genes_all$Freq >= 50]
  length(selected_genes)  # should be <= 90
  
  selected_genes_all = selected_genes_all[order(selected_genes_all$Freq, decreasing = T),]
  colnames(selected_genes_all) = c("Gene", "Frequency")
  selected_genes_all = selected_genes_all[selected_genes_all$Frequency >=50,]
  selected_genes_all$Gene = factor(selected_genes_all$Gene, levels = selected_genes_all$Gene)
  ggplot(selected_genes_all, aes(x = Gene, y = Frequency)) +
    geom_col(fill = as.character(mycolors[[1]])[1], alpha = 0.8) +
    theme_bw() +
    theme(
      text = element_text(size = 9),              # base text size
      axis.title = element_text(size = 9),
      axis.text = element_text(size = 9),
      plot.title = element_text(size = 9),
      legend.text = element_text(size = 9),
      legend.title = element_text(size = 9),
      axis.text.x = element_text(angle = 45, hjust = 1))
  ggsave("RFE_frq.pdf", width = 4, height = 2)
  
  
  # Step 4: Train RF model using selected features
  test_data_2 <- test_data[, selected_genes]
  rf_model_rfe <- randomForest(x = test_data_2, y = as.factor(test_output), ntree = length(selected_genes), importance = TRUE)
  
  # Step 5: Align TCGA input to selected features
  missing_genes <- setdiff(selected_genes, colnames(test_data_2))
  common_genes <- intersect(selected_genes, colnames(test_data_2))
  
  # Create aligned TCGA matrix
  input_all_TCGA_selected <- as.data.frame(matrix(0, nrow = nrow(test_data_2), ncol = length(selected_genes)))
  colnames(input_all_TCGA_selected) <- selected_genes
  rownames(input_all_TCGA_selected) <- rownames(test_data_2)
  
  # Fill in available genes
  input_all_TCGA_selected[, common_genes] <- test_data_2[, common_genes]
  
  # Step 6: Predict on TCGA
  rf_pred_TCGA_rfe_prob <- predict(rf_model_rfe, newdata = input_all_TCGA_selected, type = "prob")[, 2]
  
  # Ensure output is factor
  output_all_TCGA <- as.factor(test_output)
  
  {
    ML_data = data.frame(PATIENT_ID = row.names(test_data_2), Predicted_score = as.numeric(as.character(rf_pred_TCGA_rfe_prob)), 
                         True_label = output_all_TCGA)
    
    library(dplyr)
    library(tidyr)
    ML_data$PATIENT_ID = str_remove_all(ML_data$PATIENT_ID, '_.*')
    ML_data_wide <- ML_data %>%
      pivot_wider(
        id_cols = PATIENT_ID,
        names_from = True_label,
        values_from = Predicted_score
      )
    
  }
  
  # Compute ROC
  roc_TCGA_rfe <- roc(response = output_all_TCGA, predictor = rf_pred_TCGA_rfe_prob)
  
  # Plot ROC
  roc_df <- data.frame(
    specificity = rev(roc_TCGA_rfe$specificities),
    sensitivity = rev(roc_TCGA_rfe$sensitivities)
  )
  
  roc_TCGA_rfe
  ggplot(roc_df, aes(x = 1 - specificity, y = sensitivity)) +
    geom_line(color = "black", size = 0.5) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed") +
    labs(
      title = paste("ROC Curve on TCGA\nRFE-selected genes, n = ", length(selected_genes),"\nAUC =", round(auc(roc_TCGA_rfe), 3), ")"),
      x = "1 - Specificity",
      y = "Sensitivity"
    ) +
    theme_minimal() +
    theme(
      text = element_text(size = 9),
      axis.title = element_text(size = 9),
      axis.text = element_text(size = 9),
      plot.title = element_text(size = 9)
    )
  ggsave('ML_TCGA_test_rfe.pdf', width = 2.5, height = 2.5)
  
  # Create a data frame of predictions and true labels
  df_pred <- data.frame(
    true_label     = output_all_TCGA,
    predicted_prob = rf_pred_TCGA_rfe_prob
  )
  
  # Make sure true_label is a factor with meaningful levels
  df_pred$true_label <- as.factor(df_pred$true_label)
  
  p = wilcox.test(predicted_prob~true_label, data = df_pred)
  p = formatC(p$p.value, format = "e", digits = 2) 
  # Plot predicted probabilities by true label
  ggplot(df_pred, aes(x = true_label, y = predicted_prob, fill = true_label)) +
    geom_violin(trim=T, aes(fill=true_label), lwd = 0.3)+
    geom_jitter(size = 0.5, alpha= 0.3)+theme_bw()+
    scale_fill_manual(values= mycolors[[2]]) +
    labs(
      title = paste0("p-value = ", p),
      x = "True Class Label",
      y = "Predicted Probability"
    ) +
    theme_minimal() +
    theme(
      text = element_text(size = 9),
      axis.title = element_text(size = 9),
      axis.text = element_text(size = 9),
      legend.position = "none",
      plot.title = element_text(size = 9)
    )
  ggsave('ML_TCGA_test_box_rfe.pdf', width = 2, height = 2.3)
}

# RNA-seq modeling and single cell sequencing testing using RFE
{
  input_all = as.data.frame(t(normalized_df))
  DEG = read.csv(paste0(root_wd,'/results/ML/selected_genes.csv'))
  DEG = DEG$selected_genes_all[DEG$Freq >=50]
  input_all = input_all[,colnames(input_all) %in% DEG]
  
  output_all = metadata_all_participant$Tissue
  output_all = as.factor(output_all)
  
  # Load required packages
  library(ggplot2)
  library(pROC)
  library(caret)
  library(randomForest)
  
  set.seed(123)  # for reproducibility
  
  # Combine input and output into one data frame
  data_all <- cbind(input_all, output_all)
  colnames(data_all)[ncol(data_all)] <- "label"
  
  # Ensure the label is a factor (required for classification)
  data_all$label <- as.factor(data_all$label)
  
  # PRJNA545296
  {
    # 
    keep = metadata_all_participant$BioProject != "PRJNA545296" & metadata_all_participant$BioProject != "PRJNA490686"
    train_data <- data_all[keep, ]
    
    keep = metadata_all_participant$BioProject == "PRJNA545296"
    test_data <- data_all[keep, ]
    
    # Train random forest model
    rf_model <- randomForest(label ~ ., data = train_data, ntree = as.integer(nrow(train_data)/2), importance = TRUE)
    
    # Predict class probabilities on the test set
    rf_prob <- predict(rf_model, newdata = test_data, type = "prob")[, 2]  # probability of class 1
    true_label <- test_data$label
    
    # Compute ROC
    roc_obj <- roc(response = true_label, predictor = rf_prob)
    
    # Prepare data for ggplot2
    roc_df <- data.frame(
      specificity = rev(roc_obj$specificities),
      sensitivity = rev(roc_obj$sensitivities)
    )
    
    p = formatC(roc_obj$auc, format = "f", digits = 2) 
    
    # Plot ROC curve with ggplot2
    ggplot(roc_df, aes(x = 1 - specificity, y = sensitivity)) +
      geom_line(color = "black", size = 0.5) +
      geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "gray") +
      labs(
        title = paste("AUC = ",as.numeric(as.character(p))),
        x = "1 - Specificity (False Positive Rate)",
        y = "Sensitivity (True Positive Rate)"
      ) +
      theme_minimal() +
      theme(
        text = element_text(size = 9),              # base text size
        axis.title = element_text(size = 9),
        axis.text = element_text(size = 9),
        plot.title = element_text(size = 9),
        legend.text = element_text(size = 9),
        legend.title = element_text(size = 9)
      )
    ggsave('ML_PRJNA545296_test_RFE.pdf', width = 2.5, height = 2.3)
    
    # Create a data frame of predictions and true labels
    df_pred <- data.frame(
      true_label     = true_label,
      predicted_prob = rf_prob
    )
    
    # Make sure true_label is a factor with meaningful levels
    df_pred$true_label <- as.factor(df_pred$true_label)
    
    p = wilcox.test(predicted_prob~true_label, data = df_pred)
    p = formatC(p$p.value, format = "e", digits = 2)
    
    # Plot predicted probabilities by true label
    ggplot(df_pred, aes(x = true_label, y = predicted_prob, fill = true_label)) +
      geom_violin(trim=T, aes(fill=true_label), lwd = 0.3)+
      geom_boxplot(fill='white', color="black", outlier.shape=NA, width=0.1) +
      geom_jitter(size = 1, alpha= 0.3)+theme_bw()+
      scale_fill_manual(values= mycolors[[2]]) +
      labs(
        title = paste0("p-value = ", p),
        x = "True Class Label",
        y = "Predicted Probability"
      ) +
      theme_minimal() +
      theme(
        text = element_text(size = 9),
        axis.title = element_text(size = 9),
        axis.text = element_text(size = 9),
        legend.position = "none",
        plot.title = element_text(size = 9)
      )
    ggsave('ML_PRJNA545296_test_box_RFE.pdf', width = 2, height = 2.3)
  }
  
  # PRJNA490686
  {
    
    keep = metadata_all_participant$BioProject == "PRJNA490686"; sum(keep)
    test_data <- data_all[keep, ]
    
    # Train random forest model
    rf_model <- randomForest(label ~ ., data = train_data, ntree = as.integer(nrow(train_data)/2), importance = TRUE)
    
    # Predict class probabilities on the test set
    rf_prob <- predict(rf_model, newdata = test_data, type = "prob")[, 2]  # probability of class 1
    true_label <- test_data$label
    
    # Compute ROC
    roc_obj <- roc(response = true_label, predictor = rf_prob)
    
    # Prepare data for ggplot2
    roc_df <- data.frame(
      specificity = rev(roc_obj$specificities),
      sensitivity = rev(roc_obj$sensitivities)
    )
    
    p = formatC(roc_obj$auc, format = "f", digits = 2) 
    
    # Plot ROC curve with ggplot2
    ggplot(roc_df, aes(x = 1 - specificity, y = sensitivity)) +
      geom_line(color = "black", size = 0.5) +
      geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "gray") +
      labs(
        title = paste("AUC = ",as.numeric(as.character(p))),
        x = "1 - Specificity (False Positive Rate)",
        y = "Sensitivity (True Positive Rate)"
      ) +
      theme_minimal() +
      theme(
        text = element_text(size = 9),              # base text size
        axis.title = element_text(size = 9),
        axis.text = element_text(size = 9),
        plot.title = element_text(size = 9),
        legend.text = element_text(size = 9),
        legend.title = element_text(size = 9)
      )
    ggsave('ML_PRJNA490686_test_RFE.pdf', width = 2.5, height = 2.3)
    
    # Create a data frame of predictions and true labels
    df_pred <- data.frame(
      true_label     = true_label,
      predicted_prob = 1-rf_prob
    )
    
    # Make sure true_label is a factor with meaningful levels
    df_pred$true_label <- as.factor(df_pred$true_label)
    
    p= wilcox.test(predicted_prob~true_label, data = df_pred)
    p = formatC(p$p.value, format = "e", digits = 2)
    # Plot predicted probabilities by true label
    ggplot(df_pred, aes(x = true_label, y = predicted_prob, fill = true_label)) +
      geom_violin(trim=T, aes(fill=true_label), lwd = 0.3)+
      geom_boxplot(fill='white', color="black", outlier.shape=NA, width=0.1) +
      geom_jitter(size = 0.5, alpha= 0.3)+theme_bw()+
      scale_fill_manual(values= mycolors[[2]]) +
      labs(
        title = paste0("p-value = ", p),
        x = "True Class Label",
        y = "Predicted Probability"
      ) +
      theme_minimal() +
      theme(
        text = element_text(size = 9),
        axis.title = element_text(size = 9),
        axis.text = element_text(size = 9),
        legend.position = "none",
        plot.title = element_text(size = 9)
      )
    ggsave('ML_PRJNA490686_test_box_RFE.pdf', width = 2, height = 2.3)
  }
}

# RNA-seq modeling and single cell sequencing testing using all DEGs
{
  input_all = as.data.frame(t(normalized_df))
  DEG = read.csv(paste0(root_wd,'/results/DEG/DEG/DEG_Tissue_Tumor_vs_Normal.csv'))
  input_all = input_all[,colnames(input_all) %in% DEG$X[DEG$padj <=0.05 & abs(DEG$log2FoldChange) >=1]]
  input_all = as.data.frame(scale(input_all))
  
  output_all = metadata_all_participant$Tissue
  output_all = as.factor(output_all)
  
  # Load required packages
  library(ggplot2)
  library(pROC)
  library(caret)
  library(randomForest)
  
  set.seed(123)  # for reproducibility
  
  # Combine input and output into one data frame
  data_all <- cbind(input_all, output_all)
  colnames(data_all)[ncol(data_all)] <- "label"
  
  # Ensure the label is a factor (required for classification)
  data_all$label <- as.factor(data_all$label)
  
  # PRJNA545296
  {
    # 
    keep = metadata_all_participant$BioProject != "PRJNA545296" & metadata_all_participant$BioProject != "PRJNA490686"
    train_data <- data_all[keep, ]
    
    keep = metadata_all_participant$BioProject == "PRJNA545296"
    test_data <- data_all[keep, ]
    
    # Train random forest model
    rf_model <- randomForest(label ~ ., data = train_data, ntree = as.integer(nrow(train_data)/2), importance = TRUE)
    
    # Predict class probabilities on the test set
    rf_prob <- predict(rf_model, newdata = test_data, type = "prob")[, 2]  # probability of class 1
    true_label <- test_data$label
    
    # Compute ROC
    roc_obj <- roc(response = true_label, predictor = rf_prob)
    
    # Prepare data for ggplot2
    roc_df <- data.frame(
      specificity = rev(roc_obj$specificities),
      sensitivity = rev(roc_obj$sensitivities)
    )
    
    p = formatC(roc_obj$auc, format = "f", digits = 2) 
    
    # Plot ROC curve with ggplot2
    ggplot(roc_df, aes(x = 1 - specificity, y = sensitivity)) +
      geom_line(color = "black", size = 0.5) +
      geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "gray") +
      labs(
        title = paste("AUC = ",as.numeric(as.character(p))),
        x = "1 - Specificity (False Positive Rate)",
        y = "Sensitivity (True Positive Rate)"
      ) +
      theme_minimal() +
      theme(
        text = element_text(size = 9),              # base text size
        axis.title = element_text(size = 9),
        axis.text = element_text(size = 9),
        plot.title = element_text(size = 9),
        legend.text = element_text(size = 9),
        legend.title = element_text(size = 9)
      )
    ggsave('ML_PRJNA545296_test_all_5590.pdf', width = 2.5, height = 2.3)
    
    # Create a data frame of predictions and true labels
    df_pred <- data.frame(
      true_label     = true_label,
      predicted_prob = rf_prob
    )
    
    # Make sure true_label is a factor with meaningful levels
    df_pred$true_label <- as.factor(df_pred$true_label)
    
    p = wilcox.test(predicted_prob~true_label, data = df_pred)
    p = formatC(p$p.value, format = "e", digits = 2)
    
    # Plot predicted probabilities by true label
    ggplot(df_pred, aes(x = true_label, y = predicted_prob, fill = true_label)) +
      geom_violin(trim=T, aes(fill=true_label), lwd = 0.3)+
      geom_boxplot(fill='white', color="black", outlier.shape=NA, width=0.1) +
      geom_jitter(size = 1, alpha= 0.3)+theme_bw()+
      scale_fill_manual(values= mycolors[[2]]) +
      labs(
        title = paste0("p-value = ", p),
        x = "True Class Label",
        y = "Predicted Probability"
      ) +
      theme_minimal() +
      theme(
        text = element_text(size = 9),
        axis.title = element_text(size = 9),
        axis.text = element_text(size = 9),
        legend.position = "none",
        plot.title = element_text(size = 9)
      )
    ggsave('ML_PRJNA545296_test_box_all_5590.pdf', width = 2, height = 2.3)
  }
  
  # PRJNA490686
  {
    
    keep = metadata_all_participant$BioProject == "PRJNA490686"; sum(keep)
    test_data <- data_all[keep, ]
    
    # Train random forest model
    rf_model <- randomForest(label ~ ., data = train_data, ntree = as.integer(nrow(train_data)/2), importance = TRUE)
    
    # Predict class probabilities on the test set
    rf_prob <- predict(rf_model, newdata = test_data, type = "prob")[, 2]  # probability of class 1
    true_label <- test_data$label
    
    # Compute ROC
    roc_obj <- roc(response = true_label, predictor = rf_prob)
    
    # Prepare data for ggplot2
    roc_df <- data.frame(
      specificity = rev(roc_obj$specificities),
      sensitivity = rev(roc_obj$sensitivities)
    )
    
    p = formatC(roc_obj$auc, format = "f", digits = 2) 
    
    # Plot ROC curve with ggplot2
    ggplot(roc_df, aes(x = 1 - specificity, y = sensitivity)) +
      geom_line(color = "black", size = 0.5) +
      geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "gray") +
      labs(
        title = paste("AUC = ",as.numeric(as.character(p))),
        x = "1 - Specificity (False Positive Rate)",
        y = "Sensitivity (True Positive Rate)"
      ) +
      theme_minimal() +
      theme(
        text = element_text(size = 9),              # base text size
        axis.title = element_text(size = 9),
        axis.text = element_text(size = 9),
        plot.title = element_text(size = 9),
        legend.text = element_text(size = 9),
        legend.title = element_text(size = 9)
      )
    ggsave('ML_PRJNA490686_test_all_5590.pdf', width = 2.5, height = 2.3)
    
    # Create a data frame of predictions and true labels
    df_pred <- data.frame(
      true_label     = true_label,
      predicted_prob = 1-rf_prob
    )
    
    # Make sure true_label is a factor with meaningful levels
    df_pred$true_label <- as.factor(df_pred$true_label)
    
    p= wilcox.test(predicted_prob~true_label, data = df_pred)
    p = formatC(p$p.value, format = "e", digits = 2)
    # Plot predicted probabilities by true label
    ggplot(df_pred, aes(x = true_label, y = predicted_prob, fill = true_label)) +
      geom_violin(trim=T, aes(fill=true_label), lwd = 0.3)+
      geom_boxplot(fill='white', color="black", outlier.shape=NA, width=0.1) +
      geom_jitter(size = 0.5, alpha= 0.3)+theme_bw()+
      scale_fill_manual(values= mycolors[[2]]) +
      labs(
        title = paste0("p-value = ", p),
        x = "True Class Label",
        y = "Predicted Probability"
      ) +
      theme_minimal() +
      theme(
        text = element_text(size = 9),
        axis.title = element_text(size = 9),
        axis.text = element_text(size = 9),
        legend.position = "none",
        plot.title = element_text(size = 9)
      )
    ggsave('ML_PRJNA490686_test_box_all_5590.pdf', width = 2, height = 2.3)
  }
}

# correlation between ML_score (RFE) & metadata
{
  ML_data_wide$PATIENT_ID = str_remove_all(ML_data_wide$PATIENT_ID, '_.*')
  ML_data_wide$Delta = ML_data_wide$Tumor - ML_data_wide$Normal
  
  # get metadata
  {
    metadata = read.delim('data_clinical_patient.txt', header = T)
    treatment = read.delim('data_timeline_treatment.txt', header = T)
    colnames(metadata) = metadata[4,]
    metadata = metadata[-c(1:4),]
    metadata$treatment = NA; metadata$TOBACCO_SMOKING_HISTORY_INDICATOR = NA;metadata$SMOKING_YEAR_STARTED = NA;
    metadata$SMOKING_YEAR_STOPPED = NA;metadata$SMOKING_PACK_YEARS = NA;
    metadata_2 = read.delim('data_clinical_patient_2.txt', header = T)
    colnames(metadata_2) = metadata_2[4,]
    metadata_2 = metadata_2[-c(1:4),]
    
    for (a in 1: nrow(metadata)) {
      n = which(treatment$PATIENT_ID == metadata$PATIENT_ID[a])
      if (length(n) == 1) {
        metadata$treatment[a] = treatment$TREATMENT_TYPE[n]
      } else {next}
      
      n = which(metadata_2$PATIENT_ID == metadata$PATIENT_ID[a])
      if (length(n) == 1) {
        metadata$TOBACCO_SMOKING_HISTORY_INDICATOR[a] = metadata_2$TOBACCO_SMOKING_HISTORY_INDICATOR[n]
        metadata$SMOKING_YEAR_STARTED[a] = metadata_2$SMOKING_YEAR_STARTED[n]
        metadata$SMOKING_YEAR_STOPPED[a] = metadata_2$SMOKING_YEAR_STOPPED[n]
        metadata$SMOKING_PACK_YEARS[a] = metadata_2$SMOKING_PACK_YEARS[n]
      }
    }
    
    treatment = treatment[,colnames(treatment) %in% c("PATIENT_ID", 'EVENT_TYPE', 'TREATMENT_TYPE')]
    treatment$EVENT_TYPE = 'Y'
    
    treatment_wide <- treatment %>%
      pivot_wider(
        id_cols = PATIENT_ID,
        names_from = TREATMENT_TYPE,
        values_from = EVENT_TYPE
      )
    
    treatment_wide = as.data.frame(treatment_wide)
    treatment_wide[] = lapply(treatment_wide, function(x) as.character(x))
    keep = treatment_wide == 'NULL'; sum(keep)
    treatment_wide[keep] = 'No'
    treatment_wide[] <- lapply(treatment_wide, function(col) {
      if (is.character(col) | is.factor(col)) {
        ifelse(grepl("Y", col), "Yes", col)
      } else {
        col
      }
    })
    
    metadata$PATIENT_ID = str_replace_all(metadata$PATIENT_ID, '-','.')
    treatment_wide$PATIENT_ID = str_replace_all(treatment_wide$PATIENT_ID, '-','.')
    
    library(dplyr)
    # Merge df1 and df2 based only on df1
    merged_df <- merge(ML_data_wide, metadata, by = "PATIENT_ID", all.x = TRUE)
    
    # Merge the result with df3, again only keeping df1 samples
    metadata <- merge(merged_df, treatment_wide, by = "PATIENT_ID", all.x = TRUE)
    metadata = metadata[,!str_detect(colnames(metadata), '\\.x')]
    colnames(metadata) = str_remove_all(colnames(metadata), '\\.y')
    metadata[metadata == ''] = NA
    
  }
  
  setwd(paste0(root_wd,'/results/'))
  if (!dir.exists('ML/RFE')) {
    dir.create('ML/RFE')
  }
  setwd(paste0(root_wd,'/results/ML/RFE'))
  
  # plot predicted tumor score
  {
    # 1 OS_STATUS
    {
      data = metadata
      data$OS_MONTHS = as.numeric(as.character(data$OS_MONTHS))
      data <- data %>% mutate(OS_STATUS = recode(OS_STATUS, `0:LIVING` = 0, `1:DECEASED` = 1))
      
      data$OS_STATUS = as.numeric(as.character(data$OS_STATUS))
      keep = data$Tumor >= mean(data$Tumor); sum(keep)
      data$value[keep] = 'High'; data$value[!keep] = 'Low'
      
      
      library(survival)
      library(survminer)
      
      df = data
      fit <- survfit(Surv(OS_MONTHS, OS_STATUS) ~ value, data = df)
      
      ggsurvplot(fit,
                 data = df,
                 pval = T,
                 conf.int = TRUE,
                 palette = c("#E97991", "#81AABC"),
                 legend.title = "Tumor score",            # remove "Tumor=" prefix
                 legend.labs = levels(df$Tumor),         # optional: keep original factor labels
                 legend = "right",                       # move legend to the right
                 xlab = "Time (Month)",
                 ylab = "Overall survival probability")                        # move legend to the right
      ggsave("Kaplan_Meier_plot_tumor_survival.pdf", width = 4.5,height = 3)
      
    }
    
    # 2 PATH_N_STAGE
    {
      # Ensure PATH_N_STAGE is factor
      data$PATH_N_STAGE <- factor(data$PATH_N_STAGE)
      
      # Perform pairwise Wilcoxon tests
      pairwise_res <- pairwise.wilcox.test(
        x = data$Tumor,
        g = data$PATH_N_STAGE,
        p.adjust.method = "fdr"   # adjust for multiple testing
      )
      kruskal.test(Tumor ~ PATH_N_STAGE, data = data)
      ggplot(data, aes(x=PATH_N_STAGE, y=Tumor)) + geom_violin(trim=T, aes(fill=PATH_N_STAGE))+
        geom_boxplot(fill='white', color="black", outlier.shape=NA, width=0.1) +
        scale_fill_manual(values = as.character(mycolors[[1]])[1:length(unique(data$PATH_N_STAGE))]) +
        geom_jitter(size = 0.1)+ theme_bw()+
        labs(x = 'Pathologic lymph node stage', 
             y = 'Tumor score')+
        theme(axis.title = element_text(size = 12), 
              axis.text = element_text(size = 12), 
              legend.position = "none")
      ggsave("tumor_score_PATH_N_STAGE.pdf", width = 3.5,height = 3)
      # N Stage	Meaning
      # N0	No regional lymph node metastasis. Cancer has not spread to nearby lymph nodes.
      # N1	Metastasis to 1–3 nearby (regional) lymph nodes. Indicates limited nodal involvement.
      # N2	Metastasis to 4 or more regional lymph nodes, or involvement of specific groups of lymph nodes depending on cancer type. Indicates more extensive nodal disease.
      # NX	Regional lymph nodes cannot be assessed. Either the lymph node status is unknown or insufficient information is available.
      
    }
    
    # 3 AJCC_PATHOLOGIC_TUMOR_STAGE
    {
      data = metadata
      # Ensure PATH_N_STAGE is factor
      data$AJCC_PATHOLOGIC_TUMOR_STAGE <- factor(data$AJCC_PATHOLOGIC_TUMOR_STAGE)
      
      # Perform pairwise Wilcoxon tests
      pairwise_res <- pairwise.wilcox.test(
        x = data$Tumor,
        g = data$AJCC_PATHOLOGIC_TUMOR_STAGE,
        p.adjust.method = "fdr"   # adjust for multiple testing
      )
      pairwise_res
      
      kruskal.test(Tumor ~ AJCC_PATHOLOGIC_TUMOR_STAGE, data = data)
      ggplot(data, aes(x=AJCC_PATHOLOGIC_TUMOR_STAGE, y=Tumor)) + geom_violin(trim=T, aes(fill=AJCC_PATHOLOGIC_TUMOR_STAGE))+
        geom_boxplot(fill='white', color="black", outlier.shape=NA, width=0.1) +
        scale_fill_manual(values = as.character(mycolors[[1]])[1:length(unique(data$AJCC_PATHOLOGIC_TUMOR_STAGE))]) +
        geom_jitter(size = 0.1)+ theme_bw()+
        labs(x = 'AJCC pathologic tumor stage', 
             y = 'Tumor score')+
        theme(axis.title = element_text(size = 12), 
              axis.text = element_text(size = 12), 
              axis.text.x = element_text(angle = 45, hjust = 1),  # rotate x-axis labels
              legend.position = "none")
      ggsave("tumor_score_AJCC_PATHOLOGIC_TUMOR_STAGE.pdf", width = 3.5,height = 3)
      # N Stage	Meaning
      # N0	No regional lymph node metastasis. Cancer has not spread to nearby lymph nodes.
      # N1	Metastasis to 1–3 nearby (regional) lymph nodes. Indicates limited nodal involvement.
      # N2	Metastasis to 4 or more regional lymph nodes, or involvement of specific groups of lymph nodes depending on cancer type. Indicates more extensive nodal disease.
      # NX	Regional lymph nodes cannot be assessed. Either the lymph node status is unknown or insufficient information is available.
      
    }    
    
    # 4 DSS_STATUS
    {
      data = metadata
      data = data[!is.na(data$DSS_STATUS),]
      data$DSS_MONTHS = as.numeric(as.character(data$DSS_MONTHS))
      data <- data %>% mutate(DSS_STATUS = recode(DSS_STATUS, `0:ALIVE OR DEAD TUMOR FREE` = 0, `1:DEAD WITH TUMOR` = 1))
      
      data$DSS_STATUS = as.numeric(as.character(data$DSS_STATUS))
      keep = data$Tumor >= mean(data$Tumor); sum(keep); nrow(data)
      data$value[keep] = 'High'; data$value[!keep] = 'Low'
      
      
      library(survival)
      library(survminer)
      
      df = data
      fit <- survfit(Surv(DSS_MONTHS, DSS_STATUS) ~ value, data = df)
      
      ggsurvplot(fit,
                 data = df,
                 pval = T,
                 conf.int = TRUE,
                 palette = c("#E97991", "#81AABC"),
                 legend.title = "Tumor score",            # remove "Tumor=" prefix
                 legend.labs = levels(df$Tumor),         # optional: keep original factor labels
                 legend = "right",                       # move legend to the right
                 xlab = "Time (Month)",
                 ylab = "Disease-specific survival probability")                        # move legend to the right
      ggsave("Kaplan_Meier_plot_DSS_MONTHS_tumor_survival.pdf", width = 4.5,height = 3)
      
    }
    
    # 5 PFS_STATUS
    {
      data = metadata
      data = data[!is.na(data$PFS_STATUS),]
      data$PFS_MONTHS = as.numeric(as.character(data$PFS_MONTHS))
      data <- data %>% mutate(PFS_STATUS = recode(PFS_STATUS, `0:CENSORED` = 0, `1:PROGRESSION` = 1))
      
      data$PFS_STATUS = as.numeric(as.character(data$PFS_STATUS))
      keep = data$Delta >= mean(data$Delta); sum(keep); nrow(data)
      data$value[keep] = 'High'; data$value[!keep] = 'Low'
      
      
      library(survival)
      library(survminer)
      
      df = data
      fit <- survfit(Surv(PFS_MONTHS, PFS_STATUS) ~ value, data = df)
      
      ggsurvplot(fit,
                 data = df,
                 pval = T,
                 conf.int = TRUE,
                 palette = c("#E97991", "#81AABC"),
                 legend.title = "Score of (tumor - normal)",            # remove "Tumor=" prefix
                 legend.labs = levels(df$Tumor),         # optional: keep original factor labels
                 legend = "right",                       # move legend to the right
                 xlab = "Time (Month)",
                 ylab = "Progress free survival probability")                        # move legend to the right
      ggsave("Kaplan_Meier_plot_PFS_MONTHS_tumor_survival.pdf", width = 4.5,height = 3.3)
      
      
      
      data = metadata
      data = data[!is.na(data$PFS_STATUS),]
      data$PFS_MONTHS = as.numeric(as.character(data$PFS_MONTHS))
      data <- data %>% mutate(PFS_STATUS = recode(PFS_STATUS, `0:CENSORED` = 0, `1:PROGRESSION` = 1))
      
      data$PFS_STATUS = as.numeric(as.character(data$PFS_STATUS))
      keep = data$Tumor >= mean(data$Tumor); sum(keep); nrow(data)
      data$value[keep] = 'High'; data$value[!keep] = 'Low'
      
      
      library(survival)
      library(survminer)
      
      df = data
      fit <- survfit(Surv(PFS_MONTHS, PFS_STATUS) ~ value, data = df)
      
      ggsurvplot(fit,
                 data = df,
                 pval = T,
                 conf.int = TRUE,
                 palette = c("#E97991", "#81AABC"),
                 legend.title = "Tumor score",            # remove "Tumor=" prefix
                 legend.labs = levels(df$Tumor),         # optional: keep original factor labels
                 legend = "right",                       # move legend to the right
                 xlab = "Time (Month)",
                 ylab = "Progress free survival probability")                        # move legend to the right
      ggsave("Kaplan_Meier_plot_PFS_MONTHS_tumor_survival.pdf", width = 4.5,height = 3.3)
      
    }
    
    
  }
  
  # plot predicted normal score
  {
    # 1 OS_STATUS
    {
      data = metadata
      data$OS_MONTHS = as.numeric(as.character(data$OS_MONTHS))
      data <- data %>% mutate(OS_STATUS = recode(OS_STATUS, `0:LIVING` = 0, `1:DECEASED` = 1))
      
      data$OS_STATUS = as.numeric(as.character(data$OS_STATUS))
      keep = data$Normal >= mean(data$Normal); sum(keep)
      data$value[keep] = 'High'; data$value[!keep] = 'Low'
      
      
      library(survival)
      library(survminer)
      
      df = data
      fit <- survfit(Surv(OS_MONTHS, OS_STATUS) ~ value, data = df)
      
      ggsurvplot(fit,
                 data = df,
                 pval = T,
                 conf.int = TRUE,
                 palette = c("#E97991", "#81AABC"),
                 legend.title = "Normal score",            # remove "Normal=" prefix
                 legend.labs = levels(df$Normal),         # optional: keep original factor labels
                 legend = "right",                       # move legend to the right
                 xlab = "Time (Month)",
                 ylab = "Overall survival probability")                        # move legend to the right
      ggsave("Kaplan_Meier_plot_Normal_survival.pdf", width = 4.5,height = 3)
      
    }
    
    # 2 PATH_N_STAGE
    {
      # Ensure PATH_N_STAGE is factor
      data$PATH_N_STAGE <- factor(data$PATH_N_STAGE)
      
      # Perform pairwise Wilcoxon tests
      pairwise_res <- pairwise.wilcox.test(
        x = data$Normal,
        g = data$PATH_N_STAGE,
        p.adjust.method = "fdr"   # adjust for multiple testing
      )
      kruskal.test(Normal ~ PATH_N_STAGE, data = data)
      ggplot(data, aes(x=PATH_N_STAGE, y=Normal)) + geom_violin(trim=T, aes(fill=PATH_N_STAGE))+
        geom_boxplot(fill='white', color="black", outlier.shape=NA, width=0.1) +
        scale_fill_manual(values = as.character(mycolors[[1]])[1:length(unique(data$PATH_N_STAGE))]) +
        geom_jitter(size = 0.1)+ theme_bw()+
        labs(x = 'Pathologic lymph node stage', 
             y = 'Normal score')+
        theme(axis.title = element_text(size = 12), 
              axis.text = element_text(size = 12), 
              legend.position = "none")
      ggsave("Normal_score_PATH_N_STAGE.pdf", width = 3.5,height = 3)
      # N Stage	Meaning
      # N0	No regional lymph node metastasis. Cancer has not spread to nearby lymph nodes.
      # N1	Metastasis to 1–3 nearby (regional) lymph nodes. Indicates limited nodal involvement.
      # N2	Metastasis to 4 or more regional lymph nodes, or involvement of specific groups of lymph nodes depending on cancer type. Indicates more extensive nodal disease.
      # NX	Regional lymph nodes cannot be assessed. Either the lymph node status is unknown or insufficient information is available.
      
    }
    
    # 3 AJCC_PATHOLOGIC_Normal_STAGE
    {
      data = metadata
      # Ensure PATH_N_STAGE is factor
      data$AJCC_PATHOLOGIC_TUMOR_STAGE <- factor(data$AJCC_PATHOLOGIC_TUMOR_STAGE)
      
      # Perform pairwise Wilcoxon tests
      pairwise_res <- pairwise.wilcox.test(
        x = data$Normal,
        g = data$AJCC_PATHOLOGIC_TUMOR_STAGE,
        p.adjust.method = "fdr"   # adjust for multiple testing
      )
      pairwise_res
      
      kruskal.test(Normal ~ AJCC_PATHOLOGIC_TUMOR_STAGE, data = data)
      ggplot(data, aes(x=AJCC_PATHOLOGIC_TUMOR_STAGE, y=Normal)) + geom_violin(trim=T, aes(fill=AJCC_PATHOLOGIC_TUMOR_STAGE))+
        geom_boxplot(fill='white', color="black", outlier.shape=NA, width=0.1) +
        scale_fill_manual(values = as.character(mycolors[[1]])[1:length(unique(data$AJCC_PATHOLOGIC_TUMOR_STAGE))]) +
        geom_jitter(size = 0.1)+ theme_bw()+
        labs(x = 'AJCC pathologic Normal stage', 
             y = 'Normal score')+
        theme(axis.title = element_text(size = 12), 
              axis.text = element_text(size = 12), 
              axis.text.x = element_text(angle = 45, hjust = 1),  # rotate x-axis labels
              legend.position = "none")
      ggsave("Normal_score_AJCC_PATHOLOGIC_Normal_STAGE.pdf", width = 3.5,height = 3)
      # N Stage	Meaning
      # N0	No regional lymph node metastasis. Cancer has not spread to nearby lymph nodes.
      # N1	Metastasis to 1–3 nearby (regional) lymph nodes. Indicates limited nodal involvement.
      # N2	Metastasis to 4 or more regional lymph nodes, or involvement of specific groups of lymph nodes depending on cancer type. Indicates more extensive nodal disease.
      # NX	Regional lymph nodes cannot be assessed. Either the lymph node status is unknown or insufficient information is available.
      
    }    
    
    # 4 DSS_STATUS
    {
      data = metadata
      data = data[!is.na(data$DSS_STATUS),]
      data$DSS_MONTHS = as.numeric(as.character(data$DSS_MONTHS))
      data <- data %>% mutate(DSS_STATUS = recode(DSS_STATUS, `0:ALIVE OR DEAD TUMOR FREE` = 0, `1:DEAD WITH TUMOR` = 1))
      
      data$DSS_STATUS = as.numeric(as.character(data$DSS_STATUS))
      keep = data$Normal >= mean(data$Normal); sum(keep); nrow(data)
      data$value[keep] = 'High'; data$value[!keep] = 'Low'
      
      
      library(survival)
      library(survminer)
      
      df = data
      fit <- survfit(Surv(DSS_MONTHS, DSS_STATUS) ~ value, data = df)
      
      ggsurvplot(fit,
                 data = df,
                 pval = T,
                 conf.int = TRUE,
                 palette = c("#E97991", "#81AABC"),
                 legend.title = "Normal score",            # remove "Normal=" prefix
                 legend.labs = levels(df$Normal),         # optional: keep original factor labels
                 legend = "right",                       # move legend to the right
                 xlab = "Time (Month)",
                 ylab = "Disease-specific survival probability")                        # move legend to the right
      ggsave("Kaplan_Meier_plot_DSS_MONTHS_Normal_survival.pdf", width = 4.5,height = 3)
      
    }
    
    # 5 PFS_STATUS
    {
      data = metadata
      data = data[!is.na(data$PFS_STATUS),]
      data$PFS_MONTHS = as.numeric(as.character(data$PFS_MONTHS))
      data <- data %>% mutate(PFS_STATUS = recode(PFS_STATUS, `0:CENSORED` = 0, `1:PROGRESSION` = 1))
      
      data$PFS_STATUS = as.numeric(as.character(data$PFS_STATUS))
      keep = data$Delta >= mean(data$Delta); sum(keep); nrow(data)
      data$value[keep] = 'High'; data$value[!keep] = 'Low'
      
      
      library(survival)
      library(survminer)
      
      df = data
      fit <- survfit(Surv(PFS_MONTHS, PFS_STATUS) ~ value, data = df)
      
      ggsurvplot(fit,
                 data = df,
                 pval = T,
                 conf.int = TRUE,
                 palette = c("#E97991", "#81AABC"),
                 legend.title = "Score of (Normal - normal)",            # remove "Normal=" prefix
                 legend.labs = levels(df$Normal),         # optional: keep original factor labels
                 legend = "right",                       # move legend to the right
                 xlab = "Time (Month)",
                 ylab = "Progress free survival probability")                        # move legend to the right
      ggsave("Kaplan_Meier_plot_PFS_MONTHS_Normal_survival.pdf", width = 4.5,height = 3.3)
      
      
      
      data = metadata
      data = data[!is.na(data$PFS_STATUS),]
      data$PFS_MONTHS = as.numeric(as.character(data$PFS_MONTHS))
      data <- data %>% mutate(PFS_STATUS = recode(PFS_STATUS, `0:CENSORED` = 0, `1:PROGRESSION` = 1))
      
      data$PFS_STATUS = as.numeric(as.character(data$PFS_STATUS))
      keep = data$Normal >= mean(data$Normal); sum(keep); nrow(data)
      data$value[keep] = 'High'; data$value[!keep] = 'Low'
      
      
      library(survival)
      library(survminer)
      
      df = data
      fit <- survfit(Surv(PFS_MONTHS, PFS_STATUS) ~ value, data = df)
      
      ggsurvplot(fit,
                 data = df,
                 pval = T,
                 conf.int = TRUE,
                 palette = c("#E97991", "#81AABC"),
                 legend.title = "Normal score",            # remove "Normal=" prefix
                 legend.labs = levels(df$Normal),         # optional: keep original factor labels
                 legend = "right",                       # move legend to the right
                 xlab = "Time (Month)",
                 ylab = "Progress free survival probability")                        # move legend to the right
      ggsave("Kaplan_Meier_plot_PFS_MONTHS_Tumor_survival.pdf", width = 4.5,height = 3.3)
      
    }
    
    
  }
}

# others modeling and TCGA testing 5590 DEG set
{
  load("save4_ML.RData")
  
  input_all = as.data.frame(t(normalized_df))
  DEG = read.csv(paste0(root_wd,'/results/DEG/DEG/DEG_Tissue_Tumor_vs_Normal.csv'))
  input_all = input_all[,colnames(input_all) %in% DEG$X[DEG$padj <=0.05 & abs(DEG$log2FoldChange) >=1]]
  input_all = as.data.frame(scale(input_all))
  
  output_all = metadata$Tissue
  output_all = as.factor(output_all)
  
  # Load required packages
  library(ggplot2)
  library(pROC)
  library(caret)
  library(randomForest)
  
  set.seed(123)  # for reproducibility
  
  # Combine input and output into one data frame
  data_all <- cbind(input_all, output_all)
  colnames(data_all)[ncol(data_all)] <- "label"
  
  # Ensure the label is a factor (required for classification)
  data_all$label <- as.factor(data_all$label)
  colnames(data_all) = str_replace_all(colnames(data_all), '-', "_")
  {
    # 
    keep = metadata_all_participant$BioProject != "TCGA_PanCancer_Atlas"; sum(keep); sum(!keep)
    train_data <- data_all[keep, ]
    test_data <- data_all[!keep, ]
    
    # Train random forest model
    rf_model <- randomForest(label ~ ., data = train_data, ntree = as.integer(nrow(train_data)/2), importance = TRUE)
    
    # Predict class probabilities on the test set
    rf_prob <- predict(rf_model, newdata = test_data, type = "prob")[, 2]  # probability of class 1
    true_label <- test_data$label
    
    {
      ML_data = data.frame(PATIENT_ID = row.names(test_data), Predicted_score = as.numeric(as.character(rf_prob)), 
                           True_label = true_label)
      
      library(dplyr)
      library(tidyr)
      ML_data$PATIENT_ID = str_remove_all(ML_data$PATIENT_ID, '_.*')
      ML_data_wide <- ML_data %>%
        pivot_wider(
          id_cols = PATIENT_ID,
          names_from = True_label,
          values_from = Predicted_score
        )
      
    }
    
    # Compute ROC
    roc_obj <- roc(response = true_label, predictor = rf_prob)
    
    # Prepare data for ggplot2
    roc_df <- data.frame(
      specificity = rev(roc_obj$specificities),
      sensitivity = rev(roc_obj$sensitivities)
    )
    
    p = formatC(roc_obj$auc, format = "f", digits = 2) 
    # Plot ROC curve with ggplot2
    ggplot(roc_df, aes(x = 1 - specificity, y = sensitivity)) +
      geom_line(color = "black", size = 0.5) +
      geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "gray") +
      labs(
        title = paste("AUC = ",as.numeric(as.character(p))),
        x = "1 - Specificity (False Positive Rate)",
        y = "Sensitivity (True Positive Rate)"
      ) +
      theme_minimal() +
      theme(
        text = element_text(size = 9),              # base text size
        axis.title = element_text(size = 9),
        axis.text = element_text(size = 9),
        plot.title = element_text(size = 9),
        legend.text = element_text(size = 9),
        legend.title = element_text(size = 9)
      )
    ggsave('ML_TCGA_test_5590_DEG_set.pdf', width = 2.5, height = 2.3)
    
    # Create a data frame of predictions and true labels
    df_pred <- data.frame(
      true_label     = true_label,
      predicted_prob = rf_prob
    )
    
    # Make sure true_label is a factor with meaningful levels
    df_pred$true_label <- as.factor(df_pred$true_label)
    df_pred = df_pred[!is.na(df_pred$true_label),]
    p = wilcox.test(predicted_prob~true_label, data = df_pred)
    p = formatC(p$p.value, format = "e", digits = 2)
    
    # Plot predicted probabilities by true label
    ggplot(df_pred, aes(x = true_label, y = predicted_prob, fill = true_label)) +
      geom_violin(trim=T, aes(fill=true_label), lwd = 0.3)+
      geom_boxplot(fill='white', color="black", outlier.shape=NA, width=0.1) +
      geom_jitter(size = 1, alpha= 0.3)+theme_bw()+
      scale_fill_manual(values= mycolors[[2]]) +
      labs(
        title = paste0("p-value = ", p),
        x = "True Class Label",
        y = "Predicted Probability"
      ) +
      theme_minimal() +
      theme(
        text = element_text(size = 9),
        axis.title = element_text(size = 9),
        axis.text = element_text(size = 9),
        legend.position = "none",
        plot.title = element_text(size = 9)
      )
    ggsave('ML_TCGA_test_box_5590_DEG_set.pdf', width = 2, height = 2.3)
  }
  
}

##### test ML performance #####
load("save4_ML.RData")

setwd(paste0(root_wd,'/results/'))
if (!dir.exists('test_ML_OS')) {
  dir.create('test_ML_OS')
}

# testing set TCGA_LUAD
{
  # get testing set
  load("TCGA_LUAD.RData")
  true_label <- c(rep('Tumor', nrow(metadata_case_PA)), rep('Normal', nrow(metadata_control_PA)))
  reads_table_mRNA_case_PA = reads_table_mRNA_case_PA[row.names(reads_table_mRNA_case_PA) %in% row.names(reads_table_mRNA_control_PA),]
  reads_table_mRNA_control_PA = reads_table_mRNA_control_PA[row.names(reads_table_mRNA_control_PA) %in% row.names(reads_table_mRNA_case_PA),]
  reads_table_mRNA_control_PA = reads_table_mRNA_control_PA[match(row.names(reads_table_mRNA_case_PA), row.names(reads_table_mRNA_control_PA)),]
  #colnames(reads_table_mRNA_control_PA) = paste0('Normal_',colnames(reads_table_mRNA_control_PA))
  reads_table_test = cbind(reads_table_mRNA_case_PA, reads_table_mRNA_control_PA)
  colnames(reads_table_test) = paste0('TCGA', c(1:ncol(reads_table_test)))
  
  #reads_table_LUAD = reads_table_test
  #metadata_LUAD = rbind(metadata_case_PA, metadata_control_PA)
  
  setwd(paste0(root_wd,'/results/test_ML_OS'))
  # align testing set with training data
  {
    keep = metadata_all_participant$BioProject != 'TCGA_PanCancer_Atlas' & metadata_all_participant$BioProject != 'PRJNA490686'
    x = reads_table_all_participant[,keep]
    x$Gene = row.names(x)
    reads_table_test$Gene = row.names(reads_table_test)
    
    library(dplyr)
    library(tibble)
    
    merged <- full_join(
      reads_table_test,
      x,
      by = "Gene"
    ) %>%
      mutate(across(where(is.numeric), ~replace_na(.x, 0))) %>%
      column_to_rownames("Gene")
    
    reads_table_test$Gene = NULL
    
    reads_table_all = merged
    reads_table_all[is.na(reads_table_all)] = 0
    
    # normalization
    reads_table_all[] = lapply(reads_table_all, function(x) as.integer(x))
    reads_table = varianceStabilizingTransformation(as.matrix(reads_table_all), blind = TRUE, fitType = "parametric")
    reads_table = as.matrix(t(reads_table))
    reads_table_cp = reads_table
    
    DEG = read.csv(paste0(root_wd,'/results/DEG/DEG/DEG_Tissue_Tumor_vs_Normal.csv'))
    #reads_table = reads_table[,colnames(reads_table) %in% DEG$X[DEG$padj <=0.001 & abs(DEG$log2FoldChange) >= 3]]
    reads_table = reads_table[,colnames(reads_table) %in% DEG$X[DEG$padj <=0.05 & abs(DEG$log2FoldChange) >= 1]]
    
  }
  
  # train and test
  {
    library(pROC)
    library(doSNOW)
    library(parallel)
    library(matrixStats)
    
    library(ggplot2)
    library(randomForest)
    library(forestError)
    
    library(caret)
    library(tidyr) # for 'gather'
    
    cl <- makeSOCKcluster(detectCores())
    registerDoSNOW(cl)
    
    train_data <- reads_table[c((ncol(reads_table_test)+1):nrow(reads_table)), ]
    test_data <- reads_table[c(1:ncol(reads_table_test)), ]
    dim(train_data); dim(test_data); 
    
    keep = metadata_all_participant$BioProject != 'TCGA_PanCancer_Atlas' & metadata_all_participant$BioProject != 'PRJNA490686'
    train_data = as.data.frame(train_data)
    train_data$label <- as.factor(metadata_all_participant$Tissue[keep])
    # Train random forest model
    colnames(train_data) <- make.names(colnames(train_data))
    rf_model <- randomForest(label ~ ., data = train_data, ntree = as.integer(nrow(train_data)/2), importance = TRUE)
    
    # Predict class probabilities on the test set
    colnames(test_data) <- make.names(colnames(test_data))
    rf_prob <- predict(rf_model, newdata = test_data, type = "prob")[, 2]  # probability of class 1
  }
  
  # plot ROC 
  {
    # Compute ROC
    roc_obj <- roc(response = true_label, predictor = as.numeric(rf_prob))
    
    # Prepare data for ggplot2
    roc_df <- data.frame(
      specificity = rev(roc_obj$specificities),
      sensitivity = rev(roc_obj$sensitivities)
    )
    
    p = formatC(roc_obj$auc, format = "f", digits = 5) 
    # Plot ROC curve with ggplot2
    ggplot(roc_df, aes(x = 1 - specificity, y = sensitivity)) +
      geom_line(color = "black", size = 0.5) +
      geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "gray") +
      labs(
        title = paste("AUC = ",as.numeric(as.character(p))),
        x = "1 - Specificity (False Positive Rate)",
        y = "Sensitivity (True Positive Rate)"
      ) +
      theme_minimal() +
      theme(
        text = element_text(size = 9),              # base text size
        axis.title = element_text(size = 9),
        axis.text = element_text(size = 9),
        plot.title = element_text(size = 9),
        legend.text = element_text(size = 9),
        legend.title = element_text(size = 9)
      )
    ggsave('ML_TCGA_test_5590set.pdf', width = 2.5, height = 2.3)
    
    # Create a data frame of predictions and true labels
    df_pred <- data.frame(
      true_label     = true_label,
      predicted_prob = as.numeric(rf_prob)
    )
    
    # Make sure true_label is a factor with meaningful levels
    df_pred$true_label <- as.factor(df_pred$true_label)
    df_pred = df_pred[!is.na(df_pred$true_label),]
    df_pred$Predict = NA; df_pred$Predict[df_pred$predicted_prob > 0.5] = 'Tumor'; df_pred$Predict[df_pred$predicted_prob <= 0.5] = 'Normal'
    df_pred$Accuracy = df_pred$Predict == df_pred$true_label
    
    p = wilcox.test(predicted_prob~true_label, data = df_pred)
    p = formatC(p$p.value, format = "e", digits = 2)
    accuracy = table(df_pred$Accuracy)
    accuracy = formatC(accuracy[2] / (accuracy[2] + accuracy[1]), format = "f", digits = 5)
    
    # Plot predicted probabilities by true label
    ggplot(df_pred, aes(x = true_label, y = predicted_prob, fill = true_label)) +
      geom_violin(trim=T, aes(fill=true_label), lwd = 0.3)+
      geom_boxplot(fill='white', color="black", outlier.shape=NA, width=0.1) +
      geom_jitter(size = 0.2, alpha= 0.3)+theme_bw()+
      scale_fill_manual(values= mycolors[[2]]) +
      labs(
        title = paste0("p-value = ", p, '\n','Accuracy = ', accuracy),
        x = "True Class Label",
        y = "Predicted Probability"
      ) +
      theme_minimal() +
      theme(
        text = element_text(size = 9),
        axis.title = element_text(size = 9),
        axis.text = element_text(size = 9),
        legend.position = "none",
        plot.title = element_text(size = 9)
      )
    ggsave('ML_TCGA_test_box_5590set.pdf', width = 2, height = 2.3)
  }
  
  # plot predicted tumor score
  {
    # 1 OS_STATUS
    {
      data = metadata_case_PA
      data <- data %>% mutate(OS_STATUS = recode(OS_STATUS, `0:LIVING` = 0, `1:DECEASED` = 1))
      data$OS_MONTHS = as.numeric(as.character(data$OS_MONTHS))
      data$PATIENT_ID = paste0('TCGA', seq(nrow(data)))
      
      rf_prob  = rf_prob[c(1:ncol(reads_table_mRNA_case_PA))]
      rf_prob = as.data.frame(rf_prob)
      rf_prob$PATIENT_ID = row.names(rf_prob)
      data = merge(rf_prob,data,  'PATIENT_ID')
      colnames(data)[colnames(data) == 'rf_prob'] = "Tumor"
      
      data$OS_MONTHS = as.numeric(as.character(data$OS_MONTHS))
      
      unique(data$OS_STATUS)
      # data <- data %>% mutate(OS_STATUS = recode(OS_STATUS, `0:LIVING` = 0, `1:DECEASED` = 1))
      data$OS_STATUS = as.numeric(as.character(data$OS_STATUS))
      data <- data[!is.na(data$OS_STATUS) & !is.na(data$OS_MONTHS),]
      
      keep = data$Tumor >= mean(data$Tumor); sum(keep)
      data$value[keep] = 'High'; data$value[!keep] = 'Low'
      
      
      library(survival)
      library(survminer)
      
      df = data
      fit <- survfit(Surv(OS_MONTHS, OS_STATUS) ~ value, data = df)
      
      ggsurvplot(fit,
                 data = df,
                 pval = T,
                 conf.int = TRUE,
                 palette = c("#E97991", "#81AABC"),
                 legend.title = "Tumor score",            # remove "Tumor=" prefix
                 legend.labs = levels(df$Tumor),         # optional: keep original factor labels
                 legend = "right",                       # move legend to the right
                 xlab = "Time (Month)",
                 ylab = "Overall survival probability")                        # move legend to the right
      ggsave("TCGA_TCGA_Kaplan_Meier_plot_tumor_survival.pdf", width = 4.5,height = 3)
      
    }
    
    
    
  }
  
  # plot stage
  {
    data$AJCC_PATHOLOGIC_TUMOR_STAGE <- factor(data$AJCC_PATHOLOGIC_TUMOR_STAGE)
    
    # Perform pairwise Wilcoxon tests
    pairwise_res <- pairwise.wilcox.test(
      x = data$Tumor,
      g = data$AJCC_PATHOLOGIC_TUMOR_STAGE,
      p.adjust.method = "fdr"   # adjust for multiple testing
    )
    pairwise_res
    
    kruskal.test(Tumor ~ AJCC_PATHOLOGIC_TUMOR_STAGE, data = data)
    ggplot(data, aes(x=AJCC_PATHOLOGIC_TUMOR_STAGE, y=Tumor)) + geom_violin(trim=T, aes(fill=AJCC_PATHOLOGIC_TUMOR_STAGE))+
      geom_boxplot(fill='white', color="black", outlier.shape=NA, width=0.1) +
      scale_fill_manual(values = as.character(mycolors[[1]])[1:length(unique(data$AJCC_PATHOLOGIC_TUMOR_STAGE))]) +
      geom_jitter(size = 0.1)+ theme_bw()+
      labs(x = 'AJCC pathologic Tumor stage', 
           y = 'Predicted score')+
      theme(axis.title = element_text(size = 12), 
            axis.text = element_text(size = 12), 
            axis.text.x = element_text(angle = 45, hjust = 1),  # rotate x-axis labels
            legend.position = "none")
    ggsave("Normal_score_AJCC_PATHOLOGIC_Normal_STAGE.pdf", width = 3.5,height = 3)
  }
  
  # rarefy
  for (rarefy_reads in c(1e6, 1e5,1e4, 1e3)) {
    # prepare data
    {
      
      cl <- makeSOCKcluster(detectCores())
      registerDoSNOW(cl)
      
      reads_table = reads_table_all
      # scale each column so total = rarefy_reads
      reads_table <- sweep(
        reads_table,
        2,
        colSums(reads_table),
        FUN = function(x, total) round(x / total * rarefy_reads)
      )
      
      if (rarefy_reads == 1e3) {reads_table = reads_table+1}
      normalized_counts <- varianceStabilizingTransformation(as.matrix(reads_table), blind = TRUE, fitType = "parametric")
      
      # Step 4: Convert to data frame if needed
      normalized_df <- as.data.frame(normalized_counts)
      colnames(normalized_df) = str_replace_all(colnames(normalized_df), '-', "_")
      row.names(normalized_df) = str_replace_all(row.names(normalized_df), '-', "_")
      
      reads_table = as.data.frame(t(normalized_df))
      DEG = read.csv(paste0(root_wd,'/results/DEG/DEG/DEG_Tissue_Tumor_vs_Normal.csv'))
      #reads_table = reads_table[,colnames(reads_table) %in% DEG$X[DEG$padj <=0.001 & abs(DEG$log2FoldChange) >= 3]]
      reads_table = reads_table[,colnames(reads_table) %in% DEG$X[DEG$padj <=0.05 & abs(DEG$log2FoldChange) >= 1]]
      reads_table[is.na(reads_table)] = 0
    }
    
    # train and test
    {
      library(pROC)
      library(doSNOW)
      library(parallel)
      library(matrixStats)
      
      library(ggplot2)
      library(randomForest)
      library(forestError)
      
      library(caret)
      library(tidyr) # for 'gather'
      
      cl <- makeSOCKcluster(detectCores())
      registerDoSNOW(cl)
      
      train_data <- reads_table[c((ncol(reads_table_test)+1):nrow(reads_table)), ]
      test_data <- reads_table[c(1:ncol(reads_table_test)), ]
      dim(train_data); dim(test_data); 
      
      keep = metadata_all_participant$BioProject != 'TCGA_PanCancer_Atlas' & metadata_all_participant$BioProject != 'PRJNA490686'
      train_data = as.data.frame(train_data)
      train_data$label <- as.factor(metadata_all_participant$Tissue[keep])
      
      # Train random forest model
      colnames(train_data) <- make.names(colnames(train_data))
      rf_model <- randomForest(label ~ ., data = train_data, ntree = as.integer(nrow(train_data)/2), importance = TRUE)
      
      # Predict class probabilities on the test set
      colnames(test_data) <- make.names(colnames(test_data))
      rf_prob <- predict(rf_model, newdata = test_data, type = "prob")[, 2]  # probability of class 1
    }
    
    # plot ROC 
    {
      # Compute ROC
      roc_obj <- roc(response = true_label, predictor = as.numeric(rf_prob))
      
      # Prepare data for ggplot2
      roc_df <- data.frame(
        specificity = rev(roc_obj$specificities),
        sensitivity = rev(roc_obj$sensitivities)
      )
      
      p = formatC(roc_obj$auc, format = "f", digits = 5) 
      # Plot ROC curve with ggplot2
      ggplot(roc_df, aes(x = 1 - specificity, y = sensitivity)) +
        geom_line(color = "black", size = 0.5) +
        geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "gray") +
        labs(
          title = paste("AUC = ",as.numeric(as.character(p))),
          x = "1 - Specificity (False Positive Rate)",
          y = "Sensitivity (True Positive Rate)"
        ) +
        theme_minimal() +
        theme(
          text = element_text(size = 9),              # base text size
          axis.title = element_text(size = 9),
          axis.text = element_text(size = 9),
          plot.title = element_text(size = 9),
          legend.text = element_text(size = 9),
          legend.title = element_text(size = 9)
        )
      ggsave(paste0(rarefy_reads,'_','ML_TCGA_test_5590set.pdf'), width = 2.5, height = 2.3)
      
      # Create a data frame of predictions and true labels
      df_pred <- data.frame(
        true_label     = true_label,
        predicted_prob = as.numeric(rf_prob)
      )
      
      # Make sure true_label is a factor with meaningful levels
      df_pred$true_label <- as.factor(df_pred$true_label)
      df_pred = df_pred[!is.na(df_pred$true_label),]
      df_pred$Predict = NA; df_pred$Predict[df_pred$predicted_prob > 0.5] = 'Tumor'; df_pred$Predict[df_pred$predicted_prob <= 0.5] = 'Normal'
      df_pred$Accuracy = df_pred$Predict == df_pred$true_label
      
      p = wilcox.test(predicted_prob~true_label, data = df_pred)
      p = formatC(p$p.value, format = "e", digits = 2)
      accuracy = table(df_pred$Accuracy)
      accuracy = formatC(accuracy[2] / (accuracy[2] + accuracy[1]), format = "f", digits = 5)
      
      # Plot predicted probabilities by true label
      ggplot(df_pred, aes(x = true_label, y = predicted_prob, fill = true_label)) +
        geom_violin(trim=T, aes(fill=true_label), lwd = 0.3)+
        geom_boxplot(fill='white', color="black", outlier.shape=NA, width=0.1) +
        geom_jitter(size = 0.2, alpha= 0.3)+theme_bw()+
        scale_fill_manual(values= mycolors[[2]]) +
        labs(
          title = paste0("p-value = ", p, '\n','Accuracy = ', accuracy),
          x = "True Class Label",
          y = "Predicted Probability"
        ) +
        theme_minimal() +
        theme(
          text = element_text(size = 9),
          axis.title = element_text(size = 9),
          axis.text = element_text(size = 9),
          legend.position = "none",
          plot.title = element_text(size = 9)
        )
      ggsave(paste0(rarefy_reads,'_','ML_TCGA_test_box_5590set.pdf'), width = 2, height = 2.3)
      
    }
    
    
    
  }
  
  # 244 DEG set
  {
    # align testing set with training data
    {
      reads_table = reads_table_cp
      DEG = read.csv(paste0(root_wd,'/results/DEG/DEG/DEG_Tissue_Tumor_vs_Normal.csv'))
      reads_table = reads_table[,colnames(reads_table) %in% DEG$X[DEG$padj <=0.001 & abs(DEG$log2FoldChange) >= 3]]
      
    }
    
    # train and test
    {
      library(pROC)
      library(doSNOW)
      library(parallel)
      library(matrixStats)
      
      library(ggplot2)
      library(randomForest)
      library(forestError)
      
      library(caret)
      library(tidyr) # for 'gather'
      
      cl <- makeSOCKcluster(detectCores())
      registerDoSNOW(cl)
      
      train_data <- reads_table[c((ncol(reads_table_test)+1):nrow(reads_table)), ]
      test_data <- reads_table[c(1:ncol(reads_table_test)), ]
      dim(train_data); dim(test_data); 
      
      keep = metadata_all_participant$BioProject != 'TCGA_PanCancer_Atlas' & metadata_all_participant$BioProject != 'PRJNA490686'
      train_data = as.data.frame(train_data)
      train_data$label <- as.factor(metadata_all_participant$Tissue[keep])
      # Train random forest model
      colnames(train_data) <- make.names(colnames(train_data))
      rf_model <- randomForest(label ~ ., data = train_data, ntree = as.integer(nrow(train_data)/2), importance = TRUE)
      
      # Predict class probabilities on the test set
      colnames(test_data) <- make.names(colnames(test_data))
      rf_prob <- predict(rf_model, newdata = test_data, type = "prob")[, 2]  # probability of class 1
    }
    
    # plot ROC 
    {
      # Compute ROC
      roc_obj <- roc(response = true_label, predictor = as.numeric(rf_prob))
      
      # Prepare data for ggplot2
      roc_df <- data.frame(
        specificity = rev(roc_obj$specificities),
        sensitivity = rev(roc_obj$sensitivities)
      )
      
      p = formatC(roc_obj$auc, format = "f", digits = 5) 
      # Plot ROC curve with ggplot2
      ggplot(roc_df, aes(x = 1 - specificity, y = sensitivity)) +
        geom_line(color = "black", size = 0.5) +
        geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "gray") +
        labs(
          title = paste("AUC = ",as.numeric(as.character(p))),
          x = "1 - Specificity (False Positive Rate)",
          y = "Sensitivity (True Positive Rate)"
        ) +
        theme_minimal() +
        theme(
          text = element_text(size = 9),              # base text size
          axis.title = element_text(size = 9),
          axis.text = element_text(size = 9),
          plot.title = element_text(size = 9),
          legend.text = element_text(size = 9),
          legend.title = element_text(size = 9)
        )
      ggsave('ML_TCGA_test_244set.pdf', width = 2.5, height = 2.3)
      
      # Create a data frame of predictions and true labels
      df_pred <- data.frame(
        true_label     = true_label,
        predicted_prob = as.numeric(rf_prob)
      )
      
      # Make sure true_label is a factor with meaningful levels
      df_pred$true_label <- as.factor(df_pred$true_label)
      df_pred = df_pred[!is.na(df_pred$true_label),]
      df_pred$Predict = NA; df_pred$Predict[df_pred$predicted_prob > 0.5] = 'Tumor'; df_pred$Predict[df_pred$predicted_prob <= 0.5] = 'Normal'
      df_pred$Accuracy = df_pred$Predict == df_pred$true_label
      
      p = wilcox.test(predicted_prob~true_label, data = df_pred)
      p = formatC(p$p.value, format = "e", digits = 2)
      accuracy = table(df_pred$Accuracy)
      accuracy = formatC(accuracy[2] / (accuracy[2] + accuracy[1]), format = "f", digits = 5)
      
      # Plot predicted probabilities by true label
      ggplot(df_pred, aes(x = true_label, y = predicted_prob, fill = true_label)) +
        geom_violin(trim=T, aes(fill=true_label), lwd = 0.3)+
        geom_boxplot(fill='white', color="black", outlier.shape=NA, width=0.1) +
        geom_jitter(size = 0.2, alpha= 0.3)+theme_bw()+
        scale_fill_manual(values= mycolors[[2]]) +
        labs(
          title = paste0("p-value = ", p, '\n','Accuracy = ', accuracy),
          x = "True Class Label",
          y = "Predicted Probability"
        ) +
        theme_minimal() +
        theme(
          text = element_text(size = 9),
          axis.title = element_text(size = 9),
          axis.text = element_text(size = 9),
          legend.position = "none",
          plot.title = element_text(size = 9)
        )
      ggsave('ML_TCGA_test_box_244set.pdf', width = 2, height = 2.3)
    }
    
    # plot predicted tumor score
    {
      # 1 OS_STATUS
      {
        data = metadata_case_PA
        data <- data %>% mutate(OS_STATUS = recode(OS_STATUS, `0:LIVING` = 0, `1:DECEASED` = 1))
        data$OS_MONTHS = as.numeric(as.character(data$OS_MONTHS))
        data$PATIENT_ID = paste0('TCGA', seq(nrow(data)))
        
        rf_prob  = rf_prob[c(1:ncol(reads_table_mRNA_case_PA))]
        rf_prob = as.data.frame(rf_prob)
        rf_prob$PATIENT_ID = row.names(rf_prob)
        data = merge(rf_prob,data,  'PATIENT_ID')
        colnames(data)[colnames(data) == 'rf_prob'] = "Tumor"
        
        data$OS_MONTHS = as.numeric(as.character(data$OS_MONTHS))
        
        unique(data$OS_STATUS)
        # data <- data %>% mutate(OS_STATUS = recode(OS_STATUS, `0:LIVING` = 0, `1:DECEASED` = 1))
        data$OS_STATUS = as.numeric(as.character(data$OS_STATUS))
        data <- data[!is.na(data$OS_STATUS) & !is.na(data$OS_MONTHS),]
        
        keep = data$Tumor >= mean(data$Tumor); sum(keep)
        data$value[keep] = 'High'; data$value[!keep] = 'Low'
        
        
        library(survival)
        library(survminer)
        
        df = data
        fit <- survfit(Surv(OS_MONTHS, OS_STATUS) ~ value, data = df)
        
        ggsurvplot(fit,
                   data = df,
                   pval = T,
                   conf.int = TRUE,
                   palette = c("#E97991", "#81AABC"),
                   legend.title = "Tumor score",            # remove "Tumor=" prefix
                   legend.labs = levels(df$Tumor),         # optional: keep original factor labels
                   legend = "right",                       # move legend to the right
                   xlab = "Time (Month)",
                   ylab = "Overall survival probability")                        # move legend to the right
        ggsave("TCGA_TCGA_Kaplan_Meier_plot_tumor_survival_244set.pdf", width = 4.5,height = 3)
        
      }
      
      
      
    }
    
    # plot stage
    {
      data$AJCC_PATHOLOGIC_TUMOR_STAGE <- factor(data$AJCC_PATHOLOGIC_TUMOR_STAGE)
      
      # Perform pairwise Wilcoxon tests
      pairwise_res <- pairwise.wilcox.test(
        x = data$Tumor,
        g = data$AJCC_PATHOLOGIC_TUMOR_STAGE,
        p.adjust.method = "fdr"   # adjust for multiple testing
      )
      pairwise_res
      
      kruskal.test(Tumor ~ AJCC_PATHOLOGIC_TUMOR_STAGE, data = data)
      ggplot(data, aes(x=AJCC_PATHOLOGIC_TUMOR_STAGE, y=Tumor)) + geom_violin(trim=T, aes(fill=AJCC_PATHOLOGIC_TUMOR_STAGE))+
        geom_boxplot(fill='white', color="black", outlier.shape=NA, width=0.1) +
        scale_fill_manual(values = as.character(mycolors[[1]])[1:length(unique(data$AJCC_PATHOLOGIC_TUMOR_STAGE))]) +
        geom_jitter(size = 0.1)+ theme_bw()+
        labs(x = 'AJCC pathologic Tumor stage', 
             y = 'Predicted score')+
        theme(axis.title = element_text(size = 12), 
              axis.text = element_text(size = 12), 
              axis.text.x = element_text(angle = 45, hjust = 1),  # rotate x-axis labels
              legend.position = "none")
      ggsave("Normal_score_AJCC_PATHOLOGIC_Normal_STAGE_244set.pdf", width = 3.5,height = 3)
    }
    
    # rarefy
    for (rarefy_reads in c(1e6, 1e5,1e4, 1e3)) {
      # prepare data
      {
        
        cl <- makeSOCKcluster(detectCores())
        registerDoSNOW(cl)
        
        reads_table = reads_table_all
        # scale each column so total = rarefy_reads
        reads_table <- sweep(
          reads_table,
          2,
          colSums(reads_table),
          FUN = function(x, total) round(x / total * rarefy_reads)
        )
        
        if (rarefy_reads == 1e3) {reads_table = reads_table+1}
        normalized_counts <- varianceStabilizingTransformation(as.matrix(reads_table), blind = TRUE, fitType = "parametric")
        
        # Step 4: Convert to data frame if needed
        normalized_df <- as.data.frame(normalized_counts)
        colnames(normalized_df) = str_replace_all(colnames(normalized_df), '-', "_")
        row.names(normalized_df) = str_replace_all(row.names(normalized_df), '-', "_")
        
        reads_table = as.data.frame(t(normalized_df))
        DEG = read.csv(paste0(root_wd,'/results/DEG/DEG/DEG_Tissue_Tumor_vs_Normal.csv'))
        reads_table = reads_table[,colnames(reads_table) %in% DEG$X[DEG$padj <=0.001 & abs(DEG$log2FoldChange) >= 3]]
        #reads_table = reads_table[,colnames(reads_table) %in% DEG$X[DEG$padj <=0.05 & abs(DEG$log2FoldChange) >= 1]]
        reads_table[is.na(reads_table)] = 0
      }
      
      # train and test
      {
        library(pROC)
        library(doSNOW)
        library(parallel)
        library(matrixStats)
        
        library(ggplot2)
        library(randomForest)
        library(forestError)
        
        library(caret)
        library(tidyr) # for 'gather'
        
        cl <- makeSOCKcluster(detectCores())
        registerDoSNOW(cl)
        
        train_data <- reads_table[c((ncol(reads_table_test)+1):nrow(reads_table)), ]
        test_data <- reads_table[c(1:ncol(reads_table_test)), ]
        dim(train_data); dim(test_data); 
        
        keep = metadata_all_participant$BioProject != 'TCGA_PanCancer_Atlas' & metadata_all_participant$BioProject != 'PRJNA490686'
        train_data = as.data.frame(train_data)
        train_data$label <- as.factor(metadata_all_participant$Tissue[keep])
        
        # Train random forest model
        colnames(train_data) <- make.names(colnames(train_data))
        rf_model <- randomForest(label ~ ., data = train_data, ntree = as.integer(nrow(train_data)/2), importance = TRUE)
        
        # Predict class probabilities on the test set
        colnames(test_data) <- make.names(colnames(test_data))
        rf_prob <- predict(rf_model, newdata = test_data, type = "prob")[, 2]  # probability of class 1
      }
      
      # plot ROC 
      {
        # Compute ROC
        roc_obj <- roc(response = true_label, predictor = as.numeric(rf_prob))
        
        # Prepare data for ggplot2
        roc_df <- data.frame(
          specificity = rev(roc_obj$specificities),
          sensitivity = rev(roc_obj$sensitivities)
        )
        
        p = formatC(roc_obj$auc, format = "f", digits = 5) 
        # Plot ROC curve with ggplot2
        ggplot(roc_df, aes(x = 1 - specificity, y = sensitivity)) +
          geom_line(color = "black", size = 0.5) +
          geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "gray") +
          labs(
            title = paste("AUC = ",as.numeric(as.character(p))),
            x = "1 - Specificity (False Positive Rate)",
            y = "Sensitivity (True Positive Rate)"
          ) +
          theme_minimal() +
          theme(
            text = element_text(size = 9),              # base text size
            axis.title = element_text(size = 9),
            axis.text = element_text(size = 9),
            plot.title = element_text(size = 9),
            legend.text = element_text(size = 9),
            legend.title = element_text(size = 9)
          )
        ggsave(paste0(rarefy_reads,'_','ML_TCGA_test_244set.pdf'), width = 2.5, height = 2.3)
        
        # Create a data frame of predictions and true labels
        df_pred <- data.frame(
          true_label     = true_label,
          predicted_prob = as.numeric(rf_prob)
        )
        
        # Make sure true_label is a factor with meaningful levels
        df_pred$true_label <- as.factor(df_pred$true_label)
        df_pred = df_pred[!is.na(df_pred$true_label),]
        df_pred$Predict = NA; df_pred$Predict[df_pred$predicted_prob > 0.5] = 'Tumor'; df_pred$Predict[df_pred$predicted_prob <= 0.5] = 'Normal'
        df_pred$Accuracy = df_pred$Predict == df_pred$true_label
        
        p = wilcox.test(predicted_prob~true_label, data = df_pred)
        p = formatC(p$p.value, format = "e", digits = 2)
        accuracy = table(df_pred$Accuracy)
        accuracy = formatC(accuracy[2] / (accuracy[2] + accuracy[1]), format = "f", digits = 5)
        
        # Plot predicted probabilities by true label
        ggplot(df_pred, aes(x = true_label, y = predicted_prob, fill = true_label)) +
          geom_violin(trim=T, aes(fill=true_label), lwd = 0.3)+
          geom_boxplot(fill='white', color="black", outlier.shape=NA, width=0.1) +
          geom_jitter(size = 0.2, alpha= 0.3)+theme_bw()+
          scale_fill_manual(values= mycolors[[2]]) +
          labs(
            title = paste0("p-value = ", p, '\n','Accuracy = ', accuracy),
            x = "True Class Label",
            y = "Predicted Probability"
          ) +
          theme_minimal() +
          theme(
            text = element_text(size = 9),
            axis.title = element_text(size = 9),
            axis.text = element_text(size = 9),
            legend.position = "none",
            plot.title = element_text(size = 9)
          )
        ggsave(paste0(rarefy_reads,'_','ML_TCGA_test_box_244set.pdf'), width = 2, height = 2.3)
        
      }
      
    }
  }
  
  # RFE DEG set
  {
    # align testing set with training data
    {
      reads_table = reads_table_cp
      DEG = read.csv(paste0(root_wd,'/results/ML/selected_genes.csv'))
      DEG = DEG$selected_genes_all[DEG$Freq >=50]
      reads_table = reads_table[,colnames(reads_table) %in% DEG]
    }
    
    # train and test
    {
      library(pROC)
      library(doSNOW)
      library(parallel)
      library(matrixStats)
      
      library(ggplot2)
      library(randomForest)
      library(forestError)
      
      library(caret)
      library(tidyr) # for 'gather'
      
      cl <- makeSOCKcluster(detectCores())
      registerDoSNOW(cl)
      
      train_data <- reads_table[c((ncol(reads_table_test)+1):nrow(reads_table)), ]
      test_data <- reads_table[c(1:ncol(reads_table_test)), ]
      dim(train_data); dim(test_data); 
      
      keep = metadata_all_participant$BioProject != 'TCGA_PanCancer_Atlas' & metadata_all_participant$BioProject != 'PRJNA490686'
      train_data = as.data.frame(train_data)
      train_data$label <- as.factor(metadata_all_participant$Tissue[keep])
      # Train random forest model
      colnames(train_data) <- make.names(colnames(train_data))
      rf_model <- randomForest(label ~ ., data = train_data, ntree = as.integer(nrow(train_data)/2), importance = TRUE)
      
      # Predict class probabilities on the test set
      colnames(test_data) <- make.names(colnames(test_data))
      rf_prob <- predict(rf_model, newdata = test_data, type = "prob")[, 2]  # probability of class 1
    }
    
    # plot ROC 
    {
      # Compute ROC
      roc_obj <- roc(response = true_label, predictor = as.numeric(rf_prob))
      
      # Prepare data for ggplot2
      roc_df <- data.frame(
        specificity = rev(roc_obj$specificities),
        sensitivity = rev(roc_obj$sensitivities)
      )
      
      p = formatC(roc_obj$auc, format = "f", digits = 5) 
      # Plot ROC curve with ggplot2
      ggplot(roc_df, aes(x = 1 - specificity, y = sensitivity)) +
        geom_line(color = "black", size = 0.5) +
        geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "gray") +
        labs(
          title = paste("AUC = ",as.numeric(as.character(p))),
          x = "1 - Specificity (False Positive Rate)",
          y = "Sensitivity (True Positive Rate)"
        ) +
        theme_minimal() +
        theme(
          text = element_text(size = 9),              # base text size
          axis.title = element_text(size = 9),
          axis.text = element_text(size = 9),
          plot.title = element_text(size = 9),
          legend.text = element_text(size = 9),
          legend.title = element_text(size = 9)
        )
      ggsave('ML_TCGA_test_RFEset.pdf', width = 2.5, height = 2.3)
      
      # Create a data frame of predictions and true labels
      df_pred <- data.frame(
        true_label     = true_label,
        predicted_prob = as.numeric(rf_prob)
      )
      
      # Make sure true_label is a factor with meaningful levels
      df_pred$true_label <- as.factor(df_pred$true_label)
      df_pred = df_pred[!is.na(df_pred$true_label),]
      df_pred$Predict = NA; df_pred$Predict[df_pred$predicted_prob > 0.5] = 'Tumor'; df_pred$Predict[df_pred$predicted_prob <= 0.5] = 'Normal'
      df_pred$Accuracy = df_pred$Predict == df_pred$true_label
      
      p = wilcox.test(predicted_prob~true_label, data = df_pred)
      p = formatC(p$p.value, format = "e", digits = 2)
      accuracy = table(df_pred$Accuracy)
      accuracy = formatC(accuracy[2] / (accuracy[2] + accuracy[1]), format = "f", digits = 5)
      
      # Plot predicted probabilities by true label
      ggplot(df_pred, aes(x = true_label, y = predicted_prob, fill = true_label)) +
        geom_violin(trim=T, aes(fill=true_label), lwd = 0.3)+
        geom_boxplot(fill='white', color="black", outlier.shape=NA, width=0.1) +
        geom_jitter(size = 0.2, alpha= 0.3)+theme_bw()+
        scale_fill_manual(values= mycolors[[2]]) +
        labs(
          title = paste0("p-value = ", p, '\n','Accuracy = ', accuracy),
          x = "True Class Label",
          y = "Predicted Probability"
        ) +
        theme_minimal() +
        theme(
          text = element_text(size = 9),
          axis.title = element_text(size = 9),
          axis.text = element_text(size = 9),
          legend.position = "none",
          plot.title = element_text(size = 9)
        )
      ggsave('ML_TCGA_test_box_RFEset.pdf', width = 2, height = 2.3)
    }
    
    # plot predicted tumor score
    {
      # 1 OS_STATUS
      {
        data = metadata_case_PA
        data <- data %>% mutate(OS_STATUS = recode(OS_STATUS, `0:LIVING` = 0, `1:DECEASED` = 1))
        data$OS_MONTHS = as.numeric(as.character(data$OS_MONTHS))
        data$PATIENT_ID = paste0('TCGA', seq(nrow(data)))
        
        rf_prob  = rf_prob[c(1:ncol(reads_table_mRNA_case_PA))]
        rf_prob = as.data.frame(rf_prob)
        rf_prob$PATIENT_ID = row.names(rf_prob)
        data = merge(rf_prob,data,  'PATIENT_ID')
        colnames(data)[colnames(data) == 'rf_prob'] = "Tumor"
        
        data$OS_MONTHS = as.numeric(as.character(data$OS_MONTHS))
        
        unique(data$OS_STATUS)
        # data <- data %>% mutate(OS_STATUS = recode(OS_STATUS, `0:LIVING` = 0, `1:DECEASED` = 1))
        data$OS_STATUS = as.numeric(as.character(data$OS_STATUS))
        data <- data[!is.na(data$OS_STATUS) & !is.na(data$OS_MONTHS),]
        
        keep = data$Tumor >= mean(data$Tumor); sum(keep)
        data$value[keep] = 'High'; data$value[!keep] = 'Low'
        
        
        library(survival)
        library(survminer)
        
        df = data
        fit <- survfit(Surv(OS_MONTHS, OS_STATUS) ~ value, data = df)
        
        ggsurvplot(fit,
                   data = df,
                   pval = T,
                   conf.int = TRUE,
                   palette = c("#E97991", "#81AABC"),
                   legend.title = "Tumor score",            # remove "Tumor=" prefix
                   legend.labs = levels(df$Tumor),         # optional: keep original factor labels
                   legend = "right",                       # move legend to the right
                   xlab = "Time (Month)",
                   ylab = "Overall survival probability")                        # move legend to the right
        ggsave("TCGA_TCGA_Kaplan_Meier_plot_tumor_survival_RFEset.pdf", width = 4.5,height = 3)
        
      }
      
      
      
    }
    
    # plot stage
    {
      data$AJCC_PATHOLOGIC_TUMOR_STAGE <- factor(data$AJCC_PATHOLOGIC_TUMOR_STAGE)
      
      # Perform pairwise Wilcoxon tests
      pairwise_res <- pairwise.wilcox.test(
        x = data$Tumor,
        g = data$AJCC_PATHOLOGIC_TUMOR_STAGE,
        p.adjust.method = "fdr"   # adjust for multiple testing
      )
      pairwise_res
      
      kruskal.test(Tumor ~ AJCC_PATHOLOGIC_TUMOR_STAGE, data = data)
      ggplot(data, aes(x=AJCC_PATHOLOGIC_TUMOR_STAGE, y=Tumor)) + geom_violin(trim=T, aes(fill=AJCC_PATHOLOGIC_TUMOR_STAGE))+
        geom_boxplot(fill='white', color="black", outlier.shape=NA, width=0.1) +
        scale_fill_manual(values = as.character(mycolors[[1]])[1:length(unique(data$AJCC_PATHOLOGIC_TUMOR_STAGE))]) +
        geom_jitter(size = 0.1)+ theme_bw()+
        labs(x = 'AJCC pathologic Tumor stage', 
             y = 'Predicted score')+
        theme(axis.title = element_text(size = 12), 
              axis.text = element_text(size = 12), 
              axis.text.x = element_text(angle = 45, hjust = 1),  # rotate x-axis labels
              legend.position = "none")
      ggsave("Normal_score_AJCC_PATHOLOGIC_Normal_STAGE_RFEset.pdf", width = 3.5,height = 3)
    }
    
    # rarefy
    for (rarefy_reads in c(1e6, 1e5,1e4, 1e3)) {
      # prepare data
      {
        
        cl <- makeSOCKcluster(detectCores())
        registerDoSNOW(cl)
        
        reads_table = reads_table_all
        # scale each column so total = rarefy_reads
        reads_table <- sweep(
          reads_table,
          2,
          colSums(reads_table),
          FUN = function(x, total) round(x / total * rarefy_reads)
        )
        
        if (rarefy_reads == 1e3) {reads_table = reads_table+1}
        normalized_counts <- varianceStabilizingTransformation(as.matrix(reads_table), blind = TRUE, fitType = "parametric")
        
        # Step 4: Convert to data frame if needed
        normalized_df <- as.data.frame(normalized_counts)
        colnames(normalized_df) = str_replace_all(colnames(normalized_df), '-', "_")
        row.names(normalized_df) = str_replace_all(row.names(normalized_df), '-', "_")
        
        reads_table = as.data.frame(t(normalized_df))
        DEG = read.csv(paste0(root_wd,'/results/ML/selected_genes.csv'))
        DEG = DEG$selected_genes_all[DEG$Freq >=50]
        reads_table = reads_table[,colnames(reads_table) %in% DEG]
        reads_table[is.na(reads_table)] = 0
      }
      
      # train and test
      {
        library(pROC)
        library(doSNOW)
        library(parallel)
        library(matrixStats)
        
        library(ggplot2)
        library(randomForest)
        library(forestError)
        
        library(caret)
        library(tidyr) # for 'gather'
        
        cl <- makeSOCKcluster(detectCores())
        registerDoSNOW(cl)
        
        train_data <- reads_table[c((ncol(reads_table_test)+1):nrow(reads_table)), ]
        test_data <- reads_table[c(1:ncol(reads_table_test)), ]
        dim(train_data); dim(test_data); 
        
        keep = metadata_all_participant$BioProject != 'TCGA_PanCancer_Atlas' & metadata_all_participant$BioProject != 'PRJNA490686'
        train_data = as.data.frame(train_data)
        train_data$label <- as.factor(metadata_all_participant$Tissue[keep])
        
        # Train random forest model
        colnames(train_data) <- make.names(colnames(train_data))
        rf_model <- randomForest(label ~ ., data = train_data, ntree = as.integer(nrow(train_data)/2), importance = TRUE)
        
        # Predict class probabilities on the test set
        colnames(test_data) <- make.names(colnames(test_data))
        rf_prob <- predict(rf_model, newdata = test_data, type = "prob")[, 2]  # probability of class 1
      }
      
      # plot ROC 
      {
        # Compute ROC
        roc_obj <- roc(response = true_label, predictor = as.numeric(rf_prob))
        
        # Prepare data for ggplot2
        roc_df <- data.frame(
          specificity = rev(roc_obj$specificities),
          sensitivity = rev(roc_obj$sensitivities)
        )
        
        p = formatC(roc_obj$auc, format = "f", digits = 5) 
        # Plot ROC curve with ggplot2
        ggplot(roc_df, aes(x = 1 - specificity, y = sensitivity)) +
          geom_line(color = "black", size = 0.5) +
          geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "gray") +
          labs(
            title = paste("AUC = ",as.numeric(as.character(p))),
            x = "1 - Specificity (False Positive Rate)",
            y = "Sensitivity (True Positive Rate)"
          ) +
          theme_minimal() +
          theme(
            text = element_text(size = 9),              # base text size
            axis.title = element_text(size = 9),
            axis.text = element_text(size = 9),
            plot.title = element_text(size = 9),
            legend.text = element_text(size = 9),
            legend.title = element_text(size = 9)
          )
        ggsave(paste0(rarefy_reads,'_','ML_TCGA_test_RFEset.pdf'), width = 2.5, height = 2.3)
        
        # Create a data frame of predictions and true labels
        df_pred <- data.frame(
          true_label     = true_label,
          predicted_prob = as.numeric(rf_prob)
        )
        
        # Make sure true_label is a factor with meaningful levels
        df_pred$true_label <- as.factor(df_pred$true_label)
        df_pred = df_pred[!is.na(df_pred$true_label),]
        df_pred$Predict = NA; df_pred$Predict[df_pred$predicted_prob > 0.5] = 'Tumor'; df_pred$Predict[df_pred$predicted_prob <= 0.5] = 'Normal'
        df_pred$Accuracy = df_pred$Predict == df_pred$true_label
        
        p = wilcox.test(predicted_prob~true_label, data = df_pred)
        p = formatC(p$p.value, format = "e", digits = 2)
        accuracy = table(df_pred$Accuracy)
        accuracy = formatC(accuracy[2] / (accuracy[2] + accuracy[1]), format = "f", digits = 5)
        
        # Plot predicted probabilities by true label
        ggplot(df_pred, aes(x = true_label, y = predicted_prob, fill = true_label)) +
          geom_violin(trim=T, aes(fill=true_label), lwd = 0.3)+
          geom_boxplot(fill='white', color="black", outlier.shape=NA, width=0.1) +
          geom_jitter(size = 0.2, alpha= 0.3)+theme_bw()+
          scale_fill_manual(values= mycolors[[2]]) +
          labs(
            title = paste0("p-value = ", p, '\n','Accuracy = ', accuracy),
            x = "True Class Label",
            y = "Predicted Probability"
          ) +
          theme_minimal() +
          theme(
            text = element_text(size = 9),
            axis.title = element_text(size = 9),
            axis.text = element_text(size = 9),
            legend.position = "none",
            plot.title = element_text(size = 9)
          )
        ggsave(paste0(rarefy_reads,'_','ML_TCGA_test_box_RFEset.pdf'), width = 2, height = 2.3)
        
      }
      
    }
    
    # test each gene
    {
      # train and test
      {
        library(pROC)
        library(doSNOW)
        library(parallel)
        library(matrixStats)
        
        library(ggplot2)
        library(randomForest)
        library(forestError)
        
        library(caret)
        library(tidyr) # for 'gather'
        
        cl <- makeSOCKcluster(detectCores())
        registerDoSNOW(cl)
        
        train_data <- reads_table[c((ncol(reads_table_test)+1):nrow(reads_table)), ]
        test_data <- reads_table[c(1:ncol(reads_table_test)), ]
        dim(train_data); dim(test_data); 
        
        keep = metadata_all_participant$BioProject != 'TCGA_PanCancer_Atlas' & metadata_all_participant$BioProject != 'PRJNA490686'
        train_data = as.data.frame(train_data)
        train_data$label <- as.factor(metadata_all_participant$Tissue[keep])
        # Train random forest model
        #colnames(train_data) <- make.names(colnames(train_data))
        #rf_model <- randomForest(label ~ ., data = train_data, ntree = as.integer(nrow(train_data)/2), importance = TRUE)
        
        # Predict class probabilities on the test set
        #colnames(test_data) <- make.names(colnames(test_data))
        #rf_prob <- predict(rf_model, newdata = test_data, type = "prob")[, 2]  # probability of class 1
      }
      
      # ROC comparison for each individual gene
      {
        library(pROC)
        library(ggplot2)
        
        # Make sure colnames are valid
        colnames(train_data) <- make.names(colnames(train_data))
        colnames(test_data)  <- make.names(colnames(test_data))
        
        gene_names <- colnames(test_data)   # all 20 genes
        roc_list   <- list()
        
        library(randomForest)
        library(pROC)
        library(ggplot2)
        
        roc_list <- list()
        
        # --- 1. Single-gene models ---
        for (g in gene_names) {
          df_train <- data.frame(expr = train_data[[g]], 
                                 label = train_data$label)
          df_test  <- data.frame(expr = test_data[colnames(test_data) == g], 
                                 true_label = true_label)
          
          rf_model <- randomForest(label ~ expr, 
                                   data = df_train, 
                                   ntree = as.integer(nrow(df_train)/2), 
                                   importance = TRUE)
          
          rf_prob <- predict(rf_model, newdata = df_test, type = "prob")[,2]
          roc_obj <- roc(response = df_test$true_label, predictor = rf_prob)
          
          roc_list[[g]] <- roc_obj
        }
        
        # --- 2. Full 20-gene model ---
        rf_full <- randomForest(label ~ ., 
                                data = train_data, 
                                ntree = as.integer(nrow(train_data)/2), 
                                importance = TRUE)
        
        rf_full_prob <- predict(rf_full, newdata = test_data, type = "prob")[,2]
        roc_full <- roc(response = true_label, predictor = rf_full_prob)
        
        roc_list[["All_20_Genes"]] <- roc_full
        
        # --- 3. Prepare ROC data ---
        roc_df_all <- data.frame()
        for (g in names(roc_list)) {
          roc_obj <- roc_list[[g]]
          tmp_df <- data.frame(
            gene = paste0(g, " (AUC=", sprintf("%.3f", as.numeric(roc_obj$auc)), ")"),
            fpr  = 1 - roc_obj$specificities,
            tpr  = roc_obj$sensitivities
          )
          roc_df_all <- rbind(roc_df_all, tmp_df)
        }
        
        # --- 4. Plot all ROC curves together ---
        ggplot(roc_df_all, aes(x = fpr, y = tpr, color = gene)) +
          geom_line(size = 0.6) +
          geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "gray") +
          labs(
            title = "ROC Curves for Single Genes vs All 20 Genes",
            x = "1 - Specificity (False Positive Rate)",
            y = "Sensitivity (True Positive Rate)"
          ) +
          theme_minimal() +
          theme(
            text = element_text(size = 9),
            axis.title = element_text(size = 9),
            axis.text = element_text(size = 9),
            legend.position = "right",
            legend.text = element_text(size = 7)
          ) +
          guides(color = guide_legend(ncol = 1))
        
        ggsave("ML_TCGA_singleGenes_vs_All20.pdf", width = 5, height = 6)
        
      }
      
      # ROC each two 
      {
        library(randomForest)
        library(pROC)
        library(ggplot2)
        library(reshape2)
        
        # 1. Gene names
        gene_names <- colnames(train_data)[colnames(train_data) != "label"]
        n_genes <- length(gene_names)
        
        # 2. Initialize AUC matrix
        auc_matrix <- matrix(NA, nrow = n_genes, ncol = n_genes)
        rownames(auc_matrix) <- colnames(auc_matrix) <- gene_names
        
        # 3. Loop through all combinations of 2 genes
        for (i in 1:(n_genes-1)) {
          for (j in (i+1):n_genes) {
            genes_pair <- c(gene_names[i], gene_names[j])
            
            # Prepare train and test data for this pair
            df_train <- train_data[, c(genes_pair, "label")]
            df_test  <- test_data[, genes_pair]
            
            df_train <- as.data.frame(df_train)
            df_test  <- as.data.frame(df_test)
            
            # Random forest
            rf_model <- randomForest(label ~ ., 
                                     data = df_train, 
                                     ntree = as.integer(nrow(df_train)/2),
                                     importance = TRUE)
            
            # Predict probabilities
            rf_prob <- predict(rf_model, newdata = df_test, type = "prob")[,2]
            
            # Compute ROC
            roc_obj <- roc(response = true_label, predictor = rf_prob)
            
            # Save AUC to matrix (both [i,j] and [j,i] for symmetry)
            auc_matrix[i,j] <- as.numeric(roc_obj$auc)
            auc_matrix[j,i] <- auc_matrix[i,j]
          }
        }
        
        # 4. Convert matrix to long format for ggplot
        auc_df <- melt(auc_matrix, varnames = c("Gene1", "Gene2"), value.name = "AUC")
        
        # 5. Plot heatmap
        ggplot(auc_df, aes(x = Gene1, y = Gene2, fill = AUC)) +
          geom_tile(color = "white") +
          scale_fill_gradient(low = "white", high = "red", na.value = "gray90") +
          labs(title = "AUC Heatmap for All Two-Gene Combinations") +
          theme_minimal() +
          theme(
            axis.text.x = element_text(angle = 45, hjust = 1, size = 9),
            axis.text.y = element_text(size = 9),
            plot.title = element_text(size = 11),
            legend.title = element_text(size = 9)
          )
        
        ggsave("TwoGene_AUC_heatmap.pdf", width = 6, height = 5)
        
      }
    }
    
    # test different algorithms
    {
      # -------------------------------
      # 1. Install required packages if not installed
      # -------------------------------
      packages <- c("pROC","caret","randomForest","gbm","e1071",
                    "class","xgboost","lightgbm","ggplot2","reshape2")
      for(p in packages){
        if(!requireNamespace(p, quietly = TRUE)) install.packages(p)
      }
      
      # -------------------------------
      # 2. Load libraries
      # -------------------------------
      library(pROC); library(caret); library(randomForest); library(gbm)
      library(e1071); library(class); library(xgboost); library(lightgbm)
      library(ggplot2); library(reshape2)
      
      # -------------------------------
      # 3. Prepare train/test data
      # -------------------------------
      train_data <- as.data.frame(reads_table[(ncol(reads_table_test)+1):nrow(reads_table), ])
      test_data  <- as.data.frame(reads_table[1:ncol(reads_table_test), ])
      
      keep <- metadata_all_participant$BioProject != 'TCGA_PanCancer_Atlas' &
        metadata_all_participant$BioProject != 'PRJNA490686'
      train_data$label <- as.factor(metadata_all_participant$Tissue[keep])
      
      colnames(train_data) <- make.names(colnames(train_data))
      colnames(test_data)  <- make.names(colnames(test_data))
      true_label <- factor(true_label)
      
      # Numeric labels for 0/1 models
      y_train_num <- ifelse(train_data$label == levels(train_data$label)[2], 1, 0)
      y_test_num  <- ifelse(true_label == levels(true_label)[2], 1, 0)
      
      X_train <- as.matrix(train_data[,-ncol(train_data)])
      X_test  <- as.matrix(test_data)
      
      # -------------------------------
      # 4. Define model functions
      # -------------------------------
      model_list <- list()
      
      # 逻辑回归
      model_list$logistic <- function(){
        model <- glm(label ~ ., data = train_data, family = binomial)
        predict(model, newdata = test_data, type = "response")
      }
      
      # 随机森林
      model_list$random_forest <- function(){
        model <- randomForest(label ~ ., data = train_data,
                              ntree = as.integer(nrow(train_data)/2), importance = TRUE)
        predict(model, newdata = test_data, type = "prob")[,2]
      }
      
      # GBM
      model_list$GBM <- function(){
        df_train <- data.frame(X_train)
        df_train$label <- y_train_num
        model <- gbm(label ~ ., data = df_train, distribution = "bernoulli",
                     n.trees = 100, interaction.depth = 3, shrinkage = 0.01, verbose = FALSE)
        df_test <- data.frame(X_test)
        predict(model, newdata = df_test, n.trees = 100, type = "response")
      }
      
      # XGBoost
      model_list$xgboost <- function(){
        dtrain <- xgb.DMatrix(data = X_train, label = y_train_num)
        dtest  <- xgb.DMatrix(data = X_test)
        model <- xgboost(data = dtrain, objective = "binary:logistic",
                         nrounds = 100, verbose = 0)
        predict(model, newdata = dtest)
      }
      
      # LightGBM
      model_list$lightgbm <- function(){
        dtrain <- lgb.Dataset(data = X_train, label = y_train_num)
        model <- lgb.train(params = list(objective = "binary"),
                           data = dtrain, nrounds = 100)
        predict(model, X_test)
      }
      
      # -------------------------------
      # 5. Run models and compute ROC/AUC/Accuracy
      # -------------------------------
      results_list <- list()
      for(m in names(model_list)){
        cat("Running model:", m, "\n")
        
        prob <- model_list[[m]]()
        if(m %in% c("GBM","xgboost","lightgbm")){
          roc_obj <- roc(response = y_test_num, predictor = prob)
          auc <- as.numeric(roc_obj$auc)
          pred_class <- ifelse(prob > 0.5, 1, 0)
          accuracy <- mean(pred_class == y_test_num)
        } else {
          roc_obj <- roc(response = true_label, predictor = prob)
          auc <- as.numeric(roc_obj$auc)
          pred_class <- ifelse(prob > 0.5, levels(true_label)[2], levels(true_label)[1])
          accuracy <- mean(pred_class == true_label)
        }
        
        results_list[[m]] <- list(prob = prob, roc_obj = roc_obj, auc = auc, accuracy = accuracy)
      }
      
      # -------------------------------
      # 6. Plot ROC curves
      # -------------------------------
      roc_df_all <- data.frame()
      for (m in names(results_list)) {
        roc_obj <- results_list[[m]]$roc_obj
        tmp_df <- data.frame(
          model = paste0(m, " (AUC=", sprintf("%.3f", results_list[[m]]$auc), ")"),
          fpr = 1 - roc_obj$specificities,
          tpr = roc_obj$sensitivities
        )
        roc_df_all <- rbind(roc_df_all, tmp_df)
      }
      
      ggplot(roc_df_all, aes(x = fpr, y = tpr, color = model)) +
        geom_line(size = 0.8) +
        geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "gray") +
        labs(title = "ROC Curves of All ML Models", x = "1 - Specificity", y = "Sensitivity") +
        theme_minimal() +
        theme(legend.text = element_text(size = 7))
      
      # -------------------------------
      # 7. Summary table
      # -------------------------------
      summary_table <- data.frame(
        Model = names(results_list),
        AUC = sapply(results_list, function(x) x$auc),
        Accuracy = sapply(results_list, function(x) x$accuracy)
      )
      print(summary_table)
      
    }
  }
  
  # accuracy heatmap
  {
    library(pheatmap)
    
    # Load data (row/col names as text)
    data <- read.csv(
      "Rarefy_accuracy.csv",
      row.names = 1,
      check.names = FALSE,
      stringsAsFactors = FALSE
    )
    
    mat <- as.matrix(t(data))
    
    # Define color palette
    my_colors <- colorRampPalette(c("white", "#81AABC"))(100)
    
    save_heatmap_pdf <- function(x, filename, width=7, height=7) {
      stopifnot(!missing(x))
      stopifnot(!missing(filename))
      pdf(filename, width=width, height=height)
      grid::grid.newpage()
      grid::grid.draw(x$gtable)
      dev.off()
    }
    
    # Draw heatmap
    x = pheatmap(
      mat,
      color = my_colors,
      cluster_rows = FALSE,
      cluster_cols = FALSE,
      show_rownames = TRUE,
      show_colnames = TRUE,
      display_numbers = TRUE,
      number_color = "black",
      fontsize_number = 8,
      legend_labels = "Accuracy"   # <-- custom legend title
    )
    
    save_heatmap_pdf(x, 'Rarefy_accuracy.pdf', width=3, height=2) 
    
  }
}

# testing GTEx
{
  # get testing set
  {
    con <- gzfile("/Users/binzhu/Desktop/Lung_cancer/GTEx/gene_reads_v10_lung.gct.gz", "rt")
    df <- read.csv(con, skip = 2, sep = '\t')  # skip = 2 means skip the first two rows
    close(con)
    reads_table_mRNA = df
    reads_table_mRNA$Name = NULL
    #row.names(reads_table_mRNA) = reads_table_mRNA$Description
    
    # 1. Sum duplicates based on Description
    df <- aggregate(. ~ Description, data = reads_table_mRNA, FUN = sum)
    # 2. Set Description as rownames
    rownames(df) <- df$Description
    # 3. Remove the Description column
    df$Description <- NULL
    reads_table_mRNA = df
    reads_table_test = reads_table_mRNA[!str_detect(row.names(reads_table_mRNA), 'ENSG|rRNA'),]
    
    #reads_table_GTEx = reads_table_test
  }
  
  setwd(paste0(root_wd,'/results/test_ML_OS'))
  
  # align testing set with training data
  {
    keep = metadata_all_participant$BioProject != 'PRJNA490686'
    x = reads_table_all_participant[,keep]
    x$Gene = row.names(x)
    
    reads_table_test$Gene = row.names(reads_table_test)
    
    library(dplyr)
    library(tibble)
    
    merged <- full_join(
      reads_table_test,
      x,
      by = "Gene"
    ) %>%
      mutate(across(everything(), ~replace_na(.x, 0))) %>%
      column_to_rownames("Gene")   # <-- convert the "Gene" column back to rownames
    
    reads_table_all = merged
    reads_table_all[is.na(reads_table_all)] = 0
    
    # normalization
    reads_table_all[] = lapply(reads_table_all, function(x) as.integer(x))
    reads_table = varianceStabilizingTransformation(as.matrix(reads_table_all), blind = TRUE, fitType = "parametric")
    reads_table = as.matrix(t(reads_table))
    reads_table_cp = reads_table
  }
  
  for (DEG_set in c("5590 DEG set","224 DEG set","RFE set")) {
    # feature
    {
      
      if (DEG_set == "5590 DEG set") {
        DEG = read.csv(paste0(root_wd,'/results/DEG/DEG/DEG_Tissue_Tumor_vs_Normal.csv'))
        reads_table = reads_table[,colnames(reads_table) %in% DEG$X[DEG$padj <=0.05 & abs(DEG$log2FoldChange) >= 1]]
      } else if (DEG_set == "224 DEG set") {
        DEG = read.csv(paste0(root_wd,'/results/DEG/DEG/DEG_Tissue_Tumor_vs_Normal.csv'))
        reads_table = reads_table[,colnames(reads_table) %in% DEG$X[DEG$padj <=0.001 & abs(DEG$log2FoldChange) >= 3]]
      } else {
        DEG = read.csv(paste0(root_wd,'/results/ML/selected_genes.csv'))
        DEG = DEG$selected_genes_all[DEG$Freq >=50]
        reads_table = reads_table[,colnames(reads_table) %in% DEG]
      }
      
    }
    
    # train and test
    {
      library(pROC)
      library(doSNOW)
      library(parallel)
      library(matrixStats)
      
      library(ggplot2)
      library(randomForest)
      library(forestError)
      
      library(caret)
      library(tidyr) # for 'gather'
      
      cl <- makeSOCKcluster(detectCores())
      registerDoSNOW(cl)
      
      train_data <- reads_table[c((ncol(reads_table_test)+1):nrow(reads_table)), ]
      test_data <- reads_table[c(1:ncol(reads_table_test)), ]
      dim(train_data); dim(test_data); 
      
      x = metadata_all_participant[metadata_all_participant$Sample_ID %in% row.names(train_data),]
      x = x[match(row.names(train_data), x$Sample_ID),]
      
      train_data = as.data.frame(train_data)
      train_data$label <- as.factor(x$Tissue)
      # Train random forest model
      colnames(train_data) <- make.names(colnames(train_data))
      colnames(test_data) <- make.names(colnames(test_data))
      rf_model <- randomForest(label ~ ., data = train_data, ntree = as.integer(nrow(train_data)/2), importance = TRUE)
      
      # Predict class probabilities on the test set
      rf_prob <- predict(rf_model, newdata = test_data, type = "prob")[, 2]  # probability of class 1
      library(ggplot2)
      x = data.frame(x = rf_prob)
      
      rf_prob <- predict(rf_model, newdata = test_data, type = "response")
      rf_prob = as.data.frame(rf_prob)
      accuracy = table(rf_prob$rf_prob)
      accuracy = formatC(accuracy[1] / (accuracy[2] + accuracy[1]), format = "f", digits = 5)
      
      ggplot(x, aes(x = x)) +
        geom_density(fill = "skyblue", alpha = 0.5) +
        labs(
          title = paste0("Feature = ", DEG_set, '\n','Accuracy = ', accuracy),
          x = "Predicted score",
          y = "Density"
        ) +
        geom_vline(xintercept = 0.5, linetype = "dashed", color = "black") +
        theme_bw()+
        theme(
          plot.title   = element_text(size = 6),
          axis.title   = element_text(size = 7),
          axis.text    = element_text(size = 6),
          legend.title = element_text(size = 7),
          legend.text  = element_text(size = 6)
        )
      ggsave(paste0('GTEx_predicted_scores_',DEG_set, '.pdf'), width = 1.5, height = 1.5)
      
    }
  }
  
  
}

# testing set GSE67639
{
  # get testing set GSE67639
  setwd(paste0(root_wd,'/data_collection/'))
  {
    library(readxl)
    
    # Read Excel file (first sheet by default)
    metadata_test <- read_excel("GSE67639_metadata.xlsx")
    reads_table <- read.delim("GSE67639_data_normalized.txt", sep = "\t")
    reads_table = reads_table[!is.na(reads_table$ID_REF) & reads_table$ID_REF != "",]
    row.names(reads_table) = reads_table$ID_REF
    reads_table = reads_table[,-c(1:2)]
    reads_table[is.na(reads_table)] = 0
    
  }
  
  setwd(paste0(root_wd,'/results/test_ML_OS'))
  # convert normalized data to pseudo counts
  {
    # expr_gene = your gene-level expression matrix (rows = genes, columns = samples)
    expr_gene_mat <- as.data.frame(reads_table)  # ensure it’s a dataframe
    
    total_reads <- 10000000  # total reads per sample
    
    # Ensure numeric matrix
    expr_gene_numeric <- as.matrix(expr_gene_mat)
    
    # Scale each column to sum = total_reads
    expr_counts <- sweep(expr_gene_numeric, 2, colSums(expr_gene_numeric), FUN = "/") * total_reads
    expr_counts = as.data.frame(expr_counts)
    expr_counts[expr_counts<0] = 0
    reads_table_test = expr_counts
    
  }
  
  # align testing set with training data
  {
    keep = metadata_all_participant$BioProject != 'PRJNA490686' & metadata_all_participant$BioProject != "TCGA_PanCancer_Atlas"
    x = reads_table_all_participant[,keep]
    x$Gene = row.names(x)
    
    reads_table_test$Gene = row.names(reads_table_test)
    
    library(dplyr)
    library(tibble)
    
    merged <- full_join(
      reads_table_test,
      x,
      by = "Gene"
    ) %>%
      mutate(across(everything(), ~replace_na(.x, 0))) %>%
      column_to_rownames("Gene")   # <-- convert the "Gene" column back to rownames
    
    reads_table_all = merged
    reads_table_all[is.na(reads_table_all)] = 0
    reads_table_test$Gene = NULL
    
    # normalization
    reads_table_all[] = lapply(reads_table_all, function(x) as.integer(x))
    reads_table_all = reads_table_all+1
    reads_table = varianceStabilizingTransformation(as.matrix(reads_table_all), blind = TRUE, fitType = "parametric")
    reads_table = as.matrix(t(reads_table))
    reads_table_cp = reads_table
  }
  
  for (DEG_set in c("5590 DEG set","224 DEG set","RFE set")) {
    # feature
    {
      
      if (DEG_set == "5590 DEG set") {
        DEG = read.csv(paste0(root_wd,'/results/DEG/DEG/DEG_Tissue_Tumor_vs_Normal.csv'))
        reads_table = reads_table[,colnames(reads_table) %in% DEG$X[DEG$padj <=0.05 & abs(DEG$log2FoldChange) >= 1]]
      } else if (DEG_set == "224 DEG set") {
        DEG = read.csv(paste0(root_wd,'/results/DEG/DEG/DEG_Tissue_Tumor_vs_Normal.csv'))
        reads_table = reads_table[,colnames(reads_table) %in% DEG$X[DEG$padj <=0.001 & abs(DEG$log2FoldChange) >= 3]]
      } else {
        DEG = read.csv(paste0(root_wd,'/results/ML/selected_genes.csv'))
        DEG = DEG$selected_genes_all[DEG$Freq >=50]
        reads_table = reads_table[,colnames(reads_table) %in% DEG]
      }
      
    }
    
    # train and test
    {
      library(pROC)
      library(doSNOW)
      library(parallel)
      library(matrixStats)
      
      library(ggplot2)
      library(randomForest)
      library(forestError)
      
      library(caret)
      library(tidyr) # for 'gather'
      
      cl <- makeSOCKcluster(detectCores())
      registerDoSNOW(cl)
      
      train_data <- reads_table[c((ncol(reads_table_test)+1):nrow(reads_table)), ]
      test_data <- reads_table[c(1:ncol(reads_table_test)), ]
      dim(train_data); dim(test_data); 
      
      x = metadata_all_participant[metadata_all_participant$Sample_ID %in% row.names(train_data),]
      x = x[match(row.names(train_data), x$Sample_ID),]
      
      train_data = as.data.frame(train_data)
      train_data$label <- as.factor(x$Tissue)
      # Train random forest model
      colnames(train_data) <- make.names(colnames(train_data))
      colnames(test_data) <- make.names(colnames(test_data))
      rf_model <- randomForest(label ~ ., data = train_data, ntree = as.integer(nrow(train_data)/2), importance = TRUE)
      
      # Predict class probabilities on the test set
      rf_prob <- predict(rf_model, newdata = test_data, type = "prob")[, 2]  # probability of class 1
      library(ggplot2)
      x = data.frame(x = rf_prob)
      
      rf_prob <- predict(rf_model, newdata = test_data, type = "response")
      rf_prob = as.data.frame(rf_prob)
      accuracy = table(rf_prob$rf_prob)
      accuracy = formatC(accuracy[2] / (accuracy[2] + accuracy[1]), format = "f", digits = 5)
      
      ggplot(x, aes(x = x)) +
        geom_density(fill = "skyblue", alpha = 0.5) +
        labs(
          title = paste0("Feature = ", DEG_set, '\n','Accuracy = ', accuracy),
          x = "Predicted score",
          y = "Density"
        ) +
        geom_vline(xintercept = 0.5, linetype = "dashed", color = "black") +
        theme_bw()+
        theme(
          plot.title   = element_text(size = 6),
          axis.title   = element_text(size = 7),
          axis.text    = element_text(size = 6),
          legend.title = element_text(size = 7),
          legend.text  = element_text(size = 6)
        )
      ggsave(paste0('GSE67639_predicted_scores_',DEG_set, '.pdf'), width = 1.5, height = 1.5)
      
    }
  }
  
  
}

# testing set TCGA_LUSC
{
  # get testing set
  setwd('./lusc_tcga')
  {
    # case
    {
      reads_table = read.csv('data_mrna_seq_v2_rsem.txt',sep = '\t')
      reads_table = reads_table[reads_table$Hugo_Symbol != '',]
      reads_table$Entrez_Gene_Id = NULL
      reads_table$total_reads = rowSums(reads_table[,c(2:ncol(reads_table))])
      reads_table = reads_table[order(reads_table$total_reads,decreasing = T),]
      reads_table = reads_table[!duplicated(reads_table$Hugo_Symbol),]
      reads_table = reads_table[order(reads_table$Hugo_Symbol,decreasing = F),]
      reads_table = reads_table[!is.na(reads_table$Hugo_Symbol),]
      row.names(reads_table) = reads_table$Hugo_Symbol
      reads_table$Hugo_Symbol = NULL; reads_table$total_reads = NULL
      data = row.names(reads_table)
      reads_table = sapply(reads_table,as.numeric)
      reads_table = as.data.frame(reads_table)
      row.names(reads_table) = data
      colnames(reads_table) = sub("\\.[^\\.]+$", "", colnames(reads_table)) 
      reads_table_case = reads_table
    }
    
    # metadata
    {
      metadata = read.delim('data_clinical_patient.txt', header = T)
      colnames(metadata) = metadata[4,]
      metadata = metadata[-c(1:4),]
      table(metadata$AGE)
      table(metadata$SEX)
      table(metadata$AJCC_PATHOLOGIC_TUMOR_STAGE)
      table(metadata$ETHNICITY)
      table(metadata$RACE)
      
    }
    
    # match metadata with reads_table
    {
      metadata$PATIENT_ID = str_replace_all( metadata$PATIENT_ID, '-','.')
      
      metadata_case = metadata
      sum(colnames(reads_table_case) %in% metadata_case$PATIENT_ID)
      
      reads_table_case = reads_table_case[,colnames(reads_table_case) %in% metadata_case$PATIENT_ID]
      metadata_case = metadata_case[metadata_case$PATIENT_ID %in% colnames(reads_table_case),]
      reads_table_case = reads_table_case[metadata_case$PATIENT_ID]
    }
    
    metadata_case_PA = metadata_case
    reads_table_mRNA_case_PA = reads_table_case
    
    # modify metadata info
    {
      metadata_case_PA$AGE = as.numeric(as.character(metadata_case_PA$AGE))
      metadata_case_PA$RACE[metadata_case_PA$RACE == 'BLACK OR AFRICAN AMERICAN'] = 'Black'
      metadata_case_PA$RACE[metadata_case_PA$RACE == 'WHITE'] = 'White'
      metadata_case_PA$AJCC_PATHOLOGIC_TUMOR_STAGE[metadata_case_PA$AJCC_PATHOLOGIC_TUMOR_STAGE == 'Stage IA'] = 1
      metadata_case_PA$AJCC_PATHOLOGIC_TUMOR_STAGE[metadata_case_PA$AJCC_PATHOLOGIC_TUMOR_STAGE == 'Stage IB'] = 1
      metadata_case_PA$AJCC_PATHOLOGIC_TUMOR_STAGE[metadata_case_PA$AJCC_PATHOLOGIC_TUMOR_STAGE == 'Stage I'] = 1
      metadata_case_PA$AJCC_PATHOLOGIC_TUMOR_STAGE[metadata_case_PA$AJCC_PATHOLOGIC_TUMOR_STAGE == 'Stage II'] = 2
      metadata_case_PA$AJCC_PATHOLOGIC_TUMOR_STAGE[metadata_case_PA$AJCC_PATHOLOGIC_TUMOR_STAGE == 'Stage IIA'] = 2
      metadata_case_PA$AJCC_PATHOLOGIC_TUMOR_STAGE[metadata_case_PA$AJCC_PATHOLOGIC_TUMOR_STAGE == 'Stage IIB'] = 2
      metadata_case_PA$AJCC_PATHOLOGIC_TUMOR_STAGE[metadata_case_PA$AJCC_PATHOLOGIC_TUMOR_STAGE == 'Stage IIIA'] = 3
      metadata_case_PA$AJCC_PATHOLOGIC_TUMOR_STAGE[metadata_case_PA$AJCC_PATHOLOGIC_TUMOR_STAGE == 'Stage IIIB'] = 3
      metadata_case_PA$AJCC_PATHOLOGIC_TUMOR_STAGE[metadata_case_PA$AJCC_PATHOLOGIC_TUMOR_STAGE == 'Stage IV'] = 4
      metadata_case_PA$AJCC_PATHOLOGIC_TUMOR_STAGE[metadata_case_PA$AJCC_PATHOLOGIC_TUMOR_STAGE == '[Discrepancy]'] = NA
      metadata_case_PA$AJCC_PATHOLOGIC_TUMOR_STAGE = as.factor(as.character(metadata_case_PA$AJCC_PATHOLOGIC_TUMOR_STAGE))
      
    }
    rm(reads_table,treatment,genetic_ancestry, metadata, reads_table_control, reads_table_case, metadata_2, metadata_case, metadata_control)
    
    metadata_test = metadata_case_PA
    reads_table_test = reads_table_mRNA_case_PA
    
  }
  
  setwd(paste0(root_wd,'/results/test_ML_OS'))
  # align testing set with training data
  {
    keep = metadata_all_participant$BioProject != 'PRJNA490686' & metadata_all_participant$BioProject != "TCGA_PanCancer_Atlas"
    x = reads_table_all_participant[,keep]
    x$Gene = row.names(x)
    
    reads_table_test$Gene = row.names(reads_table_test)
    
    library(dplyr)
    library(tibble)
    
    merged <- full_join(
      reads_table_test,
      x,
      by = "Gene"
    ) %>%
      mutate(across(everything(), ~replace_na(.x, 0))) %>%
      column_to_rownames("Gene")   # <-- convert the "Gene" column back to rownames
    
    reads_table_all = merged
    reads_table_all[is.na(reads_table_all)] = 0
    
    # normalization
    reads_table_all[] = lapply(reads_table_all, function(x) as.integer(x))
    reads_table = varianceStabilizingTransformation(as.matrix(reads_table_all), blind = TRUE, fitType = "parametric")
    reads_table = as.matrix(t(reads_table))
    reads_table_cp = reads_table
  }
  
  for (DEG_set in c("5590 DEG set","224 DEG set","RFE set")) {
    # feature
    {
      
      if (DEG_set == "5590 DEG set") {
        DEG = read.csv(paste0(root_wd,'/results/DEG/DEG/DEG_Tissue_Tumor_vs_Normal.csv'))
        reads_table = reads_table[,colnames(reads_table) %in% DEG$X[DEG$padj <=0.05 & abs(DEG$log2FoldChange) >= 1]]
      } else if (DEG_set == "224 DEG set") {
        DEG = read.csv(paste0(root_wd,'/results/DEG/DEG/DEG_Tissue_Tumor_vs_Normal.csv'))
        reads_table = reads_table[,colnames(reads_table) %in% DEG$X[DEG$padj <=0.001 & abs(DEG$log2FoldChange) >= 3]]
      } else {
        DEG = read.csv(paste0(root_wd,'/results/ML/selected_genes.csv'))
        DEG = DEG$selected_genes_all[DEG$Freq >=50]
        reads_table = reads_table[,colnames(reads_table) %in% DEG]
      }
      
    }
    
    # train and test
    {
      library(pROC)
      library(doSNOW)
      library(parallel)
      library(matrixStats)
      
      library(ggplot2)
      library(randomForest)
      library(forestError)
      
      library(caret)
      library(tidyr) # for 'gather'
      
      cl <- makeSOCKcluster(detectCores())
      registerDoSNOW(cl)
      
      train_data <- reads_table[c((ncol(reads_table_test)+1):nrow(reads_table)), ]
      test_data <- reads_table[c(1:ncol(reads_table_test)), ]
      dim(train_data); dim(test_data); 
      
      x = metadata_all_participant[metadata_all_participant$Sample_ID %in% row.names(train_data),]
      x = x[match(row.names(train_data), x$Sample_ID),]
      
      train_data = as.data.frame(train_data)
      train_data$label <- as.factor(x$Tissue)
      # Train random forest model
      colnames(train_data) <- make.names(colnames(train_data))
      colnames(test_data) <- make.names(colnames(test_data))
      rf_model <- randomForest(label ~ ., data = train_data, ntree = as.integer(nrow(train_data)/2), importance = TRUE)
      
      # Predict class probabilities on the test set
      rf_prob <- predict(rf_model, newdata = test_data, type = "prob")[, 2]  # probability of class 1
      library(ggplot2)
      x = data.frame(x = rf_prob)
      
      rf_prob <- predict(rf_model, newdata = test_data, type = "response")
      rf_prob = as.data.frame(rf_prob)
      accuracy = table(rf_prob$rf_prob)
      accuracy = formatC(accuracy[2] / (accuracy[2] + accuracy[1]), format = "f", digits = 5)
      
      ggplot(x, aes(x = x)) +
        geom_density(fill = "skyblue", alpha = 0.5) +
        labs(
          title = paste0("Feature = ", DEG_set, '\n','Accuracy = ', accuracy),
          x = "Predicted score",
          y = "Density"
        ) +
        geom_vline(xintercept = 0.5, linetype = "dashed", color = "black") +
        theme_bw()+
        theme(
          plot.title   = element_text(size = 6),
          axis.title   = element_text(size = 7),
          axis.text    = element_text(size = 6),
          legend.title = element_text(size = 7),
          legend.text  = element_text(size = 6)
        )
      ggsave(paste0('LUSC_predicted_scores_',DEG_set, '.pdf'), width = 1.5, height = 1.5)
      
    }
  }
  
  
}

# testing set GSE30219
{
  setwd(paste0(root_wd,'/data_collection/GSE30219_RAW/'))
  # get reads table
  {
    library(oligo)
    
    # Set folder containing CEL.gz files
    cel_files <- list.files(paste0(root_wd,'/data_collection/GSE30219_RAW/'),
                            pattern = "\\.CEL.gz$", full.names = TRUE, ignore.case = TRUE)
    
    # Read all CEL.gz files
    raw_data <- read.celfiles(cel_files)
    
    eset <- rma(raw_data) # Normalize (RMA = Robust Multi-array Average)
    
    # Extract expression matrix
    expr_matrix <- exprs(eset)
    
    # Convert to dataframe
    expr_df <- as.data.frame(expr_matrix)
    
    # Check dimensions
    dim(expr_df)   # rows = probes/genes, cols = samples
    head(expr_df[,1:5])
    
    # convert to pseudo gene counts
    {
      # Convert all columns to numeric
      expr_df_numeric <- as.data.frame(lapply(expr_df, as.numeric))
      
      # Preserve rownames
      rownames(expr_df_numeric) <- rownames(expr_df)
      
      # 1. Back-transform log2 RMA values to linear scale
      expr_linear <- 2^expr_df_numeric  
      
      # 2. Function to rescale each sample so total = 100,000
      scale_to_total <- function(x, total = 1000000) {
        x / sum(x) * total
      }
      
      # 3. Apply scaling across all samples
      expr_pseudo <- apply(expr_linear, 2, scale_to_total, total = 1000000)
      
      # 4. Convert back to dataframe
      expr_pseudo <- as.data.frame(expr_pseudo)
      
      # 5. Optional: round to integer pseudo-counts
      expr_df <- round(expr_pseudo)
    }
    
  }
  
  setwd(paste0(root_wd,'/results/test_ML_OS'))
  # convert to gene symbol & merge rows with the same names
  {
    library(hgu133plus2.db)
    library(AnnotationDbi)
    
    # Suppose your expression matrix is expr_df
    probe_ids <- rownames(expr_df)
    
    # Map probes to gene symbols
    gene_symbols <- mapIds(
      hgu133plus2.db,
      keys = probe_ids,
      column = "SYMBOL",
      keytype = "PROBEID",
      multiVals = "first"
    )
    
    # Add gene symbols as a new column
    expr_df$GeneSymbol <- gene_symbols
  }
  
  # merge rows
  {
    library(data.table)
    dt <- as.data.table(expr_df)
    data_merged <- dt[, lapply(.SD, sum, na.rm = TRUE), by = GeneSymbol]
    data_merged = data_merged[data_merged$GeneSymbol != "",]
    y = data_merged$GeneSymbol
    
    data_merged = as.data.frame(data_merged)
    row.names(data_merged) = data_merged$GeneSymbol
    data_merged$GeneSymbol = NULL
    
    ID = colnames(data_merged)
    ID = str_remove_all(ID, '_.*')
    colnames(data_merged) = ID
    reads_table_test = data_merged
  }
  
  # align testing set with training data
  {
    keep = metadata_all_participant$BioProject != 'PRJNA490686' & metadata_all_participant$BioProject != "TCGA_PanCancer_Atlas"
    x = reads_table_all_participant[,keep]
    x$Gene = row.names(x)
    
    reads_table_test$Gene = row.names(reads_table_test)
    
    library(dplyr)
    library(tibble)
    
    merged <- full_join(
      reads_table_test,
      x,
      by = "Gene"
    ) %>%
      mutate(across(everything(), ~replace_na(.x, 0))) %>%
      column_to_rownames("Gene")   # <-- convert the "Gene" column back to rownames
    
    reads_table_all = merged
    reads_table_all[is.na(reads_table_all)] = 0
    reads_table_test$Gene = NULL
    
    # normalization
    reads_table_all[] = lapply(reads_table_all, function(x) as.integer(x))
    reads_table_all = reads_table_all+1
    reads_table = varianceStabilizingTransformation(as.matrix(reads_table_all), blind = TRUE, fitType = "parametric")
    reads_table = as.matrix(t(reads_table))
    reads_table_cp = reads_table
  }
  
  # accuracy
  {
    accuracy_df = as.data.frame(matrix(data = NA, ncol = 3, nrow = ncol(reads_table_test)))
    colnames(accuracy_df) = c("5590 DEG set","224 DEG set","RFE set")
    row.names(accuracy_df) = str_remove_all(colnames(reads_table_test), '\\..*')
    n = 1
    for (DEG_set in c("5590 DEG set","224 DEG set","RFE set")) {
      # feature
      {
        
        if (DEG_set == "5590 DEG set") {
          DEG = read.csv(paste0(root_wd,'/results/DEG/DEG/DEG_Tissue_Tumor_vs_Normal.csv'))
          reads_table = reads_table[,colnames(reads_table) %in% DEG$X[DEG$padj <=0.05 & abs(DEG$log2FoldChange) >= 1]]
        } else if (DEG_set == "224 DEG set") {
          DEG = read.csv(paste0(root_wd,'/results/DEG/DEG/DEG_Tissue_Tumor_vs_Normal.csv'))
          reads_table = reads_table[,colnames(reads_table) %in% DEG$X[DEG$padj <=0.001 & abs(DEG$log2FoldChange) >= 3]]
        } else {
          DEG = read.csv(paste0(root_wd,'/results/ML/selected_genes.csv'))
          DEG = DEG$selected_genes_all[DEG$Freq >=50]
          reads_table = reads_table[,colnames(reads_table) %in% DEG]
        }
        
      }
      
      # train and test
      {
        library(pROC)
        library(doSNOW)
        library(parallel)
        library(matrixStats)
        
        library(ggplot2)
        library(randomForest)
        library(forestError)
        
        library(caret)
        library(tidyr) # for 'gather'
        
        cl <- makeSOCKcluster(detectCores())
        registerDoSNOW(cl)
        
        train_data <- reads_table[c((ncol(reads_table_test)+1):nrow(reads_table)), ]
        test_data <- reads_table[c(1:ncol(reads_table_test)), ]
        dim(train_data); dim(test_data); 
        
        x = metadata_all_participant[metadata_all_participant$Sample_ID %in% row.names(train_data),]
        x = x[match(row.names(train_data), x$Sample_ID),]
        
        train_data = as.data.frame(train_data)
        train_data$label <- as.factor(x$Tissue)
        # Train random forest model
        colnames(train_data) <- make.names(colnames(train_data))
        colnames(test_data) <- make.names(colnames(test_data))
        rf_model <- randomForest(label ~ ., data = train_data, ntree = as.integer(nrow(train_data)/2), importance = TRUE)
        
        # Predict class probabilities on the test set
        rf_prob <- predict(rf_model, newdata = test_data, type = "prob")[, 2]  # probability of class 1
        accuracy_df[,n] = as.numeric(rf_prob)
        n = n+1
      }
    }
  }
  
  # plot
  {
    accuracy_df$Sample_ID = row.names(accuracy_df)
    metadata = read.csv(paste0(root_wd,'/data_collection/GSE30219_metadata.csv'))
    accuracy_df = merge(accuracy_df, metadata, 'Sample_ID')
    accuracy_df$Tissue = 'Tumor'; accuracy_df$Tissue[accuracy_df$Cancer_type == 'Non tumoral lung'] = 'Normal'
    table(accuracy_df$Cancer_type)
    
    # plot ROC5590
    {
      # Compute ROC
      roc_obj <- roc(response = accuracy_df$Tissue, predictor = as.numeric(accuracy_df$`5590 DEG set`))
      
      # Prepare data for ggplot2
      roc_df <- data.frame(
        specificity = rev(roc_obj$specificities),
        sensitivity = rev(roc_obj$sensitivities)
      )
      
      p = formatC(roc_obj$auc, format = "f", digits = 5) 
      # Plot ROC curve with ggplot2
      ggplot(roc_df, aes(x = 1 - specificity, y = sensitivity)) +
        geom_line(color = "black", size = 0.5) +
        geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "gray") +
        labs(
          title = paste("AUC = ",as.numeric(as.character(p))),
          x = "1 - Specificity (False Positive Rate)",
          y = "Sensitivity (True Positive Rate)"
        ) +
        theme_minimal() +
        theme(
          text = element_text(size = 9),              # base text size
          axis.title = element_text(size = 9),
          axis.text = element_text(size = 9),
          plot.title = element_text(size = 9),
          legend.text = element_text(size = 9),
          legend.title = element_text(size = 9)
        )
      ggsave('GSE30219_ML_TCGA_test_5590set.pdf', width = 2.5, height = 2.3)
      
      # Create a data frame of predictions and true labels
      df_pred <- data.frame(
        true_label     = accuracy_df$Tissue,
        predicted_prob = as.numeric(accuracy_df$`5590 DEG set`)
      )
      
      # Make sure true_label is a factor with meaningful levels
      df_pred$true_label <- as.factor(df_pred$true_label)
      df_pred = df_pred[!is.na(df_pred$true_label),]
      df_pred$Predict = NA; df_pred$Predict[df_pred$predicted_prob > 0.5] = 'Tumor'; df_pred$Predict[df_pred$predicted_prob <= 0.5] = 'Normal'
      df_pred$Accuracy = df_pred$Predict == df_pred$true_label
      
      p = wilcox.test(predicted_prob~true_label, data = df_pred)
      p = formatC(p$p.value, format = "e", digits = 2)
      accuracy = table(df_pred$Accuracy)
      accuracy = formatC(accuracy[2] / (accuracy[2] + accuracy[1]), format = "f", digits = 5)
      
      # Plot predicted probabilities by true label
      ggplot(df_pred, aes(x = true_label, y = predicted_prob, fill = true_label)) +
        geom_violin(trim=T, aes(fill=true_label), lwd = 0.3)+
        geom_boxplot(fill='white', color="black", outlier.shape=NA, width=0.1) +
        geom_jitter(size = 0.2, alpha= 0.3)+theme_bw()+
        scale_fill_manual(values= mycolors[[2]]) +
        labs(
          title = paste0("p-value = ", p, '\n','Accuracy = ', accuracy),
          x = "True Class Label",
          y = "Predicted Probability"
        ) +
        theme_minimal() +
        theme(
          text = element_text(size = 9),
          axis.title = element_text(size = 9),
          axis.text = element_text(size = 9),
          legend.position = "none",
          plot.title = element_text(size = 9)
        )
      ggsave('GSE30219_TCGA_test_box_5590set.pdf', width = 2, height = 2.3)
    }
    
    # plot ROC244
    {
      # Compute ROC
      roc_obj <- roc(response = accuracy_df$Tissue, predictor = as.numeric(accuracy_df$`224 DEG set`))
      
      # Prepare data for ggplot2
      roc_df <- data.frame(
        specificity = rev(roc_obj$specificities),
        sensitivity = rev(roc_obj$sensitivities)
      )
      
      p = formatC(roc_obj$auc, format = "f", digits = 5) 
      # Plot ROC curve with ggplot2
      ggplot(roc_df, aes(x = 1 - specificity, y = sensitivity)) +
        geom_line(color = "black", size = 0.5) +
        geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "gray") +
        labs(
          title = paste("AUC = ",as.numeric(as.character(p))),
          x = "1 - Specificity (False Positive Rate)",
          y = "Sensitivity (True Positive Rate)"
        ) +
        theme_minimal() +
        theme(
          text = element_text(size = 9),              # base text size
          axis.title = element_text(size = 9),
          axis.text = element_text(size = 9),
          plot.title = element_text(size = 9),
          legend.text = element_text(size = 9),
          legend.title = element_text(size = 9)
        )
      ggsave('GSE30219_ML_TCGA_test_244set.pdf', width = 2.5, height = 2.3)
      
      # Create a data frame of predictions and true labels
      df_pred <- data.frame(
        true_label     = accuracy_df$Tissue,
        predicted_prob = as.numeric(accuracy_df$`224 DEG set`)
      )
      
      # Make sure true_label is a factor with meaningful levels
      df_pred$true_label <- as.factor(df_pred$true_label)
      df_pred = df_pred[!is.na(df_pred$true_label),]
      df_pred$Predict = NA; df_pred$Predict[df_pred$predicted_prob > 0.5] = 'Tumor'; df_pred$Predict[df_pred$predicted_prob <= 0.5] = 'Normal'
      df_pred$Accuracy = df_pred$Predict == df_pred$true_label
      
      p = wilcox.test(predicted_prob~true_label, data = df_pred)
      p = formatC(p$p.value, format = "e", digits = 2)
      accuracy = table(df_pred$Accuracy)
      accuracy = formatC(accuracy[2] / (accuracy[2] + accuracy[1]), format = "f", digits = 5)
      
      # Plot predicted probabilities by true label
      ggplot(df_pred, aes(x = true_label, y = predicted_prob, fill = true_label)) +
        geom_violin(trim=T, aes(fill=true_label), lwd = 0.3)+
        geom_boxplot(fill='white', color="black", outlier.shape=NA, width=0.1) +
        geom_jitter(size = 0.2, alpha= 0.3)+theme_bw()+
        scale_fill_manual(values= mycolors[[2]]) +
        labs(
          title = paste0("p-value = ", p, '\n','Accuracy = ', accuracy),
          x = "True Class Label",
          y = "Predicted Probability"
        ) +
        theme_minimal() +
        theme(
          text = element_text(size = 9),
          axis.title = element_text(size = 9),
          axis.text = element_text(size = 9),
          legend.position = "none",
          plot.title = element_text(size = 9)
        )
      ggsave('GSE30219_TCGA_test_box_244set.pdf', width = 2, height = 2.3)
    }
    
    # plot RFE
    {
      # Compute ROC
      roc_obj <- roc(response = accuracy_df$Tissue, predictor = as.numeric(accuracy_df$`RFE set`))
      
      # Prepare data for ggplot2
      roc_df <- data.frame(
        specificity = rev(roc_obj$specificities),
        sensitivity = rev(roc_obj$sensitivities)
      )
      
      p = formatC(roc_obj$auc, format = "f", digits = 5) 
      # Plot ROC curve with ggplot2
      ggplot(roc_df, aes(x = 1 - specificity, y = sensitivity)) +
        geom_line(color = "black", size = 0.5) +
        geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "gray") +
        labs(
          title = paste("AUC = ",as.numeric(as.character(p))),
          x = "1 - Specificity (False Positive Rate)",
          y = "Sensitivity (True Positive Rate)"
        ) +
        theme_minimal() +
        theme(
          text = element_text(size = 9),              # base text size
          axis.title = element_text(size = 9),
          axis.text = element_text(size = 9),
          plot.title = element_text(size = 9),
          legend.text = element_text(size = 9),
          legend.title = element_text(size = 9)
        )
      ggsave('GSE30219_ML_TCGA_test_RFEset.pdf', width = 2.5, height = 2.3)
      
      # Create a data frame of predictions and true labels
      df_pred <- data.frame(
        true_label     = accuracy_df$Tissue,
        predicted_prob = as.numeric(accuracy_df$`RFE set`)
      )
      
      # Make sure true_label is a factor with meaningful levels
      df_pred$true_label <- as.factor(df_pred$true_label)
      df_pred = df_pred[!is.na(df_pred$true_label),]
      df_pred$Predict = NA; df_pred$Predict[df_pred$predicted_prob > 0.5] = 'Tumor'; df_pred$Predict[df_pred$predicted_prob <= 0.5] = 'Normal'
      df_pred$Accuracy = df_pred$Predict == df_pred$true_label
      
      p = wilcox.test(predicted_prob~true_label, data = df_pred)
      p = formatC(p$p.value, format = "e", digits = 2)
      accuracy = table(df_pred$Accuracy)
      accuracy = formatC(accuracy[2] / (accuracy[2] + accuracy[1]), format = "f", digits = 5)
      
      # Plot predicted probabilities by true label
      ggplot(df_pred, aes(x = true_label, y = predicted_prob, fill = true_label)) +
        geom_violin(trim=T, aes(fill=true_label), lwd = 0.3)+
        geom_boxplot(fill='white', color="black", outlier.shape=NA, width=0.1) +
        geom_jitter(size = 0.2, alpha= 0.3)+theme_bw()+
        scale_fill_manual(values= mycolors[[2]]) +
        labs(
          title = paste0("p-value = ", p, '\n','Accuracy = ', accuracy),
          x = "True Class Label",
          y = "Predicted Probability"
        ) +
        theme_minimal() +
        theme(
          text = element_text(size = 9),
          axis.title = element_text(size = 9),
          axis.text = element_text(size = 9),
          legend.position = "none",
          plot.title = element_text(size = 9)
        )
      ggsave('GSE30219_TCGA_test_box_RFEset.pdf', width = 2, height = 2.3)
    }
    
    # accuracy by cancer type
    {
      
      accuracy_df$Predict = NA; accuracy_df$Predict[accuracy_df$`RFE set` > 0.5] = 'Tumor'; accuracy_df$Predict[accuracy_df$`RFE set` <= 0.5] = 'Normal'
      
      library(dplyr)
      
      # Summarize accuracy by Cancer_type
      accuracy_table <- accuracy_df %>%
        group_by(Cancer_type) %>%
        summarise(
          Total = n(),  # total samples
          Correct = sum(Tissue == Predict),  # number of correct predictions
          Accuracy = Correct / Total  # proportion correct
        )
      
      # View the table
      write.csv(accuracy_table, file = "GSE30219_accuracy_by_cancer_type.csv", row.names = FALSE)
    }
  }
}

# testing set GSE274293
{
  # get testing set GSE67639
  setwd(paste0(root_wd,'/data_collection/'))
  
  {
    library(readxl)
    
    # Read Excel file (first sheet by default)
    df <- read.delim("GSE274293_TPM.tsv", sep = "\t")
    colnames(df)[1] <- "Gene"  # Ensure the first column is named "Gene"
    
    # convert ensembl to gene official gene symbol
    if (sum(str_detect(df$Gene, 'ENSG')) > 100) {
      library(biomaRt)
      
      # Connect to Ensembl (use "hsapiens_gene_ensembl" for human)
      mart <- useMart("ensembl", dataset = "hsapiens_gene_ensembl")
      
      # Your input vector
      ensembl_ids <- df$Gene
      
      # Remove version numbers (e.g., .14)
      ensembl_ids_clean <- sub("\\.\\d+$", "", ensembl_ids)
      
      # Query to get gene symbols
      results <- getBM(
        attributes = c("ensembl_gene_id", "hgnc_symbol"),
        filters = "ensembl_gene_id",
        values = ensembl_ids_clean,
        mart = mart
      )
      
      df$Gene = str_remove_all(df$Gene, "\\..*")
      
      library(dplyr)
      df <- df %>%
        mutate(ensembl_gene_id = sub("\\.\\d+$", "", Gene))
      
      # 2. Remove duplicates in results (keep first match per Ensembl ID)
      results_unique <- results %>%
        distinct(ensembl_gene_id, .keep_all = TRUE)
      
      # 3. Join and replace Gene
      df <- df %>%
        left_join(results_unique, by = "ensembl_gene_id") %>%
        mutate(Gene = ifelse(!is.na(hgnc_symbol), hgnc_symbol, Gene)) %>%
        dplyr::select(-ensembl_gene_id, -hgnc_symbol)
      
      df = df[df$Gene != '' & !str_detect(df$Gene, 'ENSG'),]
    }
    
    df$Gene = str_remove_all(df$Gene, "'|\\\\|`")
    df$Gene = str_remove_all(df$Gene, "-.*")
    
    library(data.table)
    # Convert to data.table
    dt <- as.data.table(df)
    # Group by Gene and sum across all other columns
    df <- dt[, lapply(.SD, sum, na.rm = TRUE), by = Gene]
    row.names(df) = df$Gene
    df$Gene = NULL
    df[] = lapply(df, function(x) as.integer(x))
  }
  
  setwd(paste0(root_wd,'/results/test_ML_OS'))
  reads_table_test = df
  
  setwd(paste0(root_wd,'/results/test_ML_OS'))
  # align testing set with training data
  {
    reads_table_all_participant$Gene = row.names(reads_table_all_participant)
    reads_table_test$Gene = row.names(reads_table_test)
    
    library(dplyr)
    library(tibble)
    
    merged <- full_join(
      reads_table_test,
      reads_table_all_participant,
      by = "Gene"
    ) %>%
      mutate(across(everything(), ~replace_na(.x, 0))) %>%
      column_to_rownames("Gene")   # <-- convert the "Gene" column back to rownames
    
    reads_table_all = merged
    reads_table_all[is.na(reads_table_all)] = 0
    reads_table_test$Gene = NULL
    
    # normalization
    reads_table_all[] = lapply(reads_table_all, function(x) as.integer(x))
    #reads_table_all = reads_table_all +1
    reads_table = varianceStabilizingTransformation(as.matrix(reads_table_all), blind = TRUE, fitType = "parametric")
    reads_table = as.matrix(t(reads_table))
    
    DEG = read.csv(paste0(root_wd,'/results/DEG/DEG/DEG_Tissue_Tumor_vs_Normal.csv'))
    #reads_table = reads_table[,colnames(reads_table) %in% DEG$X[DEG$padj <=0.001 & abs(DEG$log2FoldChange) >= 3]]
    reads_table = reads_table[,colnames(reads_table) %in% DEG$X[DEG$padj <=0.05 & abs(DEG$log2FoldChange) >= 1]]
    dim(reads_table)
  }
  
  # train and test
  {
    library(pROC)
    library(doSNOW)
    library(parallel)
    library(matrixStats)
    
    library(ggplot2)
    library(randomForest)
    library(forestError)
    
    library(caret)
    library(tidyr) # for 'gather'
    
    cl <- makeSOCKcluster(detectCores())
    registerDoSNOW(cl)
    
    train_data <- reads_table[c((ncol(reads_table_test)+1):nrow(reads_table)), ]
    test_data <- reads_table[c(1:ncol(reads_table_test)), ]
    dim(train_data); dim(test_data); 
    
    x = metadata_all_participant[metadata_all_participant$Sample_ID %in% row.names(train_data),]
    x = x[match(row.names(train_data), x$Sample_ID),]
    
    train_data = as.data.frame(train_data)
    train_data$label <- as.factor(x$Tissue)
    colnames(train_data) <- make.names(colnames(train_data))
    
    # Train random forest model
    rf_model <- randomForest(label ~ ., data = train_data, ntree = as.integer(nrow(train_data)/2), importance = F)
    
    pred <- predict(rf_model, newdata = train_data, type = "prob")  # for training set
    
    colnames(test_data) <- make.names(colnames(test_data))
    # Predict class probabilities on the test set
    rf_prob <- predict(rf_model, newdata = test_data, type = "prob")[, 2]  # probability of class 1
    rf_prob = as.data.frame(rf_prob)
  }
  
  
}

##### DEG single cell #####
{
  load("save3_after_batch_effect_removal.RData")
  setwd(paste0(root_wd,'/results/'))
  if (!dir.exists('single_cell')) {
    dir.create('single_cell')
  }
  setwd(paste0(root_wd,'/results/single_cell'))
  
  keep = metadata_all_single_cell$BioProject == "PRJNA545296"; sum(keep)
  metadata_all_participant = metadata_all_single_cell[keep,]
  reads_table_all_participant_batch_rm = reads_table_all_single_cell[,keep]
  metadata_all_participant$Cell_type[metadata_all_participant$Cell_type == "Unknown"] = "Unclassified"
  
  # total reads
  {
    # Load required packages
    library(tidyverse)
    library(DESeq2)
    library(pheatmap)
    
    ### 1) Visualize distribution of total reads per sample
    # Calculate library size per sample
    # Total reads per sample
    total_reads <- colSums(reads_table_all_participant_batch_rm) %>%
      as.data.frame()
    colnames(total_reads)[1] <- "TotalReads"
    total_reads$Sample_ID <- rownames(total_reads)
    
    # Join
    plot_data <- metadata_all_participant %>%
      left_join(total_reads, by = "Sample_ID")
    plot_data$TotalReads = log10(plot_data$TotalReads)
    
    # Plot
    ggplot(plot_data, aes(x = Cell_type, y = TotalReads, fill = Tissue)) +
      geom_boxplot(outlier.shape = NA, alpha = 0.6) +
      geom_jitter(position = position_jitterdodge(jitter.width = 0.2),
                  alpha = 0.6, size = 1) +
      scale_fill_manual(values = mycolors[[2]]) +
      ylim(4,8)+
      theme_bw() +
      labs(y = "Total reads (Log10)", x = "Cell type") +
      theme(axis.text.x = element_text(angle = 45, hjust = 1))
    ggsave('total_reads.pdf',width = 5, height = 3)
    
    # remove low quality samples and case-matched samples (matched by the same cell type and participant) 
    {
      low_samples <- plot_data %>%
        filter(TotalReads < 5)
      
      # 4) Identify their matched groups (same Participant_ID + Cell_type)
      matched_remove <- plot_data %>%
        semi_join(low_samples, by = c("Participant_ID", "Cell_type")) %>%
        pull(Sample_ID)
      
      # 5) Filter out those samples from both metadata and reads table
      metadata_all_participant <- plot_data %>%
        filter(!Sample_ID %in% matched_remove) %>%
        column_to_rownames("Sample_ID")
      
      reads_table_all_participant_batch_rm <- reads_table_all_participant_batch_rm[, rownames(metadata_all_participant)]
      
      total_reads <- colSums(reads_table_all_participant_batch_rm) %>%
        as.data.frame()
      colnames(total_reads)[1] <- "TotalReads"
      total_reads$Sample_ID <- rownames(total_reads)
      
      metadata_all_participant$TotalReads =NULL
      metadata_all_participant$Sample_ID = row.names(metadata_all_participant)
      # Join
      plot_data <- metadata_all_participant %>%
        left_join(total_reads, by = "Sample_ID")
      plot_data$TotalReads = log10(plot_data$TotalReads)
      
      # Plot
      ggplot(plot_data, aes(x = Cell_type, y = TotalReads, fill = Tissue)) +
        geom_boxplot(outlier.shape = NA, alpha = 0.6) +
        geom_jitter(position = position_jitterdodge(jitter.width = 0.2),
                    alpha = 0.6, size = 1) +
        scale_fill_manual(values = mycolors[[2]]) +
        ylim(4,8)+
        theme_bw() +
        labs(y = "Total reads (Log10)", x = "Cell type") +
        theme(axis.text.x = element_text(angle = 45, hjust = 1))
      ggsave('total_reads_after_qc.pdf',width = 5, height = 3)
    }
    length(unique(metadata_all_participant$Participant_ID))
    length(unique(metadata_all_participant$Cell_type))
    metadata_all_participant$Cell_type[metadata_all_participant$Cell_type == "T/NK cells"] = "T or NK cells"
    metadata_all_participant$Participant_ID = str_remove_all(metadata_all_participant$Participant_ID, 'PRJNA545296_')
    
    # pvalues
    {
      library(pheatmap)
      
      # ----------------------
      # 1) Paired Wilcoxon between cell types
      # ----------------------
      
      cell_types <- unique(plot_data$Cell_type)
      
      # all pairwise comparisons
      pairs <- combn(cell_types, 2, simplify = FALSE)
      
      pvals <- data.frame()
      
      for (pair in pairs) {
        ct1 <- pair[1]
        ct2 <- pair[2]
        
        df_pair <- plot_data[plot_data$Cell_type %in% c(ct1, ct2),
                             c("Participant_ID", "Cell_type", "TotalReads")]
        
        # reshape to wide: each column = cell type
        df_wide <- reshape(df_pair,
                           idvar = "Participant_ID",
                           timevar = "Cell_type",
                           direction = "wide")
        
        # keep only participants with both cell types
        df_wide <- df_wide[complete.cases(df_wide), ]
        
        if (nrow(df_wide) > 0) {
          test <- wilcox.test(df_wide[[paste0("TotalReads.", ct1)]],
                              df_wide[[paste0("TotalReads.", ct2)]],
                              paired = TRUE)
          pvals <- rbind(pvals, data.frame(Cell1 = ct1, Cell2 = ct2, p.value = test$p.value))
        }
      }
      
      # build symmetric p-value matrix
      pval_matrix <- matrix(NA, nrow = length(cell_types), ncol = length(cell_types),
                            dimnames = list(cell_types, cell_types))
      
      for (i in 1:nrow(pvals)) {
        c1 <- pvals$Cell1[i]
        c2 <- pvals$Cell2[i]
        p <- pvals$p.value[i]
        pval_matrix[c1, c2] <- p
        pval_matrix[c2, c1] <- p
      }
      
      num_matrix <- ifelse(is.na(pval_matrix), "", sprintf("%.3f", pval_matrix))
      
      # Heatmap of p-values
      p = pheatmap(pval_matrix,
                   cluster_rows = FALSE, cluster_cols = FALSE,
                   display_numbers = num_matrix)
      save_heatmap_pdf(p, 'Total_reads_dif.pdf', width=4, height=4)
      
      col_fun <- colorRampPalette(c("white", "red"))
      
      library(corrplot)
      pdf("Total_reads_dif_2.pdf", width=6, height=5)
      corrplot(pval_matrix,
               method = "color",
               type = "lower",       # only lower triangle
               is.corr = FALSE,      # values are not correlations
               tl.col = "black",     # text color
               tl.srt = 45,          # rotate labels
               na.label = " ",       # hide NAs
               col = col_fun(200),   # gradient colors
               cl.lim = c(0, 1),     # p-values range
               addCoef.col = "black",# show numbers
               number.cex = 0.7)     # adjust number size
      dev.off()
      
      # ----------------------
      # 2) Test tissue states within each cell type
      # ----------------------
      
      results_tissue <- data.frame(Cell_type = character(), p.value = numeric())
      
      for (ct in cell_types) {
        df_ct <- plot_data[plot_data$Cell_type == ct, 
                           c("Participant_ID", "Tissue", "TotalReads")]
        
        if (length(unique(df_ct$Tissue)) == 2) {
          df_wide <- reshape(df_ct,
                             idvar = "Participant_ID",
                             timevar = "Tissue",
                             direction = "wide")
          df_wide <- df_wide[complete.cases(df_wide), ]
          
          if (nrow(df_wide) > 0) {
            test <- wilcox.test(df_wide[[2]], df_wide[[3]], paired = TRUE)
            results_tissue <- rbind(results_tissue,
                                    data.frame(Cell_type = ct, p.value = test$p.value))
          }
        }
      }
      
      results_tissue
      
    }
  }
  
  # NMDS & t-sne
  {
    library(vegan)
    Bray_Curtis <- as.matrix(vegdist(t(reads_table_all_participant_batch_rm), method = "bray", binary=FALSE))
    Bray_Curtis <- as.data.frame(Bray_Curtis)
    NMDS <-
      metaMDS(Bray_Curtis,
              distance = "bray",
              k = 2,
              maxit = 999, 
              trymax = 20,
              wascores = TRUE)
    
    mds_data <- as.data.frame(NMDS$points)
    mds_data$Cell_type <- metadata_all_participant$Cell_type
    mds_data$Tissue <- metadata_all_participant$Tissue
    
    ggplot(mds_data, aes(x = MDS1, y = MDS2, 
                         colour = Cell_type)) +
      geom_point(size = 1, alpha = 0.8) +
      scale_color_manual(values = as.character(mycolors[[1]])[1:length(unique(metadata_all_participant$Cell_type))]) +
      #stat_ellipse(type = "t")+
      labs(x = "NMDS1", y = "NMDS2") +
      theme_bw()
    ggsave('NMDS.pdf', width=4, height=3)
    
    library(Rtsne) # for t-SNE
    tsne <- Rtsne(as.matrix(t(reads_table_all_participant_batch_rm)), dims = 2, perplexity=40, verbose=TRUE, max_iter = 2000)
    pic <- tsne$Y
    pic <- data.frame(pic,metadata_all_participant)
    colnames(pic)[1:2] <- c('X1','X2')
    
    colnames(pic)
    ggplot(pic, aes(X1, X2,color = Cell_type, shape = Tissue))  +
      geom_point(size=1.5, alpha = 0.8) + 
      xlab(paste0("t-SNE1")) +
      ylab(paste0("t-SNE2"))+
      #stat_ellipse(type = "t") + 
      coord_fixed()+ 
      scale_color_manual(values = as.character(mycolors[[1]])[1:length(unique(metadata_all_participant$Cell_type))]) +
      theme(
        axis.title.x = element_text( size=7),
        axis.title.y = element_text( size=7),
        legend.text = element_text(size=7),
        legend.title = element_text(size=7),
        plot.title = element_text(hjust = 0.5, size = 7)
      ) + theme_bw()
    ggsave('t_SNE.pdf', width=5, height=4)
  }
  
  # distance among groups
  {
    # within sample distance
    group_dis = gather(Bray_Curtis)
    group_dis$key2 = rep(row.names(Bray_Curtis),ncol(Bray_Curtis))
    
    metadata = metadata_all_participant$Cell_type
    Source = matrix(data = NA, ncol = length(metadata), nrow = length(metadata))
    
    for (a in 1:length(metadata)) {
      Source[a,] = metadata
    }
    Source = gather(as.data.frame(Source))
    group_dis$Source = Source$value
    group_dis$Target = rep(metadata,length(metadata))
    
    group_dis = group_dis[!is.na(group_dis$value),]
    group_dis$Source <- as.factor(group_dis$Source)
    #  group_dis$value = as.numeric(as.character(group_dis$value))
    
    group_level = unique(group_dis$Source)
    n = length(group_level)
    distance_median = matrix(data=NA, nrow = n, ncol =n)
    colnames(distance_median) = group_level
    row.names(distance_median) = group_level
    
    group_dis_sig <- matrix(data = NA, ncol=n, nrow = n)
    colnames(group_dis_sig) = group_level
    row.names(group_dis_sig) = group_level
    
    group_betadisper_sig <- matrix(data = NA, ncol=n, nrow = n)
    colnames(group_betadisper_sig) = group_level
    row.names(group_betadisper_sig) = group_level
    
    for (a in 1:n) {
      for (b in a:n) {
        distance_data = group_dis$value[group_dis$Source == row.names(distance_median)[a] & group_dis$Target == colnames(distance_median)[b]]
        distance_median[a,b] <- median(distance_data)
        distance_median[b,a] <- distance_median[a,b]
        
        if (a != b) {
          keep = metadata == group_level[a] | metadata == group_level[b]
          metadata_2 = as.character(metadata[keep])
          reads_table_2 = reads_table[keep,]
          
          metadata_2 = as.data.frame(metadata_2)
          pvalue <- adonis2(reads_table_2 ~ ., data = metadata_2, method = "bray")[1,5] 
          group_dis_sig[b,a] = pvalue
          group_dis_sig[a,b] = pvalue
          
          d = vegdist(reads_table_2)
          perm.eg.betadisper <- betadisper(d, group = as.factor(metadata_2$metadata_2), type = "centroid")
          pvalue <- adonis2(dist(perm.eg.betadisper$distances) ~ as.factor(metadata_2$metadata_2))[1,5] 
          
          group_betadisper_sig[b,a] = pvalue
          group_betadisper_sig[a,b] = pvalue
        }
        
      }
    }
    write.csv(group_dis_sig,'between_group_distance.csv', row.names = T, quote = F)
    
    {
      library(corrplot)
      pdf("between_group_distance_2.pdf")
      corrplot(distance_median,p.mat = group_dis_sig, method = 'shade', diag = F, type="upper",
               sig.level = c(0.001, 0.01, 0.05), pch.cex = 0.9,insig = 'label_sig', pch.col = 'grey20', 
               is.corr=FALSE, col=colorRampPalette(c("white","red"))(100)[c(10:100)],
               order="original",tl.col = "black")
      dev.off()
      
    }
    
  }
  
  # DEG analysis within each Cell_type 
  {
    ### 2) DEG analysis within each Cell_type
    # Create results folder
    deg_list <- list()
    p_adonis <- list()
    
    for (ct in unique(metadata_all_participant$Cell_type)) {
      message("Running DE for cell type: ", ct)
      
      # Subset samples for this cell type
      samples_ct <- rownames(metadata_all_participant[metadata_all_participant$Cell_type == ct, ])
      counts_ct <- reads_table_all_participant_batch_rm[, samples_ct]
      meta_ct <- metadata_all_participant[samples_ct, , drop = FALSE]
      
      pvalue <- adonis2(as.matrix(t(counts_ct)) ~ Tissue, data = meta_ct, method = "bray")[1,5] 
      p_adonis[[ct]] = pvalue
      
      
      # Create DESeq2 object
      dds <- DESeqDataSetFromMatrix(countData = counts_ct,
                                    colData = meta_ct,
                                    design = ~ Tissue)
      
      # Filter low count genes
      keep <- rowSums(counts(dds)) >= 10
      dds <- dds[keep, ]
      
      # Run DESeq2
      dds <- DESeq(dds)
      res <- results(dds, contrast = c("Tissue", "Tumor", "Normal"))
      res_df <- as.data.frame(res)
      res_df <- res_df %>% rownames_to_column("Gene")
      res_df$Cell_type = ct
      
      if (exists("res_df_all")) {
        res_df_all <- rbind(res_df_all, res_df)
      } else {
        res_df_all <- res_df
      }
      
      # Keep significant DEGs (adjusted p < 0.05)
      sig_genes <- res_df %>% filter(padj < 0.05) %>% pull(Gene)
      deg_list[[ct]] <- sig_genes
    }
    # Save results
    write.csv(res_df_all, "DEG_cell_types.csv", row.names = FALSE)
    write.csv(p_adonis, "p_adonis_cell_types.csv", row.names = FALSE)
    
    ### 3) Find overlap of DEGs among cell types and visualize
    # get normalized reads
    {
      dds <- DESeqDataSetFromMatrix(countData = reads_table_all_participant_batch_rm,
                                    colData = metadata_all_participant,
                                    design = ~ Tissue)
      
      # Step 2: Run DESeq to estimate size factors (required for normalization)
      dds <- DESeq(dds)
      
      # Step 3: Get normalized counts
      normalized_counts <- counts(dds, normalized = TRUE)
      
      # Step 4: Convert to data frame if needed
      normalized_df <- as.data.frame(normalized_counts)
    }
    
    res_df_all_sig = res_df_all[res_df_all$padj <=0.05, ]
    res_df_all_sig = res_df_all_sig[!is.na(res_df_all_sig$Gene),]
    
    {
      # Count DEGs in each condition
      deg_counts <- sapply(deg_list, length)
      
      # Convert to dataframe for ggplot2
      library(ggplot2)
      df_counts <- data.frame(
        Condition = names(deg_counts),
        Num_DEGs = as.numeric(deg_counts)
      )
      
      # Plot bar plot
      ggplot(df_counts, aes(x = Condition, y = Num_DEGs, fill = Condition)) +
        geom_bar(stat = "identity") +
        scale_fill_manual(values = as.character(mycolors[[1]])[1:nrow(df_counts)]) +
        labs(x = NULL,
             y = "Number of DEGs\nin tumor vs. normal"
        ) +
        theme_bw()+
        theme(legend.position = "none",
              axis.text.x = element_text(angle = 45, hjust = 1) )
      ggsave("number_of_DEG.pdf", width = 3, height = 2.5)
    }
  }
  
  # number of genes overlap
  {
    library(tidyverse)
    # 1) Build a presence/absence matrix (genes × cell types)
    overlap_df <- res_df_all_sig %>%
      dplyr::select(Gene, Cell_type) %>%
      distinct() %>%
      mutate(value = 1) %>%
      pivot_wider(names_from = Cell_type, values_from = value, values_fill = 0)
    
    
    # 2) Count overlaps between cell types (pairwise intersections)
    cell_types <- setdiff(colnames(overlap_df), "Gene")
    
    overlap_counts <- combn(cell_types, 2, simplify = FALSE, FUN = function(cts) {
      n_overlap <- sum(overlap_df[[cts[1]]] == 1 & overlap_df[[cts[2]]] == 1)
      tibble(CellType1 = cts[1], CellType2 = cts[2], Overlap = n_overlap)
    }) %>% bind_rows()
    
    cell_types <- unique(c(overlap_counts$CellType1, overlap_counts$CellType2))
    
    # Initialize square matrix
    overlap_mat <- matrix(0, nrow = length(cell_types), ncol = length(cell_types),
                          dimnames = list(cell_types, cell_types))
    
    # Fill in overlaps
    for (i in seq_len(nrow(overlap_counts))) {
      ct1 <- overlap_counts$CellType1[i]
      ct2 <- overlap_counts$CellType2[i]
      val <- overlap_counts$Overlap[i]
      overlap_mat[ct1, ct2] <- val
      overlap_mat[ct2, ct1] <- val   # symmetric
    }
    
    # Diagonal = number of DEGs in each cell type
    deg_counts <- colSums(overlap_df[,-1])   # from overlap_df created earlier
    diag(overlap_mat) <- deg_counts[cell_types]
    
    # Convert to dataframe if you prefer
    overlap_df_mat <- as.data.frame(overlap_mat)
    write.csv(overlap_df_mat, "number_overlap_DEGs.csv")
    
  }
  
  # heatmap based on Fold change of DEGs in tumor vs normal
  {
    library(tidyverse)
    library(pheatmap)
    
    res_df_all_2 = res_df_all
    #res_df_all_2$log2FoldChange[res_df_all_2$pvalue > 0.05] = 0
    
    # Pivot res_df_all into matrix format (Gene × Cell_type)
    mat <- res_df_all_2 %>%
      dplyr::select(Gene, Cell_type, log2FoldChange) %>%
      pivot_wider(names_from = Cell_type, values_from = log2FoldChange) %>%
      as.data.frame()
    
    # Keep Gene as rownames
    rownames(mat) <- mat$Gene
    mat <- mat[ , -1]
    
    # Convert to matrix
    mat <- as.matrix(mat)
    
    #deg_list_2 = unique(unlist(deg_list))
    #mat = mat[row.names(mat) %in% deg_list_2,]
    DEG = read.csv(paste0(root_wd,'/results/DEG/DEG/DEG_Tissue_Tumor_vs_Normal.csv'))
    # input_all = input_all[,colnames(input_all) %in% DEG$X[DEG$padj <=0.001 & abs(DEG$log2FoldChange) >=3]]
    DEG = DEG$X[DEG$padj <=0.05 & abs(DEG$log2FoldChange) >= 1]
    
    mat = mat[row.names(mat) %in% DEG,]
    mat[is.na(mat)] = 0
    
    bar_max = max(mat,na.rm = T)
    bar_min = min(mat,na.rm = T)
    paletteLength <- 50
    myColor <- colorRampPalette(c("#81AABC", "white", "#E97991"))(paletteLength)
    myBreaks <- c(seq(-2, 0, length.out=ceiling(paletteLength/2) +1), 
                  seq(max(mat,na.rm = T)/paletteLength, 2, length.out=floor(paletteLength/2)))
    
    myBreaks <- unique(myBreaks)
    
    colnames(mat)[colnames(mat) == "Unknown"] = "Unclassified"
    # Center color scale at 0
    p <- pheatmap(mat,
                  color=myColor, 
                  breaks=myBreaks,
                  cluster_rows = TRUE,
                  cluster_cols = TRUE,
                  show_rownames = F,
                  show_colnames = T,
                  fontsize_row = 6,
                  treeheight_row = 30, treeheight_col = 15,
                  clustering_method = "complete", 
                  clustering_distance_cols = "euclidean",
                  angle_col = 45)
    
    save_heatmap_pdf(p, 'Heatmap_fold_change.pdf', width=3, height=2.7)
    
    {
      res_df_all_2 = res_df_all
      
      # Pivot res_df_all into matrix format (Gene × Cell_type)
      mat <- res_df_all_2 %>%
        dplyr::select(Gene, Cell_type, log2FoldChange) %>%
        pivot_wider(names_from = Cell_type, values_from = log2FoldChange) %>%
        as.data.frame()
      
      # Keep Gene as rownames
      rownames(mat) <- mat$Gene
      mat <- mat[ , -1]
      
      # Convert to matrix
      mat <- as.matrix(mat)
      
      #deg_list_2 = unique(unlist(deg_list))
      #mat = mat[row.names(mat) %in% deg_list_2,]
      mat[is.na(mat)] = 0
      
      bar_max = max(mat,na.rm = T)
      bar_min = min(mat,na.rm = T)
      paletteLength <- 50
      myColor <- colorRampPalette(c("#81AABC", "white", "#E97991"))(paletteLength)
      myBreaks <- c(seq(-2, 0, length.out=ceiling(paletteLength/2) +1), 
                    seq(max(mat,na.rm = T)/paletteLength, 2, length.out=floor(paletteLength/2)))
      
      myBreaks <- unique(myBreaks)
      
      colnames(mat)[colnames(mat) == "Unknown"] = "Unclassified"
      # Center color scale at 0
      p <- pheatmap(mat,
                    color=myColor, 
                    breaks=myBreaks,
                    cluster_rows = TRUE,
                    cluster_cols = TRUE,
                    show_rownames = F,
                    show_colnames = T,
                    fontsize_row = 6,
                    treeheight_row = 30, treeheight_col = 15,
                    clustering_method = "complete", 
                    clustering_distance_cols = "euclidean",
                    angle_col = 45)
      
      save_heatmap_pdf(p, 'Heatmap_fold_change_3.pdf', width=3, height=2.7)
    }
  }
  
  # pathway enrichment
  {
    res_df_all_sig$Cell_type[res_df_all_sig$Cell_type == "Unknown"] = "Unclassified"
    keep = res_df_all_sig$log2FoldChange > 0
    res_df_all_sig$Group = NA; res_df_all_sig$Group[keep] = "Up in tumor"; res_df_all_sig$Group[!keep] = "Down in tumor"
    res_df_all_sig$Group = paste0(res_df_all_sig$Group, " ",res_df_all_sig$Cell_type)
    
    library(clusterProfiler)
    library(org.Hs.eg.db)
    gene_map <- bitr(
      unique(res_df_all_sig$Gene),
      fromType = "SYMBOL",
      toType = "ENTREZID",
      OrgDb = org.Hs.eg.db
    )
    colnames(gene_map)[1] = 'Gene'
    
    res_df_all_sig = merge(res_df_all_sig, gene_map, 'Gene')
    
    Group = unique(res_df_all_sig$Group)
    gene_list_2 = list()
    for (a in Group) {
      gene_list_2[[a]] = res_df_all_sig$ENTREZID[res_df_all_sig$Group == a]
    }
    
    # functional enrichment
    {
      library(dplyr)
      library(tidyr)
      library(tibble)
      library(tidyverse)
      library(biomaRt)
      library(clusterProfiler)
      library(org.Hs.eg.db)
      library(pheatmap)
      
      # KEGG
      {
        go_compare <- compareCluster(
          geneCluster = gene_list_2,
          fun = "enrichKEGG",
          # keyType = "kegg",  # or remove if ENTREZID
          pAdjustMethod = "BH",
          pvalueCutoff = 0.05,
          organism = "hsa"  # KEGG species code for human
        )
        
        data = go_compare@compareClusterResult
        
        {
          data_2 = data[data$p.adjust <= 0.05,]
          # Count DEGs in each condition
          deg_counts <- as.data.frame(table(str_remove_all(data_2$Cluster,".*tumor ")))
          
          # Plot bar plot
          ggplot(deg_counts, aes(x = Var1, y = Freq, fill = Var1)) +
            geom_bar(stat = "identity") +
            scale_fill_manual(values = as.character(mycolors[[1]])[1:nrow(df_counts)]) +
            labs(x = NULL,
                 y = "Number of\nenriched pathways"
            ) +
            theme_bw()+
            theme(legend.position = "none",
                  axis.text.x = element_text(angle = 45, hjust = 1) )
          ggsave("number_of_enriched_pathway.pdf", width = 3, height = 2.5)  
        }
        
        # annotate gene_symbol
        {
          data$gene_symbol = NA
          gene_list = list()
          for (a in seq(nrow(data))) {
            # Example string with ENTREZ IDs separated by "/"
            x <- data$geneID[a]
            
            # Step 1: Split the string into individual ENTREZ IDs
            entrez_ids <- unlist(strsplit(x, "/"))
            
            # Step 2: Convert ENTREZID to SYMBOL using bitr()
            gene_symbols <- bitr(
              entrez_ids,
              fromType = "ENTREZID",
              toType = "SYMBOL",
              OrgDb = org.Hs.eg.db
            )
            
            # Step 3: Extract the SYMBOLs in the original order
            symbol_vector <- gene_symbols$SYMBOL[match(entrez_ids, gene_symbols$ENTREZID)]
            
            # Convert to a named vector (remove names if needed)
            data$gene_symbol[a] <- paste0(symbol_vector, collapse = '/')
            gene_list[[a]] = symbol_vector
          }
          write.csv(data,'KEGG_Enrichment_Analysis.csv',row.names = F)
          names(gene_list) = data$ID
        }
        write.csv(data, 'Pathway_enrichment_KEGG_all.csv')
        
        # data = as.data.frame(data[data$p.adjust <= 0.01,])
        # data$gene_symbol = NA
        n_cluster = 15
        # cluster pathways
        {
          # significance of overlap: Fisher exact test
          {
            gene_universe <- unique(unlist(gene_list))
            N <- length(gene_universe)
            
            fisher_overlap_test <- function(set1, set2, universe) {
              A <- length(intersect(set1, set2))  # overlap
              B <- length(set1) - A              # in set1 but not in set2
              C <- length(set2) - A              # in set2 but not in set1
              D <- length(universe) - A - B - C  # not in set1 or set2
              
              matrix_test <- matrix(c(A, B, C, D), nrow = 2)
              fisher.test(matrix_test, alternative = "greater")$p.value
            }
            
            # Initialize empty matrix
            gene_names <- names(gene_list)
            if (is.null(gene_names)) gene_names <- as.character(seq_along(gene_list))
            
            pval_matrix <- matrix(NA, nrow = length(gene_list), ncol = length(gene_list),
                                  dimnames = list(gene_names, gene_names))
            
            # Compute pairwise p-values
            for (i in seq_along(gene_list)) {
              for (j in seq_along(gene_list)) {
                pval_matrix[i, j] <- fisher_overlap_test(gene_list[[i]], gene_list[[j]], gene_universe)
              }
            }
            
            keep = pval_matrix <=0.05
            pval_matrix[keep] = 1; pval_matrix[!keep] = 0
            
          }
          
          # Function to compute Jaccard similarity
          jaccard_index <- function(set1, set2) {
            length(intersect(set1, set2)) / length(union(set1, set2))
          }
          
          # Create similarity matrix
          n <- length(gene_list)
          sim_matrix <- matrix(0, n, n)
          rownames(sim_matrix) <- colnames(sim_matrix) <- names(gene_list)
          
          for (i in 1:n) {
            for (j in 1:n) {
              sim_matrix[i, j] <- jaccard_index(gene_list[[i]], gene_list[[j]])
            }
          }
          
          sim_matrix = sim_matrix*pval_matrix
          write.csv(sim_matrix,'KEGG_Enrichment_Analysis_pathway_sim_matrix.csv',row.names = F)
          
          {
            dist_matrix = 1-sim_matrix
            dist_vec <- as.numeric(unlist(dist_matrix))
            dist_vec <- dist_vec[dist_vec != 0]
            
            x_df <- data.frame(x = dist_vec)
            
            ggplot(x_df, aes(x = x)) +
              geom_density(fill = "skyblue", alpha = 0.5) +   # smooth density curve with fill
              theme_minimal() +
              labs(title = "Density plot of x", x = "Value", y = "Density")
            
            ggsave('sim_matrix_GO.pdf',width = 4, height = 3)
          }
          
          
          # Hierarchical clustering
          hc <- hclust(as.dist(dist_matrix), method = "ward.D")  
          
          # Plot dendrogram
          pdf("KEGG_Enrichment_Analysis_pathway_clustering.pdf", width = 4, height = 4)  # Adjust width/height as needed
          plot(hc, main = "Pathway Clustering", xlab = "", sub = "", cex = 0.1)
          dev.off()
          
          cluster_assignments <- cutree(hc, h = 2.5)  # `k` = number of clusters
          #cluster_assignments <- cutree(hc, k = n_cluster)  # `k` = number of clusters
          cluster_results <- data.frame(
            ID = names(cluster_assignments),  # Or row names of your original data
            Cluster = cluster_assignments
          )
          cluster_results = cluster_results[!duplicated(cluster_results$ID),]
          
          data = merge(data, cluster_results, 'ID')
          colnames(data)[colnames(data) == "Cluster.x"] = 'Expression'; colnames(data)[colnames(data) == "Cluster.y"] = 'Pathway_cluster'
          write.csv(data,'KEGG_Enrichment_Analysis.csv',row.names = F)
          
          x = paste0(data$Expression, data$Description); sum(duplicated(x))
        }
        
        # data = read.csv('KEGG_Enrichment_Analysis.csv')
        # plot all
        {
          data3= as.data.frame(data[data$p.adjust <= 0.05,])
          #data3 = data3[data3$Expression != 'Myeloid cells up in tumor',]
          x = paste0(data3$Cluster, data3$Description); sum(duplicated(x))
          length(unique(data3$Description))
          length(unique(data3$Expression))
          
          table(data3$Expression)
          
          pie_radius = 0.2
          pie_x_position <- as.integer(max(data3$p.adjust))+2
          data3$pie[1:dim(data3)[1]] <- pie_x_position
          data3$pie <- as.numeric(data3$pie)
          data3$radius[1:dim(data3)[1]] <- pie_radius
          data3$ord[1:dim(data3)[1]] <- (1:dim(data3)[1])
          
          data3$Pathway_cluster = factor(data3$Pathway_cluster)
          
          
          
          # Step 1: Rank clusters by the *earliest* FoldEnrichment of any pathway within the cluster
          cluster_order <- data3 %>%
            group_by(Pathway_cluster) %>%
            summarise(max_p.adjust = max(p.adjust)) %>%
            arrange(max_p.adjust) %>%
            mutate(cluster_rank = row_number())
          
          # Step 2: Join this ranking back to your data
          data3_sorted <- data3 %>%
            left_join(cluster_order, by = "Pathway_cluster") %>%
            arrange(cluster_rank, p.adjust)
          
          # Step 3: Set factor levels for Pathway based on this order
          data3_sorted$Description <- factor(data3_sorted$Description, levels = unique(data3_sorted$Description))
          data3_sorted$Expression <- factor(data3_sorted$Expression, levels = sort(as.character(unique(data3_sorted$Expression))))
          
          p <- ggplot(data3_sorted, aes(
            x = Expression,
            y = Description,   # now strictly ordered by Pathway_cluster → Expression → FoldEnrichment
            size = FoldEnrichment,
            color = Pathway_cluster
          )) +
            geom_point() +
            theme(text = element_text(size = 9)) +
            labs(
              x = "Correlation with chronological age",
              y = "KEGG pathway",
              size = "Fold enrichment",
              color = "Cluster"
            ) +
            theme_bw() +
            scale_color_manual(values = as.character(mycolors[[5]])) +
            theme(
              axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1)
            )
          pdf("KEGG_Enrichment_Analysis.pdf", width = 8, height = 0.5+nrow(data3)/15)
          print(p)
          dev.off()
          
        }
        
        table(data$category)
        table(data$subcategory)
        data = data[!is.na(data$ID),]
        # plot subcategory
        for (category in unique(data$category)) {
          data3= as.data.frame(data[data$category == category,])
          
          pie_radius = 0.2
          pie_x_position <- as.integer(max(data3$p.adjust))+2
          data3$pie[1:dim(data3)[1]] <- pie_x_position
          data3$pie <- as.numeric(data3$pie)
          data3$radius[1:dim(data3)[1]] <- pie_radius
          data3$ord[1:dim(data3)[1]] <- (1:dim(data3)[1])
          
          data3$Pathway_cluster = factor(data3$Pathway_cluster)
          
          # Step 1: Rank clusters by the *earliest* FoldEnrichment of any pathway within the cluster
          cluster_order <- data3 %>%
            group_by(Pathway_cluster) %>%
            summarise(max_p.adjust = max(p.adjust)) %>%
            arrange(max_p.adjust) %>%
            mutate(cluster_rank = row_number())
          
          # Step 2: Join this ranking back to your data
          data3_sorted <- data3 %>%
            left_join(cluster_order, by = "Pathway_cluster") %>%
            arrange(cluster_rank, p.adjust)
          
          # Step 3: Set factor levels for Pathway based on this order
          data3_sorted$Description <- factor(data3_sorted$Description, levels = unique(data3_sorted$Description))
          data3_sorted$Expression <- factor(data3_sorted$Expression, levels = sort(as.character(unique(data3_sorted$Expression))))
          data3_sorted = data3_sorted[!is.na(data3_sorted$ID),]
          
          p <- ggplot(data3_sorted, aes(
            x = Expression,
            y = Description,   # now strictly ordered by Pathway_cluster → Expression → FoldEnrichment
            size = FoldEnrichment,
            color = Pathway_cluster
          )) +
            geom_point() +
            theme(text = element_text(size = 9)) +
            labs(
              x = paste0("KEGG category: ",  category),
              y = "KEGG pathway",
              size = "Fold enrichment",
              color = "Cluster"
            ) +
            theme_bw() +
            scale_color_manual(values = as.character(mycolors[[5]])) +
            theme(
              axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1)
            )
          
          pdf(paste0('category_',category,"_KEGG_Enrichment_Analysis_2.pdf"), width = 7.5, height = 0.5+nrow(data3)/12)
          print(p)
          dev.off()
        }
        
        
      }
      
    }
    
    
  }
}



##### DEG single cell ML three DEG gene set #####
# DEG single cell ML 5590 DEG gene set 
{
  load("save3_after_batch_effect_removal.RData")
  setwd(paste0(root_wd,'/results/'))
  if (!dir.exists('single_ML')) {
    dir.create('single_ML')
  }
  setwd(paste0(root_wd,'/results/single_ML'))
  
  # prepare data
  {
    library(pROC)
    library(doSNOW)
    library(parallel)
    library(matrixStats)
    
    library(ggplot2)
    library(randomForest)
    library(forestError)
    
    library(caret)
    library(tidyr) # for 'gather'
    
    cl <- makeSOCKcluster(detectCores())
    registerDoSNOW(cl)
    
    library(DESeq2)
    normalized_counts <- varianceStabilizingTransformation(as.matrix(reads_table_all_participant), blind = TRUE, fitType = "parametric")
    
    # Step 4: Convert to data frame if needed
    normalized_df <- as.data.frame(normalized_counts)
    
    input_all = as.data.frame(t(normalized_df))
    DEG = read.csv(paste0(root_wd,'/results/DEG/DEG/DEG_Tissue_Tumor_vs_Normal.csv'))
    # input_all = input_all[,colnames(input_all) %in% DEG$X[DEG$padj <=0.001 & abs(DEG$log2FoldChange) >=3]]
    input_all = input_all[,colnames(input_all) %in% DEG$X[DEG$padj <=0.05 & abs(DEG$log2FoldChange) >= 1]]
    input_all = as.data.frame(scale(input_all))
    colnames(input_all) = str_replace_all(colnames(input_all), '-', '_')
    
    output_all = metadata_all_participant$Tissue
    output_all = as.factor(output_all)
    
  }
  
  # get model
  {
    # Load required packages
    library(ggplot2)
    library(pROC)
    library(caret)
    library(randomForest)
    
    set.seed(123)  # for reproducibility
    
    # Combine input and output into one data frame
    data_all <- cbind(input_all, output_all)
    colnames(data_all)[ncol(data_all)] <- "label"
    
    # Ensure the label is a factor (required for classification)
    data_all$label <- as.factor(data_all$label)
    
    
    keep = metadata_all_participant$BioProject != "PRJNA545296" & metadata_all_participant$BioProject != "PRJNA490686"; sum(keep)
    train_data <- data_all[keep, ]
    
    colnames(train_data) = str_replace_all(colnames(train_data), '-','_')
    # Train random forest model
    rf_model <- randomForest(label ~ ., data = train_data, ntree = 500, importance = TRUE) # as.integer(nrow(train_data)/2)
  }
  
  # get single cell data
  {
    keep = metadata_all_single_cell$BioProject == "PRJNA545296"; sum(keep)
    metadata = metadata_all_single_cell[keep,]
    reads_table = reads_table_all_single_cell[,keep]
    metadata$Cell_type[metadata$Cell_type == "Unknown"] = "Unclassified"
    metadata$Cell_type[metadata$Cell_type == "T/NK cells"] = "T or NK cells"
    
    # normalization
    reads_table = varianceStabilizingTransformation(as.matrix(reads_table), blind = TRUE, fitType = "parametric")
    reads_table = as.matrix(t(reads_table))
    
    colnames(reads_table) = str_replace_all(colnames(reads_table), '-','_')
    
    # Get sample names from input_all
    sample_names <- colnames(input_all)  # if column names
    # If they are in rownames instead:
    # sample_names <- rownames(input_all)
    
    # Match with reads_table
    common <- intersect(sample_names, colnames(reads_table))
    missing <- sample_names[!sample_names %in% colnames(reads_table)]
    
    # Keep only common columns
    new_df <- reads_table[, common, drop = FALSE]
    new_df_2 = as.data.frame(matrix(data = 0, ncol = length(missing), nrow = nrow(new_df)))
    colnames(new_df_2) = missing
    
    new_df = cbind(new_df, new_df_2); new_df = new_df[colnames(input_all)]
    
    sum(colnames(new_df) != colnames(input_all))
  }
  
  # test 
  {
    cell_type_list = unique(metadata$Cell_type)
    roc_df_list = list()
    roc_obj_list = list()
    for (cell_type in cell_type_list) {
      keep = metadata$Cell_type == cell_type
      output = metadata$Tissue[keep]; input = new_df[keep,]
      
      sum(colnames(input) != colnames(input_all))
      
      # Predict class probabilities on the test set
      rf_prob <- predict(rf_model, newdata = input, type = "prob")[, 2]  # probability of class 1
      true_label <- output
      
      # Compute ROC
      roc_obj <- roc(response = true_label, predictor = rf_prob)
      
      # Prepare data for ggplot2
      roc_df <- data.frame(
        specificity = rev(roc_obj$specificities),
        sensitivity = rev(roc_obj$sensitivities)
      )
      
      roc_obj_list[[cell_type]] = roc_obj$auc
      roc_df_list[[cell_type]] = roc_df
      # Plot ROC curve with ggplot2
      ggplot(roc_df, aes(x = 1 - specificity, y = sensitivity)) +
        geom_line(color = "black", size = 0.5) +
        geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "gray") +
        labs(
          title = paste("Cell type = ",cell_type,"\nAUC = ",as.numeric(as.character(roc_obj$auc))),
          x = "1 - Specificity",
          y = "Sensitivity"
        ) +
        theme_minimal() +
        theme(
          text = element_text(size = 9),              # base text size
          axis.title = element_text(size = 9),
          axis.text = element_text(size = 9),
          plot.title = element_text(size = 9),
          legend.text = element_text(size = 9),
          legend.title = element_text(size = 9)
        )
      ggsave(paste0("ML_PRJNA545296_test_",cell_type, ".pdf"), width = 2, height = 2)
      
      # Create a data frame of predictions and true labels
      df_pred <- data.frame(
        true_label     = true_label,
        predicted_prob = rf_prob
      )
      
      # Make sure true_label is a factor with meaningful levels
      df_pred$true_label <- as.factor(df_pred$true_label)
      
      p = wilcox.test(predicted_prob~true_label, data = df_pred)
      
      if (p$p.value >0.05) {
        p = formatC(p$p.value, format = "f", digits = 2)
      } else {
        p = formatC(p$p.value, format = "e", digits = 2)
      }
      
      # Plot predicted probabilities by true label
      ggplot(df_pred, aes(x = true_label, y = predicted_prob, fill = true_label)) +
        geom_violin(trim = TRUE, aes(fill = true_label), lwd = 0.3) +
        geom_boxplot(fill = "white", color = "black", outlier.shape = NA, width = 0.1) +
        geom_jitter(size = 0.5, alpha = 0.3) +
        theme_bw() +
        scale_fill_manual(values = mycolors[[2]]) +
        labs(
          title = paste("Cell type = ",cell_type,"\np-value = ", p),
          x = "True Class Label",
          y = "Predicted Probability"
        )+
        theme_bw() +
        theme(
          text = element_text(size = 9),              # base text size
          axis.title = element_text(size = 9),
          axis.text = element_text(size = 9),
          plot.title = element_text(size = 9),
          legend.position = "none"
        )
      ggsave(paste0("ML_PRJNA545296_test_box_",cell_type, ".pdf"), width = 2, height = 2.3)
    }
    
  }
  
}

# DEG single cell ML 244 DEG gene set 
{
  load("save3_after_batch_effect_removal.RData")
  setwd(paste0(root_wd,'/results/'))
  if (!dir.exists('single_ML')) {
    dir.create('single_ML')
  }
  setwd(paste0(root_wd,'/results/single_ML'))
  
  # prepare data
  {
    library(pROC)
    library(doSNOW)
    library(parallel)
    library(matrixStats)
    
    library(ggplot2)
    library(randomForest)
    library(forestError)
    
    library(caret)
    library(tidyr) # for 'gather'
    
    cl <- makeSOCKcluster(detectCores())
    registerDoSNOW(cl)
    
    library(DESeq2)
    normalized_counts <- varianceStabilizingTransformation(as.matrix(reads_table_all_participant), blind = TRUE, fitType = "parametric")
    
    # Step 4: Convert to data frame if needed
    normalized_df <- as.data.frame(normalized_counts)
    
    input_all = as.data.frame(t(normalized_df))
    DEG = read.csv(paste0(root_wd,'/results/DEG/DEG/DEG_Tissue_Tumor_vs_Normal.csv'))
    input_all = input_all[,colnames(input_all) %in% DEG$X[DEG$padj <=0.001 & abs(DEG$log2FoldChange) >=3]]
    input_all = as.data.frame(scale(input_all))
    colnames(input_all) = str_replace_all(colnames(input_all), '-', '_')
    
    output_all = metadata_all_participant$Tissue
    output_all = as.factor(output_all)
    
  }
  
  # get model
  {
    # Load required packages
    library(ggplot2)
    library(pROC)
    library(caret)
    library(randomForest)
    
    set.seed(123)  # for reproducibility
    
    # Combine input and output into one data frame
    data_all <- cbind(input_all, output_all)
    colnames(data_all)[ncol(data_all)] <- "label"
    
    # Ensure the label is a factor (required for classification)
    data_all$label <- as.factor(data_all$label)
    
    
    keep = metadata_all_participant$BioProject != "PRJNA545296" & metadata_all_participant$BioProject != "PRJNA490686"; sum(keep)
    train_data <- data_all[keep, ]
    
    colnames(train_data) = str_replace_all(colnames(train_data), '-','_')
    # Train random forest model
    rf_model <- randomForest(label ~ ., data = train_data, ntree = 500, importance = TRUE)
  }
  
  # get single cell data
  {
    keep = metadata_all_single_cell$BioProject == "PRJNA545296"; sum(keep)
    metadata = metadata_all_single_cell[keep,]
    reads_table = reads_table_all_single_cell[,keep]
    
    #metadata = metadata_all_single_cell
    #reads_table = reads_table_all_single_cell; reads_table[] = lapply(reads_table, function(x) as.integer(x))
    
    metadata$Cell_type[metadata$Cell_type == "Unknown"] = "Unclassified"
    metadata$Cell_type[metadata$Cell_type == "T/NK cells"] = "T or NK cells"
    
    # normalization
    reads_table = varianceStabilizingTransformation(as.matrix(reads_table), blind = TRUE, fitType = "parametric")
    reads_table = as.matrix(t(reads_table))
    
    colnames(reads_table) = str_replace_all(colnames(reads_table), '-','_')
    
    # Get sample names from input_all
    sample_names <- colnames(input_all)  # if column names
    # If they are in rownames instead:
    # sample_names <- rownames(input_all)
    
    # Match with reads_table
    common <- intersect(sample_names, colnames(reads_table))
    missing <- sample_names[!sample_names %in% colnames(reads_table)]
    
    # Keep only common columns
    new_df <- reads_table[, common, drop = FALSE]
    new_df_2 = as.data.frame(matrix(data = 0, ncol = length(missing), nrow = nrow(new_df)))
    colnames(new_df_2) = missing
    
    new_df = cbind(new_df, new_df_2); new_df = new_df[colnames(input_all)]
    
    sum(colnames(new_df) != colnames(input_all))
  }
  
  # test 
  {
    cell_type_list = unique(metadata$Cell_type)
    roc_df_list_1 = list()
    roc_obj_list_1 = list()
    for (cell_type in cell_type_list) {
      keep = metadata$Cell_type == cell_type
      output = metadata$Tissue[keep]; input = new_df[keep,]
      
      sum(colnames(input) != colnames(input_all))
      
      # Predict class probabilities on the test set
      rf_prob <- predict(rf_model, newdata = input, type = "prob")[, 2]  # probability of class 1
      true_label <- output
      
      # Compute ROC
      roc_obj <- roc(response = true_label, predictor = rf_prob)
      
      # Prepare data for ggplot2
      roc_df <- data.frame(
        specificity = rev(roc_obj$specificities),
        sensitivity = rev(roc_obj$sensitivities)
      )
      
      roc_obj_list_1[[cell_type]] = roc_obj$auc
      roc_df_list_1[[cell_type]] = roc_df
      # Plot ROC curve with ggplot2
      ggplot(roc_df, aes(x = 1 - specificity, y = sensitivity)) +
        geom_line(color = "black", size = 0.5) +
        geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "gray") +
        labs(
          title = paste("Cell type = ",cell_type,"\nAUC = ",as.numeric(as.character(roc_obj$auc))),
          x = "1 - Specificity (False Positive Rate)",
          y = "Sensitivity (True Positive Rate)"
        ) +
        theme_minimal() +
        theme(
          text = element_text(size = 9),              # base text size
          axis.title = element_text(size = 9),
          axis.text = element_text(size = 9),
          plot.title = element_text(size = 9),
          legend.text = element_text(size = 9),
          legend.title = element_text(size = 9)
        )
      ggsave(paste0("ML_PRJNA545296_test_",cell_type, ".pdf"), width = 2.5, height = 2.3)
      
      # Create a data frame of predictions and true labels
      df_pred <- data.frame(
        true_label     = true_label,
        predicted_prob = rf_prob
      )
      
      # Make sure true_label is a factor with meaningful levels
      df_pred$true_label <- as.factor(df_pred$true_label)
      
      p = wilcox.test(predicted_prob~true_label, data = df_pred)
      
      if (p$p.value >0.05) {
        p = formatC(p$p.value, format = "f", digits = 2)
      } else {
        p = formatC(p$p.value, format = "e", digits = 2)
      }
      
      # Plot predicted probabilities by true label
      ggplot(df_pred, aes(x = true_label, y = predicted_prob, fill = true_label)) +
        geom_violin(trim = TRUE, aes(fill = true_label), lwd = 0.3) +
        geom_boxplot(fill = "white", color = "black", outlier.shape = NA, width = 0.1) +
        geom_jitter(size = 0.5, alpha = 0.3) +
        theme_bw() +
        scale_fill_manual(values = mycolors[[2]]) +
        labs(
          title = paste("Cell type = ",cell_type,"\np-value = ", p),
          x = "True Class Label",
          y = "Predicted Probability"
        )+
        theme_bw() +
        theme(
          text = element_text(size = 9),              # base text size
          axis.title = element_text(size = 9),
          axis.text = element_text(size = 9),
          plot.title = element_text(size = 9),
          legend.position = "none"
        )
      ggsave(paste0("ML_PRJNA545296_test_box_",cell_type, ".pdf"), width = 2, height = 2.3)
    }
    
  }
  
}

# DEG single cell ML RFE gene set 
{
  load("save4_ML.RData")
  setwd(paste0(root_wd,'/results/'))
  if (!dir.exists('single_ML')) {
    dir.create('single_ML')
  }
  setwd(paste0(root_wd,'/results/single_ML'))
  
  # prepare data
  {
    library(pROC)
    library(doSNOW)
    library(parallel)
    library(matrixStats)
    
    library(ggplot2)
    library(randomForest)
    library(forestError)
    
    library(caret)
    library(tidyr) # for 'gather'
    
    cl <- makeSOCKcluster(detectCores())
    registerDoSNOW(cl)
    
    library(DESeq2)
    normalized_counts <- varianceStabilizingTransformation(as.matrix(reads_table_all_participant), blind = TRUE, fitType = "parametric")
    
    # Step 4: Convert to data frame if needed
    normalized_df <- as.data.frame(normalized_counts)
    
    input_all = as.data.frame(t(normalized_df))
    DEG = read.csv(paste0(root_wd,'/results/ML/selected_genes.csv'))
    DEG = DEG$selected_genes_all[DEG$Freq >=50]
    input_all = input_all[,colnames(input_all) %in% DEG]
    
    input_all = as.data.frame(scale(input_all))
    colnames(input_all) = str_replace_all(colnames(input_all), '-', '_')
    
    output_all = metadata_all_participant$Tissue
    output_all = as.factor(output_all)
    
  }
  
  # get model
  {
    # Load required packages
    library(ggplot2)
    library(pROC)
    library(caret)
    library(randomForest)
    
    set.seed(123)  # for reproducibility
    
    # Combine input and output into one data frame
    data_all <- cbind(input_all, output_all)
    colnames(data_all)[ncol(data_all)] <- "label"
    
    # Ensure the label is a factor (required for classification)
    data_all$label <- as.factor(data_all$label)
    
    
    keep = metadata_all_participant$BioProject != "PRJNA545296" & metadata_all_participant$BioProject != "PRJNA490686"; sum(keep)
    train_data <- data_all[keep, ]
    
    colnames(train_data) = str_replace_all(colnames(train_data), '-','_')
    # Train random forest model
    rf_model <- randomForest(label ~ ., data = train_data, ntree = 500, importance = TRUE)
  }
  
  # get single cell data
  {
    keep = metadata_all_single_cell$BioProject == "PRJNA545296"; sum(keep)
    metadata = metadata_all_single_cell[keep,]
    reads_table = reads_table_all_single_cell[,keep]
    metadata$Cell_type[metadata$Cell_type == "Unknown"] = "Unclassified"
    metadata$Cell_type[metadata$Cell_type == "T/NK cells"] = "T or NK cells"
    
    # normalization
    reads_table = varianceStabilizingTransformation(as.matrix(reads_table), blind = TRUE, fitType = "parametric")
    reads_table = as.matrix(t(reads_table))
    
    colnames(reads_table) = str_replace_all(colnames(reads_table), '-','_')
    
    # Get sample names from input_all
    sample_names <- colnames(input_all)  # if column names
    # If they are in rownames instead:
    # sample_names <- rownames(input_all)
    
    # Match with reads_table
    common <- intersect(sample_names, colnames(reads_table))
    missing <- sample_names[!sample_names %in% colnames(reads_table)]
    
    # Keep only common columns
    new_df <- reads_table[, common, drop = FALSE]
    new_df_2 = as.data.frame(matrix(data = 0, ncol = length(missing), nrow = nrow(new_df)))
    colnames(new_df_2) = missing
    
    new_df = cbind(new_df, new_df_2); new_df = new_df[colnames(input_all)]
    
    sum(colnames(new_df) != colnames(input_all))
  }
  
  # test 
  {
    cell_type_list = unique(metadata$Cell_type)
    roc_df_list_2 = list()
    roc_obj_list_2 = list()
    for (cell_type in cell_type_list) {
      keep = metadata$Cell_type == cell_type
      output = metadata$Tissue[keep]; input = new_df[keep,]
      
      sum(colnames(input) != colnames(input_all))
      
      # Predict class probabilities on the test set
      rf_prob <- predict(rf_model, newdata = input, type = "prob")[, 2]  # probability of class 1
      true_label <- output
      
      # Compute ROC
      roc_obj <- roc(response = true_label, predictor = rf_prob)
      
      # Prepare data for ggplot2
      roc_df <- data.frame(
        specificity = rev(roc_obj$specificities),
        sensitivity = rev(roc_obj$sensitivities)
      )
      
      roc_obj_list_2[[cell_type]] = roc_obj$auc
      roc_df_list_2[[cell_type]] = roc_df
      # Plot ROC curve with ggplot2
      ggplot(roc_df, aes(x = 1 - specificity, y = sensitivity)) +
        geom_line(color = "black", size = 0.5) +
        geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "gray") +
        labs(
          title = paste("Cell type = ",cell_type,"\nROC Curve; AUC = ",as.numeric(as.character(roc_obj$auc))),
          x = "1 - Specificity (False Positive Rate)",
          y = "Sensitivity (True Positive Rate)"
        ) +
        theme_minimal() +
        theme(
          text = element_text(size = 9),              # base text size
          axis.title = element_text(size = 9),
          axis.text = element_text(size = 9),
          plot.title = element_text(size = 9),
          legend.text = element_text(size = 9),
          legend.title = element_text(size = 9)
        )
      ggsave(paste0("RFE_ML_PRJNA545296_test_",cell_type, ".pdf"), width = 2.5, height = 2.3)
      
      # Create a data frame of predictions and true labels
      df_pred <- data.frame(
        true_label     = true_label,
        predicted_prob = rf_prob
      )
      
      # Make sure true_label is a factor with meaningful levels
      df_pred$true_label <- as.factor(df_pred$true_label)
      
      p = wilcox.test(predicted_prob~true_label, data = df_pred)
      
      if (p$p.value >0.05) {
        p = formatC(p$p.value, format = "f", digits = 2)
      } else {
        p = formatC(p$p.value, format = "e", digits = 2)
      }
      
      # Plot predicted probabilities by true label
      ggplot(df_pred, aes(x = true_label, y = predicted_prob, fill = true_label)) +
        geom_violin(trim = TRUE, aes(fill = true_label), lwd = 0.3) +
        geom_boxplot(fill = "white", color = "black", outlier.shape = NA, width = 0.1) +
        geom_jitter(size = 0.5, alpha = 0.3) +
        theme_bw() +
        scale_fill_manual(values = mycolors[[2]]) +
        labs(
          title = paste("Cell type = ",cell_type,"\np-value = ", p),
          x = "True Class Label",
          y = "Predicted Probability"
        )+
        theme_bw() +
        theme(
          text = element_text(size = 9),              # base text size
          axis.title = element_text(size = 9),
          axis.text = element_text(size = 9),
          plot.title = element_text(size = 9),
          legend.position = "none"
        )
      ggsave(paste0("RFE_ML_PRJNA545296_test_box_",cell_type, ".pdf"), width = 2, height = 2.3)
    }
    
  }
  
}

# plot merge DEG and RFE 
for (cell_type in cell_type_list) {
  df = roc_df_list[[cell_type]]
  df_1 = roc_df_list_1[[cell_type]]
  df_2 = roc_df_list_2[[cell_type]]
  df$Gene = 'All DEG set'
  df_1$Gene = 'Sensitive DEG set'
  df_2$Gene = 'RFE set'
  
  df_all = rbind(df, df_1, df_2)
  df_all$Gene[df_all$Gene == 'All DEG set'] = '5,590-DEG set'
  df_all$Gene[df_all$Gene == 'Sensitive DEG set'] = '244-DEG set'
  df_all$Gene[df_all$Gene == 'RFE set'] = 'RFE-selected set'
  
  # make sure specificity is numeric (in case it was read as char)
  df_all$specificity <- as.numeric(df_all$specificity)
  df_all$sensitivity <- as.numeric(df_all$sensitivity)
  
  
  roc_value = c(roc_obj_list[[cell_type]], roc_obj_list_1[[cell_type]],roc_obj_list_2[[cell_type]])
  
  df_all$Gene = factor(df_all$Gene, levels = c("5,590-DEG set","244-DEG set","RFE-selected set"))
  
  gene_labels <- paste0(levels(df_all$Gene), " (AUC=", round(roc_value, 3), ")")
  
  ggplot(df_all, aes(x = 1 - specificity, y = sensitivity, color = Gene)) +
    geom_line(size = 1) +
    scale_color_manual(
      values = as.character(mycolors[[1]])[1:3],
      labels = gene_labels
    ) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "gray") +
    theme_bw() +
    labs(
      title = paste0("Cell type = ", cell_type),
      x = "1 - Specificity (False Positive Rate)",
      y = "Sensitivity (True Positive Rate)",
      color = "Gene set"
    ) +
    theme(
      text = element_text(size = 8),
      axis.title = element_text(size = 9),
      axis.text = element_text(size = 8),
      plot.title = element_text(size = 9),
      legend.text = element_text(size = 8),
      legend.title = element_text(size = 9),
      legend.position = c(1.05, -0.05),   # bottom-right inside plot
      legend.justification = c("right", "bottom"),  # anchor bottom-right corner
      legend.background = element_rect(fill = NA, color = NA) # optional box
    )
  ggsave(paste0("ML_PRJNA545296_all_test_",cell_type, ".pdf"), width = 3, height = 2.5)
  
}

