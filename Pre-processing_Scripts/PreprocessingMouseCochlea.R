###### 25 Nov 2026
###### Author Charu Kapil Midha
###### Prof. Peggi Angle MUSC
###### Pre-processing of PSM file from for Mouse Choclea

# Copyright (C) 2026 Angel's Lab, Medical University of South Carolina
# 
# Pre-processing R program is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
# 
# This program is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU General Public License for more details.
# 
# 
# You should have received a copy of the GNU General Public License
# along with this program.  If not, see <https://www.gnu.org/licenses/>.

###### PAMSI DATABASE 16 files
###### 
#########################################################################
###### DEPENDENCIES 
# if (!require("BiocManager", quietly = TRUE)) {
#   install.packages("BiocManager", repos = "https://cloud.r-project.org")
# }
# 
# BiocManager::install("limma")
# BiocManager::install("edgeR")
# BiocManager::install("sva")
###### LIBRARIES
library(limma) 
library(tidyverse)
library(edgeR) 
library(sva)
library(psych)# we use this for the pairwise correlation plots
library(data.table)   # for fast rbind later
library(stringr)

# ---------------------------------------------------------------
# Helper: safely parse list-like columns (ions, ion_mz, ion_int)
# ---------------------------------------------------------------
parse_list_col <- function(x) {
  x <- gsub("^\\[|\\]$", "", x)          # strip outer brackets
  if (is.na(x) || x == "") return(character(0))
  str_split(x, ",\\s*")[[1]]
}

# ────────────────────────────────────────────────────────────────
# Get current working directory
root <- getwd()
message("Current directory: ", root)

# ---------------------------------------------------------------
# LOGGING SETUP
# Captures all message(), print(), warning(), and console output
# into a timestamped log file (also still shows on the console)
# ---------------------------------------------------------------
log_file <- file.path(root, paste0("PSM_preprocessing_log_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".txt"))
log_con  <- file(log_file, open = "wt")

# Redirect standard output (print, cat, dim, head, etc.) to both file + console
sink(log_con, type = "output", split = TRUE)

# Redirect messages and warnings to the log file
sink(log_con, type = "message")

message("==============================================================")
message("Log started: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S"))
message("Log file   : ", log_file)
message("==============================================================")

output_dir <- file.path(root, "output")

# If output directory exists, warn and delete it
if (dir.exists(output_dir)) {
  warning("Output folder already exists and will be deleted before creating a new one.")
  unlink(output_dir, recursive = TRUE)
}

# List only immediate subdirectories (not recursive)
# Matches folders starting with any digit (4…, 5…, …), AD_, or Cntrl_
all_items <- list.files(
  path       = root,
  full.names = TRUE,
  recursive  = FALSE,
  pattern    = "^([0-9])"   #----------> UPDATE THIS-----
)

# Keep directories only
subfolders <- all_items[dir.exists(all_items)]

if (length(subfolders) == 0) {
  stop("No subfolders found in the current directory.")
}

message("Found ", length(subfolders), " sample folders:")
print(basename(subfolders))

# Create fresh output directory
dir.create(output_dir)

all_psm_best  <- list()
all_fragments <- list()

# Summary table: one row per original psm file
file_summary <- list()

for (input_folder in subfolders) {
  message("Input folder: ", basename(input_folder))
  
  # Find psm*.tsv files in that folder (case insensitive)
  psm_files <- list.files(
    path        = input_folder,
    pattern     = "^psm.*\\.tsv$",
    full.names  = TRUE,
    ignore.case = TRUE
  )
  
  if (length(psm_files) == 0) {
    warning("No file matching 'psm*.tsv' found in ", basename(input_folder), " — skipping.")
    next
  }
  
  for (input_file in psm_files) {
    message("Input file: ", basename(input_file))
    
    
    #### FILE LOADING 
    
    data_start2 <- as.data.frame(read.csv(input_file, sep = '\t', check.names = FALSE))
    
    data <- data_start2 #MADE A COPY OF original data
    dim(data_start2)
    #write.csv(head(data), "headdata.csv", row.names = FALSE)
    head(data$Modified.Peptide)
    
    keep_cols <- c(
      "Spectrum", "Peptide", "Modified.Peptide", "Prev.AA","Next.AA",
      "Peptide.Length", "Charge", "Retention","Observed.Mass",
      "Calibrated.Observed.Mass", "Calibrated.Observed.M.Z",
      "Calculated.Peptide.Mass", "Calculated.M.Z","Hyperscore", "Probability",
      "Intensity","Assigned.Modifications", "MP.15.9949","NQ:0.984", "Ion.Mobility",
      "Protein", "Protein.ID", "Entry.Name", "Gene", "Protein.Description",
      "Mapped.Genes","Mapped.Proteins","ions", "ion_mz", "ion_int"
    )
    
    # Make names safe then keep intersecting columns
    names(data) <- make.names(names(data))
    keep_cols_safe <- make.names(keep_cols)
    data <- data[, intersect(keep_cols_safe, names(data)), drop = FALSE]
    
    # # ---- Filter: remove PSMs with Hyperscore < 18 ----
    # # Must run BEFORE selecting the highest-scoring PSM per precursor
    # n_before_hs <- nrow(data)
    # data <- data[!is.na(data$Hyperscore) & as.numeric(data$Hyperscore) >= 18, , drop = FALSE]
    # message("Hyperscore >= 18 filter: ", n_before_hs, " -> ", nrow(data),
    #         " rows (removed ", n_before_hs - nrow(data), ")")
    # 
    # if (nrow(data) == 0) {
    #   warning("No rows with Hyperscore >= 18 in ", basename(input_file), " — skipping.")
    #   next
    # }
    # 
    #data$Retention<- data$Retention /60 #REMOVINF EXTRA COLUMNS
    data$Retention <- as.numeric(data$Retention) / 60
    
    # Add monoisotopic M+H
    #data$"Calculated.Peptide.M+H" <- as.numeric(data$Calculated.Peptide.Mass) + 1.00727646688 #Added column for M+H mono-isotopic mass
    data$"Calibrated.Observed.M+H" <- as.numeric(data$Calibrated.Observed.Mass) + 1.00727646688 #Added column for M+H mono-isotopic mass
    head(data)
    
    #REMOVING DECOYS, CONTAMS, KEEPING PROTEOTYPIC only
    decoy <- data[!grepl("_MOUSE", data$Protein), ] #----------> UPDATE THIS-----
    data  <- data[grepl("_MOUSE", data$Protein), ] #removed decoys kept mixed ones#----------> UPDATE THIS-----
    #dataproteingp<- data[grepl(";", data$Protein), ] #proteotypic psms
    #data<- data[!grepl(";", data$Proteins), ] #removed prot gp= proteotypic
    #data[grepl("DECOY", data$Proteins), ] #removed proteotypic should b 0
    data$"Calibrated.Observed.M+H" = round(data$"Calibrated.Observed.M+H", 3)
    data$Observed.Mass = round(data$Observed.Mass,4)
    data$Calibrated.Observed.Mass = round(data$Calibrated.Observed.Mass, 4)
    data$Calibrated.Observed.M.Z = round(data$Calibrated.Observed.M.Z, 4)
    data$Calculated.Peptide.Mass = round(data$Calculated.Peptide.Mass, 4)
    data$Calculated.M.Z = round(data$Calculated.M.Z, 4)
    #data$Hyperscore = round(data$Hyperscore, 2)
    #data$Probability = round(, 4)
    #data$Intensity = round(, 4)
    
    dim(decoy)
    dim(data)
    #dim(dataproteingp)
    dim(data_start2)
    head(data)
    
    if (nrow(data) == 0) {
      warning("No HUMAN rows left in ", basename(input_file), " — skipping.")
      next
    }
    
    #APPENDING UNIMOD modification column.
    data$Modified.Peptide.Unimod <- data$Modified.Peptide
    #THIS WILL GIVE YOU ALL THE MODIFICATIONS existing in the file
    
    extracted_numbers <- unlist(str_extract_all(data$Modified.Peptide, "(?<=\\[)\\d+(?=\\])"))
    
    # 2. Keep only unique values and remove any NA (no match) entries
    unique_numbers <- unique(na.omit(extracted_numbers))
    message("Unique modification mass shifts found in this file:")
    print(unique_numbers)
    
    # Convert brackets to UNIMOD notation #----------> UPDATE THIS----- if need to add more
    data$Modified.Peptide.Unimod <- gsub("\\[113\\]", "[UNIMOD:35]", data$Modified.Peptide.Unimod) # Oxidation or Hydroxylation
    data$Modified.Peptide.Unimod <- gsub("\\[115\\]", "[UNIMOD:7]",  data$Modified.Peptide.Unimod) # Deamidation
    data$Modified.Peptide.Unimod <- gsub("\\[129\\]", "[UNIMOD:7]",  data$Modified.Peptide.Unimod)
    data$Modified.Peptide.Unimod <- gsub("\\[147\\]", "[UNIMOD:35]", data$Modified.Peptide.Unimod)
    
    #JOINING all details 
    data$Precursor <- paste0(data$Modified.Peptide.Unimod, "/", data$Charge)
    # unique(data$precursor)  # (optional; can be large)
    
    ######## Generating the USI 
    data$scan <- sub(".*\\.(\\d+)\\.\\d+\\.\\d+$", "\\1", data$Spectrum)
    data$USI <- paste0("mzspec:","USI000002:", data$Spectrum, "_timsTOFUltra2:scan:", data$scan, ":", data$Precursor) #----------> UPDATE THIS-----
    
    data$scan <- NULL
    
    # ---- Best Hyperscore per precursor (PSM-level table) ----#----------> UPDATE THIS-----
    df_best <- data %>%
      group_by(Precursor) %>%
      slice_max(order_by = Hyperscore, n = 1, with_ties = FALSE) %>%
      ungroup() %>%
      mutate(
        ExperimentID      = "PAMSI_EID0002",#----------> UPDATE THIS-----
        DataOwner         = "Peggi Angel",
        Organism          = "Mouse",#----------> UPDATE THIS-----
        Tissue            = "Mouse Cochlea",#----------> UPDATE THIS-----
        ExperimentTag     = "Cochlea, enrichment, Ultra 2",#----------> UPDATE THIS-----
        ExperimentDate    = "2025-01-09",#----------> UPDATE THIS-----
        Description       = "",
        InstrumentModel   = "timsTOF Ultra 2",#----------> UPDATE THIS-----
        ProteasesUsed     = "Collagenase",#----------> UPDATE THIS-----
        ReferenceDatabase = "2025-01-10-decoys-20250110_Mus_10090_AND_cc_sl0111.fasta.fas",#----------> UPDATE THIS-----
        Publications      = "NULL",
        Repository        = "NULL",
        WorkgroupOwner    = "Admin ckapil",
        GeneratedOn       = as.character(Sys.Date())
      )
    
    # ---- Fragment-level expansion (ONLY from the best-Hyperscore PSM) ----
    frag_list <- pmap_dfr(
      list(df_best$USI, df_best$ions, df_best$ion_mz, df_best$ion_int,
           df_best$Peptide, df_best$Modified.Peptide, df_best$Charge, df_best$Precursor),
      function(usi, ions_str, mz_str, int_str, pep, modpep, chg, prec) {
        ions  <- parse_list_col(ions_str)
        mzs   <- as.numeric(parse_list_col(mz_str))
        ints  <- as.numeric(parse_list_col(int_str))
        n     <- length(ions)
        if (n == 0 || length(mzs) != n || length(ints) != n) return(NULL)
        
        tibble(
          USI              = usi,
          Ion_ID           = paste0(usi, ":ion:", ions),
          Ion_Label        = ions,
          Ion_mz           = mzs,
          Ion_Intensity    = ints,
          Peptide          = pep,
          Modified_Peptide = modpep,
          Charge           = chg,
          Precursor        = prec
        )
      }
    )
    
    # ---------- UNIQUE KEY (critical: prevents overwrite across folders) ----------
    key <- paste0(
      basename(input_folder), "_", #It was __
      tools::file_path_sans_ext(basename(input_file))
    )
    
    all_psm_best[[key]]  <- df_best
    all_fragments[[key]] <- frag_list
    
    # Record counts for this original psm file
    file_summary[[key]] <- data.frame(
      Folder          = basename(input_folder),
      SourceFile      = basename(input_file),
      Key             = key,
      n_PSM_raw       = nrow(data_start2),          # rows before filtering
      #n_PSM_Hyperscore18 = nrow(data),              # after Hyperscore >= 18, before best-PSM
      n_PSM_HUMAN     = nrow(data),                 # after Mouse filter
      n_PSM_best      = nrow(df_best),              # best Hyperscore per precursor
      n_Fragments     = nrow(frag_list),            # ions from best PSMs only
      stringsAsFactors = FALSE
    )
    
    # Write per-file outputs (unique names)
    fwrite(df_best,  file.path(output_dir, paste0(key, "best.tsv")),  sep = "\t")
    fwrite(frag_list, file.path(output_dir, paste0(key, "_fragments.tsv")), sep = "\t")
    
    message("  Stored under key: ", key,
            " | best PSMs: ", nrow(df_best),
            " | fragments: ", nrow(frag_list))
  }
}

# ---- Merge all ----
psm_merged  <- rbindlist(all_psm_best,  fill = TRUE)
frag_merged <- rbindlist(all_fragments, fill = TRUE)

fwrite(psm_merged,  file.path(output_dir, "Mousecochlea_psm.tsv"),  sep = "\t")#----------> UPDATE THIS-----
fwrite(frag_merged, file.path(output_dir, "Mousecochlea_fragments.tsv"), sep = "\t")#----------> UPDATE THIS-----

message("Done. PSM-level rows: ", nrow(psm_merged),
        " | Fragment-level rows: ", nrow(frag_merged))
message("Number of source files merged: ", length(all_psm_best))
message("Outputs written to: ", output_dir)

# ---- Per-file summary counts ----
summary_df <- rbindlist(file_summary, fill = TRUE)

# Optional: add totals row
totals <- data.frame(
  Folder      = "TOTAL",
  SourceFile  = "",
  Key         = "",
  n_PSM_raw   = sum(summary_df$n_PSM_raw,   na.rm = TRUE),
  n_PSM_HUMAN = sum(summary_df$n_PSM_Mouse, na.rm = TRUE),
  n_PSM_best  = sum(summary_df$n_PSM_best,  na.rm = TRUE),
  n_Fragments = sum(summary_df$n_Fragments, na.rm = TRUE),
  stringsAsFactors = FALSE
)

summary_df <- rbind(summary_df, totals)

fwrite(
  summary_df,
  file.path(output_dir, "Mousecochlea_file_summary.tsv"),#----------> UPDATE THIS-----
  sep = "\t"
)

message("Per-file summary written: Mousecochlea_file_summary.tsv")#----------> UPDATE THIS-----
print(summary_df)

# ---------------------------------------------------------------
# Close logging connections
# ---------------------------------------------------------------
message("==============================================================")
message("Log finished: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S"))
message("Log file    : ", log_file)
message("==============================================================")

sink(type = "message")   # restore messages
sink()                   # restore output
close(log_con)

# Final confirmation (only goes to console after sinks are closed)
cat("\nLog file written to:\n", log_file, "\n")
