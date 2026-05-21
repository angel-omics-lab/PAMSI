###### March 3rd 2026
###### Author Charu Kapil Midha
###### Prof. Peggi Angle MUSE
###### Dataset: Preprocessing of PSM file from for Mouse Cochlea tissue
###### PAMSI DATABASE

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


# ────────────────────────────────────────────────────────────────
# Get current working directory
root <- getwd()
message("Current directory: ", root)

output_dir <- file.path(root, "output")

# If output directory exists, warn and delete it
if (dir.exists(output_dir)) {
  warning("Output folder already exists and will be deleted before creating a new one.")
  unlink(output_dir, recursive = TRUE)
}

# List only immediate subdirectories (not recursive)
subfolders <- list.files(path = root, 
                        full.names = TRUE, 
                        recursive = FALSE, 
                        pattern = "^20250109_HBT_JKM_Cochlea") #----------> UPDATE THIS-----

if (length(subfolders) == 0) {
  stop("No subfolders found in the current directory.")
}



# Create fresh output directory
dir.create(output_dir)

for (input_folder in subfolders) {
  message("Input folder: ", basename(input_folder))
  # Find psm*.tsv files in that folder (case insensitive)
  psm_files <- list.files(
  path       = input_folder,
  pattern    = "^psm.*\\.tsv$",
  full.names = TRUE,
  ignore.case = TRUE
  )
  
  if (length(psm_files) == 0) {
  stop("No file matching 'psm*.tsv' found in ", basename(input_folder))
    }
  
  for (input_file in psm_files) {
    message("Input file: ", basename(input_file))
    
    #### FILE LOADING 
    
    data_start2 <- as.data.frame(read.csv(input_file,
                                          sep = '\t'))
    
    
    data<- data_start2 #MADE A COPY OF original data
    dim(data_start2)
    head( data)
    
    data$Spectrum.File <- NULL #REMOVINF EXTRA COLUMNS
    data$Extended.Peptide <- NULL #REMOVINF EXTRA COLUMNS
    data$Obserbed.Mass <- NULL #REMOVINF EXTRA COLUMNS
    data$Observed.M.Z <- NULL #REMOVINF EXTRA COLUMNS
    #data$Calculated.Peptide.Mass <- NULL #REMOVINF EXTRA COLUMNS
    #data$Calculated.M.Z <- NULL #REMOVINF EXTRA COLUMNS
    data$Delta.Mass <- NULL #REMOVINF EXTRA COLUMNS
    data$Expectation <- NULL #REMOVINF EXTRA COLUMNS
    data$Nextscore <- NULL #REMOVINF EXTRA COLUMNS
    data$Number.of.Enzymatic.Termini <- NULL #REMOVINF EXTRA COLUMNS
    data$Number.of.Missed.Cleavages <- NULL
    data$Protein.Start <- NULL
    data$Protein.End <- NULL #REMOVINF EXTRA COLUMNS
    #data$Assigned.Modifications<- NULL
    data$Observed.Modifications <- NULL #REMOVINF EXTRA COLUMNS
    data$NQ15.9949.NQ.0.984016<- NULL
    data$NQ15.9949.NQ.0.984016.Best.Localization<- NULL
    #data$PM.15.9949<- NULL
    data$PM.15.9949.Best.Localization<- NULL
    data$Purity <- NULL #REMOVINF EXTRA COLUMNS
    data$Is.Unique <- NULL #REMOVINF EXTRA COLUMNS
    
    
    data$Retention<- data$Retention /60 #REMOVINF EXTRA COLUMNS
    data$"Calculated.Peptide.M+H" <- data$Calculated.Peptide.Mass + 1.00784 #Added column for M+H mono-isotopic mass
    head(data)
    
    #REMOVING DECOYS, CONTAMS, KEEPING PROTEOTYPIC only
    decoy<- data[!grepl("_MOUSE", data$Protein), ]
    data<-  data[grepl("_MOUSE", data$Protein), ] #removed decoys kept mixed ones
    #dataproteingp<- data[grepl(";", data$Protein), ] #proteotypic psms
    #data<- data[!grepl(";", data$Proteins), ] #removed prot gp= proteotypic
    #data[grepl("DECOY", data$Proteins), ] #removed proteotypic should b 0
    
    dim(decoy)
    dim(data)
    #dim(dataproteingp)
    dim(data_start2)
    head (data)
    
    #APPENDING UNIMOD modification column.
    data$Modified.Peptide.Unimod <- data$Modified.Peptide
    
    # Convert brackets to UNIMOD notation #----------> UPDATE THIS----- if need to add more
    data$Modified.Peptide.Unimod <- gsub("\\[113\\]", "[UNIMOD:35]", data$Modified.Peptide.Unimod) # Oxidation or Hydroxylation
    data$Modified.Peptide.Unimod <- gsub("\\[115\\]", "[UNIMOD:7]",  data$Modified.Peptide.Unimod) # Deamidation
    data$Modified.Peptide.Unimod <- gsub("\\[129\\]", "[UNIMOD:7]", data$Modified.Peptide.Unimod)
    data$Modified.Peptide.Unimod <- gsub("\\[147\\]", "[UNIMOD:35]", data$Modified.Peptide.Unimod)
    
    
    
    #JOINING all details 
    data$Precursor<- paste0(data$Modified.Peptide.Unimod,"/",data$Charge)
    unique(data$precursor)
    
    ######## Generating the USI
    data$scan <- sub(".*\\.(\\d+)\\.\\d+\\.\\d+$", "\\1", data$Spectrum)
    data$USI <- paste0("mzspec:","USI000001:",data$Spectrum, "_timsTOFflex:scan:",data$scan,":", data$Precursor) #----------> UPDATE THIS-----
    
    data$scan <- NULL
    
    ### Top hyperscore mod peptide
    
    df_best <- data %>%
      group_by(Precursor) %>%
      slice(which.max(Hyperscore)) %>%
      ungroup()
    
    head(df_best)
    
    #df_best$Instrument = rep("timsTOF",nrow(df_best) )
    #df_best$Organism = rep("Mouse",nrow(df_best) )
    #df_best$Tissue = rep("Cochlea",nrow(df_best) )
    head(df_best)
    tail(df_best)
    
    base_name <- tools::file_path_sans_ext(basename(input_file))
    alloutput_file <- file.path(root,"output", paste0(basename(input_folder), "_out.tsv"))
    message("Saving output to: ", alloutput_file) #basename(output_file))
    
    # Save with same format
    write.table(
      x          = df_best,
      file       = alloutput_file, #output_file,
      sep        = "\t",
      quote      = FALSE,
      row.names  = FALSE,
      #na         = ""
    )
    
    message("Done. Output saved.")
    
    ###collectedall output file
    write.table(
      x          = df_best,
      file       = alloutput_file,
      sep        = "\t",
      quote      = FALSE,
      row.names  = FALSE,
      #na         = ""
    )
  }
}

########MERGING THE OUTPUT


library(data.table)
folder<- paste0(root,"/output")
files <- list.files(folder, pattern="\\.tsv$", full.names=TRUE)

merged_data <- rbindlist(lapply(files, fread))

fwrite(merged_data, file = paste0(folder,"/MouseCochlea_2025_psm_output.tsv"), sep="\t") #----------> UPDATE THIS-----


######LINE COUNT

setwd(folder)   # Update path

message (system("grep -c '' *.tsv", intern = TRUE))
system("grep -c '' *.tsv > MouseCochlea_2025_psm_output_linecount.tsv", intern = TRUE)  #----------> UPDATE THIS-----

