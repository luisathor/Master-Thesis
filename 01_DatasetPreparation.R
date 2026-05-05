####################################
# Data Set Preparation
####################################

####################################
# SEPARATED SCIENCE COUNTRIES
####################################

library(ggplot2)
library(dplyr)
library(tibble)
library(haven)
library(lme4)
library(purrr)

########################################
# FUNCTION: prepare_country()  (SS)
########################################

prepare_country <- function(rdata_path) {
  # 1) Load country data
  dat_name <- load(rdata_path)     # name of the object in the .rdata file
  data <- get(dat_name)
  data <- as.data.frame(data)
  
  # -----------------------------
  # Subset: Student Questionnaire (SS)
  # -----------------------------
  stq <- data[, match("BSBG01", names(data)) : match("BSBP49E", names(data))] # for SS
  
  # Remove all integrated science variables
  stq <- stq[, !names(stq) %in% c(
    "BSBS24", paste0("BSBS25", LETTERS[1:9]),
    paste0("BSBS26", LETTERS[1:10]),
    paste0("BSBS27", LETTERS[1:6]),
    paste0("BSBS28", LETTERS[1:8]),
    paste0("BSBS29", LETTERS[1:9]),
    "BSBM30A", "BSBS30B"
  )]
  
  # Add BSBG02A and BSBG02B
  stq <- add_column(stq, BSBG02A = NA, BSBG02B = NA, .after = "BSBG01")
  
  # Recode: Nonresponse codes 9 and 99 as 1, valid responses as 0
  stq[] <- lapply(stq, function(x) {
    x_num <- suppressWarnings(as.numeric(as.character(x)))
    ifelse(is.na(x_num), NA, ifelse(x_num %in% c(9, 99), 1, 0))
  })
  
  # (Optional) overall nonresponse per student
  student_nonresponse <- rowMeans(stq, na.rm = TRUE)
  
  ########################################
  # Scales of the Student Questionnaire
  ########################################
  # Scales that apply to all countries
  gscales <- list(
    SQG01 = grep("^BSBG01$", names(stq), value = TRUE),
    SQG02 = c("BSBG02A", "BSBG02B"),
    SQG03 = grep("^BSBG03$", names(stq), value = TRUE),
    SQG04 = grep("^BSBG04$", names(stq), value = TRUE),
    SQG05 = grep("^BSBG05[A-J]$", names(stq), value = TRUE),
    SQG06 = grep("^BSBG06[AB]$", names(stq), value = TRUE),
    SQG07 = grep("^BSBG07$", names(stq), value = TRUE),
    SQG08 = grep("^BSBG08[AB]$", names(stq), value = TRUE),
    SQG09 = grep("^BSBG09[AB]$", names(stq), value = TRUE),
    SQG10 = grep("^BSBG10$", names(stq), value = TRUE),
    SQG11 = grep("^BSBG11[AB]$", names(stq), value = TRUE),
    SQG12 = grep("^BSBG12[A-F]$", names(stq), value = TRUE),
    SQG13 = grep("^BSBG13[A-G]$", names(stq), value = TRUE),
    SQG14 = grep("^BSBG14[A-I]$", names(stq), value = TRUE),
    SQG15 = grep("^BSBG15[A-F]$", names(stq), value = TRUE),
    SQG16 = grep("^BSBG16[A-H]$", names(stq), value = TRUE),
    SQG17 = grep("^BSBG17[A-N]$", names(stq), value = TRUE),
    SQM18 = grep("^BSBM18$", names(stq), value = TRUE),
    SQM19 = grep("^BSBM19[A-I]$", names(stq), value = TRUE),
    SQM20 = grep("^BSBM20[A-J]$", names(stq), value = TRUE),
    SQM21 = grep("^BSBM21[A-F]$", names(stq), value = TRUE),
    SQM22 = grep("^BSBM22[A-H]$", names(stq), value = TRUE),
    SQM23 = grep("^BSBM23[A-I]$", names(stq), value = TRUE)
  )
  
  # Integrated Science scales (excluded later from SS analyses if you want)
  isscales <- list(
    SQIS24 = grep("^BSBS24$", names(stq), value = TRUE),
    SQIS25 = grep("^BSBS25[A-I]$", names(stq), value = TRUE),
    SQIS26 = grep("^BSBS26[A-J]$", names(stq), value = TRUE),
    SQIS27 = grep("^BSBS27[A-F]$", names(stq), value = TRUE),
    SQIS28 = grep("^BSBS28[A-H]$", names(stq), value = TRUE),
    SQIS29 = grep("^BSBS29[A-I]$", names(stq), value = TRUE),
    SQIS30 = grep("^BSBM30A$|^BSBS30B$", names(stq), value = TRUE)
  )
  
  # Separated Science scales
  ssscales <- list(
    SQSS24 = grep("^BSBB24$", names(stq), value = TRUE),
    SQSS25 = grep("^BSBB25", names(stq), value = TRUE),
    SQSS26 = grep("^BSBB26[A-J]$", names(stq), value = TRUE),
    SQSS27 = grep("^BSBB27[A-J]$", names(stq), value = TRUE),
    SQSS28 = grep("^BSBB28[A-H]$", names(stq), value = TRUE),
    SQSS29 = grep("^BSBB29[A-I]$", names(stq), value = TRUE),
    SQSS30 = grep("^BSBE30$", names(stq), value = TRUE),
    SQSS31 = grep("^BSBE31$", names(stq), value = TRUE),
    SQSS32 = grep("^BSBE32", names(stq), value = TRUE),
    SQSS33 = grep("^BSBE33", names(stq), value = TRUE),
    SQSS34 = grep("^BSBE34", names(stq), value = TRUE),
    SQSS35 = grep("^BSBE35", names(stq), value = TRUE),
    SQSS36 = grep("^BSBC36", names(stq), value = TRUE),
    SQSS37 = grep("^BSBC37", names(stq), value = TRUE),
    SQSS38 = grep("^BSBC38", names(stq), value = TRUE),
    SQSS39 = grep("^BSBC39", names(stq), value = TRUE),
    SQSS40 = grep("^BSBC40", names(stq), value = TRUE),
    SQSS41 = grep("^BSBC41", names(stq), value = TRUE),
    SQSS42 = grep("^BSBP42", names(stq), value = TRUE),
    SQSS43 = grep("^BSBP43", names(stq), value = TRUE),
    SQSS44 = grep("^BSBP44", names(stq), value = TRUE),
    SQSS45 = grep("^BSBP45", names(stq), value = TRUE),
    SQSS46 = grep("^BSBP46", names(stq), value = TRUE),
    SQSS47 = grep("^BSBP47", names(stq), value = TRUE),
    SQSS48 = grep("^BSBS48", names(stq), value = TRUE),
    SQSS49 = grep("^BSBM49A$|^BSBB49B$|^BSBE49C$|^BSBC49D$|^BSBP49E$", names(stq), value = TRUE)
  )
  
  # All scales
  scales   <- c(gscales, isscales, ssscales)
  icscales <- c(gscales, isscales)
  scscales <- c(gscales, ssscales)
  
  ########################################
  # Response Format per Scale
  ########################################
  format_labels <- c("1" = "Dichotomous",
                     "2" = "Multiple-choice",
                     "3" = "Likert Agreement",
                     "4" = "Likert Frequency")
  
  format <- list(
    SQG01 = 2, SQG02 = 2, SQG03 = 4, SQG04 = 2, SQG05 = 1, SQG06 = 2, SQG07 = 2,
    SQG08 = 1, SQG09 = 1, SQG10 = 4, SQG11 = 4, SQG12 = 4,
    SQG13 = 3, SQG14 = 3, SQG15 = 4, SQG16 = 3, SQG17 = 4,
    # mathematics
    SQM18 = 4, SQM19 = 3, SQM20 = 3, SQM21 = 4, SQM22 = 3, SQM23 = 3,
    # integrated science
    SQIS24 = 4, SQIS25 = 3, SQIS26 = 3, SQIS27 = 4, SQIS28 = 3,
    SQIS29 = 3, SQIS30 = 4,
    # separated science
    SQSS24 = 1, SQSS25 = 4, SQSS26 = 3,
    SQSS27 = 3, SQSS28 = 4, SQSS29 = 3, SQSS30 = 1, SQSS31 = 4,
    SQSS32 = 3, SQSS33 = 3, SQSS34 = 4, SQSS35 = 3, SQSS36 = 1,
    SQSS37 = 4, SQSS38 = 3, SQSS39 = 3, SQSS40 = 4, SQSS41 = 3,
    SQSS42 = 1, SQSS43 = 4, SQSS44 = 3, SQSS45 = 3, SQSS46 = 4,
    SQSS47 = 3, SQSS48 = 3, SQSS49 = 4
  )
  
  ########################################
  # Construct Coding
  ########################################
  construct_labels <- c("1" = "Home Context",
                        "2" = "School Context",
                        "3" = "Classroom Context",
                        "4" = "Student Attributes")
  
  construct_map <- c(
    SQG01 = 4, SQG02 = 4, SQG03 = 1, SQG04 = 1, SQG05 = 1, SQG06 = 1, SQG07 = 1, SQG08 = 1,
    SQG09 = 4,
    SQG10 = 3, SQG11 = 3,
    SQG12 = 4, SQG13 = 4, SQG14 = 4, SQG15 = 4,
    SQG16 = 2, SQG17 = 2,
    # Mathematics
    SQM18 = 3, SQM19 = 4, SQM20 = 3, SQM21 = 3, SQM22 = 4, SQM23 = 4,
    # Integrated Science
    SQIS24 = 3, SQIS25 = 4, SQIS26 = 3, SQIS27 = 3, SQIS28 = 4, SQIS29 = 4, SQIS30 = 3,
    # Separated science
    SQSS24 = 3, SQSS25 = 3, SQSS26 = 4, SQSS27 = 3, SQSS28 = 3, SQSS29 = 4,
    SQSS30 = 3, SQSS31 = 3, SQSS32 = 4, SQSS33 = 3, SQSS34 = 3, SQSS35 = 4,
    SQSS36 = 3, SQSS37 = 3, SQSS38 = 4, SQSS39 = 3, SQSS40 = 3, SQSS41 = 4,
    SQSS42 = 3, SQSS43 = 3, SQSS44 = 4, SQSS45 = 3, SQSS46 = 3, SQSS47 = 4,
    SQSS48 = 4, SQSS49 = 3
  )
  
  ########################################
  # Subject Coding
  ########################################
  subject_labels <- c("1" = "General", 
                      "2" = "Mathematics", 
                      "3" = "Integrated Science", 
                      "4" = "Biology", 
                      "5" = "Earth Science", 
                      "6" = "Chemistry", 
                      "7" = "Physics", 
                      "8" = "Overall Science")
  
  subject_map <- c(
    SQG01 = 1, SQG02 = 1, SQG03 = 1, SQG04 = 1, SQG05 = 1, SQG06 = 1, SQG07 = 1, SQG08 = 1,
    SQG09 = 1, SQG10 = 1, SQG11 = 1, SQG12 = 1, SQG13 = 1,
    SQG14 = 1, SQG15 = 1, SQG16 = 1, SQG17 = 1, # General
    
    SQM18 = 2, SQM19 = 2, SQM20 = 2, SQM21 = 2, SQM22 = 2, SQM23 = 2, # Mathematics
    
    SQIS24 = 3, SQIS25 = 3, SQIS26 = 3, SQIS27 = 3, SQIS28 = 3, SQIS29 = 3, SQIS30 = 3, # Integrated Science
    
    # Separated Science
    SQSS24 = 4, SQSS25 = 4, SQSS26 = 4, SQSS27 = 4, SQSS28 = 4, SQSS29 = 4, # Biology
    SQSS30 = 5, SQSS31 = 5, SQSS32 = 5, SQSS33 = 5, SQSS34 = 5, SQSS35 = 5, # Earth Science
    SQSS36 = 6, SQSS37 = 6, SQSS38 = 6, SQSS39 = 6, SQSS40 = 6, SQSS41 = 6, # Chemistry
    SQSS42 = 7, SQSS43 = 7, SQSS44 = 7, SQSS45 = 7, SQSS46 = 7, SQSS47 = 7, # Physics
    SQSS48 = 8, SQSS49 = 8  # Overall Science
  )
  
  ########################################
  # Reshape to long format
  ########################################
  stq_long <- reshape(
    stq,
    varying  = names(stq),
    v.names  = "NONRESPONSE",
    timevar  = "ITEM",
    idvar    = "STUDENTID",
    times    = names(stq),
    direction = "long"
  )
  rownames(stq_long) <- NULL
  
  ########################################
  # Add Gender and remove missing gender
  ########################################
  stq_long$GENDER <- factor(
    data$ITSEX[stq_long$STUDENTID],
    levels = c(1, 2),
    labels = c("Female", "Male")
  )
  
  # Remove students with missing gender completely
  stq_long <- stq_long %>% filter(!is.na(GENDER))
  
  ########################################
  # Item → Scale & Scale → Format
  ########################################
  itemscale <- data.frame(
    ITEM  = unlist(scales),
    SCALE = rep(names(scales), lengths(scales))
  )
  
  scale_format <- data.frame(
    SCALE  = names(format),
    FORMAT = as.numeric(format)
  )
  
  stq_long <- merge(stq_long, itemscale,    by = "ITEM",  all.x = TRUE)
  stq_long <- merge(stq_long, scale_format, by = "SCALE", all.x = TRUE)
  
  ########################################
  # Add CONSTRUCT and SUBJECT
  ########################################
  stq_long <- merge(
    stq_long,
    data.frame(
      SCALE     = names(construct_map),
      CONSTRUCT = unname(construct_map),
      SUBJECT   = subject_map[names(construct_map)]
    ),
    by = "SCALE",
    all.x = TRUE
  )
  
  ########################################
  # Add Item Position (GLOBAL_C and LOCAL_C)
  ########################################
  item_info <- data.frame(
    ITEM   = names(stq),
    GLOBAL = seq_along(names(stq))
  )
  
  item_info <- merge(item_info, itemscale, by = "ITEM", all.x = TRUE)
  
  item_info <- item_info %>%
    arrange(SCALE, GLOBAL) %>%
    group_by(SCALE) %>%
    mutate(
      LOCAL = row_number(),
      GLOBAL_RESCALED = (GLOBAL - 1) / 50,
      LOCAL_RESCALED  = (LOCAL  - 1) / 50,
      LOCAL_C = LOCAL_RESCALED - mean(LOCAL_RESCALED, na.rm = TRUE)
    ) %>%
    ungroup() %>%
    mutate(
      GLOBAL_C = GLOBAL_RESCALED - mean(GLOBAL_RESCALED, na.rm = TRUE)
    )
  
  stq_long <- merge(
    stq_long,
    item_info[, c("ITEM", "GLOBAL_C", "LOCAL_C")],
    by = "ITEM",
    all.x = TRUE
  )
  
  ########################################
  # Final cleaning for modeling
  ########################################
  stq_long <- stq_long %>% filter(!is.na(NONRESPONSE))
  
  stq_long <- stq_long %>%
    mutate(
      FORMAT    = factor(FORMAT),
      CONSTRUCT = factor(CONSTRUCT),
      SCALE     = factor(SCALE),
      STUDENTID = factor(STUDENTID)
    )
  
  return(stq_long)
}

########################################
# LOOP: run for all SS countries
#       save per-country .rds as /data/data sets/XXX.rds
########################################

base_dir    <- "/Users/luisa/Documents/Master Thesis/data"
data_dir_SS <- file.path(base_dir, "SS")
out_dir_all <- file.path(base_dir, "data sets")

if (!dir.exists(out_dir_all)) dir.create(out_dir_all)

files_SS <- list.files(
  path       = data_dir_SS,
  pattern    = "^bsg[a-z]{3}m8\\.rdata$",
  full.names = TRUE
)

stq_by_country <- list()

for (f in files_SS) {
  fname <- basename(f)
  country_code <- substr(fname, 4, 6)   # "aut", "arm", etc.
  
  message("Processing SS ", country_code, " from ", fname, " ...")
  
  stq_long <- prepare_country(f)
  
  # store in list and global env
  stq_by_country[[country_code]] <- stq_long
  assign(country_code, stq_long, envir = .GlobalEnv)
  
  # save as RDS named only by the 3-letter code
  saveRDS(
    stq_long,
    file = file.path(out_dir_all, paste0(country_code, ".rds"))
  )
}

####################################
# INTEGRATED SCIENCE COUNTRIES
####################################

########################################
# FUNCTION: prepare_country_IS()
########################################

prepare_country_IS <- function(rdata_path) {
  # 1) Load country data
  dat_name <- load(rdata_path)     # name of the object in the .rdata file
  data <- get(dat_name)
  data <- as.data.frame(data)
  
  # -----------------------------
  # Creating subset of Student Questionnaire (Integrated Science)
  # -----------------------------
  stq <- data[, match("BSBG01", names(data)) : match("BSBS30B", names(data))] # for IS
  
  # Remove all separated science variables (if present in IS files)
  stq <- stq[, !names(stq) %in% c(
    # biology
    "BSBB24", paste0("BSBB25", LETTERS[1:9]),
    paste0("BSBB26", LETTERS[1:10]),
    paste0("BSBB27", LETTERS[1:10]),
    paste0("BSBB28", LETTERS[1:8]),
    paste0("BSBB29", LETTERS[1:9]),
    # earth science
    "BSBE30", "BSBE31",
    paste0("BSBE32", LETTERS[1:9]),
    paste0("BSBE33", LETTERS[1:9]),
    paste0("BSBE34", LETTERS[1:9]),
    paste0("BSBE35", LETTERS[1:9]),
    # chemistry
    paste0("BSBC36", LETTERS[1:9]),
    paste0("BSBC37", LETTERS[1:9]),
    paste0("BSBC38", LETTERS[1:9]),
    paste0("BSBC39", LETTERS[1:9]),
    paste0("BSBC40", LETTERS[1:9]),
    paste0("BSBC41", LETTERS[1:9]),
    # physics
    paste0("BSBP42", LETTERS[1:9]),
    paste0("BSBP43", LETTERS[1:9]),
    paste0("BSBP44", LETTERS[1:9]),
    paste0("BSBP45", LETTERS[1:9]),
    paste0("BSBP46", LETTERS[1:9]),
    paste0("BSBP47", LETTERS[1:9]),
    # overall science
    paste0("BSBS48", LETTERS[1:9]),
    c("BSBM49A", "BSBB49B", "BSBE49C", "BSBC49D", "BSBP49E")
  )]
  
  # Adding BSBG02A and BSBG02B
  if (!"BSBG02A" %in% names(stq) | !"BSBG02B" %in% names(stq)) {
    stq <- add_column(stq, BSBG02A = NA, BSBG02B = NA, .after = "BSBG01")
  }
  
  # Recode Nonresponse codes 9 and 99 as 1, recode valid responses to 0
  stq[] <- lapply(stq, function(x) {
    x_num <- suppressWarnings(as.numeric(as.character(x)))
    ifelse(is.na(x_num), NA, ifelse(x_num %in% c(9, 99), 1, 0))
  })
  
  # Overall Nonresponse across students (not used further, but kept for parity)
  student_nonresponse <- rowMeans(stq, na.rm = TRUE)
  
  ########################################
  # Defining the Scales of the Student Questionnaire
  ########################################
  # Scales that apply to all countries
  gscales <- list(
    SQG01 = grep("^BSBG01$", names(stq), value = TRUE),
    SQG02 = c("BSBG02A", "BSBG02B"),
    SQG03 = grep("^BSBG03$", names(stq), value = TRUE),
    SQG04 = grep("^BSBG04$", names(stq), value = TRUE),
    SQG05 = grep("^BSBG05[A-J]$", names(stq), value = TRUE),
    SQG06 = grep("^BSBG06[AB]$", names(stq), value = TRUE),
    SQG07 = grep("^BSBG07$", names(stq), value = TRUE),
    SQG08 = grep("^BSBG08[AB]$", names(stq), value = TRUE),
    SQG09 = grep("^BSBG09[AB]$", names(stq), value = TRUE),
    SQG10 = grep("^BSBG10$", names(stq), value = TRUE),
    SQG11 = grep("^BSBG11[AB]$", names(stq), value = TRUE),
    SQG12 = grep("^BSBG12[A-F]$", names(stq), value = TRUE),
    SQG13 = grep("^BSBG13[A-G]$", names(stq), value = TRUE),
    SQG14 = grep("^BSBG14[A-I]$", names(stq), value = TRUE),
    SQG15 = grep("^BSBG15[A-F]$", names(stq), value = TRUE),
    SQG16 = grep("^BSBG16[A-H]$", names(stq), value = TRUE),
    SQG17 = grep("^BSBG17[A-N]$", names(stq), value = TRUE),
    SQM18 = grep("^BSBM18$", names(stq), value = TRUE),
    SQM19 = grep("^BSBM19[A-I]$", names(stq), value = TRUE),
    SQM20 = grep("^BSBM20[A-J]$", names(stq), value = TRUE),
    SQM21 = grep("^BSBM21[A-F]$", names(stq), value = TRUE),
    SQM22 = grep("^BSBM22[A-H]$", names(stq), value = TRUE),
    SQM23 = grep("^BSBM23[A-I]$", names(stq), value = TRUE)
  )
  
  # Integrated Science scales
  isscales <- list(
    SQIS24 = grep("^BSBS24$", names(stq), value = TRUE),
    SQIS25 = grep("^BSBS25[A-I]$", names(stq), value = TRUE),
    SQIS26 = grep("^BSBS26[A-J]$", names(stq), value = TRUE),
    SQIS27 = grep("^BSBS27[A-F]$", names(stq), value = TRUE),
    SQIS28 = grep("^BSBS28[A-H]$", names(stq), value = TRUE),
    SQIS29 = grep("^BSBS29[A-I]$", names(stq), value = TRUE),
    SQIS30 = grep("^BSBM30A$|^BSBS30B$", names(stq), value = TRUE)
  )
  
  # All scales used for IS countries (general + math + integrated science)
  scales   <- c(gscales, isscales)
  icscales <- c(gscales, isscales)
  
  ########################################
  # Response Format per Scale
  ########################################
  format_labels <- c("1" = "Dichotomous",
                     "2" = "Multiple-choice",
                     "3" = "Likert Agreement",
                     "4" = "Likert Frequency")
  
  format <- list(
    SQG01 = 2, SQG02 = 2, SQG03 = 4, SQG04 = 2, SQG05 = 1, SQG06 = 2, SQG07 = 2,
    SQG08 = 1, SQG09 = 1, SQG10 = 4, SQG11 = 4, SQG12 = 4,
    SQG13 = 3, SQG14 = 3, SQG15 = 4, SQG16 = 3, SQG17 = 4,
    # mathematics
    SQM18 = 4, SQM19 = 3, SQM20 = 3, SQM21 = 4, SQM22 = 3, SQM23 = 3,
    # integrated science
    SQIS24 = 4, SQIS25 = 3, SQIS26 = 3, SQIS27 = 4, SQIS28 = 3,
    SQIS29 = 3, SQIS30 = 4
  )
  
  ########################################
  # Construct Coding
  ########################################
  construct_labels <- c("1" = "Home Context",
                        "2" = "School Context",
                        "3" = "Classroom Context",
                        "4" = "Student Attributes")
  
  construct_map <- c(
    SQG01 = 4, SQG02 = 4, SQG03 = 1, SQG04 = 1, SQG05 = 1, SQG06 = 1, SQG07 = 1, SQG08 = 1,
    SQG09 = 4,
    SQG10 = 3, SQG11 = 3,
    SQG12 = 4, SQG13 = 4, SQG14 = 4, SQG15 = 4,
    SQG16 = 2, SQG17 = 2,
    # Mathematics
    SQM18 = 3, SQM19 = 4, SQM20 = 3, SQM21 = 3, SQM22 = 4, SQM23 = 4,
    # Integrated Science
    SQIS24 = 3, SQIS25 = 4, SQIS26 = 3, SQIS27 = 3, SQIS28 = 4, SQIS29 = 4, SQIS30 = 3
  )
  
  ########################################
  # Subject Coding
  ########################################
  subject_labels <- c("1" = "General", 
                      "2" = "Mathematics", 
                      "3" = "Integrated Science", 
                      "4" = "Biology", 
                      "5" = "Earth Science", 
                      "6" = "Chemistry", 
                      "7" = "Physics", 
                      "8" = "Overall Science")
  
  subject_map <- c(
    SQG01 = 1, SQG02 = 1, SQG03 = 1, SQG04 = 1, SQG05 = 1, SQG06 = 1, SQG07 = 1, SQG08 = 1,
    SQG09 = 1, SQG10 = 1, SQG11 = 1, SQG12 = 1, SQG13 = 1,
    SQG14 = 1, SQG15 = 1, SQG16 = 1, SQG17 = 1, # General
    
    SQM18 = 2, SQM19 = 2, SQM20 = 2, SQM21 = 2, SQM22 = 2, SQM23 = 2, # Mathematics
    
    SQIS24 = 3, SQIS25 = 3, SQIS26 = 3, SQIS27 = 3, SQIS28 = 3, SQIS29 = 3, SQIS30 = 3  # Integrated Science
  )
  
  ########################################
  # Reshaping to long format
  ########################################
  stq_long <- reshape(
    stq,
    varying   = names(stq),
    v.names   = "NONRESPONSE",
    timevar   = "ITEM",
    idvar     = "STUDENTID",
    times     = names(stq),
    direction = "long"
  )
  rownames(stq_long) <- NULL
  
  ########################################
  # Adding Gender
  ########################################
  stq_long$GENDER <- factor(
    data$ITSEX[stq_long$STUDENTID],
    levels = c(1, 2),
    labels = c("Female", "Male")
  )
  
  # Remove students with missing gender completely
  stq_long <- stq_long %>% filter(!is.na(GENDER))
  
  ########################################
  # Item → Scale & Scale → Format
  ########################################
  itemscale <- data.frame(
    ITEM  = unlist(scales),
    SCALE = rep(names(scales), lengths(scales))
  )
  
  scale_format <- data.frame(
    SCALE  = names(format),
    FORMAT = as.numeric(format)
  )
  
  stq_long <- merge(stq_long, itemscale,    by = "ITEM",  all.x = TRUE)
  stq_long <- merge(stq_long, scale_format, by = "SCALE", all.x = TRUE)
  
  ########################################
  # Add CONSTRUCT and SUBJECT
  ########################################
  stq_long <- merge(
    stq_long,
    data.frame(
      SCALE     = names(construct_map),
      CONSTRUCT = unname(construct_map),
      SUBJECT   = subject_map[names(construct_map)]
    ),
    by = "SCALE",
    all.x = TRUE
  )
  
  ########################################
  # Adding Item Position
  ########################################
  item_info <- data.frame(
    ITEM   = names(stq),
    GLOBAL = seq_along(names(stq))
  )
  
  item_info <- merge(item_info, itemscale, by = "ITEM", all.x = TRUE)
  
  item_info <- item_info %>%
    arrange(SCALE, GLOBAL) %>%
    group_by(SCALE) %>%
    mutate(
      LOCAL = row_number(),
      GLOBAL_RESCALED = (GLOBAL - 1) / 50,
      LOCAL_RESCALED  = (LOCAL  - 1) / 50,
      LOCAL_C = LOCAL_RESCALED - mean(LOCAL_RESCALED, na.rm = TRUE)
    ) %>%
    ungroup() %>%
    mutate(
      GLOBAL_C = GLOBAL_RESCALED - mean(GLOBAL_RESCALED, na.rm = TRUE)
    )
  
  stq_long <- merge(
    stq_long,
    item_info[, c("ITEM", "GLOBAL_C", "LOCAL_C")],
    by = "ITEM",
    all.x = TRUE
  )
  
  ########################################
  # Final cleaning for modeling
  ########################################
  stq_long <- stq_long %>% filter(!is.na(NONRESPONSE))
  
  stq_long <- stq_long %>%
    mutate(
      FORMAT    = factor(FORMAT),
      CONSTRUCT = factor(CONSTRUCT),
      SCALE     = factor(SCALE),
      STUDENTID = factor(STUDENTID)
    )
  
  return(stq_long)
}

########################################
# LOOP: run for all integrated science countries,
#       save per-country .rds named by 3-letter code
########################################

base_dir    <- "/Users/luisa/Documents/Master Thesis/data"
data_dir_IS <- file.path(base_dir, "IS")
out_dir_all <- file.path(base_dir, "data sets")

if (!dir.exists(out_dir_all)) dir.create(out_dir_all)

files_IS <- list.files(
  path       = data_dir_IS,
  pattern    = "^bsg[a-z]{3}m8\\.rdata$",
  full.names = TRUE
)
stq_by_country_IS <- list()

for (f in files_IS) {
  fname <- basename(f)
  country_code <- substr(fname, 4, 6)   # "aut", "arm", etc.
  
  message("Processing IS ", country_code, " from ", fname, " ...")
  
  stq_long <- prepare_country_IS(f)
  
  # store in list and global env
  stq_by_country_IS[[country_code]] <- stq_long
  assign(country_code, stq_long, envir = .GlobalEnv)
  
  # save as RDS named only by the 3-letter code
  saveRDS(
    stq_long,
    file = file.path(out_dir_all, paste0(country_code, ".rds"))
  )
}



##############################################
# LOAD ALL COUNTRY DATASETS (SS + IS)
##############################################

data_dir_all <- "/Users/luisa/Documents/Master Thesis/data/data sets"

rds_files <- list.files(
  path       = data_dir_all,
  pattern    = "^[a-z]{3}\\.rds$",   # aut.rds, arm.rds, ...
  full.names = TRUE
)

# Named list: stq_by_country_all[["aut"]], stq_by_country_all[["arm"]], ...
stq_by_country_all <- setNames(
  lapply(rds_files, readRDS),
  tools::file_path_sans_ext(basename(rds_files))
)

##############################################
# GENDER × NONRESPONSE DESCRIPTIVES PER COUNTRY
##############################################

# 1. Item-level nonresponse by gender & country
nr_gender_country_item_all <- map_dfr(
  names(stq_by_country_all),
  ~ stq_by_country_all[[.x]] %>%
    group_by(GENDER) %>%
    summarise(
      MeanNonresp = mean(NONRESPONSE, na.rm = TRUE),
      SDNonresp   = sd(NONRESPONSE,   na.rm = TRUE),
      N           = n(),
      .groups = "drop"
    ) %>%
    mutate(
      Country        = .x,
      MeanNonrespPct = MeanNonresp * 100,
      SDNonrespPct   = SDNonresp   * 100
    )
)

# 2. Student-level nonresponse by gender & country
nr_gender_country_student_all <- map_dfr(
  names(stq_by_country_all),
  ~ {
    dat <- stq_by_country_all[[.x]]
    
    stu_nr <- dat %>%
      group_by(STUDENTID, GENDER) %>%
      summarise(
        StudentNonresp = mean(NONRESPONSE, na.rm = TRUE),
        .groups = "drop"
      )
    
    stu_nr %>%
      group_by(GENDER) %>%
      summarise(
        MeanNonrespStu = mean(StudentNonresp, na.rm = TRUE),
        SDNonrespStu   = sd(StudentNonresp,   na.rm = TRUE),
        Nstudents      = n(),
        .groups = "drop"
      ) %>%
      mutate(
        Country           = .x,
        MeanNonrespStuPct = MeanNonrespStu * 100,
        SDNonrespStuPct   = SDNonrespStu   * 100
      )
  }
)

# 3. Plot: student-level means by gender (all countries)
ggplot(
  nr_gender_country_student_all,
  aes(x = Country, y = MeanNonrespStuPct, fill = GENDER)
) +
  geom_col(position = position_dodge(width = 0.8)) +
  labs(
    title = "Average Student Nonresponse Rate by Gender and Country",
    x = "Country",
    y = "Nonresponse Rate (%)",
    fill = "Gender"
  ) +
  theme_minimal(base_size = 12) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

##############################################
# STUDENT COUNTS BY COUNTRY AND GENDER
##############################################

student_counts_all <- map_dfr(
  names(stq_by_country_all),
  ~ {
    dat <- stq_by_country_all[[.x]]
    
    stu <- dat %>%
      select(STUDENTID, GENDER) %>%
      distinct()
    
    total <- nrow(stu)
    
    stu %>%
      group_by(GENDER) %>%
      summarise(
        N_gender = n(),
        .groups = "drop"
      ) %>%
      mutate(
        Country    = .x,
        N_total    = total,
        Pct_gender = 100 * N_gender / N_total
      )
  }
)

# Plots: counts and percentages
ggplot(student_counts_all,
       aes(x = Country, y = N_gender, fill = GENDER)) +
  geom_col(position = position_dodge(width = 0.8)) +
  labs(
    title = "Number of Students by Gender and Country",
    x = "Country",
    y = "Number of Students",
    fill = "Gender"
  ) +
  theme_minimal(base_size = 12) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

ggplot(student_counts_all,
       aes(x = Country, y = Pct_gender, fill = GENDER)) +
  geom_col(position = position_dodge(width = 0.8)) +
  labs(
    title = "Percentage of Students by Gender and Country",
    x = "Country",
    y = "Percentage of Students (%)",
    fill = "Gender"
  ) +
  theme_minimal(base_size = 12) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

##############################################
# NONRESPONSE BY COUNTRY, FORMAT, AND POSITION
##############################################

# 1. Total nonresponse by country
nr_country_all <- map_dfr(
  names(stq_by_country_all),
  ~ stq_by_country_all[[.x]] %>%
    summarise(
      MeanNonresp = mean(NONRESPONSE, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    mutate(
      Country        = .x,
      MeanNonrespPct = MeanNonresp * 100
    )
)

ggplot(nr_country_all,
       aes(x = Country, y = MeanNonrespPct)) +
  geom_col(fill = "steelblue") +
  labs(
    title = "Average Item Nonresponse Rate by Country",
    x = "Country",
    y = "Nonresponse Rate (%)"
  ) +
  theme_minimal(base_size = 12) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

# 2. Nonresponse by FORMAT and country
nr_format_country_all <- map_dfr(
  names(stq_by_country_all),
  ~ stq_by_country_all[[.x]] %>%
    group_by(FORMAT) %>%
    summarise(
      MeanNonresp = mean(NONRESPONSE, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    mutate(
      Country        = .x,
      MeanNonrespPct = MeanNonresp * 100
    )
)

format_labels <- c(
  "1" = "Dichotomous",
  "2" = "Multiple-choice",
  "3" = "Likert Agreement",
  "4" = "Likert Frequency"
)

nr_format_country_all$FORMAT <- factor(
  nr_format_country_all$FORMAT,
  levels = 1:4,
  labels = format_labels
)

ggplot(nr_format_country_all,
       aes(x = Country, y = MeanNonrespPct, fill = FORMAT)) +
  geom_col(position = position_dodge(width = 0.8)) +
  labs(
    title = "Average Item Nonresponse Rate by Format and Country",
    x = "Country",
    y = "Nonresponse Rate (%)",
    fill = "Format"
  ) +
  theme_minimal(base_size = 12) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

# 3. Nonresponse by GLOBAL position and country (binned)
n_bins <- 10

nr_global_country_all <- map_dfr(
  names(stq_by_country_all),
  ~ {
    dat <- stq_by_country_all[[.x]]
    
    breaks <- quantile(
      dat$GLOBAL_C,
      probs = seq(0, 1, length.out = n_bins + 1),
      na.rm = TRUE,
      names = FALSE
    )
    breaks <- unique(breaks)
    
    dat %>%
      mutate(
        GLOBAL_BIN = cut(GLOBAL_C, breaks = breaks, include.lowest = TRUE)
      ) %>%
      group_by(GLOBAL_BIN) %>%
      summarise(
        MeanNonresp = mean(NONRESPONSE, na.rm = TRUE),
        MidPos      = mean(GLOBAL_C,   na.rm = TRUE),
        .groups = "drop"
      ) %>%
      mutate(
        Country        = .x,
        MeanNonrespPct = MeanNonresp * 100
      )
  }
)

ggplot(nr_global_country_all,
       aes(x = MidPos, y = MeanNonrespPct, color = Country)) +
  geom_line() +
  geom_point(size = 1) +
  labs(
    title = "Average Item Nonresponse Rate by Global Position",
    x = "Global Position (centered)",
    y = "Nonresponse Rate (%)",
    color = "Country"
  ) +
  theme_minimal(base_size = 12)
