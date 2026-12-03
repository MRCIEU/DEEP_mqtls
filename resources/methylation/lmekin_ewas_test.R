# run lmekin EWAS 
#
#
# Note: each lmekin() fit  builds n x n matrices internally, so each worker
# uses real memory while fitting. If you hit memory limits, lower n_workers.

# Args
arguments <- commandArgs(T)
grm_name <- arguments[1]
beta_file <- arguments[2]
updated_pheno_file <- arguments[3]
cellcounts_cov <- arguments[4]
output_file <- arguments[5]
study_specific_vars <- arguments[6]
scripts_directory <- arguments[7]
n_workers_arg <- arguments[8] # 10
study_name <- arguments[9]
cpg_subset <- arguments[10] # "mcigarette" | "random"
  
# Settings
n_cpg_test <- NULL   # set to NULL to run all CpGs 1000
chunk_size <- 10     # CpGs per parallel task (small enough to balance load)
set.seed(303)

library(genio)
library(sva)
library(tidyverse)
library(meffil)
library(coxme)
library(parallel)

source(paste0(scripts_directory,"/resources/datacheck/fn_rm_constant_col.R"))
source(paste0(scripts_directory,"/resources/datacheck/fn_rm_highlycor.R"))

# impute.matrix borrowed from meffil
impute.matrix <- function(x, margin=1, fun=function(x) mean(x, na.rm=T)) {
  if (margin == 2) x <- t(x)
  
  idx <- which(is.na(x) | !is.finite(x), arr.ind=T)
  if (length(idx) > 0) {
    na.idx <- unique(idx[,"row"])
    v <- apply(x[na.idx,,drop=F],1,fun) ## v = summary for each row
    v[which(is.na(v))] <- fun(v)      ## if v[i] is NA, v[i] = fun(v)
    x[idx] <- v[match(idx[,"row"],na.idx)] ##
    stopifnot(all(!is.na(x)))
  }
  
  if (margin == 2) x <- t(x)
  x
}

grm <- read_grm(
  grm_name,
  n_ind = NA,
  verbose = TRUE,
  ext = "grm",
  shape = "triangle",
  size_bytes = 4,
  comment = "#"
)

grm_mat <- as.data.frame(grm$kinship)
rm(grm)

# load in DNAm data
load(beta_file)
load(updated_pheno_file)
cell_counts <- read.table(cellcounts_cov, header=T)
rownames(cell_counts) <- cell_counts$IID
rownames(pheno) <- pheno$IID


# impute missing DNAm values with row means
# as glint can't handle missing values
norm.beta <- impute.matrix(norm.beta,1)

# detect cell count panel prefixes
cell_count_cols <- setdiff(colnames(cell_counts), c("FID","IID"))
cellcount_panel_prefixes <- unique(sub("\\..*", "", cell_count_cols))
message("Detected cell count panel prefixes: ", paste(cellcount_panel_prefixes, collapse = ", "))

# del treg cell types if present
celltypes <- grep(paste0("^(", paste0(cellcount_panel_prefixes, collapse="|"), ")"), colnames(cell_counts), value = TRUE)
celltypes <- celltypes[!grepl("treg", celltypes, ignore.case = TRUE)]
cell_counts <- cell_counts[,c("IID",celltypes)]

# del nRBC if mean age > 1
if(mean(pheno$Age_numeric) < 1){
  message("Keeping nRBC as mean age is less than 1")
} else {
  message("Removing nRBC as mean age is greater than 1")
  celltypes <- celltypes[!grepl("nRBC", celltypes, ignore.case = TRUE)]
}

cell_counts <- cell_counts[,c("IID",celltypes)]

# del columns with no variation
cell_counts <- remove_constant_cols(cell_counts, "cell_counts")

has_study_vars <- !(length(study_specific_vars) == 1 && is.na(study_specific_vars))
make_covs <- function(base) {
  if (has_study_vars) {
    unique(c(base, celltypes, study_specific_vars))
  } else {
    unique(c(base, celltypes))
  }
}

# rm Age_numeric and Sex_factor if no variation
if (length(unique(na.omit(pheno$Age_numeric))) < 2) {
  message("Age_numeric has no variation (only one value). Removing Age_numeric column from pheno.")
  pheno$Age_numeric <- NULL
}
if (length(unique(na.omit(pheno$Sex_factor))) < 2) {
  message("Sex_factor has no variation (only one value). Removing Sex_factor column from pheno.")
  pheno$Sex_factor <- NULL
}

ewas_covars <- make_covs(c("Age_numeric", "Sex_factor"))
ewas_covars <- ewas_covars[ewas_covars%in%colnames(pheno)]
pheno <- pheno[,c(ewas_covars,"Smoking_factor","IID")]
# remove participants who have missing data
keep <- complete.cases(pheno)
pheno <- pheno[keep, , drop = FALSE]
participants <- as.character(pheno$IID)

# match up DNAm and grm IDs and make sure they're in the same order
participants2 <- as.character(intersect(colnames(norm.beta),colnames(grm_mat)))
participants <- intersect(participants,participants2)
norm.beta <- norm.beta[,participants,drop = FALSE]
grm_mat <- grm_mat[participants,participants, drop = FALSE]
identical(colnames(norm.beta),colnames(grm_mat))
cell_counts <- cell_counts[participants,,drop = FALSE]
pheno <- pheno[participants,,drop = FALSE]

message("any NAs in norm.beta?")
message(sum(is.na(norm.beta)))


# set cell count panel to unilife
##### will need to edit this part ####
# maybe add as an arg so zheng can also be specified
cellcount_panel <- cellcount_panel_prefixes[2]
cell_counts_colnames <- grep(paste0("^", cellcount_panel, "\\."), colnames(cell_counts), value = TRUE)
cellcounts_temp <- cell_counts[,c("IID",cell_counts_colnames)]
cellcounts_temp <- filter_correlated_cols(cellcounts_temp, setdiff(colnames(cellcounts_temp), "IID"), thresh = 0.9, method ="pearson")

pheno_panel <- merge(pheno, cellcounts_temp, by="IID")
rownames(pheno_panel) <- pheno_panel$IID
pheno_panel <- pheno_panel[participants,]
rm(cell_counts, cellcounts_temp, pheno)

message("Final phenotype dataframe columns: ", paste(colnames(pheno_panel), collapse = ", "))

if("Sex_factor" %in% colnames(pheno_panel)) {
  pheno_panel$Sex_factor <- ifelse(pheno_panel$Sex_factor == "M", 1,
                                   ifelse(pheno_panel$Sex_factor == "F", 0, NA))
}

# generate SVs

ewas_covars <- ewas_covars[ewas_covars%in%colnames(pheno_panel)]
covariates <- pheno_panel[,ewas_covars]

message(paste("ewas covars = ",ewas_covars))

var.sites <- meffil.most.variable.cpgs(norm.beta, n=50000)
meth <- norm.beta[var.sites,,drop=F]

if (!is.null(covariates)) {
  cov.frame <- model.frame(~., data.frame(covariates, stringsAsFactors=F), na.action=na.pass)
  mod0 <- model.matrix(~., cov.frame)
}

mod <- cbind(mod0, pheno_panel$Smoking_factor)

set.seed(3337)
sva.ret <- sva(meth, mod=mod, mod0=mod0, n.sv=10)
rm(meth, mod, mod0, cov.frame); invisible(gc())
dat <- as.data.frame(sva.ret$sv)
names(dat) <- paste0("sv",seq(1:ncol(dat)))
rownames(dat) <- rownames(pheno_panel)

pheno_svs <- merge(pheno_panel, dat, by.x="IID",by.y="row.names")
rownames(pheno_svs) <- pheno_svs$IID

# make_covs just adds in study specific vars and cell counts)
ewas_covars <- make_covs(c("Age_numeric", "Sex_factor", "sv1", "sv2", "sv3", "sv4", "sv5"))
ewas_covars <- ewas_covars[ewas_covars%in%colnames(pheno_svs)]

# Convert GRM to a plain numeric matrix once and drop the data.frame copy
grm_mat <- as.matrix(grm_mat)
storage.mode(grm_mat) <- "double"

stopifnot(
  identical(rownames(grm_mat), colnames(grm_mat)),
  identical(colnames(grm_mat), colnames(norm.beta)),
  identical(colnames(norm.beta), rownames(pheno_svs))
)

# Check GRM symmetry
stopifnot(
  isTRUE(all.equal(grm_mat, t(grm_mat), tolerance = 1e-6))
)

# Check diagonal
summary(diag(grm_mat))

# Keep only the CpGs we are going to test (frees most of the memory)
#########

if(cpg_subset == "mcigarette"){
  mcig <- read.csv("/user/home/sw14321/scripts/DEEP/coefs_mcigarette.csv",header = T)
  cpgs <- as.character(mcig[2:nrow(mcig),1])
} else if(cpg_subset == "random") {
  cpgs <- sample(rownames(norm.beta), size = 1200, replace = FALSE)
}

norm.beta <- norm.beta[rownames(norm.beta) %in% cpgs, , drop = FALSE]

#########

cpgs_to_test <- if (is.null(n_cpg_test)) rownames(norm.beta) else head(rownames(norm.beta), n_cpg_test)
norm.beta <- norm.beta[cpgs_to_test, , drop = FALSE]
invisible(gc())

run_lmekin_ewas <- function(
    norm.beta,
    pheno_file,
    grm_mat,
    exposure,
    covariates,
    cpgs = NULL,
    n_workers = 10L,
    chunk_size = 25L,
    method = "REML"
) {
  
  # Check participant ordering
  participants <- colnames(norm.beta)
  
  stopifnot(
    identical(rownames(pheno_file), participants),
    identical(rownames(grm_mat), participants),
    identical(colnames(grm_mat), participants)
  )
  
  if (is.null(cpgs)) cpgs <- rownames(norm.beta)
  
  # Check variables
  required_vars <- c(exposure, covariates)
  message(paste("required_vars =",required_vars))
  available_vars <- intersect(required_vars,colnames(pheno_file))
  missing_vars <- setdiff(required_vars,colnames(pheno_file))
  if (length(missing_vars) > 0) {
    message("PLEASE CHECK: Exposure or covariates not found in pheno_file: ",paste(missing_vars," "))
  }
  
  # Create model formula
  fixed_terms <- paste(
    sprintf("`%s`", available_vars),
    collapse = " + "
  )
  message("fixed_terms = ",fixed_terms)
  
  # "+ (1 | IID)" specifies a random intercept for each participant
  # where the covariance structure of the random intercepts is defined by the GRM
  model_formula <- as.formula(
    paste("y ~", fixed_terms, "+ (1 | IID)")
  )
  message("model_formula = ", deparse(model_formula))
  
  # ---- built once, reused for every CpG ----
  varlist <- list(coxmeMlist(list(grm_mat), rescale = FALSE))
  exposure_is_factor <- is.factor(pheno_file[[exposure]])
  n <- nrow(pheno_file)
  dat <- pheno_file          # one copy per worker (copy-on-write), reused across CpGs
  cpg_idx <- match(cpgs, rownames(norm.beta))
  stopifnot(!anyNA(cpg_idx))
  
  na_row <- function(err) list(beta = NA_real_, SE = NA_real_, error = err)
  
  ### Function to fit one CpG ####
  fit_cpg <- function(i) {
    
    dat$y <- as.numeric(norm.beta[i, ])
    
    fit <- tryCatch(
      lmekin(
        formula = model_formula,
        data = dat,
        varlist = varlist,
        method = method,
        na.action = na.fail
      ),
      error = function(e) e
    )
    
    if (inherits(fit, "error")) return(na_row(conditionMessage(fit)))
    
    fixed_coefs <- fit$coefficients$fixed
    
    # Identify exposure coefficient
    exposure_term <- if (exposure_is_factor) {
      grep(paste0("^", exposure), names(fixed_coefs), value = TRUE)
    } else {
      exposure
    }
    
    if (length(exposure_term) != 1 || !exposure_term %in% names(fixed_coefs)) {
      return(na_row("Could not identify a single exposure coefficient"))
    }
    
    # only the exposure's variance is needed
    vcov_mat <- vcov(fit)
    list(
      beta = unname(fixed_coefs[exposure_term]),
      SE = unname(sqrt(vcov_mat[exposure_term, exposure_term])),
      error = NA_character_
    )
  }
  
  # Run EWAS
  chunks <- split(cpg_idx, ceiling(seq_along(cpg_idx) / chunk_size))
  message("Running EWAS across ", length(cpgs), " CpGs in ", length(chunks),
          " chunks on ", n_workers, " forked workers")
  
  # Forked workers share the parent's memory (no per-worker copy of norm.beta etc.).
  # mc.preschedule = FALSE hands out chunks as workers become free, which balances
  # the load when some fits take longer than others.
  chunk_res <- mclapply(chunks, function(ii) lapply(ii, fit_cpg),
                        mc.cores = n_workers, mc.preschedule = FALSE)
  
  failed <- vapply(chunk_res, function(x) !is.list(x), logical(1))
  if (any(failed)) {
    warning(sum(failed), " chunk(s) failed (probably killed for memory); their CpGs are returned as NA. Try fewer workers.")
    for (k in which(failed)) {
      chunk_res[[k]] <- lapply(seq_along(chunks[[k]]), function(j) na_row("worker failed"))
    }
  }
  res <- unlist(chunk_res, recursive = FALSE)
  
  results <- data.frame(
    CpG = cpgs,
    beta = vapply(res, `[[`, numeric(1), "beta"),
    SE = vapply(res, `[[`, numeric(1), "SE"),
    stringsAsFactors = FALSE
  )
  results$z <- results$beta / results$SE
  results$p <- 2 * pnorm(-abs(results$z))
  results$n <- n
  results$error <- vapply(res, `[[`, character(1), "error")
  
  # Multiple testing correction
  results$FDR <- p.adjust(
    results$p,
    method = "BH"
  )
  
  message(
    "EWAS complete. Successful models: ",
    sum(!is.na(results$p)),
    " / ",
    length(cpgs)
  )
  
  return(results)
}


# Choose the number of workers from the cores and memory actually available.
# Each lmekin() fit works with several n x n matrices, so memory per worker is
# estimated as mem_factor * n^2 * 8 bytes. mem_factor is a rough guess; raise it
# if you still run out of memory, lower it if workers are clearly under-used.
choose_n_workers <- function(n_samples, mem_factor, n_tasks,
                             requested = NA_integer_, reserve_cores = 1L,
                             mem_safety = 0.8) {
  if (!is.na(requested)) {
    message("Using n_workers from command line: ", requested)
    return(requested)
  }
  
  # cores (parallelly respects SLURM / cgroup limits if installed)
  cores <- tryCatch(
    if (requireNamespace("parallelly", quietly = TRUE)) parallelly::availableCores()
    else parallel::detectCores(),
    error = function(e) NA_integer_
  )
  if (is.na(cores)) cores <- 1L
  cores <- max(1L, as.integer(cores) - reserve_cores)
  
  # memory currently available to this job, in bytes (smallest limit found)
  rd <- function(f) tryCatch(readLines(f, warn = FALSE)[1], error = function(e) NA_character_)
  limits <- numeric(0)
  mi <- tryCatch(readLines("/proc/meminfo"), error = function(e) character(0))
  ma <- grep("^MemAvailable:", mi, value = TRUE)
  if (length(ma)) limits <- c(limits, as.numeric(gsub("\\D", "", ma)) * 1024)
  cg_lim <- suppressWarnings(as.numeric(rd("/sys/fs/cgroup/memory.max")))
  cg_use <- suppressWarnings(as.numeric(rd("/sys/fs/cgroup/memory.current")))
  if (!is.na(cg_lim) && !is.na(cg_use)) limits <- c(limits, cg_lim - cg_use)
  slurm_mb <- suppressWarnings(as.numeric(Sys.getenv("SLURM_MEM_PER_NODE", NA)))
  if (!is.na(slurm_mb)) limits <- c(limits, slurm_mb * 1024^2 - sum(gc()[, 2]) * 1024^2)
  avail <- if (length(limits)) min(limits) else NA_real_
  
  per_worker <- mem_factor * as.numeric(n_samples)^2 * 8
  by_mem <- if (is.na(avail)) cores else max(1L, floor(mem_safety * avail / per_worker))
  
  n_w <- max(1L, as.integer(min(cores, by_mem, n_tasks)))
  message(sprintf(
    "Auto workers: %d (cores usable: %d; memory allows: %s; chunks: %d; est. %.2f GB/worker; %.1f GB available)",
    n_w, cores, if (is.na(avail)) "unknown" else as.character(by_mem), n_tasks,
    per_worker / 1e9, if (is.na(avail)) NA_real_ else avail / 1e9))
  n_w
}

n_workers <- choose_n_workers(
  n_samples = ncol(norm.beta),
  mem_factor = 10,
  n_tasks = ceiling(length(cpgs_to_test) / chunk_size),
  requested = n_workers_arg
)

results_test <- run_lmekin_ewas(
  norm.beta = norm.beta,
  pheno_file = pheno_svs,
  grm_mat = grm_mat,
  exposure = "Smoking_factor",
  covariates = ewas_covars,
  cpgs = cpgs_to_test,
  n_workers = n_workers,
  chunk_size = chunk_size
)

# Top associations
results_test <- results_test[
  order(results_test$p),
]

head(results_test, 20)

# Number of failed models
table(is.na(results_test$p))

save(results_test,file=paste0(output_file,"_smoking_ewas_",cpg_subset,"_",study_name,".Rdata"))

# Significant associations
subset(results_test, FDR < 0.05)

summary(results_test$beta)

jpeg(filename = paste0(output_file,"_smoking_ewas_coef_distribution_",cpg_subset,"_",study_name,".jpg"),width = 8, height = 8, units = "in", res = 600)
hist(
  results_test$beta,
  breaks = 50,
  main = "Distribution of EWAS coefficients",
  xlab = "Regression coefficient"
)
dev.off()
