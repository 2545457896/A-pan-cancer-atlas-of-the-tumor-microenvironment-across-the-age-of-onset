# Run from the project directory. Do not commit clinical metadata.
if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  if (!length(args)) stop("Rscript run.R metadata.rds [output_directory]")
  metatotal_clean <- readRDS(args[1])
  if (length(args) >= 2L) options(ecotype.out = args[2])
}
source("01_identify.R", encoding = "UTF-8")
source("02_networks.R", encoding = "UTF-8")
k6 <- ecotype_result$by_k$k6
message("k = 6: cell subsets per ecotype")
print(k6$ecosystem_sizes)
