# Rscript simulation.R [--paper] [output-folder]
# Run once for an illustration. The --paper option launches all 18 designs.
library(HRAlpha)

args <- commandArgs(trailingOnly = TRUE)
full <- "--paper" %in% args
paths <- args[args != "--paper"]
out <- if (length(paths)) paths[1L] else if (full) "study" else "study-demo"
if (!dir.exists(out)) dir.create(out, recursive = TRUE)
if (!dir.exists(out)) stop("Cannot create output folder.")
if (file.exists(file.path(out, "simulation.rds")))
    stop("Choose a new output folder to preserve the previous simulation.")

result <- simulate_study(paper = full, keep = TRUE, progress = TRUE)
saveRDS(result, file.path(out, "simulation.rds"))
for (key in c("size", "power", "differences")) {
    if (!is.null(result[[key]]))
        utils::write.csv(result[[key]], file.path(out, paste0(key, ".csv")),
                         row.names = FALSE)
}
if (full) {
    for (T in c(80L, 100L)) for (pattern in c("dense", "sparse")) {
        grDevices::pdf(file.path(out, paste0(pattern, T, ".pdf")), 10, 8)
        tryCatch(plot_power(result$power, T = T, pattern = pattern),
                 finally = grDevices::dev.off())
    }
}
print(result$size)
