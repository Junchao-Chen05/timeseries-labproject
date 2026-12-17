# =============================================================================
# run_all.R -- reproduce every figure, table and number used in the report
#
# Usage (from this folder):   Rscript run_all.R
# Outputs:                    output/figures/*.pdf   figures
#                             output/tables/*.tex    table bodies
#                             output/tables/*.csv    forecasts, simulation draws
#                             output/values.tex      numbers quoted in the text
#                             output/sessionInfo.txt R and package versions
# =============================================================================

if (!file.exists("run_all.R")) {
  stop("Please run this script from the project folder (the one containing run_all.R).")
}
PROJECT_ROOT <- normalizePath(".")

required <- c("ggplot2", "patchwork", "scales", "TSA")
missing <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) {
  stop("Missing packages: ", paste(missing, collapse = ", "),
       "\nInstall with: install.packages(c(", paste0('"', missing, '"', collapse = ", "), "))")
}

source(file.path("R", "00_setup.R"))
source(file.path("R", "01_johnson.R"))
source(file.path("R", "02_deere.R"))
source(file.path("R", "03_ma1_sim.R"))

put_val("env.R", paste(R.version$major, R.version$minor, sep = "."))
for (p in c("ggplot2", "patchwork", "TSA")) {
  put_val(paste0("env.", p), as.character(packageVersion(p)))
}
write_values(file.path(OUT_DIR, "values.tex"))
writeLines(capture.output(sessionInfo()), file.path(OUT_DIR, "sessionInfo.txt"))

message("Done. ", length(ls(VALUES)), " values, ", length(FIGS),
        " figures and ", length(list.files(TAB_DIR, "\\.tex$")), " tables written to ",
        OUT_DIR)
