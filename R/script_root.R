# Locate the repository root from the running script's path (works from any working directory),
# then load the shared helpers.
this_script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
ROOT <- normalizePath(file.path(dirname(this_script), ".."))
source(file.path(ROOT, "R", "common.R"))
