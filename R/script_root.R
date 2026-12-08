# Locate the repository root from the running script's path (works from any working directory).
.f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
ROOT <- normalizePath(file.path(dirname(.f), ".."))
source(file.path(ROOT, "R", "common.R"))
