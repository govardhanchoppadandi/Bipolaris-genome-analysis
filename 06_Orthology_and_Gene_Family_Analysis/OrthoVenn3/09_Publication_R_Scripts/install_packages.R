
packages <- c(
  "ggplot2",
  "ggforce",
  "ggtext",
  "patchwork",
  "scales",
  "svglite",
  "ragg"
)

missing <- setdiff(
  packages,
  rownames(installed.packages())
)

if (length(missing) > 0) {
  install.packages(
    missing,
    repos = "https://cloud.r-project.org"
  )
}

