
# ============================================================
# Bipolaris sorokiniana: 29-genome orthologous cluster analysis
# Flower diagram, total clusters and sharing frequencies
# ============================================================

library(ggplot2)
library(ggforce)
library(ggtext)
library(patchwork)
library(scales)
library(svglite)
library(ragg)

# ============================================================
# 1. INPUT AND OUTPUT
# ============================================================

BASE <- "D:/Bipolaris_genomes/Orthoven3"

TASK <- "50c893c4c1534328b9d5ae20c16bf832"

INPUT <- file.path(
  BASE, "work", TASK,
  "orthagogue", "out.all.abc.I15"
)

OUT <- file.path(
  BASE, "final_results",
  "07_Venn_and_Orthologous_Analysis"
)

FIG <- file.path(OUT, "04_Publication_Figures")
STAT <- file.path(OUT, "03_Statistics")
DATA <- file.path(OUT, "01_Input")

for (d in c(FIG, STAT, DATA)) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
}

stopifnot(file.exists(INPUT))

# ============================================================
# 2. GENOME ORDER
# ============================================================

species <- c(
  "Bipsor_ND90Pr",
  "Bipsor_ND90Pr_ref",
  "Bipsor_WAI2432",
  "Bipsor_WAI3295",
  "Bipsor_WAI3382",
  "Bipsor_WAI3384",
  "Bipsor_WAI3285",
  "Bipsor_WAI2431",
  "Bipsor_WAI3398",
  "Bipsor_WAI2411",
  "Bipsor_CS27",
  "Bipsor__Sacc",
  "Bipsor_Yt-6",
  "Bipsor_BS112",
  "Bipsor_BRIP10943a",
  "Bipsor_ND93-1",
  "Bipsor_WAI2406",
  "Bipsor_LK93",
  "DDK_1025",
  "Bipsor_WAI2411_1",
  "SEED_28",
  "RAJ_3972",
  "Bipsor_BRIP27492a",
  "MP_1261",
  "Black",
  "KO_5803",
  "RAJ_3705",
  "HD_3091",
  "HI_1538"
)

new_isolates <- c(
  "DDK_1025",
  "SEED_28",
  "RAJ_3972",
  "MP_1261",
  "Black",
  "KO_5803",
  "RAJ_3705",
  "HD_3091",
  "HI_1538"
)

N <- length(species)

stopifnot(N == 29)

# ============================================================
# 3. ORIGINAL COLOR PALETTE
# ============================================================

pal <- c(
  "#4E79A7", "#76A5CF", "#59A14F",
  "#8CD17D", "#F28E2B", "#FFBE7D",
  "#E15759", "#FF9D9A", "#B07AA1",
  "#D4A6C8", "#499894", "#86BCB6",
  "#9C755F", "#D7B5A6", "#B6992D",
  "#E5D17A", "#79706E", "#BAB0AC",
  "#3973AC", "#A1C9F4", "#228B65",
  "#77BFA3", "#C75B39", "#F2A17C",
  "#8056A6", "#BE9DDF", "#C95D91",
  "#E7A9C6", "#6F8C37"
)

names(pal) <- species

# ============================================================
# 4. EXACT ORTHOLOGOUS CLUSTER MEMBERSHIP
# ============================================================

lines <- readLines(INPUT, warn = FALSE)
lines <- lines[nzchar(trimws(lines))]

members <- strsplit(lines, "\t", fixed = TRUE)

copy_number <- t(vapply(
  members,
  function(x) {

    x <- x[nzchar(x)]

    stopifnot(all(grepl("|", x, fixed = TRUE)))

    sp <- sub("\\|.*$", "", x)

    stopifnot(all(sp %in% species))

    tabulate(match(sp, species), nbins = N)
  },
  integer(N)
))

colnames(copy_number) <- species

membership <- 1L * (copy_number > 0)

rownames(membership) <- sprintf(
  "Cluster_%05d", seq_len(nrow(membership))
)

rownames(copy_number) <- rownames(membership)

sharing <- rowSums(membership)

core <- sum(sharing == N)
unique_total <- sum(sharing == 1)
accessory <- sum(sharing > 1 & sharing < N)

total_clusters <- nrow(membership)

stopifnot(
  core + unique_total + accessory == total_clusters
)

unique_counts <- colSums(
  membership[sharing == 1, , drop = FALSE]
)

total_counts <- colSums(membership)

# ============================================================
# 5. GENOME STATISTICS
# ============================================================

df <- data.frame(
  Genome = species,
  Label = sub("^Bipsor_+", "", species),
  Total = as.integer(total_counts),
  Unique = as.integer(unique_counts),
  Core = core,
  Origin = ifelse(
    species %in% new_isolates,
    "Newly sequenced",
    "Additional assembly"
  ),
  Color = unname(pal[species])
)

df$Accessory <- df$Total - df$Core - df$Unique

df$Angle <- pi / 2 -
  2 * pi * (seq_len(N) - 1) / N

df$RichLabel <- ifelse(
  df$Genome %in% new_isolates,
  paste0("<b>", df$Label, "</b>"),
  df$Label
)

df$FlowerLabel <- paste0(
  df$RichLabel,
  "<br>",
  comma(df$Total)
)

df$LabelX <- 3.55 * cos(df$Angle)
df$LabelY <- 3.55 * sin(df$Angle)

df$UniqueX <- 2.72 * cos(df$Angle)
df$UniqueY <- 2.72 * sin(df$Angle)

# ============================================================
# 6. EXPORT EXACT STATISTICS
# ============================================================

write.csv(
  membership,
  file.path(DATA, "29_genomes_cluster_membership.csv")
)

write.csv(
  copy_number,
  file.path(DATA, "29_genomes_gene_copy_number.csv")
)

write.csv(
  df,
  file.path(STAT, "Genome_Orthologous_Statistics.csv"),
  row.names = FALSE
)

frequency <- data.frame(
  Genomes = seq_len(N),
  Clusters = tabulate(sharing, nbins = N)
)

frequency$Category <- ifelse(
  frequency$Genomes == 1,
  "Unique",
  ifelse(
    frequency$Genomes == N,
    "Core",
    "Shared accessory"
  )
)

write.csv(
  frequency,
  file.path(
    STAT,
    "Cluster_Sharing_Frequencies_1_to_29.csv"
  ),
  row.names = FALSE
)

masks <- apply(membership, 1, paste0, collapse = "")

intersections <- as.data.frame(table(masks))

names(intersections) <- c(
  "Membership_mask", "Clusters"
)

write.csv(
  intersections,
  file.path(STAT, "Exact_Intersections.csv"),
  row.names = FALSE
)

overall <- data.frame(
  Category = c(
    "Genomes",
    "Total clusters",
    "Core clusters",
    "Shared accessory clusters",
    "Unique clusters",
    "Exact intersections"
  ),
  Count = c(
    N,
    total_clusters,
    core,
    accessory,
    unique_total,
    nrow(intersections)
  )
)

write.csv(
  overall,
  file.path(STAT, "Overall_Orthologous_Statistics.csv"),
  row.names = FALSE
)

print(overall)

# ============================================================
# 7. FLOWER PETAL GEOMETRY
# ============================================================

make_petal <- function(genome, angle) {

  theta <- seq(0, 2 * pi, length.out = 361)

  radial <- 1.65 + 1.65 * cos(theta)

  tangential <- 0.29 * sin(theta)

  data.frame(
    Genome = genome,
    x = radial * cos(angle) -
        tangential * sin(angle),
    y = radial * sin(angle) +
        tangential * cos(angle)
  )
}

petals <- do.call(
  rbind,
  lapply(seq_len(N), function(i) {
    make_petal(df$Genome[i], df$Angle[i])
  })
)

# ============================================================
# 8. PANEL A: FLOWER DIAGRAM
# ============================================================

pA <- ggplot() +

  geom_polygon(
    data = petals,
    aes(
      x = x, y = y,
      group = Genome,
      fill = Genome,
      colour = Genome
    ),
    alpha = 0.48,
    linewidth = 0.45
  ) +

  scale_fill_manual(values = pal) +

  scale_colour_manual(values = pal) +

  geom_circle(
    data = data.frame(
      x0 = 0, y0 = 0, r = 1.03
    ),
    aes(x0 = x0, y0 = y0, r = r),
    inherit.aes = FALSE,
    fill = "white",
    colour = "black",
    linewidth = 0.85
  ) +

  geom_text(
    data = df,
    aes(
      x = UniqueX,
      y = UniqueY,
      label = Unique
    ),
    size = 4.1,
    fontface = "bold"
  ) +

  geom_richtext(
    data = df,
    aes(
      x = LabelX,
      y = LabelY,
      label = FlowerLabel
    ),
    size = 3.5,
    fill = NA,
    label.color = NA,
    label.padding = grid::unit(
      rep(0, 4), "pt"
    )
  ) +

  annotate(
    "text",
    x = 0, y = 0.43,
    label = "Core orthologs",
    size = 3.2,
    fontface = "bold"
  ) +

  annotate(
    "text",
    x = 0, y = 0.03,
    label = comma(core),
    size = 9,
    fontface = "bold"
  ) +

  annotate(
    "text",
    x = 0, y = -0.32,
    label = "Shared by all",
    size = 2.5
  ) +

  annotate(
    "text",
    x = 0, y = -0.55,
    label = "29 genomes",
    size = 2.4
  ) +

  coord_equal(
    xlim = c(-5.1, 5.1),
    ylim = c(-5, 5),
    clip = "off"
  ) +

  theme_void() +

  theme(
    legend.position = "none",
    plot.margin = margin(10, 10, 10, 10)
  )

# ============================================================
# 9. PANEL B: TOTAL ORTHOLOGOUS CLUSTERS
# ============================================================

df$Genome <- factor(
  df$Genome,
  levels = species
)

label_map <- setNames(
  df$RichLabel,
  species
)

pB <- ggplot(
  df,
  aes(
    x = Genome,
    y = Total,
    fill = Genome
  )
) +

  geom_col(width = 0.78) +

  geom_hline(
    yintercept = core,
    linetype = "dashed",
    linewidth = 0.5
  ) +

  scale_fill_manual(values = pal) +

  scale_x_discrete(labels = label_map) +

  scale_y_continuous(
    labels = comma,
    expand = expansion(mult = c(0, 0.08))
  ) +

  labs(
    x = NULL,
    y = "Orthologous clusters"
  ) +

  theme_classic(base_size = 11) +

  theme(
    legend.position = "none",
    axis.text.x = element_markdown(
      angle = 60,
      hjust = 1,
      size = 8
    )
  )

# ============================================================
# 10. PANEL C: CLUSTER SHARING FREQUENCY
# ============================================================

pC <- ggplot(
  frequency,
  aes(
    x = factor(Genomes),
    y = 1,
    fill = Category
  )
) +

  geom_tile(
    colour = "white",
    linewidth = 0.4
  ) +

  geom_text(
    aes(label = Clusters),
    size = 3
  ) +

  scale_fill_manual(
    values = c(
      "Unique" = "#F1B27B",
      "Shared accessory" = "#D5C9E5",
      "Core" = "#91C9B6"
    )
  ) +

  labs(
    x = "Number of genomes sharing a cluster",
    y = NULL,
    fill = NULL
  ) +

  theme_minimal(base_size = 10) +

  theme(
    axis.text.y = element_blank(),
    axis.ticks.y = element_blank(),
    panel.grid = element_blank(),
    legend.position = "bottom"
  )

# ============================================================
# 11. COMBINED PUBLICATION FIGURE
# ============================================================

combined <- (pA / pB / pC) +

  plot_layout(
    heights = c(7.5, 2.1, 1)
  ) +

  plot_annotation(
    tag_levels = "A"
  )

prefix <- file.path(
  FIG,
  "Bipolaris29_Orthologous_Publication_Bold_Isolates"
)

ggsave(
  paste0(prefix, ".pdf"),
  combined,
  width = 15,
  height = 16,
  device = cairo_pdf
)

ggsave(
  paste0(prefix, ".svg"),
  combined,
  width = 15,
  height = 16,
  device = svglite
)

ggsave(
  paste0(prefix, ".png"),
  combined,
  width = 15,
  height = 16,
  dpi = 600,
  device = agg_png
)

ggsave(
  paste0(prefix, ".tiff"),
  combined,
  width = 15,
  height = 16,
  dpi = 600,
  device = agg_tiff,
  compression = "lzw"
)

ggsave(
  paste0(prefix, "_Panel_A.pdf"),
  pA, width = 14, height = 14
)

ggsave(
  paste0(prefix, "_Panel_B.pdf"),
  pB, width = 15, height = 4
)

ggsave(
  paste0(prefix, "_Panel_C.pdf"),
  pC, width = 15, height = 2.5
)

# ============================================================
# 12. FIGURE LEGEND AND REPRODUCIBILITY
# ============================================================

legend <- paste0(
  "Orthologous cluster distribution across 29 ",
  "Bipolaris sorokiniana genome assemblies. ",
  "(A) Schematic flower diagram showing ",
  comma(core), " core orthologous clusters. ",
  "Petal numbers represent genome-specific clusters ",
  "and numbers beneath genome names represent total ",
  "orthologous clusters. Newly sequenced isolates ",
  "are shown in bold. ",
  "(B) Total orthologous clusters per genome. ",
  "(C) Frequency distribution of orthologous clusters ",
  "according to the number of genomes in which ",
  "they occur. Petal geometry is illustrative and ",
  "does not represent exact intersection areas."
)

writeLines(
  legend,
  file.path(FIG, "Manuscript_Figure_Legend.txt")
)

capture.output(
  sessionInfo(),
  file = file.path(STAT, "R_Session_Info.txt")
)

print(combined)

cat("\nPublication figure generation completed.\n")

