library(ggplot2)
library(dplyr)
library(ggrepel)

# =======================================
# Parse command-line arguments
# =======================================

args <- commandArgs(trailingOnly = TRUE)

x <- 3
m <- 30

i <- 1

while (i <= length(args)) {

  if (args[i] == "-x") {

    if (i == length(args)) {
      stop("Missing value for -x")
    }

    x <- suppressWarnings(as.numeric(args[i + 1]))
    i <- i + 2

  } else if (args[i] == "-m") {

    if (i == length(args)) {
      stop("Missing value for -m")
    }

    m <- suppressWarnings(as.numeric(args[i + 1]))
    i <- i + 2

  } else {

    stop(paste("Unknown argument:", args[i]))

  }
}

if (
  !is.finite(x) ||
  !is.finite(m) ||
  x < 1 ||
  m <= x ||
  x != floor(x) ||
  m != floor(m)
) {
  stop("Parameters must be positive integers with -m > -x")
}

cat("Expected alignment count (-x):", x, "\n")
cat("STR/VNTR threshold (-m):", m, "\n")

# =======================================
# Read data
# =======================================

data <- read.delim(
  "SV_self_alignment.txt",
  check.names = FALSE
)

# =======================================
# NEW STEP: Classify SVs
# =======================================

# Preserve original SV order
sv_order <- unique(data$SV)

# Count alignments for each SV
sv_counts <- data %>%
  group_by(SV) %>%
  summarise(
    alignment_count = n(),
    .groups = "drop"
  )

# Classify SVs
sv_classification <- sv_counts %>%
  mutate(
    new_position = case_when(

      alignment_count == x ~ SV,

      alignment_count > m ~ "STR/VNTR",

      alignment_count > x &
        alignment_count <= m ~ "see_visualization",

      alignment_count < x ~ "see_visualization"

    )
  )

# Restore original input order
sv_classification <- sv_classification %>%
  mutate(
    order = match(SV, sv_order)
  ) %>%
  arrange(order)

# Write corrected position table
corrected_positions <- sv_classification %>%
  transmute(
    old_position = SV,
    new_position = new_position
  )

write.table(
  corrected_positions,
  file = "SV_corrected_position.txt",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE,
  col.names = TRUE
)

cat("\nClassification completed.\n")
cat("Output: SV_corrected_position.txt\n")

# =======================================
# Select SVs requiring visualization
# =======================================

sv_to_plot <- sv_classification %>%
  filter(new_position == "see_visualization") %>%
  pull(SV)

cat("Total SVs:", nrow(sv_classification), "\n")
cat("SVs requiring visualization:", length(sv_to_plot), "\n")

# Stop plotting if no SV requires visualization
if (length(sv_to_plot) == 0) {

  cat("No SV requires visualization.\n")

} else {

  # =======================================
  # Original plotting code
  # =======================================

  # Only keep SVs requiring visualization
  data <- data %>%
    filter(SV %in% sv_to_plot)

  # Convert identity percentage
  data$idPct <- as.numeric(gsub("%", "", data$idPct))

  # Extract SV genomic start coordinate
  data <- data %>%
    mutate(
      sv_start = as.numeric(
        sub("^[^_]+_([0-9]+)_[0-9]+$", "\\1", SV)
      ),

      # name1 coordinates
      genomic_start1 = sv_start + zstart1,
      genomic_end1 = sv_start + end1,

      # name2 coordinates
      genomic_start2 = sv_start + zstart2,
      genomic_end2 = sv_start + end2
    )

  # Full sequence regions
  full_regions <- data %>%
    group_by(SV, name1, name2) %>%
    summarise(
      zstart1 = 0,
      end1 = max(size1),
      zstart2 = 0,
      end2 = max(size2),
      .groups = "drop"
    ) %>%
    mutate(
      y1 = 1,
      y2 = 2
    )

  # Output PDF
  pdf(
    file = "SV_self_alignment_plots.pdf",
    width = 12,
    height = 7
  )

  for(current_sv in unique(data$SV))
  {

    plot_data <- data %>%
      filter(SV == current_sv)

    plot_full_regions <- full_regions %>%
      filter(SV == current_sv)

    # =======================================
    # name1 coordinate labels
    # =======================================

    coord_labels1 <- bind_rows(

      plot_data %>%
        distinct(zstart1, genomic_start1) %>%
        transmute(
          x = zstart1,
          label = genomic_start1
        ),

      plot_data %>%
        distinct(end1, genomic_end1) %>%
        transmute(
          x = end1,
          label = genomic_end1
        )

    ) %>%
      distinct(x, .keep_all = TRUE) %>%
      arrange(x)

    # =======================================
    # name2 coordinate labels
    # =======================================

    coord_labels2 <- bind_rows(

      plot_data %>%
        distinct(zstart2, genomic_start2) %>%
        transmute(
          x = zstart2,
          label = genomic_start2
        ),

      plot_data %>%
        distinct(end2, genomic_end2) %>%
        transmute(
          x = end2,
          label = genomic_end2
        )

    ) %>%
      distinct(x, .keep_all = TRUE) %>%
      arrange(x)

    p <- ggplot() +

      # =======================================
      # full sequence tracks
      # =======================================

      geom_segment(
        data = plot_full_regions,
        aes(
          x = zstart1,
          xend = end1,
          y = 1,
          yend = 1
        ),
        colour = "grey",
        linewidth = 6,
        alpha = 0.7
      ) +

      geom_segment(
        data = plot_full_regions,
        aes(
          x = zstart2,
          xend = end2,
          y = 2,
          yend = 2
        ),
        colour = "grey",
        linewidth = 6,
        alpha = 0.7
      ) +

      # =======================================
      # alignment blocks
      # =======================================

      geom_segment(
        data = plot_data,
        aes(
          x = zstart1,
          xend = end1,
          y = 1,
          yend = 1,
          colour = idPct
        ),
        linewidth = 6
      ) +

      geom_segment(
        data = plot_data,
        aes(
          x = zstart2,
          xend = end2,
          y = 2,
          yend = 2,
          colour = idPct
        ),
        linewidth = 6
      ) +

      # =======================================
      # alignment connections
      # =======================================

      geom_segment(
        data = plot_data,
        aes(
          x = zstart1,
          xend = zstart2,
          y = 1.02,
          yend = 1.98,
          colour = idPct
        ),
        linewidth = 1
      ) +

      geom_segment(
        data = plot_data,
        aes(
          x = end1,
          xend = end2,
          y = 1.02,
          yend = 1.98,
          colour = idPct
        ),
        linewidth = 1
      ) +

      # =======================================
      # name1 ticks
      # =======================================

      geom_segment(
        data = coord_labels1,
        aes(
          x = x,
          xend = x,
          y = 0.97,
          yend = 1.03
        ),
        colour = "black",
        linewidth = 0.4,
        inherit.aes = FALSE
      ) +

      # =======================================
      # name2 ticks
      # =======================================

      geom_segment(
        data = coord_labels2,
        aes(
          x = x,
          xend = x,
          y = 1.97,
          yend = 2.03
        ),
        colour = "black",
        linewidth = 0.4,
        inherit.aes = FALSE
      ) +

      # =======================================
      # name1 genomic labels
      # =======================================

      geom_text_repel(
        data = coord_labels1,
        aes(
          x = x,
          y = 0.90,
          label = format(label, scientific = FALSE)
        ),
        angle = 45,
        size = 2.5,
        direction = "x",
        segment.color = "black",
        segment.size = 0.2,
        min.segment.length = 0,
        box.padding = 0.2,
        point.padding = 0.05,
        max.overlaps = Inf
      ) +

      # =======================================
      # name2 genomic labels
      # =======================================

      geom_text_repel(
        data = coord_labels2,
        aes(
          x = x,
          y = 2.10,
          label = format(label, scientific = FALSE)
        ),
        angle = 45,
        size = 2.5,
        direction = "x",
        segment.color = "black",
        segment.size = 0.2,
        min.segment.length = 0,
        box.padding = 0.2,
        point.padding = 0.05,
        max.overlaps = Inf
      ) +

      scale_color_gradient(
        low = "pink",
        high = "red"
      ) +

      scale_y_continuous(
        breaks = NULL
      ) +

      coord_cartesian(
        ylim = c(0.70, 2.30),
        clip = "off"
      ) +

      labs(
        title = current_sv,
        x = "Position within sequence",
        y = NULL,
        colour = "Percent Identity"
      ) +

      theme_minimal() +
      theme(
        plot.margin = margin(
          t = 60,
          r = 20,
          b = 60,
          l = 20
        ),

        axis.text.y = element_blank(),
        axis.title.y = element_blank(),

        panel.background = element_rect(
          fill = "white",
          colour = NA
        ),

        plot.background = element_rect(
          fill = "white",
          colour = NA
        ),

        panel.grid.major = element_line(
          colour = "grey80",
          linewidth = 0.5
        ),

        panel.grid.minor = element_line(
          colour = "grey90",
          linewidth = 0.25
        )
      )

    print(p)
  }

  dev.off()

  cat("Output: SV_self_alignment_plots.pdf\n")
}

cat("\nFinished.\n")
