# Load required packages
library(ggplot2)
library(dplyr)

# Read the data from the tab-delimited file
data <- read.delim("QC_read.txt")

# Separate data into two sets
set1 <- data %>% filter(!grepl("_upstream$|_downstream$", name2))
set2 <- data %>% filter(grepl("_upstream$|_downstream$", name2))

# Check for cases where number_of_copy is "0:0" or "0.0:0.0" and create fake set1 entries
zero_copy_data <- data %>% filter(number_of_copy %in% c("0:0", "0.0:0.0"))

if (nrow(zero_copy_data) > 0) {

  # Find _upstream rows in zero copy data
  upstream_rows <- zero_copy_data %>% filter(grepl("_upstream$", name2))

  if (nrow(upstream_rows) > 0) {

    # Create fake set1 entries from upstream rows
    fake_set1 <- upstream_rows %>%
      mutate(
        zstart2 = 0,
        end2 = 0,
        name2 = gsub("_upstream$", "", name2) # Remove _upstream suffix
      )

    # Add fake entries to set1
    set1 <- bind_rows(set1, fake_set1)
  }
}

# Compute the full sequence regions for each unique name1 and name2 in BOTH sets
full_regions_set1 <- set1 %>%
  group_by(name1, name2) %>%
  summarise(
    zstart1 = 0,
    end1 = max(size1), # Full region from 0 to size1
    zstart2 = 0,
    end2 = max(size2), # Full region from 0 to size2
    .groups = "drop"
  ) %>%
  mutate(
    y1 = 1, # Set y for name1
    y2 = 2, # Set y for name2
    label1 = name1,
    label2 = name2
  )

# Also compute full regions for set2
full_regions_set2 <- set2 %>%
  group_by(name1, name2) %>%
  summarise(
    zstart1 = 0,
    end1 = max(size1), # Full region from 0 to size1
    zstart2 = 0,
    end2 = max(size2), # Full region from 0 to size2
    .groups = "drop"
  ) %>%
  mutate(
    y1 = 1, # Set y for name1
    y2 = 2, # Set y for name2
    label1 = name1,
    label2 = name2
  )

# Remove '%' sign and convert idPct to numeric for plotting
set1$idPct <- as.numeric(gsub("%", "", set1$idPct))
set2$idPct <- as.numeric(gsub("%", "", set2$idPct))

# Create a single PDF file
pdf(file = "all_plots.pdf", width = 10, height = 6)

# List unique positions (now set1 should include fake entries for 0:0 cases)
unique_positions <- unique(set1$position)

for (pos in unique_positions) {

  # Filter data for the current position in the first set
  plot_data <- set1 %>% filter(position == pos)

  plot_full_regions <- full_regions_set1 %>%
    filter(name1 %in% plot_data$name1,
           name2 %in% plot_data$name2)

  # List unique name1 for the current position
  unique_names <- unique(plot_data$name1)

  for (name in unique_names) {

    # Filter data for the current name1
    name_data <- plot_data %>% filter(name1 == name)

    name_full_regions <- plot_full_regions %>%
      filter(name1 == name)

    # Get number_of_copy for the current name1
    number_of_copy <- unique(name_data$number_of_copy)

    p <- ggplot() +

      # Plot the full sequence regions with increased width
      geom_segment(
        data = name_full_regions %>% filter(!is.na(label1)),
        aes(x = zstart1, xend = end1, y = y1, yend = y1),
        color = "grey",
        size = 6,
        alpha = 0.7
      ) +

      geom_segment(
        data = name_full_regions %>% filter(!is.na(label2)),
        aes(x = zstart2, xend = end2, y = y2, yend = y2),
        color = "grey",
        size = 6,
        alpha = 0.7
      ) +

      # Plot the alignment regions for name1 with idPct color
      geom_segment(
        data = name_data,
        aes(x = zstart1, xend = end1, y = 1, yend = 1, color = idPct),
        size = 6
      ) +

      # Plot the alignment regions for name2 with idPct color
      geom_segment(
        data = name_data,
        aes(x = zstart2, xend = end2, y = 2, yend = 2, color = idPct),
        size = 6
      ) +

      # Check if set2 has data for the current name and position
      {
        if (nrow(set2 %>% filter(name1 == name, position == pos)) > 0) {

          geom_segment(
            data = set2 %>% filter(name1 == name, position == pos),
            aes(x = zstart1, xend = end1, y = 1, yend = 1),
            color = "green",
            size = 6
          )

        } else {
          NULL
        }
      } +

      # Add continuous links between alignment regions
      {
        connecting_data <- name_data %>% filter(end2 != 0)

        if (nrow(connecting_data) > 0) {

          list(
            geom_segment(
              data = connecting_data,
              aes(
                x = zstart1,
                xend = zstart2,
                y = 1.02,
                yend = 1.98,
                color = idPct
              ),
              size = 1
            ),

            geom_segment(
              data = connecting_data,
              aes(
                x = end1,
                xend = end2,
                y = 1.02,
                yend = 1.98,
                color = idPct
              ),
              size = 1
            )
          )

        } else {
          NULL
        }
      } +

      # Add labels for the sequences closer to the full sequence regions
      geom_text(
        data = name_full_regions,
        aes(
          x = (zstart1 + end1) / 2,
          y = y1 - 0.1,
          label = label1
        ),
        size = 4,
        hjust = 0.5
      ) +

      geom_text(
        data = name_full_regions,
        aes(
          x = zstart2,
          y = y2 + 0.1,
          label = label2
        ),
        size = 4,
        hjust = 0
      ) +

      # Add strand2 labels to the alignment sequences of name1
      geom_text(
        data = name_data,
        aes(
          x = (zstart1 + end1) / 2,
          y = 1,
          label = strand2
        ),
        size = 6,
        hjust = 0.5
      ) +

      # Use a red gradient color scale for percent identity
      scale_color_gradient(low = "pink", high = "red") +

      scale_y_continuous(breaks = NULL) +

      labs(
        x = "Position",
        y = "Sequence",
        color = "Percent Identity",
        title = pos,
        subtitle = paste("Number of Copies:", number_of_copy)
      ) +

      theme_minimal() +

      # ONLY CHANGE: prevent label clipping
      coord_cartesian(clip = "off") +

      theme(
        axis.text.y = element_blank(),
        axis.title.y = element_blank(),
        panel.background = element_rect(fill = "white"),
        plot.background = element_rect(fill = "white"),
        panel.grid.major = element_line(color = "grey", size = 0.5),
        panel.grid.minor = element_line(color = "grey", size = 0.25),

        # extra space so long labels are not cut off
        plot.margin = margin(5.5, 40, 5.5, 40)
      )

    print(p)

  }
}

# Close the PDF device
dev.off()
