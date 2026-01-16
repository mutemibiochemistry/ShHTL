# ======================================================
# RMSF Comparison for HTL7 and HTL9 with Catalytic & Binding Pocket Annotations
# ======================================================

# --- Load libraries ---
library(ggplot2)
library(dplyr)
library(patchwork)

# ---  read .xvg files ---
read_xvg_clean <- function(file) {
  if (!file.exists(file)) stop(paste("❌ File not found:", file))
  
  lines <- readLines(file)
  numeric_lines <- lines[grepl("^\\s*[0-9]", lines)]  # Keep only numeric lines
  df <- read.table(text = numeric_lines, fill = TRUE)
  df <- df[, 1:2]
  colnames(df) <- c("Residue", "RMSF")
  return(df)
}

# --- File names ---
files <- list(
  HTL7_GR24 = "rmsf_HTL7_GR24.xvg",
  HTL7_SL1A = "rmsf_HTL7_SL1A.xvg",
  HTL9_GR24 = "rmsf_HTL9_GR24.xvg",
  HTL9_SL1A = "rmsf_HTL9_SL1A.xvg"
)

# --- Read and combine data ---
df_list <- lapply(names(files), function(name) {
  tmp <- read_xvg_clean(files[[name]])
  parts <- strsplit(name, "_")[[1]]
  tmp$Receptor <- parts[1]
  tmp$Ligand <- parts[2]
  tmp
})
rmsf_df <- do.call(rbind, df_list)

# --- Define catalytic residues and binding pockets ---
catalytic_residues <- data.frame(
  Residue = c(95, 217, 246),
  Label = c("Ser95", "Asp217", "His246")
)

binding_pockets <- data.frame(
  xmin = c(26, 119, 134, 153, 190, 219, 50),
  xmax = c(26, 123, 146, 160, 197, 219, 60),
  label = c("Pocket 1 (Thr26)",
            "Pocket 2 (119–123)",
            "Pocket 3 (134–146)",
            "Pocket 4 (153–160)",
            "Pocket 5 (190–197)",
            "Pocket 6 (Res219)",
            "Loop near catalytic (50–60)")
)

# --- Define color palettes ---
ligand_colors <- c("GR24" = "#1b9e77", "SL1A" = "#d95f02")
region_colors <- c(
  "Pocket 1 (Thr26)" = "#FAD7A0",
  "Pocket 2 (119–123)" = "#BB8FCE",
  "Pocket 3 (134–146)" = "#AED6F1",
  "Pocket 4 (153–160)" = "#F5B7B1",
  "Pocket 5 (190–197)" = "#A9DFBF",
  "Pocket 6 (Res219)" = "#F9E79F",
  "Loop near catalytic (50–60)" = "#D2B4DE"
)

# --- Plot function ---
plot_rmsf <- function(df, receptor_name) {
  ggplot(df, aes(x = Residue, y = RMSF, color = Ligand)) +
    # shaded binding pockets
    geom_rect(
      data = binding_pockets,
      aes(xmin = xmin, xmax = xmax, ymin = -Inf, ymax = Inf, fill = label),
      inherit.aes = FALSE, alpha = 0.15
    ) +
    # main RMSF lines
    geom_line(size = 1.1) +
    # catalytic residues (vertical dashed lines)
    geom_vline(
      data = catalytic_residues,
      aes(xintercept = Residue),
      color = "black", linetype = "dashed", linewidth = 0.7
    ) +
    # catalytic residue labels
    geom_text(
      data = catalytic_residues,
      aes(x = Residue, y = max(df$RMSF) * 0.9, label = Label),
      color = "black", angle = 90, vjust = -0.5, size = 3
    ) +
    scale_color_manual(values = ligand_colors) +
    scale_fill_manual(values = region_colors, name = "Binding Regions") +
    labs(
      title = paste("RMSF —", receptor_name),
      x = "Residue number",
      y = "RMSF (nm)",
      color = "Ligand"
    ) +
    theme_bw(base_size = 14) +
    theme(
      legend.position = "bottom",
      legend.box = "vertical",
      legend.title = element_text(face = "bold"),
      plot.title = element_text(hjust = 0.5, face = "bold")
    )
}

# --- Generate plots for HTL7 and HTL9 ---
p1 <- plot_rmsf(subset(rmsf_df, Receptor == "HTL7"), "HTL7")
p2 <- plot_rmsf(subset(rmsf_df, Receptor == "HTL9"), "HTL9")

# --- Combine into a two-panel figure ---
combined_plot <- p1 + p2 + plot_layout(ncol = 2, guides = "collect") & theme(legend.position = "bottom")

# --- Save ---
ggsave("RMSF_HTL7_HTL9_with_Catalytic_and_BindingRegions_2.pdf", combined_plot, width = 14, height = 6, dpi = 300)

cat("✅ Plot saved as RMSF_HTL7_HTL9_with_Catalytic_and_BindingRegions.pdf\n")
