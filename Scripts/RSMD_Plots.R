# ========================
# Load required libraries
# ========================
library(ggplot2)
library(dplyr)
library(patchwork)

# ==========================
# Helper function to read .xvg
# ==========================
read_xvg <- function(file) {
  lines <- readLines(file)
  data_lines <- lines[!grepl("^[@#]", lines)]
  data_lines <- data_lines[nzchar(data_lines)]  # remove empty lines
  df <- read.table(text = data_lines)
  
  if (ncol(df) == 2) {
    colnames(df) <- c("Time", "Value")
  } else if (ncol(df) == 3) {
    colnames(df) <- c("Time", "Value", "SD")
  } else {
    stop(paste("Unexpected number of columns in:", file))
  }
  
  return(df)
}

# ==========================
# File paths (update if needed)
# ==========================
# --- HTL9 GR24 ---
p_rmsd_GR24_H9 <- "/Users/stevenruno/Library/CloudStorage/Dropbox/VINA_CYP_MAX_CLAMT_July_2025/Molecular_Dynamics/MD_GROMACS/HTL9_GR24Protein_rmsd.xvg"
l_rmsd_GR24_H9 <- "/Users/stevenruno/Library/CloudStorage/Dropbox/VINA_CYP_MAX_CLAMT_July_2025/Molecular_Dynamics/MD_GROMACS/HTL9_GR24ligand_rmsd.xvg"
hb_GR24_H9     <- "/Users/stevenruno/Library/CloudStorage/Dropbox/VINA_CYP_MAX_CLAMT_July_2025/Molecular_Dynamics/MD_GROMACS/HTL9_GR24hbond.xvg"

# --- HTL9 Small Molecule ---
p_rmsd_sm_H9  <- "/Users/stevenruno/Library/CloudStorage/Dropbox/VINA_CYP_MAX_CLAMT_July_2025/Molecular_Dynamics/MD_GROMACS/HTL9_SL1AProtein_rmsd.xvg"
l_rmsd_sm_H9  <- "/Users/stevenruno/Library/CloudStorage/Dropbox/VINA_CYP_MAX_CLAMT_July_2025/Molecular_Dynamics/MD_GROMACS/HTL9_SL1Aligand_rmsd.xvg"
hb_sm_H9      <- "/Users/stevenruno/Library/CloudStorage/Dropbox/VINA_CYP_MAX_CLAMT_July_2025/Molecular_Dynamics/MD_GROMACS/HTL9_SL1Ahbond.xvg"

# --- HTL7 GR24 ---
p_rmsd_GR24_H7 <- "/Users/stevenruno/Library/CloudStorage/Dropbox/VINA_CYP_MAX_CLAMT_July_2025/Molecular_Dynamics/MD_GROMACS/HTL7_GR24Protein_rmsd.xvg"
l_rmsd_GR24_H7 <- "/Users/stevenruno/Library/CloudStorage/Dropbox/VINA_CYP_MAX_CLAMT_July_2025/Molecular_Dynamics/MD_GROMACS/HTL7_GR24ligand_rmsd.xvg"
hb_GR24_H7     <- "/Users/stevenruno/Library/CloudStorage/Dropbox/VINA_CYP_MAX_CLAMT_July_2025/Molecular_Dynamics/MD_GROMACS/HTL7_GR24hbond.xvg"

# --- HTL7 Small Molecule ---
p_rmsd_sm_H7  <- "/Users/stevenruno/Library/CloudStorage/Dropbox/VINA_CYP_MAX_CLAMT_July_2025/Molecular_Dynamics/MD_GROMACS/HTL7_SL1AProtein_rmsd.xvg"
l_rmsd_sm_H7  <- "/Users/stevenruno/Library/CloudStorage/Dropbox/VINA_CYP_MAX_CLAMT_July_2025/Molecular_Dynamics/MD_GROMACS/HTL7_SL1Aligand_rmsd.xvg"
hb_sm_H7      <- "/Users/stevenruno/Library/CloudStorage/Dropbox/VINA_CYP_MAX_CLAMT_July_2025/Molecular_Dynamics/MD_GROMACS/HTL7_SL1Ahbond.xvg"

# ==========================
# Load data
# ==========================
p_rmsd_GR24_H9_df <- read_xvg(p_rmsd_GR24_H9)
l_rmsd_GR24_H9_df <- read_xvg(l_rmsd_GR24_H9)
hb_GR24_H9_df     <- read_xvg(hb_GR24_H9)

p_rmsd_sm_H9_df <- read_xvg(p_rmsd_sm_H9)
l_rmsd_sm_H9_df <- read_xvg(l_rmsd_sm_H9)
hb_sm_H9_df     <- read_xvg(hb_sm_H9)

p_rmsd_GR24_H7_df <- read_xvg(p_rmsd_GR24_H7)
l_rmsd_GR24_H7_df <- read_xvg(l_rmsd_GR24_H7)
hb_GR24_H7_df     <- read_xvg(hb_GR24_H7)

p_rmsd_sm_H7_df <- read_xvg(p_rmsd_sm_H7)
l_rmsd_sm_H7_df <- read_xvg(l_rmsd_sm_H7)
hb_sm_H7_df     <- read_xvg(hb_sm_H7)

# ==========================
# Helper plotting function
# ==========================
make_plot <- function(df, title, ylab) {
  ggplot(df, aes(x = Time, y = Value)) +
    geom_line(color = "#2C3E50", size = 1) +
    theme_bw(base_size = 13) +
    labs(title = title, x = "Time (ps)", y = ylab) +
    theme(
      plot.title = element_text(face = "bold", hjust = 0.5),
      panel.grid.minor = element_blank()
    )
}

# ==========================
# Generate individual plots
# ==========================
p1 <- make_plot(p_rmsd_GR24_H9_df, "HTL9 GR24 - Protein RMSD", "RMSD (nm)")
p2 <- make_plot(l_rmsd_GR24_H9_df, "HTL9 GR24 - Ligand RMSD", "RMSD (nm)")
p3 <- make_plot(hb_GR24_H9_df, "HTL9 GR24 - H-bonds", "Hbond Count")

p4 <- make_plot(p_rmsd_sm_H9_df, "HTL9 SmallMol - Protein RMSD", "RMSD (nm)")
p5 <- make_plot(l_rmsd_sm_H9_df, "HTL9 SmallMol - Ligand RMSD", "RMSD (nm)")
p6 <- make_plot(hb_sm_H9_df, "HTL9 SmallMol - H-bonds", "Hbond Count")

p7 <- make_plot(p_rmsd_GR24_H7_df, "HTL7 GR24 - Protein RMSD", "RMSD (nm)")
p8 <- make_plot(l_rmsd_GR24_H7_df, "HTL7 GR24 - Ligand RMSD", "RMSD (nm)")
p9 <- make_plot(hb_GR24_H7_df, "HTL7 GR24 - H-bonds", "Hbond Count")

p10 <- make_plot(p_rmsd_sm_H7_df, "HTL7 SmallMol - Protein RMSD", "RMSD (nm)")
p11 <- make_plot(l_rmsd_sm_H7_df, "HTL7 SmallMol - Ligand RMSD", "RMSD (nm)")
p12 <- make_plot(hb_sm_H7_df, "HTL7 SmallMol - H-bonds", "Hbond Count")

# ==========================
# Combine into a grid layout
# ==========================
final_plot <- (p1 | p2 | p3) /
  (p4 | p5 | p6) /
  (p7 | p8 | p9) /
  (p10 | p11 | p12)

# Display
final_plot

# Optional: save as PDF or PNG
ggsave("HTL_RMSD_Hbond_grid.pdf", final_plot, width = 15, height = 12)
ggsave("HTL_RMSD_Hbond_grid.png", final_plot, width = 15, height = 12, dpi = 300)







#colors
library(ggplot2)
library(dplyr)

# Helper function to add ligand name column
prep_overlay <- function(df, ligand_name) {
  df$Ligand <- ligand_name
  return(df)
}

# ==============================
# Prepare overlay data
# ==============================
# HTL9 - Protein RMSD
p_H9_overlay <- rbind(
  prep_overlay(p_rmsd_GR24_H9_df, "GR24"),
  prep_overlay(p_rmsd_sm_H9_df, "SmallMol")
)

# HTL9 - Ligand RMSD
l_H9_overlay <- rbind(
  prep_overlay(l_rmsd_GR24_H9_df, "GR24"),
  prep_overlay(l_rmsd_sm_H9_df, "SmallMol")
)

# HTL9 - Hbond
hb_H9_overlay <- rbind(
  prep_overlay(hb_GR24_H9_df, "GR24"),
  prep_overlay(hb_sm_H9_df, "SmallMol")
)

# HTL7 - Protein RMSD
p_H7_overlay <- rbind(
  prep_overlay(p_rmsd_GR24_H7_df, "GR24"),
  prep_overlay(p_rmsd_sm_H7_df, "SmallMol")
)

# HTL7 - Ligand RMSD
l_H7_overlay <- rbind(
  prep_overlay(l_rmsd_GR24_H7_df, "GR24"),
  prep_overlay(l_rmsd_sm_H7_df, "SmallMol")
)

# HTL7 - Hbond
hb_H7_overlay <- rbind(
  prep_overlay(hb_GR24_H7_df, "GR24"),
  prep_overlay(hb_sm_H7_df, "SmallMol")
)

# ==============================
# Plotting function for overlay
# ==============================
make_overlay <- function(df, title, ylab) {
  ggplot(df, aes(x = Time, y = Value, color = Ligand)) +
    geom_line(size = 1) +
    theme_bw(base_size = 13) +
    labs(title = title, x = "Time (ps)", y = ylab, color = "Ligand") +
    theme(
      plot.title = element_text(face = "bold", hjust = 0.5),
      panel.grid.minor = element_blank()
    ) +
    scale_color_manual(values = c("GR24" = "#1b9e77", "SmallMol" = "#d95f02"))
}

# ==============================
# Generate overlay plots
# ==============================
p1 <- make_overlay(p_H9_overlay, "HTL9 - Protein RMSD", "RMSD (nm)")
p2 <- make_overlay(l_H9_overlay, "HTL9 - Ligand RMSD", "RMSD (nm)")
p3 <- make_overlay(hb_H9_overlay, "HTL9 - H-bonds", "Hbond Count")

p4 <- make_overlay(p_H7_overlay, "HTL7 - Protein RMSD", "RMSD (nm)")
p5 <- make_overlay(l_H7_overlay, "HTL7 - Ligand RMSD", "RMSD (nm)")
p6 <- make_overlay(hb_H7_overlay, "HTL7 - H-bonds", "Hbond Count")

# Combine into grid (HTL9 top row, HTL7 bottom row)
library(patchwork)
overlay_grid <- (p1 | p2 | p3) /
  (p4 | p5 | p6)

#alternative arrangement 2 columns
library(patchwork)
overlay_grid_2 <- (p4 | p1) /
  (p5 | p2 )


# Show the grid
overlay_grid

# Optional: Save to file
ggsave("HTL7_HTL9_GR24_vs_SmallMol_overlay_2.pdf", overlay_grid, width = 15, height = 6)
ggsave("HTL7_HTL9_GR24_vs_SmallMol_overlay_2.png", overlay_grid, width = 15, height = 6, dpi = 300)

ggsave("HTL7_HTL9_GR24_vs_SmallMol_overlay_3.pdf", overlay_grid_2, width = 12, height = 5)
ggsave("HTL7_HTL9_GR24_vs_SmallMol_overlay_3.png", overlay_grid_2, width = 12, height = 5, dpi = 300)



