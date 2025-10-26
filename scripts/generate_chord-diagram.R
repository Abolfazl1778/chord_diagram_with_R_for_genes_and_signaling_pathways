# Title: Chord Diagram for Differentially Expressed Genes in Signaling Pathways
# Author: [Your Name]
# Date: [Current Date]
# Description: This R script generates a high-quality Chord Diagram visualization
#              to illustrate the connections between differentially expressed 
#              genes and their associated signaling pathways. It also generates
#              separate legends for gene expression status and pathways.
#
# Prerequisites:
#   R packages: circlize, dplyr, scales
#
# Input Data Requirements:
#   A data.frame named 'data_for_chord' must be available in the R environment 
#   or loaded from an external file (e.g., CSV). If loading from a file, 
#   make sure to define 'data_for_chord' before running the rest of the script.
#
#   This data.frame should contain at least the following three columns:
#     - GeneSymbol: A character string representing the unique identifier for each gene (e.g., "TP53").
#     - PathwayGroupedName: A character string representing the name of the signaling pathway 
#                           the gene is associated with (e.g., "Wnt signaling pathway").
#                           If a gene is involved in multiple pathways, it should appear 
#                           as a separate row for each pathway association.
#     - log2FoldChange: A numeric value indicating the Log2 Fold Change for gene expression.
#                       Positive values typically denote upregulation, while negative values 
#                       indicate downregulation.
#
#   Example input data structure (conceptual - this data is NOT provided in the script):
#   GeneSymbol, PathwayGroupedName, log2FoldChange
#   GeneA, Pathway1, 1.5
#   GeneB, Pathway2, -0.8
#   GeneA, PathwayX, 1.5  # If GeneA is also in PathwayX, it appears as another row
#   GeneC, Pathway1, 2.1
#   GeneD, Pathway3, -1.2
#
# Output:
#   - Chord_Diagram_Publication.pdf: PDF file containing the main Chord Diagram.
#   - Legends_Publication.pdf: PDF file containing the legends for gene
#     expression status (up/downregulated) and signaling pathways.

# ///////////////////////////////////////////////////////////////////////////////
# 1. Load Required Libraries
# ///////////////////////////////////////////////////////////////////////////////

# Install necessary packages if they are not already installed.
# You only need to run install.packages() once per package.
# install.packages("circlize")
# install.packages("dplyr")
# install.packages("scales")

# Load the installed libraries.
library(circlize)  # Core library for drawing circular visualizations, including Chord Diagrams.
library(dplyr)     # For data manipulation and piping operations (e.g., select, mutate, filter).
library(scales)    # Used for generating a palette of distinct colors for pathways.

# ///////////////////////////////////////////////////////////////////////////////
# 2. Load or Define Input Data
# ///////////////////////////////////////////////////////////////////////////////

# IMPORTANT: The 'data_for_chord' data frame needs to be loaded or created here.
# This script does NOT include any sample data to ensure your research data remains private.
#
# Users should uncomment and modify one of the following lines (or similar)
# to load their specific data into the 'data_for_chord' variable.
#
# Example 1: Loading data from a CSV file (recommended for ease of use)
# data_for_chord <- read.csv("data/your_gene_pathway_data.csv")
#
# Example 2: If 'data_for_chord' is already available in your R environment
#           (e.g., from a previous analysis session), no action needed here.
#
# Please ensure 'data_for_chord' exists and has the required columns:
# GeneSymbol, PathwayGroupedName, log2FoldChange.

# Placeholder to ensure the script doesn't error out if data_for_chord is not defined,
# useful during development or initial setup for users. This will prevent execution
# if 'data_for_chord' isn't explicitly loaded.
if (!exists("data_for_chord") || !is.data.frame(data_for_chord) ||
    !all(c("GeneSymbol", "PathwayGroupedName", "log2FoldChange") %in% names(data_for_chord))) {
  stop("Error: 'data_for_chord' data frame is not properly loaded or defined.
       Please ensure 'data_for_chord' exists with 'GeneSymbol', 'PathwayGroupedName',
       and 'log2FoldChange' columns, as described in the script header and README.")
}


# Create a data frame 'df_for_plot' suitable for the chordDiagram function.
# The chordDiagram function typically expects a data frame with two columns
# representing the source and target nodes, and an optional third column for edge weight.
# Here, each connection between a gene and a pathway is assigned a 'value' of 1.
df_for_plot <- data_for_chord %>%
  dplyr::select(GeneSymbol, PathwayGroupedName) %>% # Select only the gene and pathway columns.
  dplyr::mutate(value = 1)                          # Assign a value of 1 to represent a connection.

# ///////////////////////////////////////////////////////////////////////////////
# 3. Define Colors for Genes, Pathways, and Links
# ///////////////////////////////////////////////////////////////////////////////

# Get unique names of pathways and genes from the input data.
pathways <- unique(data_for_chord$PathwayGroupedName)
genes <- unique(data_for_chord$GeneSymbol)

# Generate a color palette for each unique pathway using the 'hue_pal' function from 'scales'.
# This ensures distinct colors for different pathways.
pathway_colors <- setNames(scales::hue_pal()(length(pathways)), pathways)

# Define grid colors for each sector (gene or pathway) in the Chord Diagram.
# Genes are colored grey, and pathways use their specific generated colors.
grid_colors <- c(
  setNames(rep("grey80", length(genes)), genes), # All gene sectors will be light grey.
  pathway_colors                                 # Pathway sectors will have their unique colors.
)

# Define link colors based on the pathway each link originates from (or connects to).
# This makes it easy to visually trace connections to specific pathways.
link_colors <- pathway_colors[df_for_plot$PathwayGroupedName]

# ///////////////////////////////////////////////////////////////////////////////
# 4. Define Sector Order
# ///////////////////////////////////////////////////////////////////////////////

# Extract log2FoldChange values for each unique gene.
# This is used to determine if a gene is upregulated or downregulated for coloring.
gene_logfc_data <- data_for_chord %>%
  dplyr::distinct(GeneSymbol, .keep_all = TRUE) %>% # Ensure unique entries for each gene.
  dplyr::select(GeneSymbol, log2FoldChange)         # Select gene symbol and log2FoldChange.

# Define text colors for gene labels based on their expression status.
# Upregulated genes are red, downregulated genes are blue.
gene_label_colors <- ifelse(gene_logfc_data$log2FoldChange > 0, "#E41A1C", "#377EB8") # Red for up, Blue for down.
names(gene_label_colors) <- gene_logfc_data$GeneSymbol # Name the vector with gene symbols.

# Categorize genes into upregulated and downregulated, then sort them alphabetically.
up_genes <- gene_logfc_data %>% dplyr::filter(log2FoldChange > 0) %>% dplyr::arrange(GeneSymbol) %>% dplyr::pull(GeneSymbol)
down_genes <- gene_logfc_data %>% dplyr::filter(log2FoldChange <= 0) %>% dplyr::arrange(GeneSymbol) %>% dplyr::pull(GeneSymbol)

# Sort pathway names alphabetically.
pathways_sorted <- sort(unique(data_for_chord$PathwayGroupedName))

# Define the order of sectors in the Chord Diagram.
# This arranges upregulated genes first, then downregulated genes, then pathways.
sector_order <- c(up_genes, down_genes, pathways_sorted)

# ///////////////////////////////////////////////////////////////////////////////
# 5. Generate Chord Diagram (Publication Quality)
# ///////////////////////////////////////////////////////////////////////////////

# Open a PDF device for saving the diagram as a high-quality PDF file.
pdf("Chord_Diagram_Publication.pdf", width = 10, height = 14)

# Clear any previous circular plots to ensure a fresh plot.
circos.clear()

# Set plot margins.
par(mar = c(1, 1, 1, 1))

# Configure global parameters for the circos plot.
#   - start.degree: Starting position of the first sector (top, 90 degrees).
#   - gap.degree: Gap size between sectors.
#   - track.margin: Margin around the tracks.
circos.par(
  start.degree = 90,
  gap.degree = 1.5,
  track.margin = c(0.01, 0.01)
)

# Draw the Chord Diagram.
circlize::chordDiagram(
  df_for_plot,                      # Data frame defining connections.
  order = sector_order,             # Custom order of sectors.
  grid.col = grid_colors,           # Colors for the background of each sector.
  col = link_colors,                # Colors for the links (connections).
  transparency = 0.4,               # Transparency level for the links.
  annotationTrack = NULL,           # Disable default annotation track.
  preAllocateTracks = list(track.height = 0.15) # Pre-allocate space for custom track.
)

# Add a custom track (track.index = 1) for sector background and labels.
circos.track(track.index = 1, panel.fun = function(x, y) {
  
  # Get the name of the current sector being processed.
  sector_name <- circlize::get.cell.meta.data("sector.index")
  
  # Draw a background rectangle for the sector using its defined grid color.
  circos.rect(
    xleft = circlize::get.cell.meta.data("xlim")[1],
    ybottom = circlize::get.cell.meta.data("ylim")[1],
    xright = circlize::get.cell.meta.data("xlim")[2],
    ytop = circlize::get.cell.meta.data("ylim")[2],
    col = grid_colors[sector_name], # Use the defined grid color.
    border = NA                     # No border for the sector background.
  )
  
  # Add labels for gene sectors.
  if(sector_name %in% genes) {
    circlize::circos.text(
      x = circlize::get.cell.meta.data("xcenter"), # Position the text at the center of the sector.
      y = circlize::get.cell.meta.data("ylim")[2] + circlize::cm_h(0.1), # Position slightly outside the sector.
      labels = sector_name,             # The gene symbol as label.
      facing = "clockwise",             # Orient text clockwise.
      niceFacing = TRUE,                # Adjust orientation for better readability.
      adj = c(0, 0.5),                  # Alignment adjustment.
      col = gene_label_colors[sector_name], # Color gene labels based on up/downregulation.
      cex = 0.4                         # Character expansion factor (text size).
    )
  }
  # Note: Pathway labels are not explicitly added here as they are often
  # best placed manually or via the default annotationTrack if not customized.
  # If you wish to add pathway names, a similar 'else if (sector_name %in% pathways)'
  # block could be added here.
  
}, bg.border = NA) # No border for the track itself.

# Close the PDF device to save the file.
dev.off()

# ///////////////////////////////////////////////////////////////////////////////
# 6. Generate Legends (Publication Quality)
# ///////////////////////////////////////////////////////////////////////////////

# Open a separate PDF device for saving the legends.
pdf("Legends_Publication.pdf", width = 10, height = 7)

# Initialize a new plot to draw legends on.
plot.new()

# Legend for Gene Expression Status (Upregulated/Downregulated).
legend(
  "topleft",                      # Position the legend in the top-left corner.
  inset = c(0.05, 0.05),          # Inset from the plot edges.
  title = "Gene Expression",      # Title of this legend block.
  title.font = 2,                 # Bold font for the title.
  legend = c("Upregulated", "Downregulated"), # Text for legend items.
  fill = c("#E41A1C", "#377EB8"), # Colors corresponding to up/downregulation.
  bty = "n",                      # No box around the legend.
  cex = 1.2                       # Character expansion factor for legend text.
)

# Legend for Signaling Pathways.
legend(
  "bottomleft",                   # Position the legend in the bottom-left corner.
  inset = c(0.05, 0.05),          # Inset from the plot edges.
  title = "Signaling Pathways",   # Title of this legend block.
  title.font = 2,                 # Bold font for the title.
  legend = names(pathway_colors), # Names of the pathways as legend items.
  fill = pathway_colors,          # Colors corresponding to each pathway.
  bty = "n",                      # No box around the legend.
  cex = 0.9,                      # Character expansion factor for legend text.
  ncol = 2                        # Arrange pathway legend items in two columns.
)

# Close the PDF device to save the legends file.
dev.off()

# End of script.