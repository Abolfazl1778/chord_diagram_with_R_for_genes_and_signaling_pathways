# Chord Diagram Visualization of Differentially Expressed Genes in Signaling Pathways

## Overview

This project provides an R script to generate stunning Chord Diagrams that visualize the intricate connections between differentially expressed genes and their respective signaling pathways. Identifying these connections is crucial for understanding disease mechanisms, drug targets, and biological processes.

The Chord Diagram effectively illustrates how a set of genes, identified as significantly up or down-regulated (e.g., from RNA-seq or microarray experiments), are distributed across various known biological pathways. Each chord represents a gene's membership in a specific pathway, offering a comprehensive and aesthetically pleasing view of gene-pathway associations.

## Features

-   **Clear Visualization:** Generates a high-resolution Chord Diagram.
-   **Expression-aware Coloring:** Genes are colored based on their `log2FoldChange` (red for upregulated, blue for downregulated).
-   **Pathway-specific Coloring:** Each signaling pathway is assigned a unique color for easy identification.
-   **Customizable Layout:** Options for sector ordering, gap degrees, and text annotations for publication-quality figures.
-   **Separate Legends:** Produces distinct legend files for gene expression status and signaling pathways.

## Example Visualization

*(Currently, no example image is provided in the repository to maintain focus on the code. You can generate one yourself by running the script with your own data.)*
*(Once you have generated an example, you can uncomment this section and update the path to your image.)*
<!-- ![Sample Chord Diagram](results/sample_chord_diagram.png) -->

## Getting Started

### Prerequisites

To run this script, you will need:

-   **R** (version 4.0 or higher is recommended)
-   The following R packages:
    -   `circlize`
    -   `dplyr`
    -   `scales`

You can install these packages within your R environment using the following commands:
```R
install.packages("circlize")
install.packages("dplyr")
install.packages("scales")