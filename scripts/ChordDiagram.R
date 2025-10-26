#CHORD DIAGRAM FOR A DEG TABLE
#here we have a deg file with up and down regulated genes and we want get a better
#perspective from up and down regulated genes in signaling pathways
#STEP.1: LET'S ANNOTAIT THE SIGNALING PATHWAYS AND ENREZIDS TO OUR GENES
data <- read.csv("C:/Users/RS/Downloads/DESEQ2_ALvsNAWM2 - Up&Down.csv")

if (!requireNamespace("BiocManager", quietly = TRUE))
  install.packages("BiocManager")
BiocManager::install(c("org.Hs.eg.db", "clusterProfiler", "DOSE"))
BiocManager::install("ReactomePA")
BiocManager::install(c("clusterProfiler", "DOSE"), force = TRUE)
install.packages(c("dplyr", "tidyr", "chorddiag"))
install.packages("circlize")
library(org.Hs.eg.db)
library(clusterProfiler)
library(DOSE)
library(dplyr)
library(tidyr)
library(circlize)
library(RColorBrewer)
library(ReactomePA)

#let's pull the gene symbols from data only
GeneSymbol <- data %>%
  pull(GeneSymbol)
gene_mapping <- AnnotationDbi::select(org.Hs.eg.db,
                                      keys = GeneSymbol,
                                      columns = c("ENTREZID", "SYMBOL"),
                                      keytype = "SYMBOL")%>%
  drop_na(ENTREZID)%>%
  distinct(SYMBOL, .keep_all = TRUE)


my_genes_entrez <- gene_mapping$ENTREZID
my_genes_entrez_vector <- gene_mapping %>% pull(ENTREZID)
my_genes_entrez <- data.frame(my_genes_entrez)
#kegg_results <- enrichKEGG(gene = my_genes_entrez_vector,
 #                          organism     = 'hsa', # Homo sapiens
  #                         pvalueCutoff = 0.05,
   #                        qvalueCutoff = 0.1,
    #                       pAdjustMethod = "BH",
     #                      keyType = "entrez")


reactome_results <- enrichPathway(gene         = my_genes_entrez,
                                  organism     = "human",
                                  pvalueCutoff = 0.01,
                                  qvalueCutoff = 0.05,
                                  pAdjustMethod = "BH",
                                  readable     = FALSE)

if (!is.null(reactome_results) && nrow(as.data.frame(reactome_results)) > 0) {
  reactome_df <- as.data.frame(reactome_results) %>%
    mutate(source = "Reactome") %>%
    separate_rows(geneID, sep = "/") %>%
    select(geneID, Description, ID, source) %>%
    rename(EntrezID = geneID, PathwayName = Description, PathwayID = ID)
  cat(paste("تعداد مسیرهای Reactome یافت شده:", nrow(reactome_df), "\n"))
} else {
  reactome_df <- data.frame()
  cat("هیچ مسیر Reactome برای ژن‌های شما یافت نشد.\n")
}

final_data <- reactome_df %>%
  left_join(gene_mapping %>% select(ENTREZID, SYMBOL), by = c("EntrezID" = "ENTREZID")) %>%
  select(EntrezID, GeneSymbol = SYMBOL, PathwayID, PathwayName, Source = source) %>%
  drop_na(GeneSymbol) %>%
  distinct()

output_csv_name <- "DESEQ2_ALvsNAWM2_Up&DownEnrichedReactomPathways.csv"
write.csv(final_data, output_csv_name, row.names = FALSE, fileEncoding = "UTF-8")

#filtering genes involved in less than 3 pathways
if (nrow(reactome_df)>0) {
  
  gene_pathway_counts<-reactome_df %>%
    group_by(EntrezID) %>%
    summarise(PathwayCounts = n_distinct(PathwayID))
  
  threshold_min_pathways <- 3
  genes_to_keep <- gene_pathway_counts %>%
    filter(PathwayCounts >= threshold_min_pathways) %>%
    pull(EntrezID)
  
  reactome_df_filtered_genes <- reactome_df %>%
    filter(EntrezID %in% genes_to_keep)
  
  cat(paste("\nتعداد جفت‌های ژن-مسیر بعد از حذف ژن‌های با سهم کم (کمتر از", threshold_min_pathways, "مسیر):", nrow(reactome_df_filtered_genes), "\n"))
  cat(paste("تعداد ژن‌های منحصر به فرد باقی‌مانده:", n_distinct(reactome_df_filtered_genes$EntrezID), "\n"))
  cat(paste("تعداد مسیرهای منحصر به فرد باقی‌مانده:", n_distinct(reactome_df_filtered_genes$PathwayID), "\n"))
  
  # reactome_df را به دیتافریم فیلتر شده جدید اختصاص دهید
  reactome_df <- reactome_df_filtered_genes
  
} else {
  cat("\nدیتافریم reactome_df خالی است یا بعد از فیلتر، هیچ داده‌ای باقی نمانده است.\n")
}

#Filtering the pathways with less than 5 genes involved

if (nrow(reactome_df) > 0) {
  
  pathway_gene_counts <- reactome_df %>%
    group_by(PathwayID) %>%
    summarise(GeneCountInFilteredDF = n_distinct(EntrezID))
  
  
  threshold_min_genes_in_pathway <- 5
  
  pathways_to_keep <- pathway_gene_counts %>%
    filter(GeneCountInFilteredDF >= threshold_min_genes_in_pathway) %>%
    pull(PathwayID)
  
  reactome_df_final_filtered <- reactome_df %>%
    filter(PathwayID %in% pathways_to_keep)
  cat(paste("\nتعداد جفت‌های ژن-مسیر بعد از حذف مسیرهای با کمتر از", threshold_min_genes_in_pathway, "ژن تغییر بیان یافته:", nrow(reactome_df_final_filtered), "\n"))
  cat(paste("تعداد ژن‌های منحصر به فرد باقی‌مانده (در مسیرهای منتخب):", n_distinct(reactome_df_final_filtered$EntrezID), "\n"))
  cat(paste("تعداد مسیرهای منحصر به فرد باقی‌مانده (حداقل", threshold_min_genes_in_pathway, "ژن):", n_distinct(reactome_df_final_filtered$PathwayID), "\n"))
  
  # reactome_df را به دیتافریم فیلتر شده نهایی اختصاص دهید
  reactome_df <- reactome_df_final_filtered
  
} else {
  cat("\nدیتافریم reactome_df خالی است یا بعد از فیلتر، هیچ داده‌ای باقی نمانده است.\n")
}

pathway_list <- unique(reactome_df_final_filtered$PathwayName)
write.csv(pathway_list, "pathway_list.csv")

#Grouping the pathways
# بعد از اینکه reactome_df نهایی شما آماده شد

reactome_df_grouped <- reactome_df_final_filtered %>%
  mutate(PathwayGroupedName = case_when(
    PathwayName %in% c("Metabolism of carbohydrates", "Metabolism of amino acids and derivatives", 
                       "Metabolism of nucleotides", "Metabolism of polyamines", 
                       "Metabolism of water-soluble vitamins and cofactors", 
                       "Metabolism of vitamins and cofactors", "Metabolism of fat-soluble vitamins", 
                       "Biological oxidations", "Gluconeogenesis", "Pyruvate metabolism", 
                       "Glucose metabolism", "Pyruvate metabolism and Citric Acid (TCA) cycle", 
                       "The citric acid (TCA) cycle and respiratory electron transport", 
                       "Respiratory electron transport", "Respiratory electron transport, ATP synthesis by chemiosmotic coupling, and heat production by uncoupling proteins.", 
                       "Integration of energy metabolism", "Regulation of pyruvate dehydrogenase (PDH) complex", 
                       "Ethanol oxidation", "Nucleotide catabolism", 
                       "Cobalamin (Cbl, vitamin B12) transport and metabolism", 
                       "Defects in vitamin and cofactor metabolism", "Selenoamino acid metabolism", 
                       "Selenocysteine synthesis", "Nicotinamide salvaging", 
                       "Nicotinate metabolism") ~ "General Metabolism",
    
    PathwayName %in% c("Phospholipid metabolism", "Fatty acid metabolism", 
                       "Metabolism of steroids", "Glycerophospholipid biosynthesis", 
                       "Sphingolipid metabolism", "Arachidonic acid metabolism", 
                       "PI Metabolism", "Inositol phosphate metabolism", 
                       "Triglyceride metabolism", "Retinoid metabolism and transport", 
                       "Plasma lipoprotein assembly, remodeling, and clearance", 
                       "Plasma lipoprotein assembly", "Plasma lipoprotein remodeling", 
                       "Plasma lipoprotein clearance", "Regulation of lipid metabolism by PPARalpha", 
                       "PPARA activates gene expression", "Synthesis of PA", 
                       "Acyl chain remodelling of PG", "Synthesis of PC", 
                       "Acyl chain remodelling of PC", "Synthesis of PIPs at the plasma membrane", 
                       "Acyl chain remodelling of PE", "Hydrolysis of LPC", 
                       "Cholesterol biosynthesis", "Endogenous sterols", 
                       "Regulation of cholesterol biosynthesis by SREBP (SREBF)", 
                       "Activation of gene expression by SREBF (SREBP)", 
                       "Metabolism of steroid hormones", "Synthesis of bile acids and bile salts", 
                       "Synthesis of bile acids and bile salts via 7alpha-hydroxycholesterol", 
                       "Synthesis of bile acids and bile salts via 24-hydroxycholesterol", 
                       "Synthesis of bile acids and bile salts via 27-hydroxycholesterol", 
                       "Recycling of bile acids and salts", "Bile acid and bile salt metabolism", 
                       "Synthesis of Prostaglandins (PG) and Thromboxanes (TX)", 
                       "Acyl chain remodelling of PI", "Acyl chain remodelling of PS", 
                       "Pregnenolone biosynthesis", "Assembly of active LPL and LIPC lipase complexes") ~ "Lipid Metabolism",
    
    PathwayName %in% c("Glycosaminoglycan metabolism", "Chondroitin sulfate/dermatan sulfate metabolism", 
                       "Heparan sulfate/heparin (HS-GAG) metabolism", "HS-GAG biosynthesis", 
                       "Keratan sulfate/keratin metabolism", "Chondroitin sulfate biosynthesis", 
                       "Glycosphingolipid metabolism", "Glycosphingolipid biosynthesis", 
                       "Sialic acid metabolism", "Glycosphingolipid catabolism", 
                       "Blood group systems biosynthesis", "Lewis blood group biosynthesis", 
                       "O-linked glycosylation of mucins", "O-linked glycosylation", 
                       "Synthesis of substrates in N-glycan biosythesis", 
                       "Biosynthesis of the N-glycan precursor (dolichol lipid-linked oligosaccharide, LLO) and transfer to a nascent protein", 
                       "N-glycan antennae elongation in the medial/trans-Golgi", 
                       "A tetrasaccharide linker sequence is required for GAG synthesis", 
                       "Dermatan sulfate biosynthesis", "Keratan sulfate degradation", 
                       "Keratan sulfate biosynthesis", "Hyaluronan metabolism", 
                       "Defective B4GALT7 causes EDS, progeroid type", 
                       "Defective B3GAT3 causes JDSSDHD", "Defective B3GALT6 causes EDSP2 and SEMDJL1", 
                       "Defects in glycosylation", "Defective EXT2 causes exostoses 2", 
                       "Defective EXT1 causes exostoses 1, TRPS2 and CHDS") ~ "Glycosylation & Glycan Metabolism",
    
    PathwayName %in% c("Opioid Signalling", "GABA B receptor activation", 
                       "Activation of GABAB receptors", "Thromboxane signalling through TP receptor", 
                       "ADP signalling through P2Y purinoceptor 12", 
                       "ADP signalling through P2Y purinoceptor 1", 
                       "Presynaptic function of Kainate receptors", 
                       "Activation of kainate receptors upon glutamate binding", 
                       "GABA receptor activation", "ADORA2B mediated anti-inflammatory cytokines production", 
                       "GPER1 signaling", "Extra-nuclear estrogen signaling", 
                       "NR1H2 and NR1H3-mediated signaling", "Regulation of insulin secretion", 
                       "Glucagon-like Peptide-1 (GLP1) regulates insulin secretion", 
                       "Glucagon signaling in metabolic regulation", 
                       "Vasopressin regulates renal water homeostasis via Aquaporins", 
                       "Insulin receptor recycling") ~ "Receptor Signaling",
    
    PathwayName %in% c("G alpha (z) signalling events", "G-protein mediated events", 
                       "G-protein activation", "G beta:gamma signalling through PLC beta", 
                       "G beta:gamma signalling through PI3Kgamma", 
                       "G beta:gamma signalling through BTK", 
                       "G beta:gamma signalling through CDC42", 
                       "G-protein beta:gamma signalling", 
                       "Cooperation of PDCL (PhLP1) and TRiC/CCT in G-protein beta folding", 
                       "Adenylate cyclase inhibitory pathway", "G alpha (i) signalling events", 
                       "G alpha (s) signalling events", 
                       "Inhibition of voltage gated Ca2+ channels via Gbeta/gamma subunits", 
                       "DAG and IP3 signaling", "Synthesis of IP3 and IP4 in the cytosol", 
                       "Ca2+ pathway", "Ca-dependent events", 
                       "Activation of G protein gated Potassium channels", 
                       "G protein gated Potassium channels") ~ "G-Protein Signaling Mechanisms",
    
    PathwayName %in% c("Signaling by Retinoic Acid", "Signaling by Nuclear Receptors", 
                       "RORA activates gene expression", "PPARA activates gene expression", 
                       "Activation of gene expression by SREBF (SREBP)", 
                       "Peptide chain elongation", "Viral mRNA Translation", 
                       "Eukaryotic Translation Elongation", "Eukaryotic Translation Termination", 
                       "Nonsense Mediated Decay (NMD) independent of the Exon Junction Complex (EJC)", 
                       "Formation of a pool of free 40S subunits", 
                       "Translation of Structural Proteins", 
                       "Response of EIF2AK4 (GCN2) to amino acid deficiency") ~ "Gene Expression Regulation & Translation",
    
    PathwayName %in% c("Phase I - Functionalization of compounds", 
                       "Phase II - Conjugation of compounds", 
                       "Cytosolic sulfonation of small molecules", 
                       "Glutathione conjugation", "Glutathione synthesis and recycling", 
                       "ROS and RNS production in phagocytes", 
                       "Cellular response to chemical stress", 
                       "Aflatoxin activation and detoxification", "Xenobiotics", 
                       "Drug ADME", "Paracetamol ADME", "Cytoprotection by HMOX1", 
                       "Metabolism of nitric oxide: NOS3 activation and regulation", 
                       "eNOS activation") ~ "Stress Response & Detoxification",
    
    PathwayName %in% c("Anti-inflammatory response favouring Leishmania parasite infection", 
                       "Leishmania parasite growth and survival", "Leishmania infection", 
                       "Parasitic Infection Pathways", 
                       "Late SARS-CoV-2 Infection Events", 
                       "Maturation of spike protein", "Attachment and Entry", 
                       "Thrombin signalling through proteinase activated receptors (PARs)") ~ "Immunity & Infection",
    
    TRUE ~ "Other Cellular Processes & Miscellaneous" # هر چیزی که در بالا نبود به این گروه میرود
  ))

# اگر می‌خواهید ببینید چند گروه نهایی دارید و هر گروه چند مسیر دارد
reactome_df_grouped %>%
  distinct(PathwayGroupedName, PathwayName) %>%
  group_by(PathwayGroupedName) %>%
  summarise(NumPathways = n()) %>%
  print()

# فرض می‌کنیم reactome_df_grouped همان دیتافریمی است که در نهایت به دست آوردید
# و شامل ستون 'PathwayGroupedName' است.

if (exists("reactome_df_grouped") && nrow(reactome_df_grouped) > 0) {
  # 1. برای هر ژن (EntrezID)، تعداد گروه‌های مسیر منحصر به فردی که در آن دخیل است را بشمارید.
  gene_group_involvement <- reactome_df_grouped %>%
    group_by(EntrezID) %>%
    summarise(NumPathwayGroups = n_distinct(PathwayGroupedName)) %>%
    arrange(desc(NumPathwayGroups)) # مرتب‌سازی بر اساس بیشترین تعداد گروه‌ها
  
  # 2. 100 ژن برتر را بر اساس این معیار انتخاب کنید.
  num_top_genes <- 100 # تعداد ژن‌هایی که می‌خواهید نمایش دهید
  
  top_100_genes_entrez <- gene_group_involvement %>%
    head(num_top_genes) %>%
    pull(EntrezID)
  
  cat(paste("\nتعداد ژن‌های منحصر به فرد بعد از انتخاب 100 ژن برتر:", length(top_100_genes_entrez), "\n"))
  
  
  # 3. reactome_df_grouped را فیلتر کنید تا فقط شامل این 100 ژن برتر باشد.
  reactome_df_final_for_chord <- reactome_df_grouped %>%
    filter(EntrezID %in% top_100_genes_entrez)
  
  # اطلاعات نهایی پس از فیلتر
  cat(paste("تعداد جفت‌های ژن-مسیر نهایی برای کورد دیاگرام:", nrow(reactome_df_final_for_chord), "\n"))
  cat(paste("تعداد ژن‌های منحصر به فرد نهایی:", n_distinct(reactome_df_final_for_chord$EntrezID), "\n"))
  cat(paste("تعداد گروه‌ مسیرهای منحصر به فرد نهایی:", n_distinct(reactome_df_final_for_chord$PathwayGroupedName), "\n"))
  
  # حالا reactome_df_final_for_chord دیتافریم نهایی شما برای رسم کورد دیاگرام است.
  # می‌توانید آن را به متغیر 'final_data' که در گذشته داشتید اختصاص دهید:
  final_data <- reactome_df_final_for_chord
  
} else {
  cat("\nدیتافریم reactome_df_grouped خالی است. هیچ ژنی برای فیلتر کردن وجود ندارد.\n")
  final_data <- data.frame() # برای اطمینان از تعریف final_data در صورت خالی بودن
}

# اگر نیاز دارید EntrezID ها را به Gene Symbol تبدیل کنید:
# (فرض بر این است که org.Hs.eg.db قبلا نصب و لود شده است)
genes_map <- AnnotationDbi::select(org.Hs.eg.db, 
                                   keys = final_data$EntrezID, 
                                   columns = c("SYMBOL", "GENENAME"), 
                                   keytype = "ENTREZID")

final_data_with_symbol <- final_data %>%
  left_join(genes_map, by = c("EntrezID" = "ENTREZID")) %>%
  mutate(GeneName = coalesce(SYMBOL, EntrezID)) %>% # اگر SYMBOL نباشد، EntrezID را به عنوان GeneName استفاده کن
  select(GeneName, EntrezID, PathwayGroupedName, PathwayName, PathwayID, source) # ستون ها را مرتب کن
# 
# # حالا از final_data_with_symbol برای رسم استفاده کنید
# # به جای EntrezID از GeneName استفاده کنید

final_data_for_chord_plot <- final_data_with_symbol %>%
  group_by(GeneName, PathwayGroupedName) %>%
  summarise(count = n(), .groups = 'drop') %>% 
  ungroup()

final_data_for_chord_plot <- final_data_for_chord_plot %>%
  rename(GeneSymbol = GeneName)

final_data_with_logFC <- final_data_for_chord_plot %>%
  left_join(data, by = "GeneSymbol")

library(ggplot2)

gene_logFC_for_ranking <- final_data_with_logFC %>%
  distinct(GeneSymbol, log2FoldChange) %>% # اطمینان از یکتا بودن هر ژن و logFC آن
  arrange(desc(log2FoldChange))

min_logFC <- min(gene_logFC_for_ranking$log2FoldChange, na.rm = TRUE)
max_logFC <- max(gene_logFC_for_ranking$log2FoldChange, na.rm = TRUE)
mid_logFC <- 0

install.packages("scales")
library(scales)

col_fun_logFC <- col_numeric(
  palette = c("darkblue", "white", "darkred"), # پالت رنگی (آبی برای down، سفید برای 0، قرمز برای up)
  domain = c(min_logFC, mid_logFC, max_logFC) # دامنه مقادیر logFC
)

pathway_group_colors <- c(
  "General Metabolism" = "#E69F00", # نارنجی
  "Lipid Metabolism" = "#56B4E9", # آبی روشن
  "Glycosylation & Glycan Metabolism" = "#009E73", # سبز
  "Receptor Signaling" = "#F0E442", # زرد
  "G-Protein Signaling Mechanisms" = "#0072B2", # آبی
  "Gene Expression Regulation & Translation" = "#D55E00", # قرمز مایل به قهوه ای
  "Stress Response & Detoxification" = "#CC79A7", # صورتی/بنفش
  "Immunity & Infection" = "#999999", # خاکستری
  "Other Cellular Processes & Miscellaneous" = "#333333" # سیاه
  # می‌توانید این رنگ‌ها را بر اساس سلیقه یا نیاز خود تغییر دهید
)

data_for_chord <- final_data_with_logFC %>%
  select(GeneSymbol, PathwayGroupedName, log2FoldChange)

# مرتب‌سازی ژن‌ها در داخل خود نمودار Chord Diagram:
data_for_chord$GeneSymbol <- factor(data_for_chord$GeneSymbol, levels = gene_logFC_for_ranking$GeneSymbol)

circos.clear()
dev.new()

circos.par("track.height" = 0.1, gap.degree = 1.5, start.degree = 90)


chordDiagram(
  data_for_chord %>% select(GeneSymbol, PathwayGroupedName),
  grid.col = c(
    setNames(col_fun_logFC(gene_logFC_for_ranking$log2FoldChange), gene_logFC_for_ranking$GeneSymbol), # رنگ برای ژن‌ها بر اساس logFC
    pathway_group_colors[unique(data_for_chord$PathwayGroupedName)] # رنگ برای گروه‌های مسیر
  ),
  col = "grey", # رنگ پیش‌فرض برای لینک‌ها
  transparency = 0.3, # شفافیت لینک‌ها
  directional = 0,
  annotationTrack = "grid",
  preAllocateTracks = 1
)

circos.trackPlotRegion(track.index = 1, panel.fun = function(x, y) {
  sector.name = get.cell.meta.data("sector.index")
  if (sector.name %in% unique(data_for_chord$GeneSymbol)) {
    circos.text(
      x = mean(get.cell.meta.data("xlim")),
      y = get.cell.meta.data("ylim")[2] + 0.1,
      labels = sector.name,
      facing = "clockwise",
      niceFacing = TRUE,
      adj = c(0, 0.5),
      cex = 0.5, # اندازه متن ژن
      col = col_fun_logFC(gene_logFC_for_ranking$log2FoldChange[gene_logFC_for_ranking$GeneSymbol == sector.name]) # رنگ متن ژن مطابق logFC
    )
  } else { # اگر گروه مسیر است (سمت چپ دایره)
    circos.text(
      x = mean(get.cell.meta.data("xlim")),
      y = get.cell.meta.data("ylim")[1] + 0.5,
      labels = sector.name,
      facing = "outside",
      niceFacing = TRUE,
      adj = c(0.5, 0),
      cex = 0.7, # اندازه متن گروه مسیر
      col = pathway_group_colors[sector.name] # رنگ متن گروه مسیر
    )
  }
}, bg.border = NA)




