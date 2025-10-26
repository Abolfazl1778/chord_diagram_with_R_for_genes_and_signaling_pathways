data_for_chord <- final_data_with_logFC[,c(1,2,3,5)]

library(circlize)
library(dplyr)

df_for_plot <- data_for_chord %>%
  select(GeneSymbol, PathwayGroupedName) %>%
  mutate(value = 1)

circos.clear()
chordDiagram(df_for_plot)

install.packages("scales")
library(scales)

pathways <- unique(data_for_chord$PathwayGroupedName)
genes <- unique(data_for_chord$GeneSymbol)

pathway_colors <- setNames(hue_pal()(length(pathways)), pathways)

grid_colors <- c(
  setNames(rep("grey80", length(genes)), genes), # همه سکتورهای ژن خاکستری
  pathway_colors                                 # همه سکتورهای مسیر با رنگ‌های خودشون
)

link_colors <- pathway_colors[df_for_plot$PathwayGroupedName]

circos.clear()

chordDiagram(
  df_for_plot,
  grid.col = grid_colors,    # <-- این خط رنگ سکتورها رو تنظیم می‌کنه
  col = link_colors,         # <-- این خط رنگ هر لینک رو جداگانه تنظیم می‌کنه
  transparency = 0.4,        # <-- کمی شفافیت به لینک‌ها می‌دیم تا شلوغی کمتر بشه
  
  # فعلا لیبل‌ها رو غیرفعال می‌کنیم تا نمودار خلوت بشه
  annotationTrack = "grid", 
  preAllocateTracks = list(track.height = 0.05)
)

circos.track(track.index = 1, panel.fun = function(x, y) {
  circos.text(CELL_META$xcenter, CELL_META$ylim[1] + cm_h(2), 
              CELL_META$sector.index, 
              facing = "clockwise", niceFacing = TRUE, adj = c(0, 0.5),
              cex = 0.7) # اندازه فونت رو کمی کوچکتر کردیم
}, bg.border = NA) 

# --- آماده‌سازی داده‌ها برای رنگ‌بندی لیبل ژن‌ها (این بخش بدون تغییر باقی می‌ماند) ---

# --- آماده‌سازی‌ها (این بخش بدون تغییر است و کاملاً درست کار می‌کند) ---
gene_logfc_data <- data_for_chord %>%
  distinct(GeneSymbol, .keep_all = TRUE) %>%
  select(GeneSymbol, log2FoldChange)

gene_label_colors <- ifelse(gene_logfc_data$log2FoldChange > 0, "#E41A1C", "#377EB8") # رنگ‌های مشخص قرمز و آبی
names(gene_label_colors) <- gene_logfc_data$GeneSymbol

up_genes <- gene_logfc_data %>% filter(log2FoldChange > 0) %>% arrange(GeneSymbol) %>% pull(GeneSymbol)
down_genes <- gene_logfc_data %>% filter(log2FoldChange <= 0) %>% arrange(GeneSymbol) %>% pull(GeneSymbol)
pathways_sorted <- sort(unique(data_for_chord$PathwayGroupedName))

sector_order <- c(up_genes, down_genes, pathways_sorted)

# --- کد اصلی برای رسم (نسخه اصلاح شده نهایی) ---

pdf("Chord_Diagram_Publication.pdf", width = 10, height = 14)

circos.clear()

par(mar = c(1, 1, 1, 1))

circos.par(
  start.degree = 90,
  gap.degree = 1.5, # کمی فاصله را بیشتر میکنیم برای خوانایی
  track.margin = c(0.01, 0.01)
)

# رسم ساختار اصلی با خاموش کردن کامل حاشیه‌نویسی پیش‌فرض
chordDiagram(
  df_for_plot,
  order = sector_order,
  grid.col = grid_colors,
  col = link_colors,
  transparency = 0.4,
  
  annotationTrack = NULL, # <-- *اصلاح کلیدی ۱*: خاموش کردن کامل لیبل‌های پیش‌فرض
  
  preAllocateTracks = list(track.height = 0.15) # ارتفاع ترک برای لیبل‌ها
)


# --- رسم سفارشی پس‌زمینه سکتورها و لیبل ژن‌ها ---

circos.track(track.index = 1, panel.fun = function(x, y) {
  
  sector_name <- get.cell.meta.data("sector.index")
  
  # <-- *اصلاح کلیدی ۲*: رنگ کردن پس‌زمینه هر سکتور به صورت دستی
  # این کار باعث می‌شود سکتورهای مسیر که لیبل ندارند، نمایش داده شوند
  circos.rect(
    xleft = get.cell.meta.data("xlim")[1],
    ybottom = get.cell.meta.data("ylim")[1],
    xright = get.cell.meta.data("xlim")[2],
    ytop = get.cell.meta.data("ylim")[2],
    col = grid_colors[sector_name], # رنگ را از وکتور رنگ‌ها می‌خوانیم
    border = NA
  )
  
  # رسم لیبل فقط برای سکتورهای ژن
  if(sector_name %in% genes) {
    circos.text(
      x = get.cell.meta.data("xcenter"),
      y = get.cell.meta.data("ylim")[2] + cm_h(0.1), # فاصله کم تا دایره
      labels = sector_name,
      facing = "clockwise",
      niceFacing = TRUE,
      adj = c(0, 0.5),
      col = gene_label_colors[sector_name],
      cex = 0.4 # فونت ریز برای خوانایی
    )
  }
  
}, bg.border = NA)


dev.off()


# --- کد رسم لجندها در یک پلات جداگانه ---

# 1. یک دستگاه گرافیکی جدید و خالی باز می‌کنیم
# اگر در RStudio هستید، یک تب پلات جدید باز می‌شود

pdf("Legends_Publication.pdf", width = 10, height = 7)

plot.new()

# 2. لجند مربوط به وضعیت بیان ژن‌ها را رسم می‌کنیم
legend(
  "topleft",                      # موقعیت: بالا-چپ
  inset = c(0.05, 0.05),          # کمی فاصله از لبه‌های کادر
  title = "Gene Expression",      # عنوان لجند
  title.font = 2,                 # فونت عنوان را Bold می‌کند
  legend = c("Upregulated", "Downregulated"),
  fill = c("#E41A1C", "#377EB8"), # دقیقا همان رنگ‌های قرمز و آبی استفاده شده در نمودار
  bty = "n",                      # حذف کادر دور لجند
  cex = 1.2                       # اندازه فونت
)

# 3. لجند مربوط به مسیرهای سیگنالینگ را رسم می‌کنیم
legend(
  "bottomleft",                   # موقعیت: پایین-چپ
  inset = c(0.05, 0.05),
  title = "Signaling Pathways",
  title.font = 2,
  legend = names(pathway_colors), # نام مسیرها از وکتوری که قبلا ساختیم
  fill = pathway_colors,          # رنگ مسیرها از همان وکتور
  bty = "n",
  cex = 0.9,                      # فونت کمی کوچکتر چون ممکن است تعداد مسیرها زیاد باشد
  ncol = 2                        # لجند را در دو ستون نمایش می‌دهد تا در صفحه جا شود
  # (اگر تعداد مسیرها خیلی زیاد است این عدد را بیشتر کنید)
)

# کد ذخیره لجند در فایل PDF



# --- دقیقا همان کد رسم لجندها را اینجا کپی کنید ---
# ... (کدهای بالا از plot.new() تا انتها)

dev.off() # فایل را ذخیره و می‌بندد
