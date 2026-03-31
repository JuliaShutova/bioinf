# загружаем пакеты
library(tximport)      # импорт результатов kallisto
library(DESeq2)        # анализ дифференциальной экспрессии
library(pheatmap)      # тепловая карта
library(rtracklayer)   # чтение gtf/gff-аннотации
library(dplyr)         # работа с таблицами

# list.files ищет файлы abundance.tsv во вложенных папках
# используем abundance.tsv, чтобы не требовался пакет rhdf5
all_files <- list.files(".", "abundance.tsv", recursive = TRUE, full.names = TRUE)

# смотрим, что найдено
all_files

# задаем образцы и условия эксперимента
samples <- c("SRR825132", "SRR825134", "SRR825147", "SRR825148")
conditions <- c("biofilm", "biofilm", "exp_phase", "exp_phase")

# задаем пути к файлам 
files <- c(
  SRR825132 = "//wsl.localhost/Ubuntu/home/shutova/2.7/GCF_026167785.1_ASM2616778v1_cds_from_genomic.fna/SRR825132/abundance.tsv",
  SRR825134 = "//wsl.localhost/Ubuntu/home/shutova/2.7/GCF_026167785.1_ASM2616778v1_cds_from_genomic.fna/SRR825134/abundance.tsv",
  SRR825147 = "//wsl.localhost/Ubuntu/home/shutova/2.7/GCF_026167785.1_ASM2616778v1_cds_from_genomic.fna/SRR825147/abundance.tsv",
  SRR825148 = "//wsl.localhost/Ubuntu/home/shutova/2.7/GCF_026167785.1_ASM2616778v1_cds_from_genomic.fna/SRR825148/abundance.tsv"
)

# проверяем найденные пути
files

# создаем таблицу метаданных образцов
sampleTable <- data.frame(
  condition = factor(conditions, levels = c("exp_phase", "biofilm")),
  row.names = samples
)

# смотрим таблицу образцов
sampleTable


# tximport импортирует оценки экспрессии из файлов kallisto
# type = "kallisto" указывает формат входных данных
# txOut = TRUE оставляет данные на уровне cds/транскриптов
# countsFromAbundance = "lengthScaledTPM" пересчитывает counts с поправкой на длину
# dropInfReps = TRUE отключает загрузку бутстрапов, чтобы не требовался rhdf5
txi <- tximport(
  files,
  type = "kallisto",
  txOut = TRUE,
  countsFromAbundance = "lengthScaledTPM",
  dropInfReps = TRUE
)

# смотрим размер матрицы counts
dim(txi$counts)

# смотрим первые строки матрицы counts
head(txi$counts)


# DESeqDataSetFromTximport создает объект для анализа в DESeq2
# design = ~ condition задает модель сравнения по фазе роста
dds <- DESeqDataSetFromTximport(
  txi = txi,
  colData = sampleTable,
  design = ~ condition
)

# смотрим информацию об объекте
dds


# фильтруем гены с низкой экспрессией до запуска DESeq
# оставляем гены, у которых count >= 10 хотя бы в 2 образцах
keep <- rowSums(counts(dds) >= 10) >= 2
dds <- dds[keep, ]

# смотрим размер после фильтрации
dim(dds)


# vst делает variance stabilizing transformation
# blind = FALSE сохраняет информацию о дизайне эксперимента
vsd <- vst(dds, blind = FALSE)

# rlog делает regularized log transformation
# blind = FALSE также учитывает дизайн эксперимента
rld <- rlog(dds, blind = FALSE)


# assay(rld) извлекает матрицу значений из объекта rld
# boxplot строит boxplot для оценки распределений по образцам
boxplot(assay(rld), las = 2, main = "rlog expression")

# assay(vsd) извлекает матрицу значений из объекта vsd
# boxplot строит boxplot для стабилизированных значений
boxplot(assay(vsd), las = 2, main = "vst expression")


# plotPCA(rld) строит pca по rlog-преобразованным данным
# intgroup = "condition" раскрашивает точки по фазам роста
plotPCA(rld, intgroup = "condition")

# plotPCA(vsd) строит pca по vst-преобразованным данным
plotPCA(vsd, intgroup = "condition")


# DESeq запускает основной пайплайн DESeq2
dds <- DESeq(dds)

# results извлекает результаты дифференциальной экспрессии
# contrast = c("condition", "biofilm", "exp_phase") сравнивает biofilm против exp_phase
# positive log2FoldChange означает выше в biofilm
# negative log2FoldChange означает выше в exp_phase
res <- results(
  dds,
  contrast = c("condition", "biofilm", "exp_phase"),
  independentFiltering = TRUE
)

# смотрим краткую сводку
summary(res)


# plotMA строит ma plot для результатов DESeq2
# ma plot строится до фильтрации по lfc и padj
plotMA(res, main = "ma plot", ylim = c(-6, 6))


# as.data.frame переводит объект результатов в обычную таблицу
results_df <- as.data.frame(res)

# добавляем target_id как отдельный столбец
results_df$target_id <- rownames(results_df)

# убираем строки с пропущенными значениями
results_df <- na.omit(results_df)

# смотрим первые строки результатов
head(results_df)


# readGFF читает аннотацию из gtf-файла
gtf.df <- readGFF("C:/Users/User/Downloads/ncbi_dataset (1)/ncbi_dataset/data/GCF_026167785.1/genomic.gtf")

# смотрим названия колонок в аннотации
colnames(gtf.df)

# из target_id вытаскиваем protein_id вида WP_...
results_df$protein_id <- sub(".*_cds_(WP_[0-9.]+)_.*", "\\1", results_df$target_id)

# из аннотации оставляем полезные столбцы
annot_df <- gtf.df %>%
  filter(!is.na(protein_id)) %>%
  select(protein_id, gene, locus_tag, product) %>%
  distinct()

# присоединяем аннотацию к результатам
results_annot <- results_df %>%
  left_join(annot_df, by = "protein_id")

# смотрим первые строки
head(results_annot)


# filter оставляет только значимые гены
# padj < 0.05 задает порог по скорректированному p-value
# abs(log2FoldChange) > 1.5 оставляет гены с заметным изменением экспрессии
sig_genes <- results_annot %>%
  filter(padj < 0.05, abs(log2FoldChange) > 1.5)

# сортируем гены по убыванию модуля log2 fold change
sig_genes <- sig_genes %>%
  arrange(desc(abs(log2FoldChange)))

# смотрим количество значимых генов
nrow(sig_genes)

# смотрим первые строки
head(sig_genes)


# берем топ-20 значимых генов для тепловой карты
sig_genes_top20 <- sig_genes %>% head(20)

# извлекаем target_id топ-20 генов
topgenes_names <- sig_genes_top20$target_id

# создаем подписи строк для heatmap
# если gene отсутствует, используем protein_id
row_labels <- ifelse(
  !is.na(sig_genes_top20$gene) & sig_genes_top20$gene != "",
  sig_genes_top20$gene,
  sig_genes_top20$protein_id
)

# pheatmap строит тепловую карту
# используем vst-данные
# scale = "row" нормирует значения по строкам
pheatmap(
  assay(vsd)[topgenes_names, ],
  scale = "row",
  fontsize_row = 7,
  labels_row = row_labels,
  annotation_col = sampleTable,
  main = "top 20 differentially expressed genes"
)


# # выбираем два значимых гена для plotCounts
# gene4 <- sig_genes_top20$target_id[1]
# gene2 <- sig_genes_top20$target_id[2]
# 
# # plotCounts строит график counts для первого гена
# plotCounts(
#   dds,
#   gene = gene1,
#   intgroup = "condition",
#   main = paste("plotCounts:", gene1)
# )
# 
# # plotCounts строит график counts для второго гена
# plotCounts(
#   dds,
#   gene = gene2,
#   intgroup = "condition",
#   main = paste("plotCounts:", gene2)
# )

# лучший ген для биопленки (log2FoldChange > 0)
top_biofilm_row <- sig_genes %>% 
  filter(log2FoldChange > 0) %>% 
  head(1)

gene_biofilm_id <- top_biofilm_row$target_id

# если есть gene - берем его, иначе protein_id
name_biofilm <- ifelse(
  !is.na(top_biofilm_row$gene) & top_biofilm_row$gene != "",
  top_biofilm_row$gene,
  top_biofilm_row$protein_id
)

# График для биопленки
plotCounts(
  dds,
  gene = gene_biofilm_id,
  intgroup = "condition",
  main = paste("plotCounts:", name_biofilm)
)

# лучший ген для экспоненциальной фазы (log2FoldChange < 0) 
top_exp_row <- sig_genes %>% 
  filter(log2FoldChange < 0) %>% 
  head(1)

gene_exp_id <- top_exp_row$target_id

# имя
name_exp <- ifelse(
  !is.na(top_exp_row$gene) & top_exp_row$gene != "",
  top_exp_row$gene,
  top_exp_row$protein_id
)


# График для экспоненциальной фазы
plotCounts(
  dds,
  gene = gene_exp_id,
  intgroup = "condition",
  main = paste("plotCounts:", name_exp)
)



# сохраняем таблицы в csv
write.csv(results_df, "DESeq2_all_results.csv", row.names = FALSE)
write.csv(results_annot, "DESeq2_annotated_results.csv", row.names = FALSE)
write.csv(sig_genes, "DESeq2_significant_genes.csv", row.names = FALSE)

