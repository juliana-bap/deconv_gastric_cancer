library(AnnotationHub)
library(ensembldb)

# Carregar EnsDb 109 (hg38)
ah  <- AnnotationHub()
edb <- ah[["AH109606"]]

# Extrair coordenadas dos genes

genes_gr <- genes(edb)
coords <- as.data.frame(genes_gr)

# Manter cromossomos padrão
coords <- coords[coords$seqnames %in% c(as.character(1:22), "X", "Y"), ]
coords <- coords[coords$gene_name != "", ]
coords <- coords[!duplicated(coords$gene_name), ]

gene_order <- data.frame(
  gene  = coords$gene_name,
  chr   = paste0("chr", coords$seqnames),
  start = coords$start,
  end   = coords$end
)
gene_order <- gene_order[order(gene_order$chr, gene_order$start), ]

dir.create("/Users/julianapinto/doutorado/deconv_gastric_cancer/data/sc_reference/processed/integrated/infercnv",
           recursive = TRUE, showWarnings = FALSE)

write.table(gene_order,
            "/Users/julianapinto/doutorado/deconv_gastric_cancer/data/sc_reference/processed/integrated/infercnv/gene_order_file.tsv",
            sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)

cat("Gene order file gerado:", nrow(gene_order), "genes\n")
