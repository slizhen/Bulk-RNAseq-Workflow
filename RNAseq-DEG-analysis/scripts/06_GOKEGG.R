options(timeout = 600)

library(clusterProfiler)
library(org.Mm.eg.db)
library(enrichplot)
library(ggplot2)

deg <- read.csv("DESeq2_results.csv", row.names = 1)


deg <- deg[!is.na(deg$padj), ]

  gene_map <- bitr(
  rownames(deg),
  fromType = "ENSEMBL",
  toType = "ENTREZID",
  OrgDb = org.Mm.eg.db
)

deg2 <- merge(deg, gene_map,
              by.x = "row.names",
              by.y = "ENSEMBL")

geneList <- deg2$log2FoldChange
names(geneList) <- deg2$ENTREZID


deg_up <- deg[deg$padj < 0.05 & deg$log2FoldChange > 1, ]
deg_down <- deg[deg$padj < 0.05 & deg$log2FoldChange < -1, ]
deg_all <- deg[deg$padj < 0.05 & abs(deg$log2FoldChange) > 1, ]


gene_up <- rownames(deg_up)
gene_down <- rownames(deg_down)
gene_all <- rownames(deg_all)


gene_up <- sub("\\..*", "", gene_up)
gene_down <- sub("\\..*", "", gene_down)
gene_all <- sub("\\..*", "", gene_all)


up_entrez <- bitr(gene_up,
                  fromType = "ENSEMBL",
                  toType = "ENTREZID",
                  OrgDb = org.Mm.eg.db)

down_entrez <- bitr(gene_down,
                    fromType = "ENSEMBL",
                    toType = "ENTREZID",
                    OrgDb = org.Mm.eg.db)

all_entrez <- bitr(gene_all,
                    fromType = "ENSEMBL",
                    toType = "ENTREZID",
                    OrgDb = org.Mm.eg.db)


#  GO analysis

ego_up <- enrichGO(
  gene = up_entrez$ENTREZID,
  OrgDb = org.Mm.eg.db,
  keyType = "ENTREZID",
  ont = "BP",
  pAdjustMethod = "BH",
  pvalueCutoff = 0.05,
  qvalueCutoff = 0.2
)

ego_down <- enrichGO(
  gene = down_entrez$ENTREZID,
  OrgDb = org.Mm.eg.db,
  keyType = "ENTREZID",
  ont = "BP",
  pAdjustMethod = "BH",
  pvalueCutoff = 0.05,
  qvalueCutoff = 0.2
)

ego_all <- enrichGO(
  gene = all_entrez$ENTREZID,
  OrgDb = org.Mm.eg.db,
  keyType = "ENTREZID",
  ont = "BP",
  pAdjustMethod = "BH",
  pvalueCutoff = 0.05,
  qvalueCutoff = 0.2
)

saveRDS(ego_up, "ego_up.rds")
saveRDS(ego_down, "ego_down.rds")
saveRDS(ego_all, "ego_all.rds")

#  KEGG analysis

ekegg_up <- enrichKEGG(
  gene = up_entrez$ENTREZID,
  organism = "mmu",
  pvalueCutoff = 0.05
)

ekegg_down <- enrichKEGG(
  gene = down_entrez$ENTREZID,
  organism = "mmu",
  pvalueCutoff = 0.05
)

ekegg_all <- enrichKEGG(
  gene = all_entrez$ENTREZID,
  organism = "mmu",
  pvalueCutoff = 0.05
)

saveRDS(ekegg_up, "ekegg_up.rds")
saveRDS(ekegg_down, "ekegg_down.rds")
saveRDS(ekegg_all, "ekegg_all.rds")

#  visualization GO

p1 <- dotplot(ego_up, showCategory = 20) + ggtitle("GO BP - Upregulated")
p2 <- dotplot(ego_down, showCategory = 20) + ggtitle("GO BP - Downregulated")
p3 <- dotplot(ego_all, showCategory = 20) + ggtitle("GO BP - All")

ggsave("GO_up.png", p1, width = 8, height = 6, dpi = 300)
ggsave("GO_down.png", p2, width = 8, height = 6, dpi = 300)
ggsave("GO_all.png", p3, width = 8, height = 6, dpi = 300)

ggsave("GO_up.pdf", p1, width = 8, height = 6)
ggsave("GO_down.pdf", p2, width = 8, height = 6)
ggsave("GO_all.pdf", p3, width = 8, height = 6, dpi = 300)

#  visualization KEGG

k1 <- dotplot(ekegg_up, showCategory = 20) + ggtitle("KEGG - Upregulated")
k2 <- dotplot(ekegg_down, showCategory = 20) + ggtitle("KEGG - Downregulated")
k3 <- dotplot(ekegg_all, showCategory = 20) + ggtitle("KEGG - All")

ggsave("KEGG_up.png", k1, width = 8, height = 6, dpi = 300)
ggsave("KEGG_down.png", k2, width = 8, height = 6, dpi = 300)
ggsave("KEGG_all.png", k3, width = 8, height = 6, dpi = 300)

ggsave("KEGG_up.pdf", k1, width = 8, height = 6)
ggsave("KEGG_down.pdf", k2, width = 8, height = 6)
ggsave("KEGG_all.pdf", k3, width = 8, height = 6)

#   GO network

ego_up <- setReadable(ego_up, OrgDb = org.Mm.eg.db, keyType = "ENTREZID")
ego_down <- setReadable(ego_down, OrgDb = org.Mm.eg.db, keyType = "ENTREZID")
ego_all <- setReadable(ego_all, OrgDb = org.Mm.eg.db, keyType = "ENTREZID")

p_cnet_go_up <- cnetplot(ego_up,
                         showCategory = 5,
                         foldChange = geneList,
                         )

p_cnet_go_down <- cnetplot(ego_down,
                           showCategory = 5,
                           foldChange = geneList,
                          )
p_cnet_go_all <- cnetplot(ego_all,
                           showCategory = 5,
                           foldChange = geneList,
                          )

ggsave("GO_network_up.png", p_cnet_go_up, dpi=300, width=10, height=8, bg = "white")
ggsave("GO_network_down.png", p_cnet_go_down, dpi=300, width=10, height=8,bg = "white")
ggsave("GO_network_all.png", p_cnet_go_all, dpi=300, width=10, height=8, bg = "white")

#  KEGG network

ekegg_up <- setReadable(ekegg_up, OrgDb = org.Mm.eg.db, keyType = "ENTREZID")
ekegg_down <- setReadable(ekegg_down, OrgDb = org.Mm.eg.db, keyType = "ENTREZID")
ekegg_all <- setReadable(ekegg_all, OrgDb = org.Mm.eg.db, keyType = "ENTREZID")

p_cnet_kegg_up <- cnetplot(ekegg_up,
                           showCategory = 5,
                           foldChange = geneList,
                          )

p_cnet_kegg_down <- cnetplot(ekegg_down,
                             showCategory = 5,
                             foldChange = geneList,
                             )
p_cnet_kegg_all <- cnetplot(ekegg_all,
                             showCategory = 5,
                             foldChange = geneList
                            )

ggsave("KEGG_network_up.png", p_cnet_kegg_up, dpi=300, width=10, height=8, bg = "white")
ggsave("KEGG_network_down.png", p_cnet_kegg_down, dpi=300, width=10, height=8, bg = "white")
ggsave("KEGG_network_all.png", p_cnet_kegg_all, dpi=300, width=10, height=8, bg = "white")

#  save tables

write.csv(as.data.frame(ego_up), "GO_up.csv", row.names = FALSE)
write.csv(as.data.frame(ego_down), "GO_down.csv", row.names = FALSE)
write.csv(as.data.frame(ego_all), "GO_all.csv", row.names = FALSE)

write.csv(as.data.frame(ekegg_up), "KEGG_up.csv", row.names = FALSE)
write.csv(as.data.frame(ekegg_down), "KEGG_down.csv", row.names = FALSE)
write.csv(as.data.frame(ekegg_all), "KEGG_all.csv", row.names = FALSE)
