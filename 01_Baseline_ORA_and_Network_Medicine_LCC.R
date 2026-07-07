# ==============================================================================
# PROJETO AVALIATIVO - BIOLOGIA DE SISTEMAS
# Pipeline Completa: Da Filtragem de Variantes à Medicina de Redes
# Análise de Sobrerrepresentação - ORA
# Bruno Janke do Nascimento
# ==============================================================================

# ------------------------------------------------------------------------------
# ETAPA 0: Carregar Pacotes
# ------------------------------------------------------------------------------
library(dplyr)
library(tidyr)
library(data.table)
library(clusterProfiler)
library(org.Hs.eg.db)
library(ReactomePA)
library(ggplot2)
library(igraph)
library(enrichplot)
library(ggraph)
library(ggplot2)

# ------------------------------------------------------------------------------
# ETAPA 1: Leitura do Dataset de Chamada e Filtragem de Variantes de Risco
# ------------------------------------------------------------------------------
dataset_bruto <- data.table::fread("/home/bruno.nascimento/storage/COVID-19/COVID-Longa/COVID-19_MILD_SEVERE_LONG_MISC_Annovar_clinvarUpdate.hg38_multianno.CEGHFilter_high_confidence.txt") # Ajuste o caminho

# Definição das colunas de frequência populacional
gnomad_pop_cols <- c("gnomad41_genome_AF_afr", "gnomad41_genome_AF_ami", "gnomad41_genome_AF_amr", 
                     "gnomad41_genome_AF_asj", "gnomad41_genome_AF_eas", "gnomad41_genome_AF_fin", 
                     "gnomad41_genome_AF_mid", "gnomad41_genome_AF_nfe", "gnomad41_genome_AF_remaining", 
                     "gnomad41_genome_AF_sas")
g1000_pop_cols <- c("1000g2015aug_all")
abraom_col <- "abraom_freq"
all_freq_cols <- c(gnomad_pop_cols, g1000_pop_cols, abraom_col)

# Parâmetros de Filtro
consequencias_funcionais <- c("nonsynonymous_SNV", "stopgain", "stoploss", "startloss", 
                              "frameshift_deletion", "frameshift_insertion", 
                              "nonframeshift_deletion", "nonframeshift_insertion", "splicing")
revel_cutoff <- 0.773 # Provavelmente patogênico
# revel_cutoff <- 0.932 # Patogênico
freq_cutoff <- 0.05

variantes_de_risco <- dataset_bruto %>%
  mutate(
    REVEL = as.numeric(na_if(REVEL, ".")),
    across(all_of(all_freq_cols), ~ as.numeric(na_if(.x, ".")), .names = "{.col}_num")
  ) %>%
  # Filtro 1: Consequência Funcional
  filter(PredictedFunc.refGene %in% consequencias_funcionais) %>%
  # Filtro 2: Patogenicidade (REVEL alto OU ClinVar Patogênico)
  filter((!is.na(REVEL) & REVEL >= revel_cutoff) | CLNSIG == "Pathogenic") %>%
  # Filtro 3: Frequência Menor que 5% em todas as bases
  filter(if_all(ends_with("_num"), ~ is.na(.) | . < freq_cutoff)) %>%
  mutate(variant_id = paste0(Chr, ":", Start, "-", End, "_", Ref, "/", Alt))

# ------------------------------------------------------------------------------
# ETAPA 2: Extração de Genes para a Coorte Alvo (COVID Longa)
# ------------------------------------------------------------------------------
# Identificar os pacientes do grupo alvo
colunas_alvo <- colnames(variantes_de_risco)[grepl("^LONG-COVID_", colnames(variantes_de_risco))]

# Filtrar apenas genes que têm a variante mutada (diferente de 0/0 e ./.) em pelo menos 1 paciente alvo
genes_alvo_brutos <- variantes_de_risco %>%
  filter(if_any(all_of(colunas_alvo), ~ !grepl("^0/0", .x) & !grepl("^\\./\\.", .x) & !is.na(.x))) %>%
  pull(Gene.refGene) %>%
  na.omit() %>%
  strsplit(split = ";") %>%
  unlist() %>%
  unique()

cat("Total de genes mutados na coorte:", length(genes_alvo_brutos), "\n")

# ------------------------------------------------------------------------------
# ETAPA 3: Definição do Universo de Genes (Background)
# ------------------------------------------------------------------------------
universo_bruto <- unique(dataset_bruto$Gene.refGene)
universo_genes_separados <- unlist(strsplit(na.omit(universo_bruto), ";"))
universo_entrez_ids <- bitr(unique(universo_genes_separados), fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db)$ENTREZID

# ------------------------------------------------------------------------------
# ETAPA 4: Função ORA (GO, KEGG e Reactome)
# ------------------------------------------------------------------------------
executar_pipeline_ora <- function(lista_genes_symbol, nome_grupo, qval_cutoff = 0.05) {
  cat("\nIniciando ORA para:", nome_grupo, "\n")
  
  gene_ids <- bitr(lista_genes_symbol, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db)
  lista_entrez <- gene_ids$ENTREZID
  
  if(length(lista_entrez) == 0) return(NULL)
  
  # 1. Gene Ontology (BP)
  ora_go <- enrichGO(gene = lista_entrez, universe = universo_entrez_ids, 
                     OrgDb = org.Hs.eg.db, ont = "BP", pAdjustMethod = "BH", 
                     qvalueCutoff = qval_cutoff, readable = TRUE)
  #if (!is.null(ora_go) && nrow(as.data.frame(ora_go)) > 0) {
    #p_go <- dotplot(ora_go, showCategory = 15, title = paste("GO (BP) -", nome_grupo))
    #print(p_go)
    #ggsave(paste0("dotplot_GO_0932_", nome_grupo, ".png"), plot = p_go, width = 10, height = 8, bg = "white")
  #}
  
  # 2. KEGG
  ora_kegg <- enrichKEGG(gene = lista_entrez, universe = universo_entrez_ids, 
                         organism = 'hsa', pAdjustMethod = "BH", qvalueCutoff = qval_cutoff)
  #if (!is.null(ora_kegg) && nrow(as.data.frame(ora_kegg)) > 0) {
    #ora_kegg <- setReadable(ora_kegg, OrgDb = org.Hs.eg.db, keyType = "ENTREZID")
    #p_kegg <- dotplot(ora_kegg, showCategory = 15, title = paste("KEGG -", nome_grupo))
    #print(p_kegg)
    #ggsave(paste0("dotplot_KEGG_0932_", nome_grupo, ".png"), plot = p_kegg, width = 10, height = 8, bg = "white")
  #}
  
  # 3. Reactome
  ora_reactome <- enrichPathway(gene = lista_entrez, universe = universo_entrez_ids, 
                                organism = "human", pAdjustMethod = "BH", qvalueCutoff = qval_cutoff)
  #if (!is.null(ora_reactome) && nrow(as.data.frame(ora_reactome)) > 0) {
    #ora_reactome <- setReadable(ora_reactome, OrgDb = org.Hs.eg.db, keyType = "ENTREZID")
    #p_react <- dotplot(ora_reactome, showCategory = 15, title = paste("Reactome -", nome_grupo))
    #print(p_react)
    #ggsave(paste0("dotplot_Reactome_0932_", nome_grupo, ".png"), plot = p_react, width = 10, height = 8, bg = "white")
  #}
  
  return(list(GO = ora_go, KEGG = ora_kegg, Reactome = ora_reactome))
}

# ------------------------------------------------------------------------------
# ETAPA 5: ORA Baseline (Sem Redes)
# ------------------------------------------------------------------------------
resultados_baseline <- executar_pipeline_ora(genes_alvo_brutos, "Longa_Baseline", qval_cutoff = 0.05)

# ------------------------------------------------------------------------------
# ETAPA 6: Medicina de Redes (Módulo da Doença e LCC)
# ------------------------------------------------------------------------------
# 6.0 Carregar a Rede (Arestas) e o Dicionário (Nós)
ppi_edges <- data.table::fread("DatasetS2.csv") 
ppi_nodes <- data.table::fread("interactome_2019_merged_protAnnots.csv")

# Construir a rede matemática
gPPI <- graph_from_data_frame(d = ppi_edges, directed = FALSE) %>% igraph::simplify()

# Filtrar o dicionário para encontrar os IDs numéricos dos genes
genes_alvo_df <- ppi_nodes %>% 
  dplyr::filter(Symbol %in% genes_alvo_brutos)

# Extrair os números como texto (o igraph trata nomes de nós como texto)
genes_alvo_ids <- as.character(genes_alvo_df$GeneID)

# 6.1 Filtrar na rede usando os IDs Numéricos
genes_na_rede <- V(gPPI)$name[V(gPPI)$name %in% genes_alvo_ids]
cat("Genes encontrados na rede:", length(genes_na_rede), "\n")

# 6.2 Extrair o Maior Componente Conectado (LCC)
subgrafo_doenca <- induced_subgraph(gPPI, vids = genes_na_rede)
componentes <- igraph::components(subgrafo_doenca)
lcc_id <- which.max(componentes$csize)
genes_LCC <- V(subgrafo_doenca)$name[componentes$membership == lcc_id]

cat("Tamanho do Módulo da Doença (LCC):", length(genes_LCC), "genes.\n")

# 6.3 Teste Estatístico (Empirical P-value)
num_permutacoes <- 1000
lcc_random_sizes <- numeric(num_permutacoes)

set.seed(42)
for(i in 1:num_permutacoes) {
  genes_aleatorios <- sample(V(gPPI)$name, length(genes_na_rede))
  comp_random <- igraph::components(induced_subgraph(gPPI, vids = genes_aleatorios))
  lcc_random_sizes[i] <- max(comp_random$csize)
}

z_score <- (length(genes_LCC) - mean(lcc_random_sizes)) / sd(lcc_random_sizes)
p_valor <- sum(lcc_random_sizes >= length(genes_LCC)) / num_permutacoes

cat("Estatística do LCC -> Z-score:", round(z_score, 2), "| P-valor:", p_valor, "\n")

# 6.4 ORA Filtrada pela Rede (Apenas genes fortemente conectados)
if(p_valor < 0.05) {
  cat("Módulo da Doença é significativo! Executando ORA no LCC...\n")
  resultados_network <- executar_pipeline_ora(genes_LCC, "Longa_Network_LCC", qval_cutoff = 0.05)
} else {
  cat("O Módulo da Doença não foi significativo. Abordagem de rede não aplicável para este set.\n")
}

# Plotar o Histograma da Distribuição Nula para o Relatório
png("Histograma_LCC_Randomizacao_REVEL0932.png", width = 8, height = 6, units = "in", res = 300)
hist(lcc_random_sizes, breaks = 30, col = "#d8b3c3", border = "white",
     main = "Distribuição Nula do LCC - REVEL 0.932 (N = 1000 randomizações)",
     xlab = "Tamanho do LCC", ylab = "Frequência")
abline(v = length(genes_LCC), col = "red", lwd = 3, lty = 2)
text(length(genes_LCC) + 2, max(table(cut(lcc_random_sizes, breaks=30))) * 0.9, 
     paste("LCC Observado =", length(genes_LCC), "\np-valor =", p_valor), 
     col = "red", pos = 4)
dev.off()

# ------------------------------------------------------------------------------
# ETAPA 7: Plotando Resutlados
# ------------------------------------------------------------------------------
# Visualização do Baseline (Vias Biológicas)

# Extraindo o resultado de GO do objeto Baseline
ora_go <- resultados_baseline$GO

# 1.1 Cnetplot (Rede Gene-Via)
# Layout "kk" (Kamada-Kawai) para compactar a rede e deixá-la mais legível
p_cnet <- cnetplot(ora_go, showCategory = 5, node_label = "all", layout = "kk")

png("Rede_Cnetplot_Longa_GO_Baseline_0932.png", width = 10, height = 8, units = "in", res = 300)
print(p_cnet)
dev.off()

# 1.2 Emapplot (Rede de Vias)
ora_go_sim <- pairwise_termsim(ora_go)
p_emap <- emapplot(ora_go_sim, showCategory = 15, color = "qvalue", layout = "nicely")

png("Rede_Emapplot_Longa_GO_Baseline_0932.png", width = 10, height = 8, units = "in", res = 300)
print(p_emap)
dev.off()

# Visualização do Interactoma e do LCC (Módulo da Doença)
V(subgrafo_doenca)$color <- ifelse(V(subgrafo_doenca)$name %in% genes_LCC, "tomato", "grey80")
V(subgrafo_doenca)$size <- ifelse(V(subgrafo_doenca)$name %in% genes_LCC, 5, 3)

plot_modulo <- ggraph(subgrafo_doenca, layout = "fr") +
  geom_edge_link(alpha = 0.5, color = "grey70") +
  geom_node_point(aes(color = I(color), size = I(size))) +
  theme_graph(background = "white") +
  labs(
    title = "Interactoma da COVID Longa (REVEL 0.932)",
    subtitle = paste("Nós vermelhos = LCC (", length(genes_LCC), "genes) | Nós cinzas = Não conectados ao LCC")
  )

png("Visualizacao_Modulo_Doenca_COVIDLonga_0932.png", width = 10, height = 10, units = "in", res = 300)
print(plot_modulo)
dev.off()

# Gephi
write_graph(subgrafo_doenca, "Rede_COVIDLonga_0932_Exportacao_Gephi.graphml", format = "graphml")

# ==============================================================================
# Cnetplots Adicionais: KEGG e Reactome
# ==============================================================================
ora_kegg <- resultados_baseline$KEGG
ora_reactome <- resultados_baseline$Reactome

# 1. Cnetplot do KEGG
if (!is.null(ora_kegg) && nrow(as.data.frame(ora_kegg)) > 0) {
   ora_kegg_nomes <- setReadable(ora_kegg, OrgDb = org.Hs.eg.db, keyType = "ENTREZID")
   p_cnet_kegg <- cnetplot(ora_kegg_nomes, showCategory = 5, node_label = "all", layout = "kk")
   png("Rede_Cnetplot_Longa_KEGG_Baseline_0773.png", width = 10, height = 8, units = "in", res = 300)
   print(p_cnet_kegg)
   dev.off()
}

# 2. Cnetplot do Reactome
if (!is.null(ora_reactome) && nrow(as.data.frame(ora_reactome)) > 0) {
  ora_reactome_nomes <- setReadable(ora_reactome, OrgDb = org.Hs.eg.db, keyType = "ENTREZID")
  p_cnet_reactome <- cnetplot(ora_reactome_nomes, showCategory = 5, node_label = "all", layout = "kk")
  png("Rede_Cnetplot_Longa_Reactome_Baseline_0773.png", width = 10, height = 8, units = "in", res = 300)
  print(p_cnet_reactome)
  dev.off()
}
