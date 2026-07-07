# Mapeamento Funcional e Topológico de Variantes de Exoma na COVID-19 Longa

Repositório contendo os scripts em linguagem R desenvolvidos para o projeto final da disciplina de Biologia de Sistemas, Programa de Pós-graduação Associado em Bioinformática (UFPR e UTFPR). 
O estudo investiga o panorama sistêmico das variantes de exoma associadas à COVID-19 Longa pediátrica.

## Descrição do Pipeline
O script principal executa as seguintes etapas metodológicas:
1. **Filtragem de Variantes:** Seleção de variantes genéticas de alto impacto baseadas no escore preditivo de patogenicidade REVEL (limiares $\ge$ 0.932 e $\ge$ 0.773).
2. **Método Funcional (Baseline):** Análise de Sobrerrepresentação (ORA) utilizando o pacote `clusterProfiler` frente às bases GO-BP (Gene Ontology - Biological Process), KEGG e Reactome.
3. **Medicina de Redes (Topologia):** Projeção das variantes no interactoma humano de referência (PPI) utilizando o pacote `igraph` para extração do Maior Componente Conectado (LCC / Módulo da Doença).
4. **Validação Empírica:** Randomização de nós baseada em distribuição uniforme (N=1000) para cálculo do p-valor empírico do LCC encontrado.

## Dependências (Pacotes R)
* `dplyr`
* `tidyr`
* `data.table`
* `clusterProfiler`
* `org.Hs.eg.db`
* `ReactomePA`
* `ggplot2`
* `igraph`
* `enrichplot`
* `ggraph`
* `ggplot2`

##  Autor
 Bruno Janke do Nascimento
 Doutorando em Bioinformática
 Mestre em Biociências e Biotecnologia
 Biomédico
