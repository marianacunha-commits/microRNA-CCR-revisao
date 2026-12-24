# Acurácia diagnóstica de microRNAs circulantes e fecais no câncer colorretal e no adenoma avançado: dados, códigos e documentação da revisão sistemática com metanálise

Pacote de reprodutibilidade da tese de doutorado de Mariana Paula Cunha Gonçalves, orientada pela Profa. Dra. Vivian Resende, no Programa de Pós-Graduação em Ciências Aplicadas à Cirurgia e à Oftalmologia da Faculdade de Medicina da Universidade Federal de Minas Gerais (UFMG).

Registro no PROSPERO: CRD420261451001. DOI do pacote, válido para todas as versões: https://doi.org/10.5281/zenodo.25549973. Cada versão tem também um DOI próprio, indicado no Zenodo.

*English summary. Data, code and documentation for a systematic review and meta-analysis of the diagnostic accuracy of circulating and faecal microRNAs for colorectal cancer and advanced adenoma (39 studies, 56 two-by-two tables). All meta-analytic estimates in the thesis can be reproduced by running `06_analise/executar_pacote.R`.*

## Finalidade

Permitir que um leitor independente confira a seleção dos estudos, os dados extraídos, os julgamentos de qualidade e as estimativas da metanálise. A revisão usou apenas dados agregados de estudos publicados. Não há dados individuais de participantes.

## Conteúdo

| Pasta | O que contém |
| --- | --- |
| `01_protocolo` | Dados do registro no PROSPERO e as nove emendas ao protocolo, em planilha e uma por arquivo |
| `02_busca` | Estratégias das quatro bases, registros por base, lista dos 2.432 registros únicos após a deduplicação por DOI e título e os 901 registros do PubMed |
| `03_selecao` | Os 230 relatórios selecionados para o texto completo, com a decisão de cada revisora, as 179 exclusões com motivo, a legenda dos motivos e o fluxograma PRISMA 2020 |
| `04_extracao` | Dados extraídos dos 39 estudos, as 56 matrizes 2×2, as matrizes reconstruídas com os valores publicados e recalculados, o dicionário de variáveis e as referências |
| `05_qualidade` | QUADAS-2 (julgamentos das duas revisoras, divergências e consenso), QUADAS-C dos dois estudos pareados e GRADE (certeza por desfecho e justificativas; ver "Onde estão os julgamentos do GRADE") |
| `06_analise` | Comandos comentados para conferir cada resultado (`COMANDOS_DO_R.md` e `comandos_para_conferencia.R`), registros completos de entrada e saída do R (`Registros`), dados de entrada, scripts completos, saídas de referência, `renv.lock` e `sessionInfo.txt` |
| `07_saidas` | As 15 tabelas e os 2 quadros da tese em CSV e as 9 figuras |
| `08_apendices_e_suplementos` | Apêndices A a J da tese em PDF e suplementos S1 (referências dos 39 estudos), S2 (matrizes 2×2 e rastreabilidade), S3 (comandos do R para conferência dos resultados) e S4 (registro de entradas e saídas do R) |

## Como conferir os resultados passo a passo

O arquivo [`06_analise/COMANDOS_DO_R.md`](06_analise/COMANDOS_DO_R.md) explica, em 16 passos, os comandos do R que verificam os resultados da tese. Cada passo informa o que é verificado, onde o resultado está na tese, como o cálculo funciona, o comando e a saída obtida. Para executar todos de uma vez, abra o R na pasta `06_analise` e use:

```r
source("comandos_para_conferencia.R", echo = TRUE)
```

O resultado esperado é "Conferências iguais à tese: 63 de 63". O mesmo conteúdo está em Word, no suplemento S3.

## Registro completo de entradas e saídas do R

A pasta `06_analise/Registros` traz nove arquivos de texto, gravados pelo próprio R, com todos os comandos executados (linhas iniciadas por `>` ou `+`) e todas as respostas do programa. O suplemento S4 reúne os nove registros em Word e indica, em um quadro, onde conferir cada tabela e figura da tese. Para gravá-los novamente, abra o R na pasta `06_analise` e use:

```r
source("refazer_registros.R")
```

## Como reproduzir as análises completas

1. Instale o R 4.6.2 (versão usada na tese). Os pacotes e as versões estão em `06_analise/renv.lock`; os principais são mada 0.5.12, metafor 5.2.1 e lme4.
2. Abra o R na pasta `06_analise` e execute `source("executar_pacote.R")`, ou rode `Rscript executar_pacote.R` no terminal, dentro dessa pasta.
3. O roteiro executa os sete scripts, grava as saídas em `06_analise/Saidas` e compara cada uma com as saídas usadas na tese. O resultado esperado é "Itens idênticos: 25 de 25".

As simulações que geram os intervalos de confiança usam 20.000 extrações com semente fixa, `set.seed(2026)`, declarada nos scripts e nos comandos de conferência. Por isso, os números se repetem a cada execução.

O script do fluxograma PRISMA usa um dispositivo gráfico próprio do macOS (`quartz`) para gerar o PDF. Em Windows ou Linux, esse item e a comparação dos arquivos de imagem podem não ficar idênticos; as estimativas não dependem dele.

## Ordem de execução e correspondência com a tese

| Ordem | Script | O que gera na tese |
| --- | --- | --- |
| 1 | `Analise_metanalise_miRNA_CCR.R` | Modelo bivariado de Reitsma: Tabelas 2, 6, 7, 8, 9 e 10; descrição do conjunto principal de câncer colorretal (Tabela 1) e probabilidades pós-teste |
| 2 | `Figuras_publicacao.R` | Figuras 3, 4, 7, 8 e 9 |
| 3 | `Analises_complementares.R` | Estádios I e II e análises de sensibilidade com modelos univariados (Tabelas 2 e 6) |
| 4 | `GRADE_DTA.R` | Tabelas 3, 11, 12 e 13 |
| 5 | `Figuras_QUADAS2.R` | Figuras 2 e 6 |
| 6 | `Fluxograma_PRISMA_2020.R` | Figura 1 |
| 7 | `Metarregressao_coeficientes_e_especime.R` | Coeficientes da Tabela 8 e comparação entre sangue e fezes em subconjuntos |
| 8 | `Tabelas_gravadas.R` | Leitura das tabelas gravadas, na ordem da tese, e cálculo das linhas S6a e S6b da Tabela 6 |
| 9 | `Conferencia_das_saidas.R` | Comparação das saídas com as usadas na tese e versões dos pacotes |

Os scripts 1 a 7 são executados por `executar_pacote.R`; os nove, por `refazer_registros.R`.

A Tabela 4 vem dos dados extraídos, a Tabela 5, das matrizes 2×2, a Tabela 14, do registro de buscas e a Tabela 15, da conferência no miRBase. A Figura 5 é um esquema conceitual.

## Onde está cada apêndice em formato aberto

| Apêndice da tese | Arquivos |
| --- | --- |
| A. Características dos estudos | `07_saidas/tabelas/tabela_04.csv` |
| B. Matrizes 2×2 | `07_saidas/tabelas/tabela_05.csv` e `04_extracao` |
| C. Risco de viés | `05_qualidade` e `07_saidas/figuras/figura_6_quadas2_por_estudo.png` |
| D. Estimativas da metanálise | `07_saidas/tabelas`, tabelas 6 a 10 |
| E. Forest plots e teste de Deeks | `07_saidas/figuras`, figuras 7 a 9 |
| F. Probabilidade pós-teste | `07_saidas/tabelas`, tabelas 11 e 12 |
| G. Certeza da evidência | `05_qualidade` e `07_saidas/tabelas`, tabela 13 |
| H. Emendas ao protocolo | `01_protocolo` |
| I. Estratégias de busca | `02_busca` |
| J. Nomenclatura dos microRNAs | `07_saidas/tabelas/tabela_15.csv` |

No PDF dos apêndices, os números sobrescritos remetem à lista de referências da tese.

## Onde estão os julgamentos do GRADE

Os 60 julgamentos por domínio e desfecho, com o racional de cada um, estão na aba "Julgamento por domínio" de `06_analise/Referencia/GRADE/GRADE_DTA_corrigido_24nov2026_bruto.xlsx`, saída do script `GRADE_DTA.R`.

O arquivo de entrada, `06_analise/Dados/GRADE_DTA_consenso_final_17nov2026.xlsx`, registra o consenso de 17/11/2026, quando o conjunto principal tinha 27 estudos de câncer colorretal e 7 de adenoma avançado. As análises finais têm 28 e 8, e o script atualiza as estimativas e os julgamentos. Parte dos textos de racional conserva a indicação "k = 27" do consenso original. A aba "Parecer independente V.R." mantém as anotações de acompanhamento daquela data.

## Nomenclatura dos microRNAs

Os arquivos de extração conservam os nomes usados nos artigos originais. Na tese, os nomes seguem o miRBase, versão 23.1. A correspondência entre o nome original, o nome atual e o número de acesso está em `07_saidas/tabelas/tabela_15.csv`.

## O que não foi depositado e por quê

Os textos integrais dos 39 artigos e o material suplementar de terceiros estão protegidos por direitos autorais; as referências completas e os identificadores estão em `04_extracao/referencias_39_estudos.csv`. As exportações brutas do Embase, do Scopus e da Web of Science, com resumos, seguem as licenças das bases e não podem ser redistribuídas; a lista dos registros únicos foi depositada sem os resumos. O registro de ações do Rayyan contém os e-mails das revisoras e foi excluído. Também não constam a lista individual dos 2.190 registros excluídos na leitura de títulos e resumos, cujo total está no fluxograma, e as anotações internas do banco de extração.

## Verificação de integridade

O arquivo `MANIFEST.sha256` traz o resumo SHA-256 de cada arquivo. Para conferir, no terminal e dentro da pasta do pacote:

```bash
shasum -a 256 -c MANIFEST.sha256
```

## Versões

- 1.0.2: inclusão do registro completo de entradas e saídas do R (pasta `06_analise/Registros`, script `refazer_registros.R` e suplemento S4) e do cálculo da linha S6a da Tabela 6, que não aparecia em nenhum script; atualização dos apêndices, dos suplementos S1 e S2, das tabelas em CSV e da Figura 5 conforme a versão atual da tese (numeração das referências, seções citadas na Tabela 15 e o termo microRNA por extenso); correção de uma remissão no suplemento S3 e do rótulo de região do estudo DENEB em `04_extracao/matrizes_2x2_56.csv` (Ásia, como nas análises e na tese). Nenhuma matriz, estimativa ou resultado mudou.
- 1.0.1: correções de documentação. Definição das colunas de `matrizes_reconstruidas.csv` no dicionário; inclusão da revista e retirada da coluna vazia do PMID nos arquivos de `03_selecao`; indicação da semente, dos julgamentos do GRADE e do DOI neste README; retirada, na aba Contagens do suplemento S2, do total de referências da tese, que estava desatualizado. Nenhum dado extraído, código ou resultado mudou.
- 1.0.0: primeira versão pública.

## Licença, citação e contato

Dados e documentação: CC BY 4.0. Códigos: MIT. Ver `LICENSE`. Para citar, use `CITATION.cff`. Para dúvidas ou correções, abra uma questão (issue) neste repositório.
