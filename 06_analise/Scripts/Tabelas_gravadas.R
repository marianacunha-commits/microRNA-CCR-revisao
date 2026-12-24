# =====================================================================
# Leitura das tabelas gravadas pelos roteiros 1 a 4
# Mostra, na tela, o conteúdo de cada arquivo de resultados, na ordem das tabelas da tese,
# para comparação com os valores publicados. O único cálculo refeito aqui é o das linhas S6a e S6b.
ler <- function(arquivo) read.csv(arquivo, encoding = "UTF-8", check.names = FALSE)

# Tabela 1 (parte descritiva do conjunto principal de câncer colorretal)
print(ler("tabelas/Tabela_descritiva_CCR_principal.csv"), row.names = FALSE)

# Tabelas 2 e 6: estimativas resumidas, análises principais e de sensibilidade
r <- ler("tabelas/Resultados_metanalise.csv")
print(r[, c("Analise", "k", "Sensibilidade", "Especificidade")], row.names = FALSE, right = FALSE)
print(r[, c("Analise", "RVpositiva", "RVnegativa", "DOR", "AUC")], row.names = FALSE, right = FALSE)

# Tabelas 2 e 6: estádios I e II (modelos univariados), S6b, S12, S13 e S14
a <- ler("Analises_complementares.csv")
print(a[, c("Analise", "k", "Sensibilidade", "Especificidade")], row.names = FALSE, right = FALSE)
print(a[, c("Analise", "RVpositiva", "RVnegativa", "DOR")], row.names = FALSE, right = FALSE)

# Tabela 6, linhas S6a e S6b: os dois estudos de coorte, cada um com sua matriz 2x2
# Sensibilidade e especificidade com intervalo exato de Clopper-Pearson; razões com intervalo na escala logarítmica
banco <- ler("Banco_R_metanalise.csv")
um_estudo <- function(TP, FN, FP, TN) {
  exato <- function(x, n) c(x / n, qbeta(.025, x, n - x + 1), qbeta(.975, x + 1, n - x))
  razao <- function(r, ep) r * exp(c(0, -1.96, 1.96) * ep)
  se <- TP / (TP + FN); sp <- TN / (TN + FP)
  rbind(Sensibilidade = exato(TP, TP + FN), Especificidade = exato(TN, TN + FP),
        RVpositiva = razao(se / (1 - sp), sqrt(1/TP - 1/(TP + FN) + 1/FP - 1/(FP + TN))),
        RVnegativa = razao((1 - se) / sp, sqrt(1/FN - 1/(TP + FN) + 1/TN - 1/(FP + TN))),
        DOR = razao(TP * TN / (FP * FN), sqrt(1/TP + 1/FN + 1/FP + 1/TN)))
}
for (m in c("M07", "M26")) {
  d <- banco[banco$IDMatriz == m, ]
  cat("\n", d$Estudo, ": TP", d$TP, "FN", d$FN, "FP", d$FP, "TN", d$TN, "\n")
  r <- um_estudo(d$TP, d$FN, d$FP, d$TN)
  colnames(r) <- c("estimativa", "IC95_inferior", "IC95_superior"); print(round(r, 3))
}

# Tabela 7: heterogeneidade e intervalos de predição
print(ler("tabelas/Heterogeneidade.csv"), row.names = FALSE)

# Tabela 8: metarregressão
print(ler("tabelas/Metarregressao_preespecificada.csv"), row.names = FALSE, right = FALSE)
print(ler("tabelas/Metarregressao_exploratoria.csv"), row.names = FALSE, right = FALSE)
m <- ler("tabelas/Metarregressao_coeficientes.csv")
print(m[, 1:6], row.names = FALSE, right = FALSE)
print(m[, c(1, 7:9)], row.names = FALSE, right = FALSE)

# Seção 4.4.2: sangue e fezes em subconjuntos
e <- ler("tabelas/Especime_subconjuntos.csv")
print(e[, 1:7], row.names = FALSE, right = FALSE)
print(e[, c(1, 8:14)], row.names = FALSE, right = FALSE)

# Tabela 9: análise de influência, com a retirada de um estudo por vez
print(ler("tabelas/P12_leave_one_out.csv"), row.names = FALSE, right = FALSE)

# Tabela 10: pesos relativos no adenoma avançado
print(ler("tabelas/Pesos_adenoma_avancado.csv"), row.names = FALSE, right = FALSE)

# Tabelas 11 e 12: câncer colorretal
print(ler("tabelas/P14_pos_teste.csv"), row.names = FALSE, right = FALSE)
print(ler("tabelas/P15_consequencias_por_1000.csv"), row.names = FALSE, right = FALSE)

# Planilha do GRADE, gravada pelo roteiro 4
planilha <- "GRADE/GRADE_DTA_corrigido_24nov2026_bruto.xlsx"
aba <- function(nome) openxlsx::read.xlsx(planilha, nome)

# Tabelas 3, 11 e 12: as três condições-alvo em cada cenário
g <- aba("Efeitos por 1.000")
print(g[, c(1, 2, 4, 5)], row.names = FALSE, right = FALSE)
print(g[, c(2, 6, 7)], row.names = FALSE, right = FALSE)
print(g[, c(2, 8:11)], row.names = FALSE, right = FALSE)

# Seção 4.9: tamanho ótimo de informação e imprecisão
o <- aba("Imprecisão GRADE 37")
print(o[, c(1:6, 9)], row.names = FALSE, right = FALSE)

# Tabela 13: julgamento de cada domínio e certeza por desfecho
j <- aba("Julgamento por domínio")
print(tapply(j$Julgamento.final, list(paste(j$Pergunta, j$Desfecho, sep = ": "), j$`Domínio`), c), quote = FALSE)
cz <- aba("Certeza por desfecho")
print(cz[, 1:4], row.names = FALSE, right = FALSE)
