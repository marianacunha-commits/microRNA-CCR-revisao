# =====================================================================
# Metanálise de acurácia diagnóstica — miRNAs no sangue e nas fezes
# para câncer colorretal (CCR) e adenoma avançado
#
# Arquivo de dados: Banco_R_metanalise.csv (mesma pasta deste script)
#   1 linha = 1 matriz 2x2 (56 matrizes de 39 estudos; IDMatriz M01–M56 = Rastreabilidade_matrizes_QUADAS2.xlsx)
#   Conjunto principal: CCR 28 | adenoma avançado 8 | CCR estádio I e II 5
#   24/11/2026: inclusão do estudo DENEB (M55, M56) e matrizes de Wang 2025 (M26, M46) restritas aos controles sem achados à colonoscopia.
#   16/11/2026: M12 e M23 corrigidas pelo IC95% publicado nos artigos; SemSobreposicao preenchida em todas as matrizes; S7 sem sobreposição.
#   Os 4 estudos com somente AUC foram excluídos por não permitirem a matriz 2x2 (critério do protocolo).
# =====================================================================

if (!isTRUE(l10n_info()[["UTF-8"]])) stop("Abra o R/RStudio com codificação UTF-8 (padrão no Mac e no Windows com R >= 4.2).")
for (p in c("mada", "MASS")) if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
library(mada)
dir.create("tabelas", showWarnings = FALSE); dir.create("figuras", showWarnings = FALSE)
dir.create("figuras/diagnosticos mada", showWarnings = FALSE)  # gráficos-padrão do mada (conferência interna; figuras da tese: Figuras_publicacao.R)

banco <- read.csv("Banco_R_metanalise.csv", encoding = "UTF-8", stringsAsFactors = FALSE)
X <- c("TP", "FN", "FP", "TN")
banco$RegiaoAsia <- ifelse(banco$Regiao == "Ásia", "Ásia", "Fora da Ásia")  # P8: Ásia x fora da Ásia

ccr_p   <- subset(banco, Analise == "CCR" & Conjunto == "Principal")
ccr     <- subset(banco, Analise == "CCR")
aa_p    <- subset(banco, Analise == "Adenoma avançado" & Conjunto == "Principal")
inicial <- subset(banco, Analise == "CCR estádio I e II")
cat("CCR principal:", nrow(ccr_p), "| CCR + sensibilidade:", nrow(ccr),
    "| adenoma avançado:", nrow(aa_p), "| estádio I e II:", nrow(inicial), "\n")

# ---------------------------------------------------------------------
# Descritivas do conjunto principal de CCR
# ---------------------------------------------------------------------
soma <- function(v) sum(v, na.rm = TRUE)
tab_desc <- data.frame(
  Variavel = c("Estudos", "Sangue", "Fezes", "Caso-controle", "Coorte", "Ásia", "Validação independente",
               "Doentes (soma)", "Controles (soma)", "% masculino nos doentes", "% masculino nos controles",
               "Mediana do % de estádio I e II", "Mediana do % de reto"),
  Valor = c(nrow(ccr_p), sum(ccr_p$Especime == "Sangue"), sum(ccr_p$Especime == "Fezes"),
            sum(ccr_p$Desenho == "Caso-controle"), sum(ccr_p$Desenho == "Coorte"), sum(ccr_p$Regiao == "Ásia"),
            sum(ccr_p$ValidacaoIndependente == "Sim"),
            soma(ccr_p$TP + ccr_p$FN), soma(ccr_p$FP + ccr_p$TN),
            round(100 * soma(ccr_p$DoentesMasculino) / (soma(ccr_p$DoentesMasculino) + soma(ccr_p$DoentesFeminino)), 1),
            round(100 * soma(ccr_p$ControlesMasculino) / (soma(ccr_p$ControlesMasculino) + soma(ccr_p$ControlesFeminino)), 1),
            median(ccr_p$PctEstadioInicial, na.rm = TRUE), median(ccr_p$PctReto, na.rm = TRUE)))
write.csv(tab_desc, "tabelas/Tabela_descritiva_CCR_principal.csv", row.names = FALSE, fileEncoding = "UTF-8"); print(tab_desc)

# ---------------------------------------------------------------------
# Funções
# ---------------------------------------------------------------------
resumo <- function(dat, rotulo) {
  if (nrow(dat) < 4) { cat(rotulo, ": menos de 4 estudos — não estimável\n")
    return(data.frame(Analise = rotulo, k = nrow(dat), Sensibilidade = "não estimável (k < 4)", Especificidade = NA,
                      RVpositiva = NA, RVnegativa = NA, DOR = NA, AUC = NA)) }
  fit <- reitsma(dat[, X], correction.control = "single")
  mu <- coef(fit); V <- vcov(fit); set.seed(2026); sim <- MASS::mvrnorm(20000, mu, V)
  se <- plogis(sim[, 1]); sp <- 1 - plogis(sim[, 2]); q <- function(x) quantile(x, c(.025, .975))
  Se <- plogis(mu[1]); Sp <- 1 - plogis(mu[2])
  cS <- plogis(mu[1] + c(-1, 1) * 1.96 * sqrt(V[1, 1])); cF <- plogis(mu[2] + c(-1, 1) * 1.96 * sqrt(V[2, 2]))
  out <- data.frame(Analise = rotulo, k = nrow(dat),
    Sensibilidade = sprintf("%.3f (%.3f a %.3f)", Se, cS[1], cS[2]),
    Especificidade = sprintf("%.3f (%.3f a %.3f)", Sp, 1 - cF[2], 1 - cF[1]),
    RVpositiva = sprintf("%.2f (%.2f a %.2f)", Se / (1 - Sp), q(se / (1 - sp))[1], q(se / (1 - sp))[2]),
    RVnegativa = sprintf("%.3f (%.3f a %.3f)", (1 - Se) / Sp, q((1 - se) / sp)[1], q((1 - se) / sp)[2]),
    DOR = sprintf("%.1f (%.1f a %.1f)", (Se / (1 - Se)) / ((1 - Sp) / Sp),
                  q((se / (1 - se)) / ((1 - sp) / sp))[1], q((se / (1 - se)) / ((1 - sp) / sp))[2]),
    AUC = sprintf("%.3f", AUC(fit)$AUC))
  attr(out, "fit") <- fit; out
}
metarregressao <- function(dat, var, rotulo = var) {
  d <- dat[!is.na(dat[[var]]) & dat[[var]] != "", ]
  d$cov <- if (is.numeric(d[[var]])) d[[var]] / 10 else factor(d[[var]])
  if (!is.numeric(d$cov) && (nlevels(d$cov) < 2 || min(table(d$cov)) < 3)) {
    cat("\n", rotulo, ": categoria com menos de 3 estudos — não estimável\n")
    return(data.frame(Covariavel = paste(rotulo, "— não estimável (categoria com < 3 estudos)"), k = nrow(d),
                      QuiQuadrado = NA, gl = NA, p = NA)) }
  f  <- reitsma(d[, c(X, "cov")], formula = cbind(tsens, tfpr) ~ cov, correction.control = "single")
  f1 <- reitsma(d[, c(X, "cov")], formula = cbind(tsens, tfpr) ~ cov, method = "ml", correction.control = "single")
  f0 <- reitsma(d[, c(X, "cov")], formula = cbind(tsens, tfpr) ~ 1,   method = "ml", correction.control = "single")
  lr <- 2 * (as.numeric(logLik(f1)) - as.numeric(logLik(f0))); gl <- length(coef(f1)) - length(coef(f0))
  cat("\n==== Metarregressão:", rotulo, "(k =", nrow(d), ") ====\n"); print(summary(f)$coefficients)
  data.frame(Covariavel = rotulo, k = nrow(d), QuiQuadrado = round(lr, 2), gl = gl,
             p = signif(pchisq(lr, gl, lower.tail = FALSE), 3))
}
forest_par <- function(dat, arq, tit) {
  png(arq, width = 2400, height = 300 + 75 * nrow(dat), res = 300); par(mfrow = c(1, 2))
  m <- madad(dat[, X], names = dat$Estudo)
  forest(m, type = "sens", main = paste("Sensibilidade —", tit)); forest(m, type = "spec", main = paste("Especificidade —", tit)); dev.off()
}

# ---------------------------------------------------------------------
# P1 — CCR (principal)
# ---------------------------------------------------------------------
P1 <- resumo(ccr_p, "P1 CCR x controles"); fit_P1 <- attr(P1, "fit"); print(summary(fit_P1))
forest_par(ccr_p, "figuras/diagnosticos mada/P1_forest_CCR.png", "CCR")
png("figuras/diagnosticos mada/P1_SROC_CCR.png", width = 2000, height = 2000, res = 300)
plot(fit_P1, sroclwd = 2, predict = TRUE, main = "SROC — CCR")
points(ccr_p$FP / (ccr_p$FP + ccr_p$TN), ccr_p$TP / (ccr_p$TP + ccr_p$FN), pch = ifelse(ccr_p$Especime == "Sangue", 16, 1))
legend("bottomright", c("Sangue", "Fezes"), pch = c(16, 1)); dev.off()

# P2 — adenoma avançado
P2 <- resumo(aa_p, "P2 adenoma avançado x controles"); forest_par(aa_p, "figuras/diagnosticos mada/P2_forest_AA.png", "adenoma avançado")
# S11 — adenoma avançado sem Wang 2025 (análise de sensibilidade; Wang 2025 permanece na análise principal)
S11 <- resumo(subset(aa_p, Estudo != "Wang 2025"), "S11 adenoma avançado sem Wang 2025")
# Pesos relativos aproximados no modelo bivariado (marginais: 1/(variância intraestudo + tau2), por dimensão)
pesos_bivariado <- function(dat) {
  f <- reitsma(dat[, X], correction.control = "single"); Psi <- f$Psi
  d <- dat[, X]; z <- apply(d == 0, 1, any); d[z, ] <- d[z, ] + 0.5
  vS <- 1 / d$TP + 1 / d$FN; vF <- 1 / d$FP + 1 / d$TN
  wS <- 1 / (vS + Psi[1, 1]); wF <- 1 / (vF + Psi[2, 2])
  data.frame(Estudo = dat$Estudo, Controles = dat$FP + dat$TN, Casos = dat$TP + dat$FN,
             PesoSensibilidade_pct = round(100 * wS / sum(wS), 1), PesoEspecificidade_pct = round(100 * wF / sum(wF), 1))
}
pesos_aa <- pesos_bivariado(aa_p)
write.csv(pesos_aa, "tabelas/Pesos_adenoma_avancado.csv", row.names = FALSE, fileEncoding = "UTF-8"); print(pesos_aa)

# Metarregressão pré-especificada (3 covariáveis com 28 estudos)
mr <- do.call(rbind, Filter(Negate(is.null), list(
  metarregressao(ccr_p, "Especime", "P3 sangue x fezes"),
  metarregressao(ccr_p, "ValidacaoIndependente", "Validação independente"),
  metarregressao(ccr_p, "RegiaoAsia", "P8 região (Ásia x fora da Ásia)"))))
write.csv(mr, "tabelas/Metarregressao_preespecificada.csv", row.names = FALSE, fileEncoding = "UTF-8"); print(mr)
# Exploratórias (geradoras de hipótese)
mr_exp <- do.call(rbind, Filter(Negate(is.null), list(
  metarregressao(ccr_p, "TipoTeste", "P4 miRNA isolado x painel"),
  metarregressao(ccr_p, "Desenho", "P7 desenho do estudo"),
  metarregressao(ccr_p, "PctEstadioInicial", "% de estádio I e II (por 10 pontos)"),
  metarregressao(ccr_p, "PctReto", "% de reto (por 10 pontos)"))))
write.csv(mr_exp, "tabelas/Metarregressao_exploratoria.csv", row.names = FALSE, fileEncoding = "UTF-8")

sub <- do.call(rbind, Filter(Negate(is.null), list(P1,
  resumo(subset(ccr_p, Especime == "Sangue"), "P3 sangue"), resumo(subset(ccr_p, Especime == "Fezes"), "P3 fezes"),
  resumo(subset(ccr_p, TipoTeste == "miRNA isolado"), "P4 miRNA isolado"), resumo(subset(ccr_p, TipoTeste == "Painel de miRNAs"), "P4 painel"),
  resumo(subset(ccr_p, Regiao == "Ásia"), "P8 Ásia"), resumo(subset(ccr_p, Regiao != "Ásia"), "P8 fora da Ásia"))))

# P5 — estádio I e II (k = 5: forest plot como resultado principal)
forest_par(inicial, "figuras/diagnosticos mada/P5_forest_estadio_I_II.png", "CCR estádio I e II")
P5 <- resumo(inicial, "P5 CCR estádio I e II (k pequeno)")

# Análises de sensibilidade
rob <- do.call(rbind, Filter(Negate(is.null), list(
  resumo(subset(ccr_p, MatrizCoerente == "Sim"), "S1 sem matrizes incompatíveis"),
  resumo(subset(ccr_p, SemSobreposicao == "Sim"), "S2 sem sobreposição (sem Chang 2016)"),
  resumo(subset(ccr_p, ValidacaoIndependente == "Sim"), "S3 só validação independente"),
  resumo(subset(ccr_p, OrigemMatriz == "Relatada"), "S4 só matrizes relatadas"),
  resumo(subset(ccr_p, ModeloClinico == "Não"), "S5 sem dados clínicos no modelo"),
  resumo(subset(ccr_p, Desenho == "Coorte"), "S6 só coorte"),
  # S7: só matrizes de sensibilidade sem sobreposição com a principal
  resumo(rbind(ccr_p, subset(ccr, Conjunto == "Sensibilidade" & SemSobreposicao == "Sim")), "S7 principal + sensibilidade sem sobreposição"),
  resumo(rbind(subset(ccr_p, Estudo != "Duran-Sanchon 2020"), subset(ccr, Estudo == "Marcuello 2019")), "S8 Barcelona: Marcuello no lugar de Duran-Sanchon"),
  resumo(subset(ccr_p, QuadasTesteIndice != "Alto"), "S9 sem alto risco no teste índice"),
  resumo(subset(ccr_p, QuadasFluxoTempo != "Alto"), "S10 sem alto risco em fluxo e tempo"))))
cat("Estudos sem alto risco no domínio seleção (QUADAS-2):", sum(ccr_p$QuadasSelecao != "Alto"), "\n")
loo <- do.call(rbind, lapply(seq_len(nrow(ccr_p)), function(i) {
  s <- summary(reitsma(ccr_p[-i, X], correction.control = "single"))$coefficients
  data.frame(EstudoRetirado = ccr_p$Estudo[i], Sensibilidade = round(s["sensitivity", "Estimate"], 3),
             Especificidade = round(1 - s["false pos. rate", "Estimate"], 3)) }))
write.csv(loo, "tabelas/P12_leave_one_out.csv", row.names = FALSE, fileEncoding = "UTF-8")

# Heterogeneidade: variâncias entre estudos e intervalos de predição
heterog <- function(dat, rot) {
  f <- reitsma(dat[, X], correction.control = "single"); Psi <- f$Psi; mu <- coef(f); V <- vcov(f)
  ps <- plogis(mu[1] + c(-1, 1) * 1.96 * sqrt(Psi[1, 1] + V[1, 1])); pf <- plogis(mu[2] + c(-1, 1) * 1.96 * sqrt(Psi[2, 2] + V[2, 2]))
  data.frame(Analise = rot, k = nrow(dat), Tau2Sensibilidade = round(Psi[1, 1], 3), Tau2FPR = round(Psi[2, 2], 3),
             Correlacao = round(Psi[1, 2] / sqrt(Psi[1, 1] * Psi[2, 2]), 2),
             IP95Sensibilidade = sprintf("%.2f a %.2f", ps[1], ps[2]), IP95Especificidade = sprintf("%.2f a %.2f", 1 - pf[2], 1 - pf[1]))
}
het <- rbind(heterog(ccr_p, "CCR principal"), heterog(subset(ccr_p, Especime == "Sangue"), "CCR sangue"),
             heterog(subset(ccr_p, Especime == "Fezes"), "CCR fezes"), heterog(aa_p, "Adenoma avançado"))
write.csv(het, "tabelas/Heterogeneidade.csv", row.names = FALSE, fileEncoding = "UTF-8"); print(het)

# P13 — Deeks (exploratório)
d <- ccr_p[, c("TP", "FP", "FN", "TN")] + 0.5; lnDOR <- log((d$TP * d$TN) / (d$FP * d$FN))
ESS <- 4 * (d$TP + d$FN) * (d$FP + d$TN) / (d$TP + d$FN + d$FP + d$TN)
deeks <- lm(lnDOR ~ I(1 / sqrt(ESS)), weights = ESS); print(summary(deeks)$coefficients)
png("figuras/diagnosticos mada/P13_Deeks.png", width = 2000, height = 1800, res = 300)
plot(1 / sqrt(ESS), lnDOR, xlab = "1/√ESS", ylab = "ln DOR", pch = 19, main = "Teste de Deeks — CCR"); abline(deeks, lty = 2); dev.off()

# P14 — probabilidade pós-teste e P15 — consequências por 1.000 (GRADE)
mu <- plogis(coef(fit_P1)); Se <- mu[1]; Sp <- 1 - mu[2]
set.seed(2026); simP <- MASS::mvrnorm(20000, coef(fit_P1), vcov(fit_P1)); seS <- plogis(simP[, 1]); spS <- 1 - plogis(simP[, 2])
ic <- function(x, d = 3) sprintf(paste0("%.", d, "f a %.", d, "f"), quantile(x, .025), quantile(x, .975))
icn <- function(x) sprintf("%.0f a %.0f", quantile(x, .025), quantile(x, .975))
prev <- c(0.005, 0.008, 0.030, 0.033); cen <- c("Rastreamento 0,5% (BLUE-C)", "Rastreamento 0,8% (ECLIPSE)", "Pós-FIT positivo 3,0% (Corley 2017)", "Sintomáticos 3,3% (NICE FIT)")
# Fontes: Imperiale NEJM 2024;390:984-93; Chung NEJM 2024;390:973-83; Corley JAMA 2017;317:1631-41; D'Souza Gut 2021;70:1130-8
pos <- function(p, lr) { o <- p / (1 - p) * lr; o / (1 + o) }
fagan <- data.frame(Cenario = cen, PreTeste = prev, PosTestePositivo = round(pos(prev, Se / (1 - Sp)), 3),
                    IC95PosTestePositivo = sapply(prev, function(p) ic(pos(p, seS / (1 - spS)))),
                    PosTesteNegativo = round(pos(prev, (1 - Se) / Sp), 4),
                    IC95PosTesteNegativo = sapply(prev, function(p) ic(pos(p, (1 - seS) / spS), 4)))
grade <- data.frame(Cenario = cen, VP = round(1000 * prev * Se), IC95VP = sapply(prev, function(p) icn(1000 * p * seS)),
                    FN = round(1000 * prev * (1 - Se)), IC95FN = sapply(prev, function(p) icn(1000 * p * (1 - seS))),
                    FP = round(1000 * (1 - prev) * (1 - Sp)), IC95FP = sapply(prev, function(p) icn(1000 * (1 - p) * (1 - spS))),
                    VN = round(1000 * (1 - prev) * Sp), IC95VN = sapply(prev, function(p) icn(1000 * (1 - p) * spS)))
write.csv(fagan, "tabelas/P14_pos_teste.csv", row.names = FALSE, fileEncoding = "UTF-8")
write.csv(grade, "tabelas/P15_consequencias_por_1000.csv", row.names = FALSE, fileEncoding = "UTF-8")
print(fagan); print(grade)

# Pós-teste e consequências por 1.000 do adenoma avançado e do CCR estádios I e II (Tabelas 11 e 12 da tese):
# calculados em GRADE_DTA.R (prevalências de Corley 2017 e ECLIPSE; modelos univariados no estádio I e II).

res <- rbind(sub, rob, P2, S11, P5); attr(res, "fit") <- NULL
write.csv(res, "tabelas/Resultados_metanalise.csv", row.names = FALSE, fileEncoding = "UTF-8"); print(res)
cat("\nPronto: resultados nas pastas tabelas/ e figuras/\n")
