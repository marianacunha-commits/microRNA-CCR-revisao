# =============================================================================
# COMANDOS DO R PARA CONFERÊNCIA DOS RESULTADOS DA TESE
# Uso: abrir o R na pasta 06_analise e executar os passos na ordem.
# Cada comando confere() mostra o valor obtido e o valor escrito na tese.
# A explicação de cada passo está em COMANDOS_DO_R.md e no Suplemento S3.
# =============================================================================

## PASSO 1 | Preparar o R e ler os dados
for (p in c("mada", "metafor", "lme4", "MASS")) if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
suppressMessages({ library(mada); library(metafor); library(lme4) })
num <- function(x, d = 2) formatC(x, format = "f", digits = d, decimal.mark = ",")
pct <- function(x, d = 1) num(100 * x, d)
placar <- c()
confere <- function(o_que, obtido, tese) {
  igual <- as.character(obtido) == as.character(tese); placar <<- c(placar, igual)
  cat(format(o_que, width = 48), "| obtido:", format(as.character(obtido), width = 22), "| tese:",
    format(as.character(tese), width = 22), "|",
      if (igual) "CONFERE\n" else "DIFERE\n")
}
banco <- read.csv("Dados/Banco_R_metanalise.csv", encoding = "UTF-8")
X   <- c("TP", "FN", "FP", "TN")
ccr <- subset(banco, Analise == "CCR" & Conjunto == "Principal")
aa  <- subset(banco, Analise == "Adenoma avançado" & Conjunto == "Principal")
est <- subset(banco, Analise == "CCR estádio I e II")
confere("Estudos incluídos", length(unique(banco$Estudo)), 39)
confere("Matrizes 2x2", nrow(banco), 56)
confere("Estudos em ao menos uma análise principal", length(unique(subset(banco, Conjunto == "Principal")$Estudo)),
  30)
confere("CCR: estudos; casos; controles", paste(nrow(ccr), sum(ccr$TP + ccr$FN), sum(ccr$FP + ccr$TN), sep = "; "),
  "28; 2701; 4100")
confere("Adenoma avançado: estudos; casos; controles", paste(nrow(aa), sum(aa$TP + aa$FN), sum(aa$FP + aa$TN),
  sep = "; "), "8; 520; 1837")
confere("Estádios I e II: estudos; casos; controles", paste(nrow(est), sum(est$TP + est$FN), sum(est$FP + est$TN),
  sep = "; "), "5; 338; 710")

## PASSO 2 | Conferir as matrizes 2x2
matrizes <- data.frame(ID = ccr$IDMatriz, Estudo = ccr$Estudo, ccr[, X],
  Se_calculada = round(100 * ccr$TP / (ccr$TP + ccr$FN), 1), Se_publicada = round(100 * ccr$SensibilidadePublicada,
    1),
  Sp_calculada = round(100 * ccr$TN / (ccr$TN + ccr$FP), 1), Sp_publicada = round(100 * ccr$EspecificidadePublicada,
    1),
  Coerente = ccr$MatrizCoerente)
print(matrizes, row.names = FALSE)
confere("Matrizes de CCR reconstruídas", sum(ccr$OrigemMatriz == "Reconstruída"), 22)
confere("Matrizes de CCR coerentes com o publicado", sum(ccr$MatrizCoerente == "Sim"), 24)

## PASSO 3 | Modelo bivariado: sensibilidade e especificidade
bivariado <- function(d) {
  m <- reitsma(d[, X], correction.control = "single"); b <- coef(m); ep <- sqrt(diag(vcov(m)))
  se <- plogis(b[1] + c(0, -1.96, 1.96) * ep[1]); sp <- 1 - plogis(b[2] + c(0, 1.96, -1.96) * ep[2])
  list(modelo = m, se = se, sp = sp)
}
ic <- function(v, d = 1) sprintf("%s (%s a %s)", pct(v[1], d), pct(v[2], d), pct(v[3], d))
r_ccr <- bivariado(ccr); r_aa <- bivariado(aa)
confere("CCR: sensibilidade (%)", ic(r_ccr$se), "82,1 (76,8 a 86,5)")
confere("CCR: especificidade (%)", ic(r_ccr$sp), "84,2 (78,7 a 88,4)")
confere("Adenoma avançado: sensibilidade (%)", ic(r_aa$se), "65,3 (54,1 a 75,0)")
confere("Adenoma avançado: especificidade (%)", ic(r_aa$sp), "79,3 (72,5 a 84,7)")
for (e in c("Sangue", "Fezes")) { r <- bivariado(subset(ccr, Especime == e))
  confere(paste0("CCR, ", tolower(e), ": sensibilidade (%)"), ic(r$se), c(Sangue = "84,9 (78,7 a 89,5)",
    Fezes = "79,2 (69,5 a 86,4)")[[e]])
  confere(paste0("CCR, ", tolower(e), ": especificidade (%)"), ic(r$sp), c(Sangue = "88,2 (83,7 a 91,6)",
    Fezes = "77,9 (67,4 a 85,8)")[[e]]) }

## PASSO 4 | Razões de verossimilhança, razão de odds diagnóstica e AUC
derivadas <- function(m) {
  set.seed(2026); s <- MASS::mvrnorm(20000, coef(m), vcov(m)); q <- function(x) quantile(x, c(.025, .975))
  Se <- plogis(coef(m)[1]); Fp <- plogis(coef(m)[2]); se <- plogis(s[, 1]); fp <- plogis(s[, 2])
  txt <- function(v, x, d) sprintf("%s (%s a %s)", num(v, d), num(q(x)[1], d), num(q(x)[2], d))
  c(RVpos = txt(Se / Fp, se / fp, 2), RVneg = txt((1 - Se) / (1 - Fp), (1 - se) / (1 - fp), 3),
    DOR = txt((Se / (1 - Se)) / (Fp / (1 - Fp)), (se / (1 - se)) / (fp / (1 - fp)), 1), AUC = num(AUC(m)$AUC, 3))
}
d_ccr <- derivadas(r_ccr$modelo); d_aa <- derivadas(r_aa$modelo)
confere("CCR: RV positiva", d_ccr[["RVpos"]], "5,18 (3,83 a 7,06)")
confere("CCR: RV negativa", d_ccr[["RVneg"]], "0,212 (0,162 a 0,274)")
confere("CCR: razão de odds diagnóstica", d_ccr[["DOR"]], "24,4 (15,5 a 38,8)")
confere("CCR: AUC", d_ccr[["AUC"]], "0,897")
confere("Adenoma avançado: razão de odds diagnóstica", d_aa[["DOR"]], "7,2 (3,8 a 13,6)")

## PASSO 5 | Heterogeneidade e intervalos de predição
predicao <- function(m) { P <- m$Psi; b <- coef(m); V <- vcov(m)
  a <- plogis(b[1] + c(-1.96, 1.96) * sqrt(P[1, 1] + V[1, 1])); f <- 1 - plogis(b[2] + c(1.96, -1.96) * sqrt(P[2,
    2] + V[2, 2]))
  c(se = sprintf("%s a %s", pct(a[1], 0), pct(a[2], 0)), sp = sprintf("%s a %s", pct(f[1], 0), pct(f[2], 0)),
    tau_se = num(P[1, 1], 3), tau_fp = num(P[2, 2], 3)) }
p_ccr <- predicao(r_ccr$modelo); p_aa <- predicao(r_aa$modelo)
confere("CCR: predição da sensibilidade (%)", p_ccr[["se"]], "48 a 96")
confere("CCR: predição da especificidade (%)", p_ccr[["sp"]], "47 a 97")
confere("CCR: tau2 da sensibilidade; dos falsos positivos", paste(p_ccr[["tau_se"]], p_ccr[["tau_fp"]], sep = "; "),
  "0,638; 0,790")
confere("Adenoma avançado: predição da especificidade (%)", p_aa[["sp"]], "60 a 91")

## PASSO 6 | Estádios I e II: modelos univariados
u_se <- rma.glmm(measure = "PLO", xi = TP, ni = TP + FN, data = est)
u_sp <- rma.glmm(measure = "PLO", xi = TN, ni = TN + FP, data = est)
print(cor_bivariado <- with(reitsma(est[, X], correction.control = "single"), Psi[1, 2] / sqrt(Psi[1, 1] * Psi[2,
  2])))
confere("Estádios I e II: correlação no modelo bivariado", num(cor_bivariado), "-1,00")
confere("Estádios I e II: sensibilidade (%)", ic(plogis(c(u_se$b, u_se$ci.lb, u_se$ci.ub))), "79,6 (70,2 a 86,6)")
confere("Estádios I e II: especificidade (%)", ic(plogis(c(u_sp$b, u_sp$ci.lb, u_sp$ci.ub))), "81,5 (74,4 a 86,9)")

## PASSO 7 | Metarregressão: teste da razão de verossimilhança
ccr$RegiaoAsia <- ifelse(ccr$Regiao == "Ásia", "Ásia", "Fora da Ásia")
trv <- function(v) {
  d <- ccr[!is.na(ccr[[v]]), ]; d$cov <- if (is.numeric(d[[v]])) d[[v]] / 10 else factor(d[[v]])
  m1 <- reitsma(d[, c(X, "cov")], formula = cbind(tsens, tfpr) ~ cov, method = "ml", correction.control = "single")
  m0 <- reitsma(d[, c(X, "cov")], formula = cbind(tsens, tfpr) ~ 1, method = "ml", correction.control = "single")
  q <- 2 * (as.numeric(logLik(m1)) - as.numeric(logLik(m0)))
  sprintf("k = %d; %s; P = %s", nrow(d), num(q), num(pchisq(q, 2, lower.tail = FALSE), 3))
}
confere("Espécime (H4)", trv("Especime"), "k = 28; 9,59; P = 0,008")
confere("Validação independente (H5)", trv("ValidacaoIndependente"), "k = 28; 0,71; P = 0,700")
confere("Região (H6)", trv("RegiaoAsia"), "k = 28; 1,81; P = 0,405")
confere("Tipo de teste índice (H7)", trv("TipoTeste"), "k = 28; 3,93; P = 0,140")
confere("Proporção de estádios I e II (H7)", trv("PctEstadioInicial"), "k = 21; 1,84; P = 0,399")
confere("Proporção de tumores retais (H7)", trv("PctReto"), "k = 13; 7,12; P = 0,028")
ccr$cov <- relevel(factor(ccr$Especime), ref = "Fezes")
m_esp <- reitsma(ccr[, c(X, "cov")], formula = cbind(tsens, tfpr) ~ cov, correction.control = "single")
V <- vcov(m_esp); b <- setNames(as.vector(coef(m_esp)), rownames(V)); i <- "tfpr.covSangue"
confere("Sangue x fezes: OR da especificidade", sprintf("%s (%s a %s)", num(exp(-b[[i]])),
  num(exp(-b[[i]] - 1.96 * sqrt(V[i, i]))), num(exp(-b[[i]] + 1.96 * sqrt(V[i, i])))), "2,33 (1,21 a 4,49)")

## PASSO 8 | Espécime no modelo misto com verossimilhança binomial exata
s <- as.numeric(ccr$Especime == "Sangue"); n <- nrow(ccr)
longo <- rbind(data.frame(estudo = 1:n, sens = 1, espec = 0, y = ccr$TP, tot = ccr$TP + ccr$FN, s = s),
               data.frame(estudo = 1:n, sens = 0, espec = 1, y = ccr$TN, tot = ccr$TN + ccr$FP, s = s))
longo$s_sens <- longo$sens * longo$s; longo$s_espec <- longo$espec * longo$s
ctl <- glmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 2e5))
g1 <- glmer(cbind(y, tot - y) ~ 0 + sens + espec + s_sens + s_espec + (0 + sens + espec | estudo), data = longo,
  family = binomial, control = ctl)
g0 <- glmer(cbind(y, tot - y) ~ 0 + sens + espec + (0 + sens + espec | estudo), data = longo, family = binomial,
  control = ctl)
confere("Espécime, modelo binomial exato: P", num(anova(g0, g1)[["Pr(>Chisq)"]][2], 3), "0,017")

## PASSO 9 | Análises de sensibilidade
todas <- subset(banco, Analise == "CCR")
S <- list(
  "S1 sem matrizes incompatíveis"    = list(subset(ccr, MatrizCoerente == "Sim"),            "24; 81,2; 84,8"),
  "S2 sem Chang 2016"                = list(subset(ccr, SemSobreposicao == "Sim"),           "27; 82,6; 84,4"),
  "S3 só validação independente"     = list(subset(ccr, ValidacaoIndependente == "Sim"),     "4; 87,3; 82,1"),
  "S4 só matrizes relatadas"         = list(subset(ccr, OrigemMatriz == "Relatada"),         "6; 80,7; 83,2"),
  "S5 sem dados clínicos no modelo"  = list(subset(ccr, ModeloClinico == "Não"),             "24; 81,6; 85,7"),
  "S7 com matrizes sem sobreposição" = list(rbind(ccr[, names(banco)], subset(todas,
    Conjunto == "Sensibilidade" & SemSobreposicao == "Sim")), "33; 81,2; 83,7"),
  "S9 sem alto risco no teste índice" = list(subset(ccr, QuadasTesteIndice != "Alto"),       "10; 84,8; 83,1"),
  "S10 sem alto risco em fluxo e tempo" = list(subset(ccr, QuadasFluxoTempo != "Alto"),      "16; 82,9; 87,8"))
for (k in names(S)) { r <- suppressWarnings(bivariado(S[[k]][[1]])); confere(k, paste(nrow(S[[k]][[1]]),
  pct(r$se[1]), pct(r$sp[1]), sep = "; "), S[[k]][[2]]) }

## PASSO 10 | Análise de influência
inf <- t(sapply(seq_len(nrow(ccr)), function(j) { r <- bivariado(ccr[-j, ]); c(r$se[1], r$sp[1]) }))
print(data.frame(Estudo_retirado = ccr$Estudo, Sensibilidade = round(100 * inf[, 1], 1),
  Especificidade = round(100 * inf[, 2], 1)), row.names = FALSE)
confere("Influência: faixa da sensibilidade (%)", paste(pct(min(inf[, 1])), pct(max(inf[, 1])), sep = " a "),
  "81,2 a 82,9")
confere("Influência: faixa da especificidade (%)", paste(pct(min(inf[, 2])), pct(max(inf[, 2])), sep = " a "),
  "83,2 a 85,0")

## PASSO 11 | Teste de assimetria de Deeks
d <- ccr[, X] + 0.5; lnDOR <- log((d$TP * d$TN) / (d$FP * d$FN))
ess <- 4 * (d$TP + d$FN) * (d$FP + d$TN) / (d$TP + d$FN + d$FP + d$TN)
deeks <- lm(lnDOR ~ I(1 / sqrt(ess)), weights = ess); print(round(summary(deeks)$coefficients, 3))
confere("Deeks: P da inclinação", num(summary(deeks)$coefficients[2, 4]), "0,47")

## PASSO 12 | Probabilidade pós-teste e consequências por 1.000 testados
Se <- r_ccr$se[1]; Sp <- r_ccr$sp[1]
pos <- function(prev, rv) { o <- prev / (1 - prev) * rv; o / (1 + o) }
cen <- c("Rastreamento, 0,5%" = 0.005, "Após FIT positivo, 3,0%" = 0.030, "Sintomáticos, 3,3%" = 0.033)
esperado <- list(c("2,5", "0,11"), c("13,8", "0,65"), c("15,0", "0,72"))
for (k in seq_along(cen)) { confere(paste0(names(cen)[k], ": teste positivo (%)"), pct(pos(cen[[k]],
  Se / (1 - Sp))), esperado[[k]][1])
  confere(paste0(names(cen)[k], ": teste negativo (%)"), pct(pos(cen[[k]], (1 - Se) / Sp), 2), esperado[[k]][2]) }
set.seed(2026); fpr <- plogis(MASS::mvrnorm(20000, coef(r_ccr$modelo), vcov(r_ccr$modelo))[, 2])
confere("Rastreamento: falsos positivos por 1.000", sprintf("%.0f (%.0f a %.0f)", 995 * (1 - Sp),
  quantile(995 * fpr, .025), quantile(995 * fpr, .975)), "158 (116 a 214)")
confere("Após FIT positivo: cânceres não detectados em 30", round(30 * (1 - Se)), 5)

## PASSO 13 | Comparação pareada entre microRNA fecal e FIT
so_fit <- 43; so_mir <- 12; casos <- 117
dif <- (so_mir - so_fit) / casos; ep <- sqrt((so_mir + so_fit) - (so_mir - so_fit)^2 / casos) / casos
confere("Koga 2013: diferença de sensibilidade (pontos)", sprintf("%s (%s a %s)", pct(dif), pct(dif - 1.96 * ep),
  pct(dif + 1.96 * ep)), "-26,5 (-38,0 a -15,0)")
print(p_koga <- binom.test(so_mir, so_mir + so_fit)$p.value)
confere("Koga 2013: P menor que 0,001", p_koga < 0.001, TRUE)
menor_p <- min(sapply(0:1, function(j) binom.test(j, 2 * j + 2)$p.value))
confere("Wang 2025: menor P possível com 16 e 18 de 19", num(menor_p, 1), "0,5")

## PASSO 14 | Tamanho ótimo de informação
props <- c(r_ccr$se[1], r_ccr$sp[1], r_aa$se[1], r_aa$sp[1], plogis(as.numeric(u_se$b)), plogis(as.numeric(u_sp$b)))
oti <- function(d) paste(range(ceiling(1.96^2 * props * (1 - props) / d^2)), collapse = " a ")
confere("Participantes necessários, margem de 0,10", oti(0.10), "52 a 88")
confere("Participantes necessários, margem de 0,05", oti(0.05), "205 a 349")

## PASSO 15 | Concordância entre as revisoras no QUADAS-2
j <- read.csv("../05_qualidade/quadas2_julgamentos_das_duas_revisoras.csv", check.names = FALSE, encoding = "UTF-8")
r1 <- unlist(j[grep("^D[1-4].*revisora 1", names(j))]); r2 <- unlist(j[grep("^D[1-4].*revisora 2", names(j))])
niveis <- c("Alto", "Baixo", "Incerto"); tab <- prop.table(table(factor(r1, niveis), factor(r2, niveis)))
po <- sum(diag(tab)); pe <- sum(rowSums(tab) * colSums(tab)); m <- (rowSums(tab) + colSums(tab)) / 2
pg <- sum(m * (1 - m)) / (length(niveis) - 1)
confere("Concordância final (%)", pct(po), "86,5")
confere("Kappa de Cohen", num((po - pe) / (1 - pe)), "0,76")
confere("AC1 de Gwet", num((po - pg) / (1 - pg)), "0,81")

## PASSO 16 | Resultado da conferência
cat("\nConferências iguais à tese:", sum(placar), "de", length(placar), "\n")
