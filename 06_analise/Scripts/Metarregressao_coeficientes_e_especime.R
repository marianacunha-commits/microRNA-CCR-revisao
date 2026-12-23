# =====================================================================
# Metarregressão bivariada: coeficientes com IC95% e comparação sangue x fezes em subconjuntos
# Lê Banco_R_metanalise.csv da pasta de trabalho e grava em tabelas/
#   Metarregressao_coeficientes.csv  — efeito de cada covariável na sensibilidade e na especificidade (OR e IC95%)
#   Especime_subconjuntos.csv        — sangue x fezes: principal, só caso-controle, só matrizes coerentes,
#                                      caso-controle e coerentes, e ajustado pelo tipo de teste
# Modelo: Reitsma (mada), REML para coeficientes e ML para o teste da razão de verossimilhanças;
# correção de continuidade "single", como nas análises principais.
# =====================================================================
suppressMessages(library(mada))
dir.create("tabelas", showWarnings = FALSE)
banco <- read.csv("Banco_R_metanalise.csv", encoding = "UTF-8", stringsAsFactors = FALSE)
X <- c("TP", "FN", "FP", "TN")
banco$RegiaoAsia <- ifelse(banco$Regiao == "Ásia", "Ásia", "Fora da Ásia")
ccr_p <- subset(banco, Analise == "CCR" & Conjunto == "Principal")

f3 <- function(x) sprintf("%.2f", x)
coefs <- function(dat, var, rotulo, ref) {
  d <- dat[!is.na(dat[[var]]) & dat[[var]] != "", ]
  if (is.numeric(d[[var]])) { d$cov <- d[[var]] / 10; termo <- "cov"; contraste <- "por 10 pontos percentuais" }
  else { d$cov <- relevel(factor(d[[var]]), ref = ref); lv <- levels(d$cov); termo <- paste0("cov", lv[2]); contraste <- paste(lv[2], "x", lv[1]) }
  if (!is.numeric(d$cov) && min(table(d$cov)) < 3) return(NULL)
  f <- reitsma(d[, c(X, "cov")], formula = cbind(tsens, tfpr) ~ cov, correction.control = "single")
  V <- vcov(f); b <- setNames(as.vector(coef(f)), rownames(V)); nm <- names(b)
  is <- which(nm == paste0("tsens.", termo)); ifp <- which(nm == paste0("tfpr.", termo))
  bs <- b[is]; ss <- sqrt(V[is, is]); bf <- b[ifp]; sf <- sqrt(V[ifp, ifp])
  data.frame(Covariavel = rotulo, Contraste = contraste, k = nrow(d),
    OR_sensibilidade = f3(exp(bs)), IC95_sensibilidade = paste(f3(exp(bs - 1.96 * ss)), "a", f3(exp(bs + 1.96 * ss))), p_sensibilidade = signif(2 * pnorm(-abs(bs / ss)), 3),
    OR_especificidade = f3(exp(-bf)), IC95_especificidade = paste(f3(exp(-bf - 1.96 * sf)), "a", f3(exp(-bf + 1.96 * sf))), p_especificidade = signif(2 * pnorm(-abs(bf / sf)), 3))
}
cf <- do.call(rbind, list(
  coefs(ccr_p, "Especime", "Espécime (pré-especificada)", "Fezes"),
  coefs(ccr_p, "ValidacaoIndependente", "Validação independente (pré-especificada)", "Não"),
  coefs(ccr_p, "RegiaoAsia", "Região (pré-especificada)", "Fora da Ásia"),
  coefs(ccr_p, "TipoTeste", "Tipo de teste (exploratória)", "Painel de miRNAs"),
  coefs(ccr_p, "PctEstadioInicial", "% de estádio I e II (exploratória)", NA),
  coefs(ccr_p, "PctReto", "% de reto (exploratória)", NA)))
write.csv(cf, "tabelas/Metarregressao_coeficientes.csv", row.names = FALSE, fileEncoding = "UTF-8"); print(cf, row.names = FALSE)

# ---- sangue x fezes em subconjuntos
pp <- function(f) { m <- coef(f); V <- vcov(f); c(Se = plogis(m[1]), Sp = 1 - plogis(m[2])) }
lrt <- function(d, extra = NULL) {
  fm <- if (is.null(extra)) cbind(tsens, tfpr) ~ Especime else as.formula(paste("cbind(tsens, tfpr) ~ Especime +", extra))
  f0 <- if (is.null(extra)) cbind(tsens, tfpr) ~ 1 else as.formula(paste("cbind(tsens, tfpr) ~", extra))
  cols <- unique(c(X, "Especime", extra))
  l1 <- reitsma(d[, cols], formula = fm, method = "ml", correction.control = "single")
  l0 <- reitsma(d[, cols], formula = f0, method = "ml", correction.control = "single")
  lr <- 2 * (as.numeric(logLik(l1)) - as.numeric(logLik(l0))); c(lr, pchisq(lr, 2, lower.tail = FALSE))
}
sub <- function(d, rotulo, extra = NULL) {
  s <- subset(d, Especime == "Sangue"); fz <- subset(d, Especime == "Fezes")
  a <- pp(reitsma(s[, X], correction.control = "single")); b <- pp(reitsma(fz[, X], correction.control = "single"))
  t <- lrt(d, extra); r <- coefs(d, "Especime", rotulo, "Fezes")
  if (!is.null(extra)) { d$cov <- relevel(factor(d$Especime), "Fezes"); d$adj <- factor(d[[extra]])
    f <- reitsma(d[, c(X, "cov", "adj")], formula = cbind(tsens, tfpr) ~ cov + adj, correction.control = "single")
    V <- vcov(f); b2 <- setNames(as.vector(coef(f)), rownames(V)); is <- which(names(b2) == "tsens.covSangue"); ifp <- which(names(b2) == "tfpr.covSangue")
    r$OR_sensibilidade <- f3(exp(b2[is])); r$IC95_sensibilidade <- paste(f3(exp(b2[is] - 1.96 * sqrt(V[is, is]))), "a", f3(exp(b2[is] + 1.96 * sqrt(V[is, is]))))
    r$p_sensibilidade <- signif(2 * pnorm(-abs(b2[is] / sqrt(V[is, is]))), 3)
    r$OR_especificidade <- f3(exp(-b2[ifp])); r$IC95_especificidade <- paste(f3(exp(-b2[ifp] - 1.96 * sqrt(V[ifp, ifp]))), "a", f3(exp(-b2[ifp] + 1.96 * sqrt(V[ifp, ifp]))))
    r$p_especificidade <- signif(2 * pnorm(-abs(b2[ifp] / sqrt(V[ifp, ifp]))), 3) }
  data.frame(Subconjunto = rotulo, k_sangue = nrow(s), k_fezes = nrow(fz),
    Se_sangue = sprintf("%.1f%%", 100 * a[1]), Sp_sangue = sprintf("%.1f%%", 100 * a[2]), Se_fezes = sprintf("%.1f%%", 100 * b[1]), Sp_fezes = sprintf("%.1f%%", 100 * b[2]),
    QuiQuadrado = round(t[1], 2), gl = 2, p = signif(t[2], 3),
    OR_sensibilidade = r$OR_sensibilidade, IC95_sensibilidade = r$IC95_sensibilidade, OR_especificidade = r$OR_especificidade, IC95_especificidade = r$IC95_especificidade)
}
cc <- subset(ccr_p, Desenho == "Caso-controle"); co <- subset(ccr_p, MatrizCoerente == "Sim")
es <- do.call(rbind, list(
  sub(ccr_p, "Conjunto principal"),
  sub(cc, "Só caso-controle"),
  sub(co, "Só matrizes coerentes"),
  sub(subset(cc, MatrizCoerente == "Sim"), "Caso-controle e matrizes coerentes"),
  sub(ccr_p, "Conjunto principal ajustado pelo tipo de teste", extra = "TipoTeste")))
# ---- sensibilidade do teste do espécime ao método de estimação (revisão de 01/12/2026, parecer da orientadora):
# modelo linear generalizado misto bivariado com verossimilhança binomial exata (lme4), sem correção de continuidade
suppressMessages(library(lme4))
glmm_esp <- function(d, rotulo) {
  s <- as.numeric(d$Especime == "Sangue")
  lg <- rbind(data.frame(st = seq_len(nrow(d)), sens = 1, spec = 0, y = d$TP, n = d$TP + d$FN, s = s),
              data.frame(st = seq_len(nrow(d)), sens = 0, spec = 1, y = d$TN, n = d$TN + d$FP, s = s))
  lg$ss <- lg$sens * lg$s; lg$sp <- lg$spec * lg$s
  ctl <- glmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 2e5))
  g1 <- suppressMessages(glmer(cbind(y, n - y) ~ 0 + sens + spec + ss + sp + (0 + sens + spec | st), data = lg, family = binomial, control = ctl))
  g0 <- suppressMessages(glmer(cbind(y, n - y) ~ 0 + sens + spec + (0 + sens + spec | st), data = lg, family = binomial, control = ctl))
  a <- anova(g0, g1); cf <- summary(g1)$coefficients; ic <- function(t) exp(cf[t, 1] + c(-1.96, 1.96) * cf[t, 2])
  data.frame(Subconjunto = rotulo, k_sangue = sum(s), k_fezes = sum(1 - s),
    Se_sangue = sprintf("%.1f%%", 100 * plogis(cf["sens", 1] + cf["ss", 1])), Sp_sangue = sprintf("%.1f%%", 100 * plogis(cf["spec", 1] + cf["sp", 1])),
    Se_fezes = sprintf("%.1f%%", 100 * plogis(cf["sens", 1])), Sp_fezes = sprintf("%.1f%%", 100 * plogis(cf["spec", 1])),
    QuiQuadrado = round(a$Chisq[2], 2), gl = a$Df[2], p = signif(a$`Pr(>Chisq)`[2], 3),
    OR_sensibilidade = f3(exp(cf["ss", 1])), IC95_sensibilidade = paste(f3(ic("ss")), collapse = " a "),
    OR_especificidade = f3(exp(cf["sp", 1])), IC95_especificidade = paste(f3(ic("sp")), collapse = " a "))
}
es <- rbind(es, glmm_esp(ccr_p, "Conjunto principal, modelo misto binomial (lme4)"))
write.csv(es, "tabelas/Especime_subconjuntos.csv", row.names = FALSE, fileEncoding = "UTF-8"); print(es, row.names = FALSE)
