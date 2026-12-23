# Análises calculadas fora do script principal (Tabela 6 da tese):
#   CCR estádios I e II (modelos univariados, porque o bivariado estima correlação no limite), S13, S14,
#   S12 (bivariado, adenoma avançado sem a matriz incompatível de Duran-Sanchon 2020) e S6b (Wang 2025 isolado).
# Uso: Rscript Analises_complementares.R Banco_R_metanalise.csv saida.csv
suppressPackageStartupMessages({ library(metafor); library(mada) })
a <- commandArgs(TRUE); b <- read.csv(a[1], stringsAsFactors = FALSE, encoding = "UTF-8")
f1 <- function(x, d) formatC(x, format = "f", digits = d, decimal.mark = ","); q <- function(x) quantile(x, c(.025, .975), names = FALSE)
fx <- function(v, ci, d) paste0(f1(v, d), " (", f1(ci[1], d), " a ", f1(ci[2], d), ")")
uni <- function(st) { us <- rma.glmm(measure = "PLO", xi = st$TP, ni = st$TP + st$FN); up <- rma.glmm(measure = "PLO", xi = st$TN, ni = st$TN + st$FP)
  Se <- plogis(as.numeric(us$b)); Sp <- plogis(as.numeric(up$b)); set.seed(2026); seS <- plogis(rnorm(20000, as.numeric(us$b), us$se)); spS <- plogis(rnorm(20000, as.numeric(up$b), up$se))
  lrp <- Se / (1 - Sp); lrn <- (1 - Se) / Sp
  c(nrow(st), fx(Se, plogis(c(us$ci.lb, us$ci.ub)), 3), fx(Sp, plogis(c(up$ci.lb, up$ci.ub)), 3), fx(lrp, q(seS / (1 - spS)), 2), fx(lrn, q((1 - seS) / spS), 3), fx(lrp / lrn, q((seS / (1 - seS)) / ((1 - spS) / spS)), 1)) }
st <- subset(b, Analise == "CCR estádio I e II"); aa <- subset(b, Analise == "Adenoma avançado" & Conjunto == "Principal")
out <- list("CCR estádios I e II, análise principal (univariados)" = uni(st), "S13. Estádios I e II sem matrizes incompatíveis" = uni(subset(st, MatrizCoerente == "Sim")),
            "S14. Estádios I e II sem Chen YX 2023" = uni(subset(st, Estudo != "Chen YX 2023")))
d <- subset(aa, IDMatriz != "M40"); fit <- reitsma(d[, c("TP", "FN", "FP", "TN")], correction.control = "single"); mu <- coef(fit); V <- vcov(fit)
set.seed(2026); sim <- MASS::mvrnorm(20000, mu, V); se <- plogis(sim[, 1]); sp <- 1 - plogis(sim[, 2]); Se <- plogis(mu[1]); Sp <- 1 - plogis(mu[2])
cS <- plogis(mu[1] + c(-1, 1) * 1.96 * sqrt(V[1, 1])); cF <- plogis(mu[2] + c(-1, 1) * 1.96 * sqrt(V[2, 2]))
out[["S12. Adenoma avançado sem matriz incompatível"]] <- c(nrow(d), fx(Se, cS, 3), fx(Sp, rev(1 - cF), 3), fx(Se / (1 - Sp), q(se / (1 - sp)), 2), fx((1 - Se) / Sp, q((1 - se) / sp), 3), fx((Se / (1 - Se)) / ((1 - Sp) / Sp), q((se / (1 - se)) / ((1 - sp) / sp)), 1))
w <- subset(b, IDMatriz == "M26"); cp <- function(x, n) c(qbeta(.025, x, n - x + 1), qbeta(.975, x + 1, n - x)); TP <- w$TP; FN <- w$FN; FP <- w$FP; TN <- w$TN
se1 <- TP / (TP + FN); sp1 <- TN / (TN + FP); s1 <- sqrt(1/TP - 1/(TP+FN) + 1/FP - 1/(FP+TN)); s2 <- sqrt(1/FN - 1/(TP+FN) + 1/TN - 1/(FP+TN)); s3 <- sqrt(1/TP + 1/FN + 1/FP + 1/TN)
lp <- se1 / (1 - sp1); ln <- (1 - se1) / sp1; dr <- TP * TN / (FP * FN)
out[["S6b. Wang 2025 (coorte)"]] <- c("1", fx(se1, cp(TP, TP + FN), 3), fx(sp1, cp(TN, TN + FP), 3), fx(lp, lp * exp(c(-1, 1) * 1.96 * s1), 2), fx(ln, ln * exp(c(-1, 1) * 1.96 * s2), 3), fx(dr, dr * exp(c(-1, 1) * 1.96 * s3), 1))
res <- data.frame(Analise = names(out), do.call(rbind, out), row.names = NULL); names(res)[-1] <- c("k", "Sensibilidade", "Especificidade", "RVpositiva", "RVnegativa", "DOR")
write.csv(res, a[2], row.names = FALSE, fileEncoding = "UTF-8"); print(res)
