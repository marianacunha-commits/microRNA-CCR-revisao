# =====================================================================
# Figuras para a tese e o artigo — rodar DEPOIS de Analise_metanalise_miRNA_CCR.R (mesma pasta)
# Padrão: Cochrane Handbook for Systematic Reviews of Diagnostic Test Accuracy (forest plot pareado
# com VP, FP, FN, VN e Se/Sp com IC95% por estudo; SROC com estudos proporcionais ao tamanho amostral,
# ponto resumido, região de confiança e de predição 95%) e Deeks et al. 2005 (funil com ln DOR × 1/√ESS).
# ABNT (NBR 14724): sem título dentro da imagem; título ("Figura X – ...") acima e fonte abaixo, no texto da tese.
# SROC no padrão RevMan: elipse por estudo, altura proporcional ao nº de doentes e largura ao nº de não doentes.
# Versão de 16/11/2026 (backup da anterior em Backup 16nov2026).
# Gera em figuras/: Fig_forest_CCR, Fig_forest_adenoma_avancado, Fig_forest_CCR_estadio_I_II, Fig_SROC_CCR, Fig_Deeks_CCR
# =====================================================================
library(mada)
banco <- read.csv("Banco_R_metanalise.csv", encoding = "UTF-8", stringsAsFactors = FALSE)
X <- c("TP", "FN", "FP", "TN")
DEC <- ","   # vírgula decimal (tese, ABNT). Para artigo em inglês, trocar por "."
options(OutDec = DEC)
fmt <- function(x, d = 2) formatC(x, format = "f", digits = d, decimal.mark = DEC)
dir.create("figuras", showWarnings = FALSE)
ccr_p   <- subset(banco, Analise == "CCR" & Conjunto == "Principal")
aa_p    <- subset(banco, Analise == "Adenoma avançado" & Conjunto == "Principal")
inicial <- subset(banco, Analise == "CCR estádio I e II")

# Estimativa resumida bivariada (Reitsma, REML) com IC95%
resumo_fit <- function(dat) {
  f <- reitsma(dat[, X], correction.control = "single"); mu <- coef(f); V <- vcov(f)
  list(se = plogis(mu[1]), se_ci = plogis(mu[1] + c(-1, 1) * 1.96 * sqrt(V[1, 1])),
       sp = 1 - plogis(mu[2]), sp_ci = rev(1 - plogis(mu[2] + c(-1, 1) * 1.96 * sqrt(V[2, 2]))), fit = f)
}

# Estimativas univariadas (efeitos aleatórios logísticos, metafor::rma.glmm), usadas quando o bivariado estima a correlação no limite (CCR estádio I e II)
resumo_uni <- function(dat) {
  us <- metafor::rma.glmm(measure = "PLO", xi = dat$TP, ni = dat$TP + dat$FN); up <- metafor::rma.glmm(measure = "PLO", xi = dat$TN, ni = dat$TN + dat$FP)
  list(se = plogis(as.numeric(us$b)), se_ci = plogis(as.numeric(us$b) + c(-1, 1) * 1.96 * us$se),
       sp = plogis(as.numeric(up$b)), sp_ci = plogis(as.numeric(up$b) + c(-1, 1) * 1.96 * up$se))
}

# ---------------------------------------------------------------------
# Forest plot pareado (estilo Cochrane DTA)
# Linhas agrupadas por espécime; dentro do grupo, ordem crescente de sensibilidade.
# Losango = estimativa bivariada do total; subtotais por espécime só no CCR (análise P3 pré-especificada).
# ---------------------------------------------------------------------
forest_dta <- function(dat, arquivo, titulo, subtotais = FALSE, marcas = NULL, nota = NULL, univariado = FALSE) {
  # titulo: só para identificação no código (ABNT: o título vai no texto da tese, acima da figura)
  # marcas: vetor nomeado Estudo = letra (ex.: c("Chen YX 2023" = "a")); nota: texto da nota correspondente
  ic <- function(x, n) { t <- binom.test(x, n)$conf.int; c(x / n, t[1], t[2]) }
  linhas <- list()
  for (g in c("Sangue", "Fezes")) {
    d <- dat[dat$Especime == g, ]; if (nrow(d) == 0) next
    S <- t(mapply(ic, d$TP, d$TP + d$FN)); E <- t(mapply(ic, d$TN, d$TN + d$FP)); o <- order(S[, 1])
    linhas[[length(linhas) + 1]] <- list(tipo = "grupo", rot = g)
    for (i in o) linhas[[length(linhas) + 1]] <- list(tipo = "estudo", rot = d$Estudo[i], tp = d$TP[i], fp = d$FP[i],
                                                       fn = d$FN[i], tn = d$TN[i], S = S[i, ], E = E[i, ])
    if (subtotais && nrow(d) >= 4) { r <- resumo_fit(d)
      linhas[[length(linhas) + 1]] <- list(tipo = "resumo", rot = paste0("Subtotal ", tolower(g), " (k = ", nrow(d), ")"), r = r) }
    linhas[[length(linhas) + 1]] <- list(tipo = "branco")
  }
  rt <- if (univariado) resumo_uni(dat) else resumo_fit(dat)
  linhas[[length(linhas) + 1]] <- list(tipo = "resumo", rot = paste0("Total (k = ", nrow(dat), ")"), r = rt, total = TRUE)
  n <- length(linhas); y <- n:1
  png(arquivo, width = 3600, height = 560 + 125 * n, res = 300)
  par(mar = c(3.6, 0.5, 0.8, 0.5), xpd = NA)
  plot.new(); plot.window(xlim = c(0, 100), ylim = c(0.3, n + 1.6), xaxs = "i", yaxs = "i")
  xs <- c(70, 83.5); xe <- c(85.5, 98.5)                       # painéis de Se e de Sp (escala 0–1)
  px <- function(v, lim) lim[1] + v * (lim[2] - lim[1])
  cab <- n + 1.05; cx <- 0.84
  text(0, cab, "Estudo", adj = 0, font = 2, cex = cx)
  text(c(29, 33.5, 38, 42.5), cab, c("VP", "FP", "FN", "VN"), font = 2, cex = cx)
  text(c(52.5, 64), cab, c("Sensibilidade\n(IC95%)", "Especificidade\n(IC95%)"), font = 2, cex = cx)
  text(mean(xs), cab, "Sensibilidade", font = 2, cex = cx); text(mean(xe), cab, "Especificidade", font = 2, cex = cx)
  segments(0, n + 0.55, 100.5, n + 0.55, lwd = 0.8)
  for (lim in list(xs, xe)) {
    segments(lim[1], 0.55, lim[2], 0.55); tk <- seq(0, 1, 0.2)
    segments(px(tk, lim), 0.55, px(tk, lim), 0.45); text(px(tk, lim), 0.25, fmt(tk, 1), cex = 0.72)
    segments(px(tk, lim), 0.55, px(tk, lim), n + 0.45, col = "grey90", lwd = 0.6)
  }
  segments(px(rt$se, xs), 0.55, px(rt$se, xs), n + 0.45, lty = 3, col = "grey35")
  segments(px(rt$sp, xe), 0.55, px(rt$sp, xe), n + 0.45, lty = 3, col = "grey35")
  for (j in seq_along(linhas)) { L <- linhas[[j]]; yy <- y[j]
    if (L$tipo == "grupo") text(0, yy, L$rot, adj = 0, font = 2, cex = cx)
    if (L$tipo == "estudo") {
      rot <- if (!is.null(marcas) && L$rot %in% names(marcas)) bquote(.(L$rot)^.(marcas[[L$rot]])) else L$rot
      text(1.5, yy, rot, adj = 0, cex = cx); text(c(29, 33.5, 38, 42.5), yy, c(L$tp, L$fp, L$fn, L$tn), cex = cx)
      text(52.5, yy, sprintf("%s (%s–%s)", fmt(L$S[1]), fmt(L$S[2]), fmt(L$S[3])), cex = cx)
      text(64, yy, sprintf("%s (%s–%s)", fmt(L$E[1]), fmt(L$E[2]), fmt(L$E[3])), cex = cx)
      segments(px(L$S[2], xs), yy, px(L$S[3], xs), yy, lwd = 1.1); points(px(L$S[1], xs), yy, pch = 15, cex = 0.8)
      segments(px(L$E[2], xe), yy, px(L$E[3], xe), yy, lwd = 1.1); points(px(L$E[1], xe), yy, pch = 15, cex = 0.8)
    }
    if (L$tipo == "resumo") { r <- L$r; ft <- if (isTRUE(L$total)) 2 else 3
      text(1.5, yy, L$rot, adj = 0, font = ft, cex = cx)
      text(52.5, yy, sprintf("%s (%s–%s)", fmt(r$se), fmt(r$se_ci[1]), fmt(r$se_ci[2])), font = ft, cex = cx)
      text(64, yy, sprintf("%s (%s–%s)", fmt(r$sp), fmt(r$sp_ci[1]), fmt(r$sp_ci[2])), font = ft, cex = cx)
      cor <- if (isTRUE(L$total)) "grey15" else "grey60"
      polygon(px(c(r$se_ci[1], r$se, r$se_ci[2], r$se), xs), yy + c(0, 0.28, 0, -0.28), col = cor, border = NA)
      polygon(px(c(r$sp_ci[1], r$sp, r$sp_ci[2], r$sp), xe), yy + c(0, 0.28, 0, -0.28), col = cor, border = NA)
    }
  }
  mtext(paste0("VP, FP, FN, VN: verdadeiros positivos, falsos positivos, falsos negativos, verdadeiros negativos. IC95% exato (Clopper-Pearson) por estudo; ", if (univariado) "losango: modelos univariados de efeitos aleatórios (correlação do modelo bivariado estimada no limite)." else "losangos: modelo bivariado (Reitsma)."),
        side = 1, line = 1.9, cex = 0.6, adj = 0)
  if (!is.null(nota)) mtext(bquote(phantom()^.(marcas[[1]]) * .(nota)), side = 1, line = 2.8, cex = 0.6, adj = 0)
  dev.off()
}
forest_dta(ccr_p,   "figuras/Fig_forest_CCR.png", "Câncer colorretal × controles", subtotais = TRUE)
forest_dta(aa_p,    "figuras/Fig_forest_adenoma_avancado.png", "Adenoma avançado × controles")
forest_dta(inicial, "figuras/Fig_forest_CCR_estadio_I_II.png", "CCR estádio I e II × controles",
           marcas = c("Chen YX 2023" = "a"), univariado = TRUE,
           nota = " Inclui casos de estádio 0 (AJCC 8ª ed.); o artigo não informa quantos.")

# ---------------------------------------------------------------------
# SROC (elipses no padrão RevMan; quadrado 1:1)
# Revisão de 01/12/2026: semieixos crescem com a raiz quadrada do nº de doentes (vertical) e de não doentes
# (horizontal), a partir de um mínimo fixo; as elipses são desenhadas antes da curva e das regiões, que ficam
# por cima; região de confiança em traço mais espesso; sem nota interna (descrição na legenda da tese);
# gravação com ragg em 300 dpi (o dispositivo png anterior registrava 72 dpi nos metadados).
# ---------------------------------------------------------------------
rc <- resumo_fit(ccr_p); f <- rc$fit
ndoe <- ccr_p$TP + ccr_p$FN; nnao <- ccr_p$FP + ccr_p$TN
alt  <- 0.008 + 0.040 * sqrt(ndoe / max(ndoe))   # semieixo vertical (sensibilidade)
larg <- 0.008 + 0.040 * sqrt(nnao / max(nnao))   # semieixo horizontal (1 − especificidade)
elipse <- function(x, y, a, b, ...) { t <- seq(0, 2 * pi, length.out = 100); polygon(x + a * cos(t), y + b * sin(t), ...) }
cor_sangue <- adjustcolor("grey60", 0.75); cor_fezes <- adjustcolor("white", 0.75)
ragg::agg_png("figuras/Fig_SROC_CCR.png", width = 2400, height = 2400, res = 300, units = "px")
par(mar = c(4.6, 5, 1, 1), pty = "s", ann = FALSE)   # ann = FALSE suprime os rótulos em inglês do mada
plot(c(0, 1), c(0, 1), type = "n", xlim = c(0, 1), ylim = c(0, 1), axes = FALSE)
ordem <- order(-(alt * larg))                      # maiores primeiro, para não encobrir os menores
for (i in ordem) elipse(ccr_p$FP[i] / nnao[i], ccr_p$TP[i] / ndoe[i], larg[i], alt[i],
                        col = if (ccr_p$Especime[i] == "Sangue") cor_sangue else cor_fezes, border = "grey25", lwd = 0.6)
par(new = TRUE)
plot(f, sroclwd = 2.4, predict = TRUE, xlim = c(0, 1), ylim = c(0, 1))   # curva SROC e regiões por cima das elipses
ROCellipse(f, level = 0.95, add = TRUE, pch = NA, lwd = 2.8, col = "grey50") # região de confiança em cinza, distinta da curva
par(ann = TRUE)
title(xlab = "1 − especificidade (taxa de falsos positivos)", ylab = "Sensibilidade")
points(1 - rc$sp, rc$se, pch = 23, bg = "grey10", cex = 2)
legend("bottomright", c("Sangue", "Fezes", "Estimativa resumida", "Curva SROC", "Região de confiança 95%", "Região de predição 95%"),
       pch = c(21, 21, 23, NA, NA, NA), pt.bg = c(cor_sangue, cor_fezes, "grey10", NA, NA, NA), col = c("grey25", "grey25", "black", "black", "grey50", "black"),
       pt.cex = c(1.4, 1.4, 1.6, 1, 1, 1), lty = c(NA, NA, NA, 1, 1, 3), lwd = c(NA, NA, NA, 2.4, 2.8, 1), bty = "n", cex = 0.95)
dev.off()

# ---------------------------------------------------------------------
# Deeks (funil): ln DOR no eixo x (escala log da DOR), 1/√ESS no eixo y; reta de regressão ponderada por ESS
# ---------------------------------------------------------------------
d <- ccr_p[, c("TP", "FP", "FN", "TN")] + 0.5; lnDOR <- log((d$TP * d$TN) / (d$FP * d$FN))
ESS <- 4 * (d$TP + d$FN) * (d$FP + d$TN) / (d$TP + d$FN + d$FP + d$TN); invr <- 1 / sqrt(ESS)
m <- lm(lnDOR ~ invr, weights = ESS); p <- summary(m)$coefficients[2, 4]
png("figuras/Fig_Deeks_CCR.png", width = 2400, height = 2200, res = 300)
par(mar = c(5, 5, 1, 1))
xl <- range(c(exp(lnDOR), 1)) * c(0.7, 1.4)
plot(exp(lnDOR), invr, log = "x", pch = 21, bg = "grey70", cex = 1.2, xlim = xl, ylim = c(0, max(invr) * 1.1), xaxt = "n",
     xlab = "Razão de odds diagnóstica (escala logarítmica)", ylab = "1/√(tamanho efetivo da amostra)")
axis(1, at = c(1, 3, 10, 30, 100, 300, 1000), labels = c(1, 3, 10, 30, 100, 300, 1000))
yy <- seq(0, max(invr) * 1.1, length.out = 50); lines(exp(coef(m)[1] + coef(m)[2] * yy), yy, lty = 2)
legend("bottomright", c("Estudos", "Reta de regressão", paste0("Teste de Deeks (inclinação): P = ", fmt(p))),
       pch = c(21, NA, NA), pt.bg = c("grey70", NA, NA), lty = c(NA, 2, NA), bty = "n", cex = 0.85)
dev.off()
cat("Deeks: p =", round(p, 3), "\nPronto: figuras/Fig_*.png\n")
options(OutDec = ".")   # devolve o ponto decimal ao R
