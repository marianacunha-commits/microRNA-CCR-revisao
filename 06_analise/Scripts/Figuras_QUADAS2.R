# Figuras QUADAS-2 da tese (resumo por domínio e semáforo por estudo), a partir de QUADAS2_final_consenso.xlsx.
# Uso: Rscript Figuras_QUADAS2.R QUADAS2_final_consenso.xlsx pasta_saida
library(readxl); library(grid); library(ragg)
a <- commandArgs(TRUE); out <- a[2]
q <- suppressMessages(read_excel(a[1], col_types = "text")); q <- q[!is.na(q$Estudo) & grepl("^[0-9]+$", q[[1]]), ]
q <- q[order(tolower(q$Estudo)), ]; n <- nrow(q)
dom <- c("D1 Seleção", "D2 Teste índice", "D3 Padrão de referência", "D4 Fluxo e tempo", "Aplic. seleção", "Aplic. teste índice", "Aplic. padrão de referência")
cor <- c(Baixo = "#2E7D32", Incerto = "#F2B705", Alto = "#C62828"); fam <- "Arial"
# ---- Figura 2: resumo
resumo <- function() {
  grid.newpage(); grid.rect(gp = gpar(fill = "white", col = NA))
  painel <- function(x0, cols, rot, tit) {
    pushViewport(viewport(x = x0, y = 0.60, width = 0.325, height = 0.60, just = c("left", "centre")))
    grid.text(tit, 0, 1.08, just = "left", gp = gpar(fontfamily = fam, fontsize = 13, fontface = "bold"))
    k <- length(cols); h <- 0.62 / k * 1.0
    for (i in seq_len(k)) { y <- 1 - (i - 0.5) / k; tb <- table(factor(q[[cols[i]]], levels = names(cor))); x <- 0
      grid.text(rot[i], -0.015, y, just = "right", gp = gpar(fontfamily = fam, fontsize = 11.5))
      for (j in names(cor)) { w <- tb[[j]] / n; if (w > 0) { grid.rect(x, y, w, 0.58 / k, just = c("left", "centre"), gp = gpar(fill = cor[j], col = "white", lwd = 1.5))
        if (tb[[j]] >= 3) grid.text(tb[[j]], x + w / 2, y, gp = gpar(fontfamily = fam, fontsize = 11, fontface = "bold", col = if (j == "Incerto") "black" else "white")) }; x <- x + w } }
    grid.lines(c(0, 1), c(-0.02, -0.02)); for (t in seq(0, 1, 0.2)) { grid.lines(c(t, t), c(-0.02, -0.04)); grid.text(100 * t, t, -0.09, gp = gpar(fontfamily = fam, fontsize = 11)) }
    grid.text(sprintf("%% dos %d estudos (número nas barras)", n), 0.5, -0.2, gp = gpar(fontfamily = fam, fontsize = 10.5)); popViewport() }
  painel(0.155, dom[1:4], c("Seleção de pacientes", "Teste índice", "Padrão de referência", "Fluxo e tempo"), "Risco de viés")
  painel(0.655, dom[5:7], c("Seleção de pacientes", "Teste índice", "Padrão de referência"), "Preocupação de aplicabilidade")
  for (i in 1:3) { x <- 0.38 + (i - 1) * 0.085; grid.rect(x, 0.04, 0.024, 0.03, just = c("left", "centre"), gp = gpar(fill = cor[i], col = NA))
    grid.text(names(cor)[i], x + 0.033, 0.04, just = "left", gp = gpar(fontfamily = fam, fontsize = 11.5)) } }
agg_png(file.path(out, "QUADAS2_resumo.png"), width = 3300, height = 1020, res = 300); resumo(); invisible(dev.off())
# ---- Figura 3: semáforo
sinal <- c(Baixo = "+", Incerto = "?", Alto = "−")
semaforo <- function() {
  grid.newpage(); grid.rect(gp = gpar(fill = "white", col = NA))
  Hin <- 1.25 + n * 0.177 + 0.55; yy <- function(i) 1 - (1.25 + (i - 0.5) * 0.177) / Hin
  xs <- c(0.38, 0.465, 0.55, 0.635, 0.755, 0.84, 0.925)
  rot <- c("D1\nSeleção", "D2\nTeste\níndice", "D3\nPadrão de\nreferência", "D4\nFluxo e\ntempo", "A1\nSeleção", "A2\nTeste\níndice", "A3\nPadrão de\nreferência")
  grid.text("Risco de viés", mean(xs[1:4]), 1 - 0.22 / Hin, gp = gpar(fontfamily = fam, fontsize = 11, fontface = "bold"))
  grid.text("Aplicabilidade", mean(xs[5:7]), 1 - 0.22 / Hin, gp = gpar(fontfamily = fam, fontsize = 11, fontface = "bold"))
  for (j in 1:7) grid.text(rot[j], xs[j], 1 - 0.95 / Hin, just = c("centre", "bottom"), gp = gpar(fontfamily = fam, fontsize = 9, lineheight = 1.05))
  grid.lines(c(0.695, 0.695), c(yy(1) - 0.3 * 0.177 / Hin, yy(n) - 0.5 * 0.177 / Hin), gp = gpar(col = "grey45"))
  for (i in seq_len(n)) { grid.text(q$Estudo[i], 0.345, yy(i), just = "right", gp = gpar(fontfamily = fam, fontsize = 9.5))
    for (j in 1:7) { v <- q[[dom[j]]][i]; grid.circle(xs[j], yy(i), r = unit(0.065, "in"), gp = gpar(fill = cor[v], col = NA))
      grid.text(sinal[v], xs[j], yy(i), gp = gpar(fontfamily = fam, fontsize = 8, fontface = "bold", col = if (v == "Incerto") "black" else "white")) } }
  lg <- c("Baixo (+)", "Incerto (?)", "Alto (−)")
  for (i in 1:3) { x <- 0.40 + (i - 1) * 0.135; grid.rect(x, 0.22 / Hin, 0.03, 0.07 / Hin, just = c("left", "centre"), gp = gpar(fill = cor[i], col = NA))
    grid.text(lg[i], x + 0.04, 0.22 / Hin, just = "left", gp = gpar(fontfamily = fam, fontsize = 9.5)) } }
Hin <- 1.25 + n * 0.177 + 0.55
agg_png(file.path(out, "QUADAS2_semaforo_por_estudo.png"), width = 2160, height = round(Hin * 300), res = 300); semaforo(); invisible(dev.off())
cat("ok", n, "estudos\n")
