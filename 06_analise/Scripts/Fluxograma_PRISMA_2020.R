# Fluxograma PRISMA 2020 (Page et al., 2021; McInnes et al., 2018) — versão de 24/11/2026.
# Uso: Rscript Fluxograma_PRISMA_2020.R pasta_saida
library(grid); library(ragg)
out <- commandArgs(TRUE)[1]; if (is.na(out)) out <- "."
roxo <- "#2E1A47"; lil <- "#ECE8F3"; inc <- "#F4F2F9"; cinza <- "#D9D9D9"
W <- 11.69; H <- 8.27
bx <- function(x0, x1, y0, y1, txt, fill = "white", bold = FALSE, just = "left", cex = 1, col = "black", lwd = 1.3, lh = 1.12) {
  grid.rect(x0, H - y1, x1 - x0, y1 - y0, just = c("left", "bottom"), default.units = "in", gp = gpar(fill = fill, col = col, lwd = lwd))
  if (just == "left") grid.text(txt, x0 + 0.05, H - (y0 + y1) / 2, just = c("left", "centre"), default.units = "in",
    gp = gpar(fontfamily = "Arial", fontsize = 8.1 * cex, fontface = if (bold) "bold" else "plain", lineheight = lh))
  else grid.text(txt, (x0 + x1) / 2, H - (y0 + y1) / 2, default.units = "in",
    gp = gpar(fontfamily = "Arial", fontsize = 8.1 * cex, fontface = if (bold) "bold" else "plain", lineheight = 1.12, col = col)) }
seta <- function(x0, y0, x1, y1) grid.lines(c(x0, x1), H - c(y0, y1), default.units = "in",
  arrow = arrow(length = unit(0.08, "in"), type = "closed"), gp = gpar(lwd = 1.5, fill = "black"))
lado <- function(y0, y1, txt) { grid.rect(0.36, H - y1, 0.38, y1 - y0, just = c("left", "bottom"), default.units = "in", gp = gpar(fill = lil, col = roxo, lwd = 1.3))
  grid.text(txt, 0.55, H - (y0 + y1) / 2, rot = 90, default.units = "in", gp = gpar(fontfamily = "Arial", fontsize = 10.5, fontface = "bold", col = roxo)) }
desenha <- function() {
  grid.newpage(); grid.rect(gp = gpar(fill = "white", col = NA))
  grid.rect(0.90, H - 0.62, 6.00, 0.32, just = c("left", "bottom"), default.units = "in", gp = gpar(fill = roxo, col = NA))
  grid.text("Identificação de estudos via bases de dados e registros", 3.90, H - 0.46, default.units = "in", gp = gpar(fontfamily = "Arial", fontsize = 10, fontface = "bold", col = "white"))
  grid.rect(7.31, H - 0.62, 4.15, 0.32, just = c("left", "bottom"), default.units = "in", gp = gpar(fill = cinza, col = NA))
  grid.text("Identificação de estudos via outros métodos", 9.385, H - 0.46, default.units = "in", gp = gpar(fontfamily = "Arial", fontsize = 10, fontface = "bold"))
  lado(0.80, 1.90, "Identificação"); lado(2.20, 5.16, "Triagem"); lado(5.46, 6.91, "Incluídos")
  bx(0.90, 3.60, 0.80, 1.90, "Registros identificados de:\nBases de dados (n = 5.350)\n    MEDLINE/PubMed (n = 901)\n    Embase (n = 1.257)\n    Scopus (n = 1.443)\n    Web of Science (n = 1.749)\nRegistros de ensaios clínicos (n = 0)")
  bx(3.95, 6.90, 0.85, 1.65, "Registros removidos antes da triagem:\n    Registros duplicados (n = 2.897)\n    Marcados como inelegíveis por ferramentas de\nautomação (n = 0)\n    Removidos por outros motivos (n = 33)")
  bx(7.31, 9.31, 0.85, 1.55, "Registros identificados de:\n    Sites (n = 0)\n    Organizações (n = 0)\n    Busca de citações (n = 2)")
  bx(0.90, 3.60, 2.20, 2.58, "Registros triados (n = 2.420)", just = "centre")
  bx(3.95, 6.90, 2.20, 2.58, "Registros excluídos (n = 2.190)")
  bx(0.90, 3.60, 2.90, 3.30, "Relatórios buscados para recuperação (n = 230)", just = "centre")
  bx(3.95, 6.90, 2.90, 3.30, "Relatórios não recuperados (n = 12)")
  bx(7.31, 9.31, 2.90, 3.30, "Relatórios buscados para recuperação\n(n = 2)", just = "centre")
  bx(9.61, 11.46, 2.90, 3.30, "Relatórios não recuperados (n = 0)")
  bx(0.90, 3.60, 4.16, 4.57, "Relatórios avaliados quanto à elegibilidade (n = 218)", just = "centre")
  bx(3.95, 6.90, 3.60, 5.16, paste("Relatórios excluídos (n = 179):", "    Controles sem colonoscopia negativa documentada\n(n = 99)", "    Objetivo não diagnóstico (n = 19)",
    "    Teste índice não é microRNA (n = 17)", "    Sem dados para matriz 2×2 (n = 12)", "    Espécime inelegível (n = 10)", "    Estudo animal, in vitro ou in silico (n = 9)",
    "    Tipo de publicação inelegível (n = 8)", "    Condição-alvo inelegível ou dados não separáveis (n = 2)", "    População sobreposta a estudo incluído (n = 2)", "    População inelegível (n = 1)", sep = "\n"), cex = 0.93, lh = 1.02)
  bx(7.31, 9.31, 4.16, 4.57, "Relatórios avaliados quanto à\nelegibilidade (n = 2)", just = "centre")
  bx(9.61, 11.46, 4.00, 4.72, "Relatórios excluídos (n = 2):\n    Controles sem colonoscopia\nnegativa documentada (n = 1)\n    Espécime inelegível (n = 1)")
  bx(0.90, 6.90, 5.46, 5.91, "Estudos incluídos na revisão (n = 39)\nRelatórios de estudos incluídos (n = 39)", fill = inc, bold = TRUE, just = "centre", cex = 1.15)
  bx(0.90, 3.60, 6.16, 6.91, "Estudos na metanálise principal:\n    Câncer colorretal × controles: 28\n    (sangue 14; fezes 14)\n    Adenoma avançado × controles: 8\n    Câncer colorretal estádios I–II × controles: 5")
  bx(3.95, 6.90, 6.16, 6.91, "Apenas análises de sensibilidade:\n    Câncer colorretal: 11\n    Adenoma avançado: 4")
  seta(3.60, 1.35, 3.95, 1.35); seta(2.25, 1.90, 2.25, 2.20); seta(3.60, 2.39, 3.95, 2.39); seta(2.25, 2.58, 2.25, 2.90)
  seta(3.60, 3.10, 3.95, 3.10); seta(2.25, 3.30, 2.25, 4.16); seta(3.60, 4.365, 3.95, 4.365); seta(2.25, 4.57, 2.25, 5.46); seta(2.25, 5.91, 2.25, 6.16)
  seta(8.31, 1.55, 8.31, 2.90); seta(9.31, 3.10, 9.61, 3.10); seta(8.31, 3.30, 8.31, 4.16); seta(9.31, 4.365, 9.61, 4.365)
  grid.text(paste("Busca em 17 e 18/08/2026, sem restrição de idioma ou data. Duplicados: 2.885 removidos por DOI e título normalizado antes da importação e 12 no Rayyan. Outros motivos: 33 livros ou capítulos de livro na exportação da Web of Science.",
    "Triagem e texto completo por duas revisoras independentes.",
    "Busca de citações: referências dos estudos incluídos conferidas contra os registros da busca; 2 relatórios não capturados foram avaliados e excluídos. Um estudo pode contribuir para mais de uma análise; as contagens do último nível não somam 39.",
    "Adaptado de Page MJ, et al. BMJ 2021;372:n71 e McInnes MDF, et al. JAMA 2018;319(4):388–96 (PRISMA-DTA).", sep = "\n"),
    0.45, H - 7.12, just = c("left", "top"), default.units = "in", gp = gpar(fontfamily = "Arial", fontsize = 6.4, col = "grey30", lineheight = 1.15)) }
agg_png(file.path(out, "Fluxograma_PRISMA_2020.png"), width = 3508, height = 2482, res = 300); desenha(); invisible(dev.off())
quartz(file = file.path(out, "Fluxograma_PRISMA_2020.pdf"), type = "pdf", width = W, height = H, family = "Arial"); desenha(); invisible(dev.off()); cat("ok\n")
