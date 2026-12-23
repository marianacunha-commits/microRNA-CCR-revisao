# =====================================================================================
# Reprodução completa das análises da tese — microRNAs circulantes e fecais na neoplasia colorretal
# Uso: abrir o R ou o RStudio NESTA pasta (06_analise) e executar:  source("executar_pacote.R")
#      ou, no terminal, dentro desta pasta:  Rscript executar_pacote.R
# O roteiro roda todos os scripts a partir dos dados em Dados/, grava as saídas em Saidas/ e compara
# cada saída com as versões de referência usadas na tese (Referencia/ e Figuras/).
# Pacotes: mada, MASS, metafor, lme4, readxl, dplyr, tidyr, ggplot2, stringr, ragg, openxlsx, grid
# =====================================================================================
BASE <- normalizePath(getwd()); stopifnot("Execute este roteiro dentro da pasta '06_analise'" = file.exists(file.path(BASE, "Dados", "Banco_R_metanalise.csv")))
pk <- c("mada", "MASS", "metafor", "lme4", "readxl", "dplyr", "tidyr", "ggplot2", "stringr", "ragg", "openxlsx"); falta <- pk[!vapply(pk, requireNamespace, TRUE, quietly = TRUE)]
if (length(falta)) install.packages(falta)
RS <- file.path(R.home("bin"), "Rscript"); SAI <- file.path(BASE, "Saidas"); unlink(SAI, recursive = TRUE); dir.create(SAI)
roda <- function(rotulo, script, args = character(), wd = SAI) { old <- setwd(wd); on.exit(setwd(old)); Sys.setenv(AUDIT_BASE = BASE)
  n <- sum(grepl("^log_", list.files(SAI))) + 1; log <- file.path(SAI, sprintf("log_%d.txt", n))
  out <- suppressWarnings(system2(RS, c(shQuote(file.path(BASE, "Scripts", script)), shQuote(args)), stdout = TRUE, stderr = TRUE)); writeLines(out, log)
  st <- attr(out, "status"); ok <- is.null(st) || identical(as.integer(st), 0L)
  cat(sprintf("%-32s %s\n", rotulo, if (ok) "executado" else paste("ERRO (ver Saidas/", basename(log), ")", sep = ""))); invisible(log) }
file.copy(file.path(BASE, "Dados", "Banco_R_metanalise.csv"), SAI)
cat("\n== Execução ==\n")
roda("1 metanálise (mada)", "Analise_metanalise_miRNA_CCR.R")
roda("2 figuras da metanálise", "Figuras_publicacao.R")
roda("3 análises complementares", "Analises_complementares.R", c(file.path(BASE, "Dados", "Banco_R_metanalise.csv"), file.path(SAI, "Analises_complementares.csv")))
roda("4 GRADE para acurácia", "GRADE_DTA.R")
dir.create(file.path(SAI, "figuras_QUADAS2_PRISMA"))
roda("5 figuras QUADAS-2", "Figuras_QUADAS2.R", c(file.path(BASE, "Dados", "QUADAS2_final_consenso.xlsx"), file.path(SAI, "figuras_QUADAS2_PRISMA")))
roda("6 fluxograma PRISMA", "Fluxograma_PRISMA_2020.R", file.path(SAI, "figuras_QUADAS2_PRISMA"))
roda("7 metarregressão: coeficientes", "Metarregressao_coeficientes_e_especime.R")
# ---- conferência com as versões usadas na tese
cat("\n== Conferência com as saídas de referência usadas na tese ==\n"); res <- data.frame(Item = character(), Resultado = character())
add <- function(i, ok) res[nrow(res) + 1, ] <<- c(i, if (isTRUE(tryCatch(ok, error = function(e) FALSE))) "idêntico" else "DIFERE ou ausente")
for (f in list.files(file.path(BASE, "Referencia", "tabelas"))) add(paste("tabela", f), identical(read.csv(file.path(BASE, "Referencia", "tabelas", f)), read.csv(file.path(SAI, "tabelas", f))))
add("Analises_complementares.csv", identical(read.csv(file.path(BASE, "Referencia", "Analises_complementares.csv")), read.csv(file.path(SAI, "Analises_complementares.csv"))))
g1 <- file.path(BASE, "Referencia", "GRADE", "GRADE_DTA_corrigido_24nov2026_bruto.xlsx"); g2 <- file.path(SAI, "GRADE", "GRADE_DTA_corrigido_24nov2026_bruto.xlsx")
for (s in c("Estimativas e IP", "Efeitos por 1.000", "Imprecisão GRADE 37", "Certeza por desfecho", "Sumário de achados (SoF)")) add(paste("GRADE:", s), identical(openxlsx::read.xlsx(g1, s), openxlsx::read.xlsx(g2, s)))
md5 <- function(f) unname(tools::md5sum(f)); for (f in c("Fig_forest_CCR.png", "Fig_SROC_CCR.png", "Fig_forest_adenoma_avancado.png", "Fig_forest_CCR_estadio_I_II.png", "Fig_Deeks_CCR.png")) add(paste("figura", f), md5(file.path(BASE, "Figuras", f)) == md5(file.path(SAI, "figuras", f)))
for (f in c("QUADAS2_resumo.png", "QUADAS2_semaforo_por_estudo.png", "Fluxograma_PRISMA_2020.png")) add(paste("figura", f), md5(file.path(BASE, "Figuras", f)) == md5(file.path(SAI, "figuras_QUADAS2_PRISMA", f)))
print(res, right = FALSE, row.names = FALSE); write.csv(res, file.path(SAI, "Conferencia_com_a_referencia.csv"), row.names = FALSE, fileEncoding = "UTF-8")
cat("\nItens idênticos:", sum(res$Resultado == "idêntico"), "de", nrow(res), "\n", R.version.string, "| mada", as.character(packageVersion("mada")), "| metafor", as.character(packageVersion("metafor")), "\n")
