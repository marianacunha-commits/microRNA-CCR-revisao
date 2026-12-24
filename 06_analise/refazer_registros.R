# =====================================================================================
# Refaz os registros de entrada e saída do R (pasta Registros/)
# Uso: abrir o R ou o RStudio NESTA pasta e executar:  source("refazer_registros.R")
# Cada roteiro da pasta Scripts/ roda em uma sessão nova do R pelo comando R CMD BATCH, que
# grava em um arquivo de texto todos os comandos (linhas iniciadas por > ou +) e todas as
# respostas do R. Os resultados vão para a pasta Saidas/. Tempo aproximado: um minuto.
# =====================================================================================
stopifnot("Execute este roteiro na pasta que contém Dados, Scripts e Registros" = file.exists("Dados/Banco_R_metanalise.csv"))
pk <- c("mada", "MASS", "metafor", "lme4", "readxl", "dplyr", "tidyr", "ggplot2", "stringr", "ragg", "openxlsx")
falta <- pk[!vapply(pk, requireNamespace, TRUE, quietly = TRUE)]; if (length(falta)) install.packages(falta)
for (d in c("Registros", "Saidas/figuras_QUADAS2_PRISMA")) dir.create(d, recursive = TRUE, showWarnings = FALSE)
invisible(file.copy("Dados/Banco_R_metanalise.csv", "Saidas", overwrite = TRUE))
perfil <- tempfile(fileext = ".R"); writeLines("options(width = 118)", perfil)   # largura das linhas impressas
Sys.setenv(AUDIT_BASE = "..", R_PROFILE_USER = perfil)
registra <- function(registro, roteiro, argumentos = character()) {
  volta <- setwd("Saidas"); on.exit(setwd(volta))
  a <- c("CMD", "BATCH", "--no-save", "--no-restore", "--no-timing", "--quiet",
         if (length(argumentos)) shQuote(paste(c("--args", argumentos), collapse = " ")),
         shQuote(paste0("../Scripts/", roteiro)), shQuote(paste0("../Registros/", registro, ".txt")))
  estado <- system2(file.path(R.home("bin"), "R"), a)
  cat(format(registro, width = 50), if (estado == 0) "gravado\n" else "ERRO (ver o fim do arquivo)\n")
}
registra("Registro 1 - Metanalise", "Analise_metanalise_miRNA_CCR.R")
registra("Registro 2 - Analises complementares", "Analises_complementares.R", c("Banco_R_metanalise.csv", "Analises_complementares.csv"))
registra("Registro 3 - Metarregressao e especime", "Metarregressao_coeficientes_e_especime.R")
registra("Registro 4 - GRADE", "GRADE_DTA.R")
registra("Registro 5 - Tabelas de resultados", "Tabelas_gravadas.R")
registra("Registro 7 - Figuras da metanalise", "Figuras_publicacao.R")
registra("Registro 8 - Figuras do QUADAS-2", "Figuras_QUADAS2.R", c("../Dados/QUADAS2_final_consenso.xlsx", "figuras_QUADAS2_PRISMA"))
registra("Registro 9 - Fluxograma PRISMA", "Fluxograma_PRISMA_2020.R", "figuras_QUADAS2_PRISMA")
registra("Registro 6 - Conferencia das saidas", "Conferencia_das_saidas.R")
