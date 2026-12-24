# =====================================================================
# Compara cada saída gerada pelos roteiros com a versão usada na tese
# (pasta Referencia/ e pasta Figuras/) e registra as versões do R e dos
# pacotes. Resultado esperado: 25 de 25 itens idênticos.
# =====================================================================
igual <- c()
compara <- function(item, a, b) {
  igual <<- c(igual, identical(a, b))
  cat(format(item, width = 52), if (identical(a, b)) "idêntico\n" else "DIFERE\n")
}

# Tabelas em CSV
for (f in list.files("../Referencia/tabelas"))
  compara(f, read.csv(file.path("../Referencia/tabelas", f)), read.csv(file.path("tabelas", f)))
compara("Analises_complementares.csv", read.csv("../Referencia/Analises_complementares.csv"), read.csv("Analises_complementares.csv"))

# Planilha do GRADE
g <- "GRADE/GRADE_DTA_corrigido_24nov2026_bruto.xlsx"
for (aba in c("Estimativas e IP", "Efeitos por 1.000", "Imprecisão GRADE 37", "Certeza por desfecho", "Sumário de achados (SoF)"))
  compara(paste("GRADE:", aba), openxlsx::read.xlsx(file.path("../Referencia", g), aba), openxlsx::read.xlsx(g, aba))

# Figuras (comparação pela soma de verificação MD5 do arquivo)
md5 <- function(f) unname(tools::md5sum(f))
for (f in c("Fig_forest_CCR.png", "Fig_SROC_CCR.png", "Fig_forest_adenoma_avancado.png", "Fig_forest_CCR_estadio_I_II.png", "Fig_Deeks_CCR.png"))
  compara(f, md5(file.path("../Figuras", f)), md5(file.path("figuras", f)))
for (f in c("QUADAS2_resumo.png", "QUADAS2_semaforo_por_estudo.png", "Fluxograma_PRISMA_2020.png"))
  compara(f, md5(file.path("../Figuras", f)), md5(file.path("figuras_QUADAS2_PRISMA", f)))

cat("\nItens idênticos:", sum(igual), "de", length(igual), "\n")

# Versões
R.version.string
for (p in c("mada", "metafor", "lme4", "MASS", "readxl", "dplyr", "tidyr", "ggplot2", "stringr", "ragg", "openxlsx")) cat(format(p, width = 10), as.character(packageVersion(p)), "\n")
