# =====================================================================
# GRADE-DTA corrigido — miRNAs circulantes e fecais na detecção do CCR,
# do adenoma avançado e do CCR estádio I e II (tese de doutorado)
# Versão: 20/11/2026 (sobre o consenso M.C. × V.R. de 17/11/2026)
#
# Sem nenhum número digitado à mão, este script:
#   1. Reajusta o modelo bivariado (Reitsma; pacote mada) das 3 perguntas a
#      partir do banco congelado (Banco_R_metanalise_1.csv).
#   2. Calcula Se/Sp (IC95%), τ², correlação, intervalo de predição (z, como
#      na tese, e t com k − 2 gl) e o teste de Deeks (k ≥ 10).
#   3. Calcula VP/FN/VN/FP por 1.000 com prevalências conferidas nas fontes
#      primárias (n/N de cada estudo).
#   4. Julga a IMPRECISÃO pelo algoritmo da GRADE guidance 37
#      (Mustafa et al., J Clin Epidemiol 2024;165:111189):
#        a) abordagem do IC contra limiares de julgamento pré-definidos —
#           o protocolo não pré-definiu limiares, logo não é aplicável;
#        b) tamanho ótimo de informação (OIS/RIS) com a margem de erro dada
#           como exemplo pela própria guidance (0,10 de sensibilidade;
#           §3.5) — conferido também com 0,05;
#        c) Tabela 1 da guidance (§3.7): se o OIS é atingido e a inconsistência
#           já foi rebaixada, a imprecisão é atribuída à inconsistência e não
#           é rebaixada de novo (evita dupla contagem).
#   5. Mantém os demais domínios do consenso de 17/11, recalcula
#      rebaixamentos e certeza (ponto de partida alta; piso muito baixa).
#   6. Exporta planilha corrigida, Sumário de Achados (SoF), textos e figura.
# =====================================================================

options(timeout = 600, repos = c(CRAN = "https://cloud.r-project.org"))
if (!isTRUE(l10n_info()[["UTF-8"]])) stop("Abra o R/RStudio com codificação UTF-8.")
pkgs <- c("mada", "MASS", "metafor", "lme4", "readxl", "dplyr", "tidyr",
          "ggplot2", "stringr", "ragg", "openxlsx")
novos <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(novos)) install.packages(novos)
suppressPackageStartupMessages(invisible(lapply(pkgs, library, character.only = TRUE)))
select <- dplyr::select; filter <- dplyr::filter

# ---- 0. Caminhos ------------------------------------------------------
BASE <- Sys.getenv("AUDIT_BASE", getwd())
banco_f <- file.path(BASE, "Dados", "Banco_R_metanalise.csv")
grade_f <- file.path(BASE, "Dados", "GRADE_DTA_consenso_final_17nov2026.xlsx")
saida <- file.path(BASE, "Saidas", "GRADE")
dir.create(saida, showWarnings = FALSE, recursive = TRUE)
stopifnot(file.exists(banco_f), file.exists(grade_f))

# ---- 1. Prevalências (conferidas nas fontes primárias em 20/11/2026) ---
# Mesmas prevalências e rótulos do script final da tese (16/11/2026), com uma
# única correção: adenoma avançado pós-FIT positivo = 2.135/27.176 = 7,86%
# (o script de 16/11 citava 2.135/27.176 no comentário, mas usava 0,081,
# que é 2.135/26.369, denominador sem os casos de CCR).
cenarios <- tibble::tribble(
  ~Pergunta,                    ~Cenario,                                ~Prev,  ~n,   ~N,    ~Fonte,
  "CCR (k = 28)",               "Rastreamento 0,5% (BLUE-C)",            0.005,   98, 20176, "Imperiale et al., N Engl J Med 2024;390:984-93",
  "CCR (k = 28)",               "Rastreamento 0,8% (ECLIPSE)",           0.008,   65,  7861, "Chung et al., N Engl J Med 2024;390:973-83",
  "CCR (k = 28)",               "Pós-FIT positivo 3,0% (Corley 2017)",   0.030,  807, 27176, "Corley et al., JAMA 2017;317:1631-41 (8-30 dias)",
  "CCR (k = 28)",               "Sintomáticos 3,3% (NICE FIT)",          0.033,  329,  9822, "D'Souza et al., Gut 2021;70:1130-8",
  "Adenoma avançado (k = 8)",   "Rastreamento 6,27% (Ferlitsch 2011)",   0.0627, 2781, 44350, "Ferlitsch et al., JAMA 2011;306:1352-8",
  "Adenoma avançado (k = 8)",   "Pós-FIT positivo 7,86% (Corley 2017)",  0.0786, 2135, 27176, "Corley et al., JAMA 2017 (8-30 dias; adenoma com histologia avançada)",
  "CCR estádio I e II (k = 5)", "Rastreamento 0,39% (ECLIPSE)",          0.0039,   31,  7861, "Chung et al., N Engl J Med 2024 (estádio I 17 + II 14; fonte secundária ASGE)",
  "CCR estádio I e II (k = 5)", "Pós-FIT positivo 1,68% (Corley 2017)",  0.0168,  456, 27176, "Corley et al., JAMA 2017 (estádio I 314 + II 142)")
stopifnot(with(cenarios, all(abs(Prev - n / N) < 0.0006)))   # rótulo arredondado confere com n/N

# ---- 2. Parâmetros da GRADE guidance 37 --------------------------------
MARGEM_G37  <- 0.10   # exemplo de margem de erro dado pela guidance (§3.5)
MARGEM_SENS <- 0.05   # verificação de robustez (margem mais exigente)
ALFA        <- 0.05

# ---- 3. Dados ----------------------------------------------------------
X <- c("TP", "FN", "FP", "TN")
banco <- read.csv(banco_f, encoding = "UTF-8", stringsAsFactors = FALSE)
perg <- list(
  "CCR (k = 28)"               = subset(banco, Analise == "CCR" & Conjunto == "Principal"),
  "Adenoma avançado (k = 8)"   = subset(banco, Analise == "Adenoma avançado" & Conjunto == "Principal"),
  "CCR estádio I e II (k = 5)" = subset(banco, Analise == "CCR estádio I e II"))
stopifnot(vapply(perg, nrow, 1) == c(28, 8, 5))
stopifnot(all(vapply(perg, function(d) !anyDuplicated(d$Estudo), TRUE)))  # 1 matriz por estudo

# ---- 4. Modelo bivariado, heterogeneidade, IP e Deeks ------------------
# Modelo de síntese: bivariado de Reitsma; quando a correlação entre efeitos
# aleatórios é estimada no limite (|ρ| > 0,99, matriz de covariância singular),
# modelos logísticos univariados de efeitos aleatórios separados para Se e Sp
# (Takwoingi et al., Stat Methods Med Res 2017;26:1896-911; Cochrane Handbook
# DTA v2, 2023, cap. 10). Na tese, isso ocorre só no CCR estádio I e II.
# Para Se e Sp, devolve na escala logito: média, EP, τ²; e 20.000 extrações (semente 2026).
modelo <- function(d) {
  f <- reitsma(d[, X], correction.control = "single")
  Psi <- f$Psi; rho <- Psi[1, 2] / sqrt(Psi[1, 1] * Psi[2, 2])
  if (abs(rho) <= 0.99) {
    mu <- coef(f); V <- vcov(f)
    set.seed(2026); s <- MASS::mvrnorm(20000, mu, V)
    list(tipo = "Bivariado (Reitsma)", rho = rho,
         m_se = mu[[1]], ep_se = sqrt(V[1, 1]), t2_se = Psi[1, 1],
         m_sp = -mu[[2]], ep_sp = sqrt(V[2, 2]), t2_sp = Psi[2, 2],
         seS = plogis(s[, 1]), spS = 1 - plogis(s[, 2]))
  } else {
    us <- rma.glmm(measure = "PLO", xi = d$TP, ni = d$TP + d$FN)
    up <- rma.glmm(measure = "PLO", xi = d$TN, ni = d$TN + d$FP)
    set.seed(2026)
    seS <- plogis(rnorm(20000, as.numeric(us$b), us$se))
    spS <- plogis(rnorm(20000, as.numeric(up$b), up$se))
    list(tipo = sprintf("Univariados separados (bivariado com ρ = %.2f, no limite)", rho), rho = NA_real_,
         m_se = as.numeric(us$b), ep_se = us$se, t2_se = us$tau2,
         m_sp = as.numeric(up$b), ep_sp = up$se, t2_sp = up$tau2, seS = seS, spS = spS)
  }
}
mods <- lapply(perg, modelo)

ajusta <- function(d, nome) {
  m <- mods[[nome]]; k <- nrow(d); z <- qnorm(1 - ALFA / 2)
  ic <- function(mu, ep) plogis(mu + c(0, -1, 1) * z * ep)
  se <- ic(m$m_se, m$ep_se); sp <- ic(m$m_sp, m$ep_sp)
  ip <- function(q) list(se = plogis(m$m_se + c(-1, 1) * q * sqrt(m$t2_se + m$ep_se^2)),
                         sp = plogis(m$m_sp + c(-1, 1) * q * sqrt(m$t2_sp + m$ep_sp^2)))
  ipz <- ip(qnorm(.975)); ipt <- ip(qt(.975, df = k - 2))
  rho <- m$rho; uni <- m$tipo
  Psi <- matrix(c(m$t2_se, NA, NA, m$t2_sp), 2)   # τ² de logit(Se) e logit(Sp) = τ² de logit(FPR)
  deeks_b <- deeks_p <- NA_real_
  if (k >= 10) {                  # Deeks et al., J Clin Epidemiol 2005;58:882-93
    dd <- d[, X] + 0.5
    lnDOR <- log((dd$TP * dd$TN) / (dd$FP * dd$FN))
    ESS <- 4 * (dd$TP + dd$FN) * (dd$FP + dd$TN) / rowSums(dd)
    cf <- summary(lm(lnDOR ~ I(1 / sqrt(ESS)), weights = ESS))$coefficients
    deeks_b <- cf[2, 1]; deeks_p <- cf[2, 4]
  }
  tibble::tibble(
    Pergunta = nome, k = k, Casos = sum(d$TP + d$FN), NaoDoentes = sum(d$FP + d$TN),
    Se = se[1], Se_lo = se[2], Se_hi = se[3],
    Sp = sp[1], Sp_lo = sp[2], Sp_hi = sp[3],
    Tau2_Se = Psi[1, 1], Tau2_FPR = Psi[2, 2], Rho = rho,
    IPz_Se = sprintf("%.2f–%.2f", ipz$se[1], ipz$se[2]), IPz_Sp = sprintf("%.2f–%.2f", ipz$sp[1], ipz$sp[2]),
    IPt_Se = sprintf("%.2f–%.2f", ipt$se[1], ipt$se[2]), IPt_Sp = sprintf("%.2f–%.2f", ipt$sp[1], ipt$sp[2]),
    Deeks_b = deeks_b, Deeks_p = deeks_p, Checagem_univariada = uni)
}
est <- dplyr::bind_rows(Map(ajusta, perg, names(perg)))

# ---- 5. Pós-teste e efeitos por 1.000 (mesmo método da tese) ----------
# IC95% por simulação: 20.000 extrações da distribuição conjunta das
# estimativas do modelo bivariado, semente 2026 (Analise_metanalise_miRNA_CCR.R).
pos <- function(p, lr) { o <- p / (1 - p) * lr; o / (1 + o) }
q95 <- function(x) quantile(x, c(.025, .975), names = FALSE)
abs1000 <- dplyr::bind_rows(lapply(names(perg), function(nm) {
  m <- mods[[nm]]
  Se <- plogis(m$m_se); Sp <- plogis(m$m_sp); seS <- m$seS; spS <- m$spS
  cn <- cenarios[cenarios$Pergunta == nm, ]
  dplyr::bind_rows(lapply(seq_len(nrow(cn)), function(i) {
    p <- cn$Prev[i]
    tibble::tibble(Pergunta = nm, Cenario = cn$Cenario[i], Prev = p, n = cn$n[i], N = cn$N[i], Fonte = cn$Fonte[i],
      PosPos = pos(p, Se / (1 - Sp)), PosPos_lo = q95(pos(p, seS / (1 - spS)))[1], PosPos_hi = q95(pos(p, seS / (1 - spS)))[2],
      PosNeg = pos(p, (1 - Se) / Sp), PosNeg_lo = q95(pos(p, (1 - seS) / spS))[1], PosNeg_hi = q95(pos(p, (1 - seS) / spS))[2],
      VP = 1000 * p * Se,             VP_lo = q95(1000 * p * seS)[1],             VP_hi = q95(1000 * p * seS)[2],
      FN = 1000 * p * (1 - Se),       FN_lo = q95(1000 * p * (1 - seS))[1],       FN_hi = q95(1000 * p * (1 - seS))[2],
      FP = 1000 * (1 - p) * (1 - Sp), FP_lo = q95(1000 * (1 - p) * (1 - spS))[1], FP_hi = q95(1000 * (1 - p) * (1 - spS))[2],
      VN = 1000 * (1 - p) * Sp,       VN_lo = q95(1000 * (1 - p) * spS)[1],       VN_hi = q95(1000 * (1 - p) * spS)[2])
  }))
}))
# VN por diferença (revisão de 01/12/2026): cada linha soma 1.000 após o arredondamento
abs1000 <- dplyr::mutate(abs1000, VN = 1000 - round(VP) - round(FN) - round(FP))
fmt <- function(x, lo, hi) sprintf("%.0f (%.0f a %.0f)", x, lo, hi)
pct <- function(x, lo, hi, d) sprintf(paste0("%.", d, "f%% (%.", d, "f–%.", d, "f%%)"), 100 * x, 100 * lo, 100 * hi)

# ---- 6. Imprecisão — GRADE guidance 37 ---------------------------------
# OIS para estimar uma proporção com margem de erro d (aproximação normal,
# como no apêndice da guidance): n = z² · p(1 − p) / d²
ois <- function(p, d) ceiling(qnorm(1 - ALFA / 2)^2 * p * (1 - p) / d^2)

sigla <- c("Verdadeiros positivos" = "VP", "Falsos negativos" = "FN",
           "Verdadeiros negativos" = "VN", "Falsos positivos" = "FP")
dom <- read_excel(grade_f, sheet = 1, skip = 2) |>
  mutate(Pergunta = sub("CCR (k = 27)", "CCR (k = 28)", sub("Adenoma avançado (k = 7)", "Adenoma avançado (k = 8)", Pergunta, fixed = TRUE), fixed = TRUE)) |>
  filter(Desfecho %in% names(sigla)) |>
  mutate(Desf = unname(sigla[Desfecho]),
         Par = ifelse(Desf %in% c("VP", "FN"), "Se", "Sp"),
         Consenso_17nov = coalesce(Consenso, `Julgamento proposto`))
stopifnot(nrow(dom) == 60)

# ---- Revisão de 20/11/2026 (parecer da orientadora, V.R.) --------------
# Adenoma avançado, VN e FP: o IP95% estreito da especificidade reflete o peso de
# Wang 2025 (maioria dos não doentes). Reajuste sem esse estudo e rebaixamento da
# inconsistência para grave; a certeza final não muda (piso muito baixa).
aa_d <- perg[["Adenoma avançado (k = 8)"]]; m_aa <- mods[["Adenoma avançado (k = 8)"]]
m_sw <- modelo(subset(aa_d, Estudo != "Wang 2025"))
ip_sp <- function(m) plogis(m$m_sp + c(-1, 1) * qnorm(.975) * sqrt(m$t2_sp + m$ep_sp^2))
p_w <- with(subset(aa_d, Estudo == "Wang 2025"), FP + TN) / sum(aa_d$FP + aa_d$TN)
txt_rev <- sprintf("Atualização de 24/11/2026: com os controles de Wang 2025 restritos aos participantes sem achados à colonoscopia, IP95%% da Sp %.2f–%.2f (τ² de logit(FPR) %.3f); sem Wang 2025, %.2f–%.2f; inconsistência grave.", ip_sp(m_aa)[1], ip_sp(m_aa)[2], m_aa$t2_sp, ip_sp(m_sw)[1], ip_sp(m_sw)[2])
txt_rev <- gsub("(\\d)\\.(\\d)", "\\1,\\2", txt_rev)
rev <- dom$Pergunta == "Adenoma avançado (k = 8)" & dom$Domínio == "Inconsistência" & dom$Par == "Sp"
stopifnot(sum(rev) == 2, all(dom$Consenso_17nov[rev] == "Não grave"))
dom$Consenso_base <- dom$Consenso_17nov; dom$Consenso_base[rev] <- "Grave"
dom$`Racional (dados verificados)`[rev] <- paste(dom$`Racional (dados verificados)`[rev], txt_rev)
cat(txt_rev, "\n")

inc <- dom |> filter(Domínio == "Inconsistência") |> distinct(Pergunta, Par, Inconsistencia = Consenso_base)
stopifnot(!anyDuplicated(inc[, c("Pergunta", "Par")]))

g37 <- est |>
  select(Pergunta, Se, Sp, Casos, NaoDoentes) |>
  tidyr::pivot_longer(c(Se, Sp), names_to = "Par", values_to = "Estimativa") |>
  mutate(n_disp   = ifelse(Par == "Se", Casos, NaoDoentes),
         OIS_010  = ois(Estimativa, MARGEM_G37),
         OIS_005  = ois(Estimativa, MARGEM_SENS),
         OIS_ok   = n_disp >= OIS_010,
         OIS_ok05 = n_disp >= OIS_005) |>
  left_join(inc, by = c("Pergunta", "Par")) |>
  mutate(
    Cenario_T1 = case_when(!OIS_ok & Inconsistencia == "Grave" ~ "E",
                           !OIS_ok                              ~ "B/C",
                           Inconsistencia == "Grave"            ~ "D",
                           TRUE                                 ~ "A"),
    Imprecisao = ifelse(OIS_ok, "Não grave", "Grave"),
    Texto = sprintf(paste0(
      "GRADE 37: sem limiares de julgamento pré-definidos no protocolo (abordagem do IC não aplicável); ",
      "OIS para %s = %d (margem 0,10) e %d (margem 0,05) vs. %d disponíveis — %s. ",
      "Tabela 1, cenário %s: %s"),
      ifelse(Par == "Se", "sensibilidade", "especificidade"), OIS_010, OIS_005, n_disp,
      ifelse(OIS_ok & OIS_ok05, "atingido nas duas margens", ifelse(OIS_ok, "atingido só na margem 0,10", "não atingido")),
      Cenario_T1,
      dplyr::case_when(
        Cenario_T1 == "D" ~ "IC amplo explicado pela heterogeneidade já rebaixada em inconsistência; imprecisão não rebaixada para evitar dupla contagem (§3.7).",
        Cenario_T1 == "A" ~ "IC estreito, sem inconsistência e OIS atingido; não rebaixar.",
        TRUE              ~ "OIS não atingido; rebaixar imprecisão.")))

# ---- 7. Julgamento final por domínio e certeza --------------------------
peso <- c("Não grave" = 0, "Grave" = -1, "Muito grave" = -2,
          "Não detectado" = 0, "Não avaliado (k < 10)" = 0)
dom <- dom |>
  left_join(g37 |> select(Pergunta, Par, Imprecisao, Texto), by = c("Pergunta", "Par")) |>
  mutate(Final    = ifelse(Domínio == "Imprecisão", Imprecisao, Consenso_base),
         Criterio = ifelse(Domínio == "Imprecisão", Texto, ""),
         Rebaixamento = unname(peso[Final]),
         Alterado = ifelse(Final != Consenso_17nov, "Sim", "Não"))
stopifnot(!anyNA(dom$Rebaixamento))
coer <- dom |> group_by(Pergunta, Domínio, Par) |> summarise(n = n_distinct(Final), .groups = "drop")
stopifnot(all(coer$n == 1))   # VP = FN e VN = FP em todos os domínios

rotulo_cert <- c("MUITO BAIXA", "BAIXA", "MODERADA", "ALTA")
cert <- dom |>
  group_by(Pergunta, Desf) |>
  summarise(Soma = sum(Rebaixamento), .groups = "drop") |>
  mutate(Nivel = pmax(1, 4 + Soma), Certeza = rotulo_cert[Nivel],
         Simbolo = paste0(strrep("⊕", Nivel), strrep("○", 4 - Nivel)),
         Nota = ifelse(4 + Soma < 1,
                       sprintf("Soma dos rebaixamentos %d; certeza limitada ao piso (muito baixa)", Soma),
                       sprintf("Soma dos rebaixamentos %d", Soma)))

mudancas <- dom |> filter(Alterado == "Sim") |>
  transmute(Pergunta, Desfecho, Domínio, `Consenso 17/11` = Consenso_17nov,
            `Final 20/11` = Final, Justificativa = Criterio)

# ---- 8. Textos para a tese ---------------------------------------------
dk <- est |> filter(!is.na(Deeks_p))
br <- function(x, d = 3) formatC(x, format = "f", digits = d, decimal.mark = ",")
textos <- c(
  "VIÉS DE PUBLICAÇÃO (Resultados)",
  sprintf(paste0("O teste de Deeks não indicou assimetria do gráfico de funil para o CCR ",
                 "(k = %d; inclinação %s; p = %s). Por seu baixo poder, o resultado não exclui ",
                 "viés de publicação; nas perguntas com menos de 10 estudos (adenoma avançado e ",
                 "CCR estádio I e II) o teste não foi aplicado."),
          dk$k, br(dk$Deeks_b, 2), br(dk$Deeks_p, 4)),
  "",
  "IMPRECISÃO (Métodos)",
  paste0("A imprecisão foi julgada conforme a GRADE guidance 37 (Mustafa et al., 2024). Como o ",
         "protocolo não pré-definiu limiares de julgamento para falsos negativos e falsos positivos, ",
         "a abordagem do intervalo de confiança contra limiares não foi aplicável, e a imprecisão foi ",
         "avaliada pelo tamanho ótimo de informação (OIS/RIS), calculado para a sensibilidade e para a ",
         "especificidade sumárias com a margem de erro de 0,10 exemplificada na guidance (verificação ",
         "com 0,05) e alfa de 0,05. Quando o OIS foi atingido e a inconsistência já havia sido ",
         "rebaixada, a amplitude do IC foi atribuída à heterogeneidade e a imprecisão não foi rebaixada ",
         "novamente, para evitar dupla contagem (Tabela 1 da guidance)."),
  "",
  "PREVALÊNCIAS PRÉ-TESTE (Métodos)",
  paste0("Correção: a prevalência de adenoma avançado após FIT positivo passa de 8,1% para 7,86% ",
         "(2.135/27.176; Corley et al., 2017). As demais prevalências permanecem: CCR 0,5% (BLUE-C), ",
         "0,8% (ECLIPSE), 3,0% (Corley 2017) e 3,3% (NICE FIT); adenoma avançado no rastreamento 6,27% ",
         "(2.781/44.350; Ferlitsch 2011); CCR estádio I e II 0,39% (31/7.861; ECLIPSE) e 1,68% ",
         "(456/27.176; Corley 2017)."))
writeLines(textos, file.path(saida, "Textos_para_a_tese.txt"), useBytes = FALSE)

# ---- 9. Planilha corrigida ---------------------------------------------
estimativas <- est |>
  transmute(Pergunta, k, Doentes = Casos, `Não doentes` = NaoDoentes,
            `Se (IC95%)` = sprintf("%.3f (%.3f–%.3f)", Se, Se_lo, Se_hi),
            `Sp (IC95%)` = sprintf("%.3f (%.3f–%.3f)", Sp, Sp_lo, Sp_hi),
            `τ² Se` = round(Tau2_Se, 3), `τ² FPR` = round(Tau2_FPR, 3), `ρ` = round(Rho, 2),
            `IP95% Se (z)` = IPz_Se, `IP95% Sp (z)` = IPz_Sp,
            `IP95% Se (t, k−2 gl)` = IPt_Se, `IP95% Sp (t, k−2 gl)` = IPt_Sp,
            `Deeks inclinação` = ifelse(is.na(Deeks_b), "", sprintf("%.2f", Deeks_b)),
            `Deeks p` = ifelse(is.na(Deeks_p), "não aplicado (k < 10)", sprintf("%.4f", Deeks_p)),
            `Modelo de síntese` = Checagem_univariada)

tab_abs <- abs1000 |>
  transmute(Pergunta, Cenario, Fonte, `n/N` = ifelse(is.na(n), "", sprintf("%d/%d", n, N)),
            `Prevalência` = Prev,
            `Pós-teste positivo (IC95%)` = pct(PosPos, PosPos_lo, PosPos_hi, 1),
            `Pós-teste negativo (IC95%)` = pct(PosNeg, PosNeg_lo, PosNeg_hi, 2),
            `VP por 1.000` = fmt(VP, VP_lo, VP_hi), `FN por 1.000` = fmt(FN, FN_lo, FN_hi),
            `FP por 1.000` = fmt(FP, FP_lo, FP_hi), `VN por 1.000` = fmt(VN, VN_lo, VN_hi))

tab_g37 <- g37 |>
  transmute(Pergunta, Medida = ifelse(Par == "Se", "Sensibilidade (VP/FN)", "Especificidade (VN/FP)"),
            Estimativa = round(Estimativa, 3), `Disponível (n)` = n_disp,
            `OIS margem 0,10` = OIS_010, `OIS margem 0,05` = OIS_005,
            `Inconsistência (consenso)` = Inconsistencia, `Cenário Tabela 1` = Cenario_T1,
            `Imprecisão final` = Imprecisao)

tab_dom <- dom |>
  transmute(Pergunta, Desfecho, Domínio, `Consenso 17/11` = Consenso_17nov, `Julgamento final` = Final,
            Rebaixamento = ifelse(Rebaixamento == 0, "0", sprintf("−%d", -Rebaixamento)),
            `Alterado em 20/11` = Alterado,
            `Racional (consenso)` = `Racional (dados verificados)` |>
              str_replace_all(fixed("p = 0,5626"), sprintf("p = %s", br(dk$Deeks_p, 4))) |>
              str_replace_all(fixed("IP95%: Se 0,50–0,93; Sp 0,62–0,91 (τ² 0,339 e 0,181; correlação no limite de −1 com k = 5: intervalo instável)."),
                              "IP95%: Se 0,59–0,92; Sp 0,65–0,91 (modelos univariados separados; τ² 0,203 e 0,143), porque o bivariado estimou a correlação no limite de −1 (Takwoingi et al., 2017)."),
            `Critério GRADE 37 (20/11)` = Criterio)

ordem_p <- names(perg); ordem_d <- c("VP", "FN", "VN", "FP")
sof <- abs1000 |>
  select(Pergunta, Cenario, starts_with(c("VP", "FN", "VN", "FP"))) |>
  tidyr::pivot_longer(-c(Pergunta, Cenario)) |>
  mutate(Desf = substr(name, 1, 2),
         Parte = case_when(grepl("_lo$", name) ~ "lo", grepl("_hi$", name) ~ "hi", TRUE ~ "pt")) |>
  select(-name) |>
  tidyr::pivot_wider(names_from = Parte, values_from = value) |>
  mutate(Valor = fmt(pt, lo, hi)) |>
  select(Pergunta, Desf, Cenario, Valor) |>
  tidyr::pivot_wider(names_from = Cenario, values_from = Valor) |>
  left_join(cert |> select(Pergunta, Desf, Simbolo, Certeza), by = c("Pergunta", "Desf")) |>
  left_join(est |> transmute(Pergunta, `Estudos (participantes)` = sprintf("%d (%d)", k, Casos + NaoDoentes)),
            by = "Pergunta") |>
  mutate(Certeza = paste(Simbolo, Certeza), Simbolo = NULL,
         Pergunta = factor(Pergunta, ordem_p), Desf = factor(Desf, ordem_d)) |>
  arrange(Pergunta, Desf)

tab_cert <- cert |>
  mutate(Pergunta = factor(Pergunta, ordem_p), Desf = factor(Desf, ordem_d)) |>
  arrange(Pergunta, Desf) |>
  transmute(Pergunta, Desfecho = Desf, `Soma dos rebaixamentos` = Soma,
            Certeza = paste(Simbolo, Certeza), Nota,
            Status = "Consenso M.C. × V.R. (17/11/2026); imprecisão pela GRADE guidance 37 (20/11/2026)")

regras <- tibble::tibble(Item = c(
  "Ponto de partida", "Risco de viés", "Evidência indireta", "Inconsistência", "Imprecisão",
  "Viés de publicação", "Piso", "Intervalo de predição", "IC dos efeitos por 1.000", "Modelo de síntese"), Regra = c(
  "Alta (estudos de acurácia; Schünemann et al., 2020, parte 1). Desenho caso-controle julgado no risco de viés.",
  "Consenso 17/11 (QUADAS-2).",
  "Consenso 17/11 (aplicabilidade QUADAS-2, população, teste-alvo).",
  "Consenso 17/11 (IP95% em relação à decisão clínica; não por I²).",
  "GRADE guidance 37 (Mustafa et al., 2024): abordagem do IC só com limiares pré-definidos (ausentes no protocolo); OIS/RIS com margem 0,10 (exemplo da guidance) e verificação com 0,05; Tabela 1 para não contar duas vezes inconsistência e imprecisão.",
  "Deeks apenas com k ≥ 10; 'não detectado' não equivale a ausência de viés; k < 10: não avaliado.",
  "A soma dos rebaixamentos é registrada; a certeza não cai abaixo de muito baixa (Schünemann et al., 2020, parte 2).",
  "z (como na tese) e t com k − 2 gl, mais adequado para k pequeno; ambos reportados.",
  "IC95% por simulação (20.000 extrações; semente 2026), como na tese.",
  "Bivariado de Reitsma; no CCR estádio I e II, a correlação foi estimada no limite (−1,00), e foram usados modelos logísticos univariados de efeitos aleatórios separados para Se e Sp (Takwoingi et al., 2017; Cochrane Handbook DTA v2, cap. 10)."))

wb <- createWorkbook()
cab <- createStyle(textDecoration = "bold", fgFill = "#3B1F5C", fontColour = "white", wrapText = TRUE)
add <- function(nome, df) {
  addWorksheet(wb, nome); writeData(wb, nome, df, headerStyle = cab)
  setColWidths(wb, nome, cols = seq_along(df), widths = "auto"); freezePane(wb, nome, firstRow = TRUE)
}
add("Julgamento por domínio", tab_dom)
add("Certeza por desfecho", tab_cert)
add("Sumário de achados (SoF)", sof)
add("Efeitos por 1.000", tab_abs)
add("Imprecisão GRADE 37", tab_g37)
add("Estimativas e IP", estimativas)
add("Alterações 20-11", mudancas)
add("Regras", regras)
setColWidths(wb, "Julgamento por domínio", cols = 8:9, widths = 80)
saveWorkbook(wb, file.path(saida, "GRADE_DTA_corrigido_24nov2026_bruto.xlsx"), overwrite = TRUE)

# ---- 10. Figura ----------------------------------------------------------
ordem_dom <- c("Risco de viés", "Evidência indireta", "Inconsistência", "Imprecisão", "Viés de publicação")
rot_desf <- c(VP = "Verdadeiros positivos", FN = "Falsos negativos",
              VN = "Verdadeiros negativos", FP = "Falsos positivos")
fac <- function(d) d |> mutate(Pergunta = factor(Pergunta, ordem_p),
                               Desf = factor(Desf, rev(ordem_d), labels = rot_desf[rev(ordem_d)]))
base <- dom |>
  transmute(Pergunta, Desf, x = match(Domínio, ordem_dom), Final, Alterado,
            Rebx = ifelse(Rebaixamento == 0, "", sprintf(" (−%d)", -Rebaixamento))) |>
  mutate(Classe = ifelse(Final %in% c("Não grave", "Grave", "Muito grave"), Final, "Não detectado / não avaliado"),
         Texto = paste0(str_replace(Final, " \\(k < 10\\)", "\n(k < 10)"), Rebx,
                        ifelse(Alterado == "Sim", " *", ""))) |> fac()
cbase  <- cert |> mutate(x = 6) |> fac()
pontos <- cert |> tidyr::crossing(i = 1:4) |> mutate(xp = 6 + (i - 2.5) * 0.11, cheio = i <= Nivel) |> fac()

roxo <- "#3B1F5C"
cores <- c("Não grave" = "#F3EFF8", "Grave" = "#B79FD6", "Muito grave" = "#5E3A8C",
           "Não detectado / não avaliado" = "#E6E6E6")
cor_txt <- c("Não grave" = roxo, "Grave" = roxo, "Muito grave" = "white",
             "Não detectado / não avaliado" = "grey30")

p <- ggplot(base, aes(x, Desf)) +
  geom_tile(aes(fill = Classe), colour = "white", linewidth = 1.4, width = 1) +
  geom_text(aes(label = Texto, colour = Classe), size = 2.9, lineheight = 0.9, fontface = "bold") +
  geom_tile(data = cbase, fill = roxo, colour = "white", linewidth = 1.4, width = 1) +
  geom_point(data = pontos, aes(x = xp, shape = cheio), colour = "white", fill = "white",
             size = 2.6, stroke = 0.9, position = position_nudge(y = 0.17)) +
  geom_text(data = cbase, aes(label = Certeza), colour = "white", size = 2.9, fontface = "bold",
            position = position_nudge(y = -0.2)) +
  scale_shape_manual(values = c(`TRUE` = 21, `FALSE` = 1), guide = "none") +
  facet_grid(Pergunta ~ ., scales = "free_y", space = "free_y", switch = "y") +
  scale_fill_manual(values = cores, breaks = names(cores), name = NULL) +
  scale_colour_manual(values = cor_txt, guide = "none") +
  scale_x_continuous(position = "top", breaks = 1:6, expand = c(0.01, 0.01),
                     labels = c(ordem_dom, "Certeza da\nevidência")) +
  labs(title = "Certeza da evidência (GRADE-DTA) por pergunta e desfecho",
       subtitle = "Consenso das duas revisoras independentes (17/11/2026); imprecisão julgada pela GRADE guidance 37 (20/11/2026)",
       x = NULL, y = NULL,
       caption = paste0(
         "Ponto de partida: alta (estudos de acurácia); piso: muito baixa. Entre parênteses: níveis rebaixados. * julgamento alterado em 20/11/2026.\n",
         "Imprecisão: tamanho ótimo de informação atingido em todas as perguntas; amplitude do IC atribuída à inconsistência quando esta já foi rebaixada (GRADE 37, Tabela 1).\n",
         sprintf("Viés de publicação: teste de Deeks apenas com k ≥ 10 (CCR: p = %s); \"não detectado\" não equivale a ausência de viés.\n", br(dk$Deeks_p, 4)),
         "Referências: Schünemann HJ et al. J Clin Epidemiol 2020;122:129-41 e 142-52. Mustafa RA et al. J Clin Epidemiol 2024;165:111189 (GRADE guidance 37).")) +
  theme_minimal(base_size = 10) +
  theme(plot.background = element_rect(fill = "white", colour = NA),
        panel.grid = element_blank(),
        plot.title = element_text(colour = roxo, face = "bold", size = 13),
        plot.subtitle = element_text(colour = roxo, size = 9.5),
        plot.caption = element_text(colour = "grey35", size = 7, hjust = 0),
        plot.title.position = "plot", plot.caption.position = "plot",
        axis.text.x.top = element_text(colour = roxo, face = "bold", size = 9),
        axis.text.y = element_text(colour = "grey15", size = 8.5),
        strip.placement = "outside",
        strip.text.y.left = element_text(colour = "white", face = "bold", angle = 90, size = 8.5),
        strip.background = element_rect(fill = roxo, colour = "white"),
        panel.spacing.y = unit(6, "pt"),
        legend.position = "bottom", legend.text = element_text(size = 8.5, colour = "grey15"))

arq <- file.path(saida, "GRADE_DTA_figura_corrigida")
ggsave(paste0(arq, ".png"), p, width = 11, height = 7.5, dpi = 600, bg = "white", device = ragg::agg_png)
ggsave(paste0(arq, ".tiff"), p, width = 11, height = 7.5, dpi = 600, bg = "white",
       device = ragg::agg_tiff, compression = "lzw")
# PDF vetorial: no Mac, motor nativo (Quartz) preserva "−" e "≥" sem XQuartz
pdf_dev <- if (Sys.info()[["sysname"]] != "Darwin") cairo_pdf else
  function(filename, width, height, ...) grDevices::quartz(type = "pdf", file = filename, width = width, height = height)
ggsave(paste0(arq, ".pdf"), p, width = 11, height = 7.5, device = pdf_dev)

options(width = 250)
cat("\n==== Estimativas ====\n");          print(as.data.frame(estimativas))
cat("\n==== Efeitos por 1.000 ====\n");    print(as.data.frame(tab_abs |> select(-Fonte)))
cat("\n==== Imprecisão (GRADE 37) ====\n"); print(as.data.frame(tab_g37))
cat("\n==== Alterações vs. consenso ====\n"); print(as.data.frame(mudancas |> select(-Justificativa)))
cat("\n==== Certeza final ====\n");        print(as.data.frame(tab_cert |> select(-Status)))
cat("\nPronto. Saídas em:", saida, "\n")
