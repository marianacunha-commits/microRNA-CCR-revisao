# Comandos do R para conferência dos resultados

Este documento traz os comandos do R que permitem conferir, passo a passo, os resultados da metanálise apresentados na tese. Cada passo informa o que é verificado, onde o resultado está na tese, o comando e a saída obtida. Não é preciso ter experiência com programação: basta copiar os comandos na ordem.

Como usar. Instale o R (versão 4.4 ou posterior), abra-o na pasta 06_analise deste pacote e execute source("comandos_para_conferencia.R", echo = TRUE), que roda todos os passos de uma vez. Para acompanhar um a um, abra o arquivo comandos_para_conferencia.R e execute cada bloco. A execução completa leva poucos segundos.

Como ler. A maior parte das linhas mostra o valor obtido, o valor escrito na tese e a palavra CONFERE ou DIFERE. Uma diferença na última casa decimal pode ocorrer em outras versões dos pacotes, sobretudo nos intervalos obtidos por simulação.

Versões usadas: R 4.6.2; mada 0.5.12; metafor 5.2.1; lme4 2.1.0.

## Passo 1. Preparar o R e ler os dados

**O que verifica.** Carrega os pacotes, lê as 56 matrizes 2×2 e confere quantos estudos, casos e controles entram em cada análise principal.

**Onde está na tese.** Seções 4.1 e 4.2; Tabela 1.

**Como funciona.** O pacote mada ajusta o modelo bivariado, o metafor, os modelos univariados, e o lme4, o modelo misto binomial. Nos dados, TP são os verdadeiros positivos, FN, os falsos negativos, FP, os falsos positivos, e TN, os verdadeiros negativos. A função confere() compara o valor obtido com o que está escrito na tese e mostra CONFERE ou DIFERE.

Comando:

```r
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
```

Saída:

```text
Estudos incluídos                                | obtido: 39                     | tese: 39                     | CONFERE
Matrizes 2x2                                     | obtido: 56                     | tese: 56                     | CONFERE
Estudos em ao menos uma análise principal        | obtido: 30                     | tese: 30                     | CONFERE
CCR: estudos; casos; controles                   | obtido: 28; 2701; 4100         | tese: 28; 2701; 4100         | CONFERE
Adenoma avançado: estudos; casos; controles      | obtido: 8; 520; 1837           | tese: 8; 520; 1837           | CONFERE
Estádios I e II: estudos; casos; controles       | obtido: 5; 338; 710            | tese: 5; 338; 710            | CONFERE
```

## Passo 2. Conferir as matrizes 2x2

**O que verifica.** Recalcula a sensibilidade e a especificidade de cada estudo a partir da matriz e as coloca ao lado dos valores publicados.

**Onde está na tese.** Seção 4.2.1; Apêndice B, Tabela 5.

**Como funciona.** A sensibilidade é TP / (TP + FN), e a especificidade, TN / (TN + FP). Pequenas diferenças vêm do arredondamento dos artigos. As quatro matrizes marcadas como não coerentes são as que não reproduzem os valores publicados; a análise S1, no passo 9, mostra o efeito de retirá-las.

Comando:

```r
matrizes <- data.frame(ID = ccr$IDMatriz, Estudo = ccr$Estudo, ccr[, X],
  Se_calculada = round(100 * ccr$TP / (ccr$TP + ccr$FN), 1), Se_publicada = round(100 * ccr$SensibilidadePublicada,
    1),
  Sp_calculada = round(100 * ccr$TN / (ccr$TN + ccr$FP), 1), Sp_publicada = round(100 * ccr$EspecificidadePublicada,
    1),
  Coerente = ccr$MatrizCoerente)
print(matrizes, row.names = FALSE)
confere("Matrizes de CCR reconstruídas", sum(ccr$OrigemMatriz == "Reconstruída"), 22)
confere("Matrizes de CCR coerentes com o publicado", sum(ccr$MatrizCoerente == "Sim"), 24)
```

Saída:

```text
  ID                Estudo  TP FN  FP   TN Se_calculada Se_publicada Sp_calculada Sp_publicada Coerente
 M01     Bader El Din 2021  68  7   5   30         90.7         90.1         85.7         87.0      Não
 M02     Bilegsaikhan 2018  61 19   6   74         76.2         76.3         92.5         92.5      Sim
 M03            Chang 2016  99 39  62  247         71.7         71.7         79.9         79.9      Sim
 M04          Chen CC 2023  72 22  67  182         76.6         76.6         73.1         73.1      Sim
 M05          Chen YX 2023 255 37  57  303         87.3         87.3         84.2         84.2      Sim
 M06             Choi 2019  26  3  14   15         89.7         89.7         51.7         51.7      Sim
 M07    Duran-Sanchon 2020  17  1  36   17         94.4         96.0         32.1         33.0      Não
 M08              Guo 2018  98  9  10  110         91.6         91.6         91.7         91.7      Sim
 M09              Han 2021  77  4   5   85         95.1         95.1         94.4         94.4      Sim
 M11            Huang 2010  83 17   9   50         83.0         83.0         84.7         84.7      Sim
 M12        Kalimutho 2011  26  9   5   34         74.3         74.3         87.2         87.2      Sim
 M13             Koga 2010 146 51  25   94         74.1         74.1         79.0         79.0      Sim
 M14             Koga 2013  40 77   3  104         34.2         34.2         97.2         97.2      Sim
 M15              Liu 2016 135 15  24   74         90.0         90.3         75.5         75.2      Não
 M17         Mehrjoei 2024  39 16   1   54         70.9         70.0         98.2         98.0      Não
 M18               Ng 2017 113  4   2   88         96.6         96.6         97.8         97.8      Sim
 M19               Ng 2025 133 22  20   85         85.8         85.8         81.0         81.0      Sim
 M20          Pardini 2023 121 34  31  110         78.1         78.0         78.0         78.0      Sim
 M21             Phua 2014  15  2   0   28         88.2         88.2        100.0        100.0      Sim
 M22           Radwan 2021  36  8   4   36         81.8         82.0         90.0         90.0      Sim
 M23           Santos 2025  21  3  12   11         87.5         88.0         47.8         48.0      Sim
 M24              Shi 2023  22  7   2   20         75.9         75.9         90.9         90.9      Sim
 M25          Toiyama 2013 154 32   5   48         82.8         82.8         90.6         90.6      Sim
 M26             Wang 2025  18  1 174 1256         94.7         94.7         87.8         87.8      Sim
 M27              Yau 2016 109 89  36  162         55.1         55.0         81.8         82.0      Sim
 M28            Zhang 2013  66 12  21   65         84.6         84.6         75.6         75.6      Sim
 M29            Zhang 2024  31 25   5   18         55.4         55.4         78.3         78.3      Sim
 M55 Mannucci 2026 (DENEB)  50  5  10   49         90.9         91.0         83.1         83.0      Sim
Matrizes de CCR reconstruídas                    | obtido: 22                     | tese: 22                     | CONFERE
Matrizes de CCR coerentes com o publicado        | obtido: 24                     | tese: 24                     | CONFERE
```

## Passo 3. Modelo bivariado: sensibilidade e especificidade

**O que verifica.** Ajusta o modelo bivariado de Reitsma e obtém a sensibilidade e a especificidade resumidas, com intervalo de confiança de 95%.

**Onde está na tese.** Seções 4.4.1 e 4.5; Tabelas 2 e 6.

**Como funciona.** A função reitsma() trabalha na escala logit e estima, ao mesmo tempo, a sensibilidade e a taxa de falsos positivos; plogis() devolve os valores à escala de proporção, e a especificidade é 1 menos a taxa de falsos positivos. A opção correction.control = "single" soma 0,5 apenas às matrizes com alguma célula igual a zero. A estimação é por máxima verossimilhança restrita.

Comando:

```r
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
```

Saída:

```text
CCR: sensibilidade (%)                           | obtido: 82,1 (76,8 a 86,5)     | tese: 82,1 (76,8 a 86,5)     | CONFERE
CCR: especificidade (%)                          | obtido: 84,2 (78,7 a 88,4)     | tese: 84,2 (78,7 a 88,4)     | CONFERE
Adenoma avançado: sensibilidade (%)              | obtido: 65,3 (54,1 a 75,0)     | tese: 65,3 (54,1 a 75,0)     | CONFERE
Adenoma avançado: especificidade (%)             | obtido: 79,3 (72,5 a 84,7)     | tese: 79,3 (72,5 a 84,7)     | CONFERE
CCR, sangue: sensibilidade (%)                   | obtido: 84,9 (78,7 a 89,5)     | tese: 84,9 (78,7 a 89,5)     | CONFERE
CCR, sangue: especificidade (%)                  | obtido: 88,2 (83,7 a 91,6)     | tese: 88,2 (83,7 a 91,6)     | CONFERE
CCR, fezes: sensibilidade (%)                    | obtido: 79,2 (69,5 a 86,4)     | tese: 79,2 (69,5 a 86,4)     | CONFERE
CCR, fezes: especificidade (%)                   | obtido: 77,9 (67,4 a 85,8)     | tese: 77,9 (67,4 a 85,8)     | CONFERE
```

## Passo 4. Razões de verossimilhança, razão de odds diagnóstica e AUC

**O que verifica.** Calcula as razões de verossimilhança, a razão de odds diagnóstica e a área sob a curva SROC.

**Onde está na tese.** Seção 4.4.1; Tabela 6.

**Como funciona.** Os intervalos de confiança vêm de 20.000 simulações da distribuição conjunta das duas estimativas. A semente fixa, set.seed(2026), faz com que os números sejam sempre os mesmos. A área sob a curva é apresentada sem intervalo.

Comando:

```r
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
```

Saída:

```text
CCR: RV positiva                                 | obtido: 5,18 (3,83 a 7,06)     | tese: 5,18 (3,83 a 7,06)     | CONFERE
CCR: RV negativa                                 | obtido: 0,212 (0,162 a 0,274)  | tese: 0,212 (0,162 a 0,274)  | CONFERE
CCR: razão de odds diagnóstica                   | obtido: 24,4 (15,5 a 38,8)     | tese: 24,4 (15,5 a 38,8)     | CONFERE
CCR: AUC                                         | obtido: 0,897                  | tese: 0,897                  | CONFERE
Adenoma avançado: razão de odds diagnóstica      | obtido: 7,2 (3,8 a 13,6)       | tese: 7,2 (3,8 a 13,6)       | CONFERE
```

## Passo 5. Heterogeneidade e intervalos de predição

**O que verifica.** Obtém as variâncias entre estudos (tau²) e os intervalos de predição de 95%.

**Onde está na tese.** Seção 4.4.2; Tabela 7.

**Como funciona.** O intervalo de predição soma a variância entre estudos (m$Psi) à incerteza da média. Ele indica a faixa em que se espera o desempenho de um novo estudo comparável, por isso é mais largo que o intervalo de confiança.

Comando:

```r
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
```

Saída:

```text
CCR: predição da sensibilidade (%)               | obtido: 48 a 96                | tese: 48 a 96                | CONFERE
CCR: predição da especificidade (%)              | obtido: 47 a 97                | tese: 47 a 97                | CONFERE
CCR: tau2 da sensibilidade; dos falsos positivos | obtido: 0,638; 0,790           | tese: 0,638; 0,790           | CONFERE
Adenoma avançado: predição da especificidade (%) | obtido: 60 a 91                | tese: 60 a 91                | CONFERE
```

## Passo 6. Estádios I e II: modelos univariados

**O que verifica.** Mostra por que a análise dos estádios I e II usou modelos univariados e reproduz suas estimativas.

**Onde está na tese.** Seção 4.6; Tabelas 2 e 6.

**Como funciona.** Com cinco estudos, o modelo bivariado estima a correlação no limite (−1,00), sinal de que não é confiável. A função rma.glmm() ajusta, em separado, um modelo logístico de efeitos aleatórios para a sensibilidade e outro para a especificidade.

Comando:

```r
u_se <- rma.glmm(measure = "PLO", xi = TP, ni = TP + FN, data = est)
u_sp <- rma.glmm(measure = "PLO", xi = TN, ni = TN + FP, data = est)
print(cor_bivariado <- with(reitsma(est[, X], correction.control = "single"), Psi[1, 2] / sqrt(Psi[1, 1] * Psi[2,
  2])))
confere("Estádios I e II: correlação no modelo bivariado", num(cor_bivariado), "-1,00")
confere("Estádios I e II: sensibilidade (%)", ic(plogis(c(u_se$b, u_se$ci.lb, u_se$ci.ub))), "79,6 (70,2 a 86,6)")
confere("Estádios I e II: especificidade (%)", ic(plogis(c(u_sp$b, u_sp$ci.lb, u_sp$ci.ub))), "81,5 (74,4 a 86,9)")
```

Saída:

```text
[1] -1
Estádios I e II: correlação no modelo bivariado  | obtido: -1,00                  | tese: -1,00                  | CONFERE
Estádios I e II: sensibilidade (%)               | obtido: 79,6 (70,2 a 86,6)     | tese: 79,6 (70,2 a 86,6)     | CONFERE
Estádios I e II: especificidade (%)              | obtido: 81,5 (74,4 a 86,9)     | tese: 81,5 (74,4 a 86,9)     | CONFERE
```

## Passo 7. Metarregressão: teste da razão de verossimilhança

**O que verifica.** Testa se cada característica dos estudos se associa à acurácia.

**Onde está na tese.** Seções 4.4.2 e 4.10; Tabela 8; hipóteses H4 a H7.

**Como funciona.** A função trv() ajusta dois modelos por máxima verossimilhança, com e sem a covariável, e compara os dois pelo teste da razão de verossimilhança, com dois graus de liberdade. A saída traz o número de estudos, o qui-quadrado e o valor de P. As proporções entram por aumento de 10 pontos percentuais. O limiar de Bonferroni para três covariáveis é 0,0167. A última linha mostra a razão de odds da especificidade no sangue em relação às fezes.

Comando:

```r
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
```

Saída:

```text
Espécime (H4)                                    | obtido: k = 28; 9,59; P = 0,008 | tese: k = 28; 9,59; P = 0,008 | CONFERE
Validação independente (H5)                      | obtido: k = 28; 0,71; P = 0,700 | tese: k = 28; 0,71; P = 0,700 | CONFERE
Região (H6)                                      | obtido: k = 28; 1,81; P = 0,405 | tese: k = 28; 1,81; P = 0,405 | CONFERE
Tipo de teste índice (H7)                        | obtido: k = 28; 3,93; P = 0,140 | tese: k = 28; 3,93; P = 0,140 | CONFERE
Proporção de estádios I e II (H7)                | obtido: k = 21; 1,84; P = 0,399 | tese: k = 21; 1,84; P = 0,399 | CONFERE
Proporção de tumores retais (H7)                 | obtido: k = 13; 7,12; P = 0,028 | tese: k = 13; 7,12; P = 0,028 | CONFERE
Sangue x fezes: OR da especificidade             | obtido: 2,33 (1,21 a 4,49)     | tese: 2,33 (1,21 a 4,49)     | CONFERE
```

## Passo 8. Espécime no modelo misto com verossimilhança binomial exata

**O que verifica.** Repete o teste do espécime com outro método de estimação, sem correção de continuidade.

**Onde está na tese.** Seções 3.6 e 4.10.

**Como funciona.** O modelo misto da função glmer() usa a verossimilhança binomial exata. O valor de P fica ligeiramente acima do limiar de Bonferroni (0,0167), e é por isso que a Conclusão apresenta os dois resultados.

Comando:

```r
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
```

Saída:

```text
Espécime, modelo binomial exato: P               | obtido: 0,017                  | tese: 0,017                  | CONFERE
```

## Passo 9. Análises de sensibilidade

**O que verifica.** Refaz a síntese retirando ou acrescentando grupos de estudos.

**Onde está na tese.** Seção 4.4.3; Tabela 6, análises S1 a S10.

**Como funciona.** Cada linha traz o número de estudos, a sensibilidade e a especificidade. Estimativas próximas das principais (82,1% e 84,2%) indicam resultado estável. As análises S6, S8 e S11 a S14 são geradas pelo roteiro completo, descrito no passo 16.

Comando:

```r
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
```

Saída:

```text
S1 sem matrizes incompatíveis                    | obtido: 24; 81,2; 84,8         | tese: 24; 81,2; 84,8         | CONFERE
S2 sem Chang 2016                                | obtido: 27; 82,6; 84,4         | tese: 27; 82,6; 84,4         | CONFERE
S3 só validação independente                     | obtido: 4; 87,3; 82,1          | tese: 4; 87,3; 82,1          | CONFERE
S4 só matrizes relatadas                         | obtido: 6; 80,7; 83,2          | tese: 6; 80,7; 83,2          | CONFERE
S5 sem dados clínicos no modelo                  | obtido: 24; 81,6; 85,7         | tese: 24; 81,6; 85,7         | CONFERE
S7 com matrizes sem sobreposição                 | obtido: 33; 81,2; 83,7         | tese: 33; 81,2; 83,7         | CONFERE
S9 sem alto risco no teste índice                | obtido: 10; 84,8; 83,1         | tese: 10; 84,8; 83,1         | CONFERE
S10 sem alto risco em fluxo e tempo              | obtido: 16; 82,9; 87,8         | tese: 16; 82,9; 87,8         | CONFERE
```

## Passo 10. Análise de influência

**O que verifica.** Retira um estudo por vez e refaz o modelo com os 27 restantes.

**Onde está na tese.** Seção 4.4.3; Tabela 9.

**Como funciona.** Se um único estudo dominasse o resultado, sua retirada mudaria muito a estimativa. A variação ficou abaixo de dois pontos percentuais.

Comando:

```r
inf <- t(sapply(seq_len(nrow(ccr)), function(j) { r <- bivariado(ccr[-j, ]); c(r$se[1], r$sp[1]) }))
print(data.frame(Estudo_retirado = ccr$Estudo, Sensibilidade = round(100 * inf[, 1], 1),
  Especificidade = round(100 * inf[, 2], 1)), row.names = FALSE)
confere("Influência: faixa da sensibilidade (%)", paste(pct(min(inf[, 1])), pct(max(inf[, 1])), sep = " a "),
  "81,2 a 82,9")
confere("Influência: faixa da especificidade (%)", paste(pct(min(inf[, 2])), pct(max(inf[, 2])), sep = " a "),
  "83,2 a 85,0")
```

Saída:

```text
       Estudo_retirado Sensibilidade Especificidade
     Bader El Din 2021          81.7           84.2
     Bilegsaikhan 2018          82.4           83.7
            Chang 2016          82.6           84.4
          Chen CC 2023          82.4           84.6
          Chen YX 2023          81.9           84.2
             Choi 2019          81.8           84.9
    Duran-Sanchon 2020          81.7           85.0
              Guo 2018          81.6           83.7
              Han 2021          81.4           83.5
            Huang 2010          82.1           84.2
        Kalimutho 2011          82.4           84.1
             Koga 2010          82.5           84.4
             Koga 2013          82.9           83.2
              Liu 2016          81.7           84.5
         Mehrjoei 2024          82.5           83.5
               Ng 2017          81.2           83.3
               Ng 2025          82.0           84.3
          Pardini 2023          82.4           84.4
             Phua 2014          82.1           83.7
           Radwan 2021          82.2           84.0
           Santos 2025          82.0           84.9
              Shi 2023          82.4           83.9
          Toiyama 2013          82.2           83.9
             Wang 2025          81.8           84.0
              Yau 2016          82.9           84.3
            Zhang 2013          82.1           84.5
            Zhang 2024          82.9           84.4
 Mannucci 2026 (DENEB)          81.7           84.3
Influência: faixa da sensibilidade (%)           | obtido: 81,2 a 82,9            | tese: 81,2 a 82,9            | CONFERE
Influência: faixa da especificidade (%)          | obtido: 83,2 a 85,0            | tese: 83,2 a 85,0            | CONFERE
```

## Passo 11. Teste de assimetria de Deeks

**O que verifica.** Verifica se estudos pequenos têm resultados sistematicamente diferentes, o que sugeriria viés de publicação.

**Onde está na tese.** Seção 4.4.3; Figura 9.

**Como funciona.** É uma regressão do logaritmo da razão de odds diagnóstica sobre o inverso da raiz do tamanho efetivo da amostra, ponderada por esse tamanho. Interessa o valor de P da inclinação, na segunda linha da tabela de coeficientes.

Comando:

```r
d <- ccr[, X] + 0.5; lnDOR <- log((d$TP * d$TN) / (d$FP * d$FN))
ess <- 4 * (d$TP + d$FN) * (d$FP + d$TN) / (d$TP + d$FN + d$FP + d$TN)
deeks <- lm(lnDOR ~ I(1 / sqrt(ess)), weights = ess); print(round(summary(deeks)$coefficients, 3))
confere("Deeks: P da inclinação", num(summary(deeks)$coefficients[2, 4]), "0,47")
```

Saída:

```text
               Estimate Std. Error t value Pr(>|t|)
(Intercept)       2.766      0.698   3.964    0.001
I(1/sqrt(ess))    6.884      9.477   0.726    0.474
Deeks: P da inclinação                           | obtido: 0,47                   | tese: 0,47                   | CONFERE
```

## Passo 12. Probabilidade pós-teste e consequências por 1.000 testados

**O que verifica.** Traduz a acurácia em probabilidades para o paciente e em números por mil pessoas testadas.

**Onde está na tese.** Seções 4.8 e 5.2; Tabelas 3, 11 e 12.

**Como funciona.** A probabilidade antes do teste vira chance (odds), é multiplicada pela razão de verossimilhança e volta a ser probabilidade. As prevalências são de estudos publicados, citados na tese. Os cenários de adenoma avançado e de estádios I e II são calculados no script GRADE_DTA.R.

Comando:

```r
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
```

Saída:

```text
Rastreamento, 0,5%: teste positivo (%)           | obtido: 2,5                    | tese: 2,5                    | CONFERE
Rastreamento, 0,5%: teste negativo (%)           | obtido: 0,11                   | tese: 0,11                   | CONFERE
Após FIT positivo, 3,0%: teste positivo (%)      | obtido: 13,8                   | tese: 13,8                   | CONFERE
Após FIT positivo, 3,0%: teste negativo (%)      | obtido: 0,65                   | tese: 0,65                   | CONFERE
Sintomáticos, 3,3%: teste positivo (%)           | obtido: 15,0                   | tese: 15,0                   | CONFERE
Sintomáticos, 3,3%: teste negativo (%)           | obtido: 0,72                   | tese: 0,72                   | CONFERE
Rastreamento: falsos positivos por 1.000         | obtido: 158 (116 a 214)        | tese: 158 (116 a 214)        | CONFERE
Após FIT positivo: cânceres não detectados em 30 | obtido: 5                      | tese: 5                      | CONFERE
```

## Passo 13. Comparação pareada entre microRNA fecal e FIT

**O que verifica.** Reproduz a comparação entre microRNA fecal e FIT em Koga 2013 e a verificação do valor de P relatado em Wang 2025.

**Onde está na tese.** Seção 4.7.

**Como funciona.** Em Koga 2013, 43 dos 117 pacientes foram detectados só pelo FIT, e 12, só pelo microRNA. O teste exato de McNemar equivale a um teste binomial sobre esses pares discordantes. Em Wang 2025, o FIT detectou 16 e o microRNA 18 dos mesmos 19 casos; em todas as distribuições possíveis dos pares, o menor valor de P é 0,5, incompatível com o P < 0,001 relatado pelos autores.

Comando:

```r
so_fit <- 43; so_mir <- 12; casos <- 117
dif <- (so_mir - so_fit) / casos; ep <- sqrt((so_mir + so_fit) - (so_mir - so_fit)^2 / casos) / casos
confere("Koga 2013: diferença de sensibilidade (pontos)", sprintf("%s (%s a %s)", pct(dif), pct(dif - 1.96 * ep),
  pct(dif + 1.96 * ep)), "-26,5 (-38,0 a -15,0)")
print(p_koga <- binom.test(so_mir, so_mir + so_fit)$p.value)
confere("Koga 2013: P menor que 0,001", p_koga < 0.001, TRUE)
menor_p <- min(sapply(0:1, function(j) binom.test(j, 2 * j + 2)$p.value))
confere("Wang 2025: menor P possível com 16 e 18 de 19", num(menor_p, 1), "0,5")
```

Saída:

```text
Koga 2013: diferença de sensibilidade (pontos)   | obtido: -26,5 (-38,0 a -15,0)  | tese: -26,5 (-38,0 a -15,0)  | CONFERE
[1] 3.305376e-05
Koga 2013: P menor que 0,001                     | obtido: TRUE                   | tese: TRUE                   | CONFERE
Wang 2025: menor P possível com 16 e 18 de 19    | obtido: 0,5                    | tese: 0,5                    | CONFERE
```

## Passo 14. Tamanho ótimo de informação

**O que verifica.** Calcula quantos participantes seriam necessários para estimar cada proporção com a precisão desejada.

**Onde está na tese.** Seções 3.7 e 4.9.

**Como funciona.** A fórmula é n = 1,96² × p × (1 − p) / d², em que p é a estimativa resumida e d, a margem de erro. As análises reuniram de 338 a 4.100 participantes por medida, acima do necessário nas duas margens.

Comando:

```r
props <- c(r_ccr$se[1], r_ccr$sp[1], r_aa$se[1], r_aa$sp[1], plogis(as.numeric(u_se$b)), plogis(as.numeric(u_sp$b)))
oti <- function(d) paste(range(ceiling(1.96^2 * props * (1 - props) / d^2)), collapse = " a ")
confere("Participantes necessários, margem de 0,10", oti(0.10), "52 a 88")
confere("Participantes necessários, margem de 0,05", oti(0.05), "205 a 349")
```

Saída:

```text
Participantes necessários, margem de 0,10        | obtido: 52 a 88                | tese: 52 a 88                | CONFERE
Participantes necessários, margem de 0,05        | obtido: 205 a 349              | tese: 205 a 349              | CONFERE
```

## Passo 15. Concordância entre as revisoras no QUADAS-2

**O que verifica.** Calcula a concordância final entre as duas revisoras nos quatro domínios de risco de viés do QUADAS-2.

**Onde está na tese.** Seção 4.3.

**Como funciona.** São 156 julgamentos (39 estudos × 4 domínios). O kappa de Cohen e o AC1 de Gwet descontam, de formas diferentes, a concordância esperada pelo acaso. Os intervalos de confiança da tese vêm de reamostragem e não são refeitos aqui.

Comando:

```r
j <- read.csv("../05_qualidade/quadas2_julgamentos_das_duas_revisoras.csv", check.names = FALSE, encoding = "UTF-8")
r1 <- unlist(j[grep("^D[1-4].*revisora 1", names(j))]); r2 <- unlist(j[grep("^D[1-4].*revisora 2", names(j))])
niveis <- c("Alto", "Baixo", "Incerto"); tab <- prop.table(table(factor(r1, niveis), factor(r2, niveis)))
po <- sum(diag(tab)); pe <- sum(rowSums(tab) * colSums(tab)); m <- (rowSums(tab) + colSums(tab)) / 2
pg <- sum(m * (1 - m)) / (length(niveis) - 1)
confere("Concordância final (%)", pct(po), "86,5")
confere("Kappa de Cohen", num((po - pe) / (1 - pe)), "0,76")
confere("AC1 de Gwet", num((po - pg) / (1 - pg)), "0,81")
```

Saída:

```text
Concordância final (%)                           | obtido: 86,5                   | tese: 86,5                   | CONFERE
Kappa de Cohen                                   | obtido: 0,76                   | tese: 0,76                   | CONFERE
AC1 de Gwet                                      | obtido: 0,81                   | tese: 0,81                   | CONFERE
```

## Passo 16. Resultado da conferência

**O que verifica.** Conta quantas conferências deram resultado igual ao da tese.

**Onde está na tese.** Todas as seções acima.

**Como funciona.** O resultado esperado é 63 de 63. Para refazer também todas as tabelas, figuras e análises complementares, execute source("executar_pacote.R"): o roteiro completo compara 25 saídas com as usadas na tese.

Comando:

```r
cat("\nConferências iguais à tese:", sum(placar), "de", length(placar), "\n")
```

Saída:

```text

Conferências iguais à tese: 63 de 63
```

