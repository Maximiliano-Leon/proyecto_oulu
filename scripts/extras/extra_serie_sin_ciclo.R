# =============================================================================
# extras/extra_serie_sin_ciclo.R · ¿Qué queda de la serie al quitarle el ciclo?
#
# Compara dos formas de representar el ciclo solar:
#   (1) ciclo determinista: el armónico de período fijo del modelo A
#       (A cos(2 pi t / P) + B sin(2 pi t / P), P = 148,3 bloques);
#   (2) ciclo observado: el término de manchas solares del modelo C
#       (beta * promedio anual de manchas).
# Para cada una se grafica la serie sin el ciclo y su ACF.
#
# No es parte del análisis principal (no está en 00_ejecutar_todo.R).
# Requiere haber corrido antes 00_ejecutar_todo.R (usa modelos_finales.rds).
# Salida: informe/figuras/extra_*.png y informe/tablas/extra_*.csv
# =============================================================================
if (!exists("RAIZ")) source(if (file.exists("scripts/00_configuracion.R")) "scripts/00_configuracion.R"
                            else if (file.exists("00_configuracion.R")) "00_configuracion.R"
                            else file.path("..", "00_configuracion.R"), encoding = "UTF-8")
titulo("Extra · La serie sin el ciclo")
if (!existe("modelos_finales")) stop("Falta modelos_finales.rds: corre primero scripts/00_ejecutar_todo.R")

serie <- cargar("serie"); mf <- cargar("modelos_finales")
bl <- serie$bloques; ntr <- serie$ntr; n <- nrow(bl); tr <- 1:ntr
y  <- as.numeric(serie$x)
cfA <- coef(mf$fitA); cfC <- coef(mf$fitC)

# ---- 1. Componentes de ciclo (centrados en su media de entrenamiento) --------
# Al restar el ciclo se suma de vuelta su media, para que la serie quede en su nivel.
ciclo_A <- cfA["cos"] * mf$XA[, "cos"] + cfA["sin"] * mf$XA[, "sin"]
ciclo_C <- cfC["ssn"] * mf$XC[, "ssn"]
ciclo_A <- ciclo_A - mean(ciclo_A[tr]); ciclo_C <- ciclo_C - mean(ciclo_C[tr])
sin_A <- y - ciclo_A          # serie menos el armónico de período fijo
sin_C <- y - ciclo_C          # serie menos el efecto de las manchas
# (las intervenciones de 1991 y 2003 NO se restan: siguen visibles como caídas bruscas)

pct <- function(v, idx) 100 * (1 - var(v[idx]) / var(y[idx]))   # % de la varianza que se va al restar el ciclo
resumen <- data.frame(
  serie = c("original", "menos el armónico (A)", "menos las manchas (C)"),
  DE_entrenamiento = c(sd(y[tr]), sd(sin_A[tr]), sd(sin_C[tr])),
  DE_validacion    = c(sd(y[-tr]), sd(sin_A[-tr]), sd(sin_C[-tr])),
  pct_varianza_quitada_entrenamiento = c(0, pct(sin_A, tr), pct(sin_C, tr)),
  pct_varianza_quitada_validacion    = c(0, pct(sin_A, -tr), pct(sin_C, -tr)))
acf_tr <- lapply(list(y, sin_A, sin_C), function(v) acf(v[tr], lag.max = PARAM$lag_acf, plot = FALSE)$acf[-1])
resumen$ACF_rezago1      <- sapply(acf_tr, `[`, 1)
resumen$ACF_rezago13     <- sapply(acf_tr, `[`, 13)
resumen$primer_cruce_0   <- sapply(acf_tr, function(a) which(a < 0)[1])
resumen$ACF_minimo       <- sapply(acf_tr, min)
resumen$rezago_minimo    <- sapply(acf_tr, which.min)
print(resumen, digits = 3, row.names = FALSE)
guardar_tabla(resumen, "extra_tabla_serie_sin_ciclo")
cat("Nota: en la validación el armónico igual quita mucha varianza, porque un desfase de ~1 año en un ciclo",
    "de ~11 todavía calza en buena parte.\n      El desfase se ve en la FORMA del residuo (fig. 1b): queda una onda",
    "lenta que el armónico no explica.\n")

# ---- 2. Figura: la serie original y sin cada ciclo -------------------------------
fechas <- bl$centro; corte <- bl$inicio[ntr + 1]
panel <- function(v, ciclo, titulo_, col_, sub_) {
  plot(fechas, v, type = "n", xlab = "", ylab = "cuentas/min", ylim = c(4850, 7000))
  abline(h = seq(5000, 7000, 500), col = grisc, lwd = 0.8)
  rect(corte, 4700, max(fechas) + 200, 7200, col = adjustcolor("grey85", 0.4), border = NA)
  if (!is.null(ciclo)) lines(fechas, mean(y[tr]) + ciclo, col = adjustcolor(col_, 0.5), lwd = 1.2, lty = 2)
  lines(fechas, v, col = col_, lwd = 0.9)
  abline(h = mean(v[tr]), col = gris, lty = 3)
  mtext(titulo_, side = 3, line = 1.1, adj = 0, cex = 0.85, font = 2)
  mtext(sub_, side = 3, line = 0.2, adj = 0, cex = 0.72, col = gris)
}
r <- resumen
guardar_figura("extra_fig1_serie_sin_ciclo", {
  par(mfrow = c(3, 1), mar = c(2.2, 4.2, 2.6, 0.8))
  panel(y, NULL, "(a) Serie original", gris, "zona gris: validación")
  panel(sin_A, ciclo_A, "(b) Serie menos el ciclo determinista (armónico de período fijo, modelo A)", naranjo,
        sprintf("quita el %.0f %% de la varianza en el entrenamiento y el %.0f %% en la validación · línea punteada: el ciclo que se resta",
                r$pct_varianza_quitada_entrenamiento[2], r$pct_varianza_quitada_validacion[2]))
  panel(sin_C, ciclo_C, "(c) Serie menos el efecto de las manchas solares (modelo C)", azul,
        sprintf("quita el %.0f %% de la varianza en el entrenamiento y el %.0f %% en la validación · línea punteada: el ciclo que se resta",
                r$pct_varianza_quitada_entrenamiento[3], r$pct_varianza_quitada_validacion[3]))
}, ancho = 8, alto = 7.5)

# ---- 3. Figura: ACF (entrenamiento) -------------------------------------------------
banda <- 1.96 / sqrt(ntr)
guardar_figura("extra_fig2_acf_sin_ciclo", {
  par(mfrow = c(3, 1), mar = c(3.6, 4.2, 2.6, 0.8))
  tit <- c("(a) ACF de la serie original (entrenamiento 1964-2014; líneas verticales: medio ciclo y un ciclo)",
           "(b) ACF sin el armónico (modelo A)", "(c) ACF sin las manchas solares (modelo C)")
  cols <- c(gris, naranjo, azul)
  for (k in 1:3) {
    plot(1:PARAM$lag_acf, acf_tr[[k]], type = "h", col = cols[k], ylim = c(-0.6, 1),
         xlab = "rezago (bloques de 27 días)", ylab = "ACF")
    abline(h = 0, col = gris); abline(h = c(-banda, banda), lty = 2, col = gris)
    abline(v = c(74, 148), lty = 3, col = grisc)
    mtext(tit[k], side = 3, line = 1.1, adj = 0, cex = 0.85, font = 2)
    mtext(sprintf("r(1) = %.2f · r(13) = %.2f · primer cruce por cero en el rezago %d · mínimo %.2f en el rezago %d",
                  resumen$ACF_rezago1[k], resumen$ACF_rezago13[k], resumen$primer_cruce_0[k],
                  resumen$ACF_minimo[k], resumen$rezago_minimo[k]), side = 3, line = 0.2, adj = 0, cex = 0.72, col = gris)
  }
}, ancho = 8, alto = 7.5)
cat("Figuras: informe/figuras/extra_fig1_serie_sin_ciclo.png y extra_fig2_acf_sin_ciclo.png\n")
