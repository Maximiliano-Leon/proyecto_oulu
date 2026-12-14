# =============================================================================
# 08_figuras_poster.R · Figuras del póster (A0), en tamaño legible
#
# No hace análisis nuevos: redibuja resultados de los scripts 01 a 07 con letra
# grande, pocos elementos y un mensaje por figura. Las figuras miden 6 pulgadas
# de ancho y se estiran a una columna del póster (~25 cm): la letra crece ~70 %.
# Entrada : datos/procesados/*.rds
# Salida  : poster/figuras/p*.png
# =============================================================================
if (!exists("RAIZ")) source(if (file.exists("00_configuracion.R")) "00_configuracion.R"
                            else file.path("scripts", "00_configuracion.R"), encoding = "UTF-8")
titulo("08 · Figuras del póster")
suppressPackageStartupMessages(library(fGarch))

DIR_POSTER <- ruta("poster", "figuras"); dir.create(DIR_POSTER, recursive = TRUE, showWarnings = FALSE)
CEX_P <- 1.55                                     # tamaño de letra de las figuras del póster
fig_poster <- function(nombre, codigo, alto, ancho = 6, cex = CEX_P) {
  archivo <- file.path(DIR_POSTER, paste0(nombre, ".png"))
  grDevices::png(archivo, width = ancho, height = alto, units = "in", res = 250)
  op <- options(OutDec = ","); on.exit({ grDevices::dev.off(); options(op) })
  par(las = 1, cex = cex, bty = "l", mgp = c(2.6, 0.7, 0), tcl = -0.35, lwd = 1.4)
  codigo
  invisible(archivo)
}
violeta <- "#8e44ad"

serie <- cargar("serie"); mf <- cargar("modelos_finales"); va <- cargar("validacion")
bl <- serie$bloques; ntr <- serie$ntr; n <- nrow(bl); tr <- 1:ntr
y <- as.numeric(serie$x); fechas <- bl$centro; corte <- bl$inicio[ntr + 1]
anno <- as.numeric(format(fechas, "%Y")) + as.numeric(format(fechas, "%j")) / 365.25
corte_a <- (anno[ntr] + anno[ntr + 1]) / 2

# ---- P1. La serie --------------------------------------------------------------
mm13 <- as.numeric(stats::filter(y, rep(1 / 13, 13), sides = 2))
fig_poster("p1_serie", {
  par(mar = c(2.6, 5.2, 0.8, 0.6))
  plot(anno, y, type = "n", xlab = "", ylab = "cuentas/min", ylim = c(4850, 7550), xaxt = "n", yaxt = "n")
  axis(2, at = seq(5000, 7000, 500))
  axis(1, at = seq(1970, 2020, 10))
  rect(corte_a, 4700, 2030, 7700, col = "grey93", border = NA)
  lines(anno, y, col = azul, lwd = 1.3)
  lines(anno, mm13, col = gris, lwd = 2.6)
  text(corte_a + 0.3, 4950, "validación", adj = 0, col = gris, cex = 0.7)
  T1_ <- PARAM$T_intervencion; T2_ <- PARAM$T_intervencion2
  points(anno[c(T1_, T2_)], y[c(T1_, T2_)], pch = 21, bg = naranjo, col = "white", cex = 1.8, lwd = 1.5)
  text(anno[T1_], y[T1_], "1991", pos = 4, offset = 0.6, col = naranjo, font = 2, cex = 0.85)
  text(anno[T2_], y[T2_], "2003", pos = 4, offset = 0.6, col = naranjo, font = 2, cex = 0.85)
  legend("topleft", c("media de 1 año", "tormenta solar"),
         col = c(gris, naranjo), lwd = c(2.6, NA), pch = c(NA, 21), pt.bg = naranjo,
         pt.cex = 1.5, bty = "n", cex = 0.75, horiz = TRUE, inset = c(-0.02, -0.03))
}, alto = 3.6)

# ---- P2. ACF, PACF y periodograma (entrenamiento) ---------------------------------
xtr <- y[tr]
a  <- acf(xtr, lag.max = 300, plot = FALSE)$acf[-1]
pa <- pacf(xtr, lag.max = 30, plot = FALSE)$acf
banda <- 1.96 / sqrt(ntr)
ttq <- tr; Zq <- resid(lm(xtr ~ ttq + I(ttq^2))); Zq <- Zq - mean(Zq)
Ip <- function(w) (sum(Zq * cos(w * ttq))^2 + sum(Zq * sin(w * ttq))^2) / (2 * pi * ntr)
P_pico <- 2 * pi / optimize(Ip, c(0.035, 0.05), maximum = TRUE)$maximum
annos_g <- seq(3, 30, by = 0.05); P_g <- annos_g * DIAS_ANNO / PARAM$largo_bloque
I_g <- sapply(2 * pi / P_g, Ip)
fig_poster("p2_acf_pacf_periodograma", {
  layout(matrix(c(1, 2, 3, 3), 2, byrow = TRUE), heights = c(1, 1.15)); par(mar = c(4.3, 4.6, 2.4, 0.6), cex = 1.3)
  plot(1:300, a, type = "h", col = azul, ylim = c(-0.5, 1), xlab = "rezago (bloques)", ylab = "ACF", lwd = 1)
  abline(h = 0); abline(h = c(-banda, banda), lty = 2, col = naranjo)
  mtext("(a) ACF", side = 3, line = 0.6, adj = 0, font = 2, cex = 1.1)
  plot(1:30, pa, type = "h", col = azul, ylim = c(-0.2, 1), xlab = "rezago (bloques)", ylab = "PACF", lwd = 3)
  abline(h = 0); abline(h = c(-banda, banda), lty = 2, col = naranjo)
  mtext("(b) PACF", side = 3, line = 0.6, adj = 0, font = 2, cex = 1.1)
  plot(annos_g, I_g / 1e5, type = "l", col = azul, lwd = 2.5, xlab = "período (años)",
       ylab = expression("periodograma" ~ (10^5)), xaxt = "n")
  axis(1, at = c(5, 11, 15, 20, 25, 30))
  abline(v = bloques_a_annos(P_pico), lty = 2, col = naranjo)
  text(bloques_a_annos(P_pico) + 0.8, max(I_g) / 1e5 * 0.92,
       paste0(format(round(bloques_a_annos(P_pico), 1), decimal.mark = ","), " años"), adj = 0, col = naranjo, font = 2)
  mtext("(c) Periodograma", side = 3, line = 0.6, adj = 0, font = 2, cex = 1.1)
}, alto = 5.6)

# ---- P3. Diagnóstico del modelo final A' ---------------------------------------------
z  <- as.numeric(residuals(mf$fitG, standardize = TRUE)); rA <- as.numeric(resid(mf$fitA))
nu <- coef(mf$fitG)["shape"]; lag_d <- 36
acf_z <- acf(z, lag_d, plot = FALSE)$acf[-1]; acf_z2 <- acf(z^2, lag_d, plot = FALSE)$acf[-1]
acf_rA2 <- acf(rA^2, lag_d, plot = FALSE)$acf[-1]
fig_poster("p3_diagnostico", {
  # Arriba: ACF de z y QQ-plot contra la t. Abajo, a todo el ancho: ACF de z^2 (A' frente a A sin GARCH)
  layout(matrix(c(1, 2, 3, 3), 2, byrow = TRUE), heights = c(1, 1.15))
  par(mar = c(3.4, 5, 2.2, 0.6), mgp = c(2.7, 0.6, 0), cex = 1.2)
  xl <- function(txt) mtext(txt, side = 1, line = 2.1, cex = 1.2)
  plot(1:lag_d, acf_z, type = "h", lwd = 3.5, col = violeta, ylim = c(-0.18, 0.18), xlab = "", ylab = "ACF"); xl("rezago (bloques)")
  abline(h = 0); abline(h = c(-banda, banda), lty = 2, col = gris)
  mtext(expression(bold("(a)") ~ bold("ACF de") ~ bolditalic(z[t])), side = 3, line = 0.5, adj = 0, cex = 1.1)
  qt_ <- qstd(ppoints(ntr), nu = nu); zs <- sort(z)
  plot(qt_, zs, pch = 16, cex = 0.6, col = violeta, xlab = "", ylab = "cuantil de z",
       xlim = c(-6.5, 6.5), ylim = c(-6.5, 6.5))
  abline(0, 1, lty = 2, col = gris); xl("cuantil teórico t")
  mtext(expression(bold("(b) QQ-plot vs. t")), side = 3, line = 0.5, adj = 0, cex = 1.1)
  plot(1:lag_d, acf_rA2, type = "h", lwd = 9, col = "grey78", ylim = c(-0.18, 0.27), xlab = "", ylab = "ACF", yaxt = "n"); xl("rezago (bloques)")
  axis(2, at = c(-0.15, -0.05, 0.05, 0.15))
  lines((1:lag_d) + 0.3, acf_z2, type = "h", lwd = 4, col = violeta)
  abline(h = 0); abline(h = c(-banda, banda), lty = 2, col = gris)
  legend("topright", c("A' (con GARCH)", "A (sin GARCH)"), col = c(violeta, "grey78"), lwd = c(4, 9), bty = "n", cex = 0.8, horiz = TRUE, inset = c(0, -0.03))
  mtext(expression(bold("(c)") ~ bold("ACF de") ~ bolditalic(z[t]^2)), side = 3, line = 0.5, adj = 0, cex = 1.1)
}, alto = 6)

# ---- P4. El ciclo fijo contra el Sol observado -------------------------------------
fig_poster("p4_armonico_vs_manchas", {
  par(mar = c(2.6, 5.2, 0.8, 0.6))
  plot(anno, y, type = "n", xlab = "", ylab = "cuentas/min", ylim = c(4250, 7050), xaxt = "n")
  axis(1, at = seq(1970, 2020, 10))
  rect(corte_a, 4100, 2030, 7200, col = "grey93", border = NA)
  lines(anno, y, col = "grey60", lwd = 1.1)
  lines(anno, mf$detA, col = naranjo, lwd = 3)
  lines(anno, mf$detC, col = azul, lwd = 2.4)
  text(corte_a + 0.3, 7000, "validación", adj = 0, col = gris, cex = 0.7)
  legend("bottomleft", c("observada", "A: ciclo fijo de 10,96 años", "C: manchas solares observadas"),
         col = c("grey60", naranjo, azul), lwd = c(1.1, 3, 2.4), bty = "n", cex = 0.75, inset = c(0, -0.02))
}, alto = 4)

# ---- P5. Pronóstico: error por horizonte y ancho del intervalo por fase -------------
tb <- va$tab_bt; tf <- va$tab_fase; hs <- PARAM$horizontes_backtest
d_ <- function(m) tb[tb$modelo == m, ]
fig_poster("p5_pronostico", {
  layout(matrix(1:2, 2), heights = c(1.3, 1))
  par(mar = c(3.2, 5.2, 2.4, 0.6), cex = 1.3)
  plot(range(hs), c(0, 400), type = "n", xlab = "", ylab = "RMSE (cuentas/min)", xaxt = "n")
  abline(h = seq(100, 400, 100), col = "grey92")
  axis(1, at = c(1, 6, 13, 27), labels = c("1 mes", "6 m", "1 año", "2 años"))
  series <- list(list("Ingenuo: igual al último bloque", "black", 2, 4, "ingenuo"),
                 list("C': manchas rezagadas", aqua, 1, 17, "C' (rezagadas)"),
                 list("A': A + GARCH-t", violeta, 1, 19, "A' (modelo final)"),
                 list("C: manchas (mismo período)", azul, 3, 1, "C (observadas)"))
  for (s_ in series) { d <- d_(s_[[1]]); lines(d$h, d$RMSE, type = "b", col = s_[[2]], lty = s_[[3]], pch = s_[[4]], lwd = 2.6, cex = 1.3) }
  legend("topleft", sapply(series, `[[`, 5), col = sapply(series, `[[`, 2), lty = sapply(series, `[[`, 3),
         pch = sapply(series, `[[`, 4), lwd = 2.6, bty = "n", cex = 0.8)
  mtext("(a) Error según el horizonte", side = 3, line = 0.6, adj = 0, font = 2, cex = 1.1)
  # (b) "La banda que respira" (clase 18): error de pronóstico a 1 mes en la validación, con el
  #     IC del 95 % de A (ancho fijo) y de A' (GARCH: se angosta con el Sol tranquilo)
  bt <- va$backtest
  Aq <- bt[bt$modelo == "A" & bt$h == 1, ]; Ag <- bt[bt$modelo == "Ag" & bt$h == 1, ]
  Aq <- Aq[order(Aq$bloque), ]; Ag <- Ag[order(Ag$bloque), ]
  xa <- anno[Ag$bloque]; e <- Ag$obs - Ag$media
  hwA <- (Aq$sup - Aq$inf) / 2; lo <- Ag$inf - Ag$media; hi <- Ag$sup - Ag$media
  par(mar = c(2.6, 5.2, 2.4, 0.6), cex = 1.3)
  plot(xa, e, type = "n", ylim = c(-440, 420), xlab = "", ylab = "error (cts/min)", yaxt = "n")
  axis(2, at = seq(-300, 300, 150))
  tranq <- range(xa[Ag$fase == "actividad baja"])
  rect(tranq[1], -400, tranq[2], 500, col = "grey95", border = NA)
  abline(h = 0, col = "grey75")
  lines(xa, e, col = "grey55", lwd = 1.4)
  lines(xa, hwA, lty = 2, lwd = 2.2, col = azul); lines(xa, -hwA, lty = 2, lwd = 2.2, col = azul)
  lines(xa, hi, lwd = 2.6, col = violeta); lines(xa, lo, lwd = 2.6, col = violeta)
  text(mean(tranq), 360, "Sol tranquilo", cex = 0.85, font = 2, col = gris)
  text(min(xa) + 0.9, 360, "Sol activo", cex = 0.85, font = 2, col = gris)
  text(max(xa) - 1.6, 360, "Sol activo", cex = 0.85, font = 2, col = gris)
  legend("bottomleft", c("IC 95 % de A' (GARCH)", "IC 95 % de A (fijo)"),
         lty = c(1, 2), lwd = c(2.6, 2.2), col = c(violeta, azul), bty = "n", cex = 0.75, horiz = TRUE,
         x.intersp = 0.5, inset = c(-0.03, -0.03), seg.len = 1.3)
  mtext("(b) Error a 1 mes e intervalo del 95 %", side = 3, line = 0.6, adj = 0, font = 2, cex = 1.1)
}, alto = 6.6)

cat("Figuras del póster en poster/figuras/:", paste(list.files(DIR_POSTER), collapse = ", "), "\n")
