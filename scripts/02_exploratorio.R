# =============================================================================
# 02_exploratorio.R · Descripción de la serie de bloques
# Descriptivos, ciclo suavizado, atípicos, ACF/PACF, periodograma y varianza.
# Entrada : datos/procesados/serie.rds
# Salida  : informe/tablas/02_*.csv · informe/figuras/02_*.png
# =============================================================================
if (!exists("RAIZ")) source(if (file.exists("00_configuracion.R")) "00_configuracion.R"
                            else file.path("scripts", "00_configuracion.R"), encoding = "UTF-8")
titulo("02 · Análisis exploratorio")

serie <- cargar("serie")
bl  <- serie$bloques; d <- serie$diario; y <- d$tasa
x   <- serie$x; xtr <- serie$xtr; xva <- serie$xva; ntr <- serie$ntr
n   <- length(x)

# ---- 1. Descriptivos -----------------------------------------------------------
desc <- function(v) c(n = length(v), media = mean(v), de = sd(v), min = min(v), mediana = median(v), max = max(v))
tab_desc <- data.frame(conjunto = c("total", "entrenamiento", "validación"),
                       rbind(desc(x), desc(xtr), desc(xva)))
print(tab_desc, digits = 5, row.names = FALSE)
guardar_tabla(tab_desc, "02_tabla_descriptivos", decimales = 1)

# ---- 2. Tendencia y forma del ciclo ------------------------------------------------
s <- runmed(bl$tasa, PARAM$ventana_suave)      # mediana móvil de ~1 año
# Si un extremo se repite en bloques cercanos (empates de la mediana móvil), queda el primero
limpiar_ext <- function(i) { k <- i[1]; for (j in i[-1]) if (j - tail(k, 1) > PARAM$ventana_extremos) k <- c(k, j); k }
mx <- limpiar_ext(extremos_locales(s, max, PARAM$ventana_extremos))
mn <- limpiar_ext(extremos_locales(s, min, PARAM$ventana_extremos))
extremos <- rbind(
  data.frame(tipo = "máximo de tasa (mínimo solar)", bloque = mx, fecha = bl$centro[mx], tasa_suav = round(s[mx])),
  data.frame(tipo = "mínimo de tasa (máximo solar)", bloque = mn, fecha = bl$centro[mn], tasa_suav = round(s[mn])))
extremos <- extremos[order(extremos$bloque), ]
print(extremos, row.names = FALSE)
guardar_tabla(extremos, "02_tabla_extremos_ciclo")
cat("    distancia entre máximos (años):", round(diff(as.numeric(bl$centro[mx])) / DIAS_ANNO, 1), "\n")
cat("    distancia entre mínimos (años):", round(diff(as.numeric(bl$centro[mn])) / DIAS_ANNO, 1), "\n")

# ---- 3. Atípicos en bloques ----------------------------------------------------
o <- tsoutliers(x)
cat("D1. tsoutliers (forecast):", length(o$index), "bloques\n")
tab_tso <- data.frame(bloque = o$index, inicio = bl$inicio[o$index], tasa = round(bl$tasa[o$index], 1),
                      reemplazo_sugerido = round(o$replacements, 1))
print(tab_tso, row.names = FALSE)
guardar_tabla(tab_tso, "02_tabla_atipicos_tsoutliers", decimales = 1)
rb <- bl$tasa - s; zb <- rb / mad(rb)
ob <- which(abs(zb) > PARAM$z_atipico)
tab_z <- data.frame(bloque = ob, inicio = bl$inicio[ob], fin = bl$fin[ob], tasa = round(bl$tasa[ob], 1), z = round(zb[ob], 1))
cat("D2. |z robusto| >", PARAM$z_atipico, "respecto de mediana móvil de", PARAM$ventana_suave, "bloques:", length(ob), "\n")
print(tab_z, row.names = FALSE)
guardar_tabla(tab_z, "02_tabla_atipicos_z", decimales = 1)

# ---- 4. ACF, PACF y periodograma (solo entrenamiento) ----------------------------
a  <- acf(xtr, lag.max = PARAM$lag_acf, plot = FALSE)
pa <- pacf(xtr, lag.max = PARAM$lag_pacf, plot = FALSE)
banda <- 1.96 / sqrt(ntr)
i_min <- which.min(a$acf)
cat("E1. ACF: r(1) =", round(a$acf[2], 3), "| r(12) =", round(a$acf[13], 3),
    "| primer cruce por cero en rezago", which(a$acf[-1] < 0)[1],
    "| mínimo", round(min(a$acf), 3), "en rezago", i_min - 1,
    "| máx después del mínimo:", round(max(a$acf[i_min:(PARAM$lag_acf + 1)]), 3), "en rezago",
    which.max(a$acf[i_min:(PARAM$lag_acf + 1)]) + i_min - 2, "\n")
cat("    PACF 1:5 =", round(pa$acf[1:5], 3), "| banda 95% = +-", round(banda, 3), "\n")
cat("    PACF significativas (rezago):", which(abs(pa$acf) > banda), "\n")

sp <- spec.pgram(xtr, taper = 0, detrend = FALSE, demean = TRUE, fast = FALSE, plot = FALSE)
top <- order(-sp$spec)[1:6]
tab_per <- data.frame(j = round(sp$freq[top] * ntr), frec = sp$freq[top], periodo_bloques = 1 / sp$freq[top],
                      periodo_annos = bloques_a_annos(1 / sp$freq[top]), ordenada = signif(sp$spec[top], 3),
                      pct_varianza = 100 * sp$spec[top] / sum(sp$spec))
cat("E2. periodograma (frecuencias de Fourier j/", ntr, "):\n", sep = ""); print(tab_per, digits = 4, row.names = FALSE)
guardar_tabla(tab_per, "02_tabla_periodograma", decimales = 4)

# Grilla fina (frecuencias no de Fourier) para ubicar el pico
Pg <- PARAM$grilla_P
Ig <- periodograma_grilla(as.numeric(xtr), 1 / Pg)
Phat <- Pg[which.max(Ig)]
cat("    pico en grilla fina: P =", Phat, "bloques =", round(bloques_a_annos(Phat), 2), "años\n")
P_anual <- DIAS_ANNO / PARAM$largo_bloque; ja <- round(ntr / P_anual)
cat("    zona anual (P =", round(P_anual, 2), "bloques, j =", ja, "): ordenada / mediana de j", ja - 10, "a", ja + 10, "=",
    round(sp$spec[ja] / median(sp$spec[(ja - 10):(ja + 10)]), 2), "\n")

# ---- 5. Varianza vs nivel (Box-Cox) ---------------------------------------------
w <- PARAM$largo_bloque                               # ventanas de 27 bloques
g <- rep(1:floor(ntr / w), each = w)
vv <- data.frame(media  = tapply(xtr[seq_along(g)], g, mean),
                 de_dif = tapply(c(NA, diff(xtr))[seq_along(g)], g, sd, na.rm = TRUE))
fit_v <- lm(log(de_dif) ~ log(media), data = vv)
b <- coef(fit_v)[2]
cat("F1. log(DE de diferencias) ~ log(media), ventanas de", w, "bloques: b =", round(b, 2),
    "(EE", round(summary(fit_v)$coef[2, 2], 2), ") -> lambda = 1 - b =", round(1 - b, 2), "\n")
cat("    cor(media, de_dif) =", round(cor(vv$media, vv$de_dif), 2), "\n")
lam_g <- BoxCox.lambda(xtr, method = "guerrero"); lam_l <- BoxCox.lambda(xtr, method = "loglik")
cat("    BoxCox.lambda guerrero:", round(lam_g, 2), "| loglik:", round(lam_l, 2), "\n")
cat("    máx/mín de la serie:", round(max(x) / min(x), 3), "\n")
guardar_tabla(data.frame(indicador = c("cor(media, DE dif)", "b de log(DE) ~ log(media)", "lambda = 1 - b",
                                       "lambda Guerrero", "lambda loglik"),
                         valor = c(cor(vv$media, vv$de_dif), b, 1 - b, lam_g, lam_l)),
              "02_tabla_varianza")

# ---- 6. Figuras ------------------------------------------------------------------
guardar_figura("02_fig1_serie", {
  par(mar = c(2.2, 4.2, 1.6, 0.8))
  plot(bl$centro, bl$tasa, type = "n", xlab = "", ylab = "cuentas/min", ylim = c(4850, 7000))
  abline(h = seq(5000, 7000, 500), col = grisc, lwd = 0.8)
  lines(bl$centro, bl$tasa, col = azul, lwd = 1.1)
  lines(bl$centro, s, col = gris, lwd = 1)
  points(bl$centro[o$index], bl$tasa[o$index], pch = 21, bg = naranjo, col = "white", cex = 1.3)
  abline(v = bl$inicio[ntr + 1], lty = 2, col = gris)
  text(bl$inicio[ntr + 1], 6960, paste0("entrenamiento (", ntr, ") "), adj = 1, cex = 0.8, col = gris)
  text(bl$inicio[ntr + 1], 6960, paste0(" validación (", n - ntr, ")"), adj = 0, cex = 0.8, col = gris)
  legend("bottomleft", c("promedio de 27 días", "mediana móvil (13 bloques)", "atípico (tsoutliers)"),
         col = c(azul, gris, naranjo), lwd = c(1.1, 1, NA), pch = c(NA, NA, 19), bty = "n", cex = 0.8)
  mtext(paste0("Oulu, tasa de conteo corregida, bloques de 27 días (n = ", n, ")"), side = 3, line = 0.3, adj = 0, cex = 0.85)
})

guardar_figura("02_fig2_acf_pacf", {
  par(mfrow = c(1, 2), mar = c(3.4, 3.6, 1.6, 0.6))
  plot(0:PARAM$lag_acf, a$acf, type = "h", col = azul, xlab = "rezago (bloques)", ylab = "ACF", ylim = c(-0.6, 1))
  abline(h = 0, col = gris); abline(h = c(-banda, banda), lty = 2, col = naranjo)
  mtext("ACF, entrenamiento", side = 3, line = 0.3, adj = 0, cex = 0.85)
  plot(1:PARAM$lag_pacf, pa$acf, type = "h", col = azul, xlab = "rezago (bloques)", ylab = "PACF", ylim = c(-0.3, 1))
  abline(h = 0, col = gris); abline(h = c(-banda, banda), lty = 2, col = naranjo)
  mtext("PACF, entrenamiento", side = 3, line = 0.3, adj = 0, cex = 0.85)
}, alto = 3.0)

# Periodograma con la normalización de Palma (sec. 4.4) y de LSTS::periodogram:
# I(lambda) = |sum (y_t - ybar) e^{i lambda t}|^2 / (2 pi n), lambda en radianes por bloque.
# Serie de entrenamiento sin tendencia cuadrática (ruta de la Clase 05 y Palma sec. 10.8).
ttq <- 1:ntr; Zq <- resid(lm(xtr ~ ttq + I(ttq^2))); Zq <- Zq - mean(Zq)
Ipq <- function(w) (sum(Zq * cos(w * ttq))^2 + sum(Zq * sin(w * ttq))^2) / (2 * pi * ntr)
jq <- 1:floor((ntr - 1) / 2); lamq <- 2 * pi * jq / ntr; Iq <- sapply(lamq, Ipq)
lamg <- 2 * pi / Pg; Iqg <- sapply(lamg, Ipq)
# El pico se ubica maximizando I(lambda) en frecuencias continuas, no solo en las de Fourier
Pq <- 2 * pi / optimize(Ipq, c(0.035, 0.05), maximum = TRUE)$maximum
cat("E3. pico del periodograma sin tendencia cuadrática (frecuencia continua): P =", round(Pq, 1), "bloques =",
    round(bloques_a_annos(Pq), 2), "años\n")
guardar_figura("02_fig3_periodograma", {
  par(mfrow = c(1, 2), mar = c(3.4, 4.4, 2.6, 0.6))
  plot(lamq, Iq, type = "l", log = "y", col = azul, xlab = expression("frecuencia " * lambda * " (rad/bloque)"),
       ylab = "periodograma (escala log)", yaxt = "n", xlim = c(0, pi))
  axis(2, at = 10^seq(0, 6, 2), labels = parse(text = paste0("10^", seq(0, 6, 2))))
  mtext("Periodograma, entrenamiento sin tendencia", side = 3, line = 1.3, adj = 0, cex = 0.85)
  k <- lamq <= 0.3
  plot(lamg, Iqg / 1e5, type = "n", xlim = c(0, 0.3), ylim = c(0, max(Iqg) / 1e5 * 1.1),
       xlab = expression("frecuencia " * lambda * " (rad/bloque)"), ylab = expression("periodograma (" %*% 10^5 * ")"))
  yrs <- c(22, 11, 7, 5, 3)
  axis(3, at = 2 * pi * PARAM$largo_bloque / (DIAS_ANNO * yrs), labels = yrs, cex.axis = 0.75, mgp = c(2, 0.3, 0), gap.axis = 0.05)
  lines(lamg, Iqg / 1e5, col = gris, lwd = 1)
  points(lamq[k], Iq[k] / 1e5, pch = 19, col = azul, cex = 0.7)
  abline(v = 2 * pi / Pq, lty = 2, col = naranjo)
  text(2 * pi / Pq, max(Iqg) / 1e5 * 1.05, paste0(" P = ", formatC(Pq, format = "f", digits = 1, decimal.mark = ","), " bloques = ",
       formatC(bloques_a_annos(Pq), format = "f", digits = 1, decimal.mark = ","), " años"), adj = 0, cex = 0.75, col = gris)
  mtext("Zoom (eje superior: período en años)", side = 3, line = 1.3, adj = 0, cex = 0.85)
}, alto = 3.1)

guardar_figura("02_fig4_varianza", {
  par(mar = c(3.6, 4.2, 1.6, 0.6))
  plot(vv$media, vv$de_dif, pch = 19, col = azul, xlab = "media de la ventana (cuentas/min)",
       ylab = "DE de las diferencias (cuentas/min)")
  abline(lm(de_dif ~ media, data = vv), col = gris, lty = 2)
  mtext("Variabilidad vs nivel (ventanas de 27 bloques)", side = 3, line = 0.3, adj = 0, cex = 0.8)
}, ancho = 4.2, alto = 3.2)

# ---- 7. Cifras complementarias --------------------------------------------------
iG <- which(d$fecha == as.Date("1989-09-29")); bG <- d$bloque[iG]
en_bG <- d$bloque %in% bG
cat("G1. día GLE 1989-09-29 en bloque", bG, ": promedio con el día =", round(bl$tasa[bG], 1),
    "| sin el día =", round(mean(y[en_bG & d$fecha != as.Date("1989-09-29")], na.rm = TRUE), 1), "\n")
i91 <- d$fecha >= as.Date("1991-05-26") & d$fecha <= as.Date("1991-07-18")
cat("G2. may-jul 1991 (bloques 362-363): días bajo 5000 cts/min =", sum(y[i91] < 5000, na.rm = TRUE), "de", sum(i91),
    "| bloques 360-361:", round(bl$tasa[360:361]), "| 364-366:", round(bl$tasa[364:366]), "\n")
pr_v <- predict(lm(de_dif ~ media, data = vv), newdata = data.frame(media = c(5600, 6700)))
cat("G3. DE de diferencias ajustada a 5600 y 6700 cts/min:", round(pr_v, 1), "| razón:", round(pr_v[1] / pr_v[2], 2),
    "| lambda necesaria para igualarlas:", round(1 + log(pr_v[1] / pr_v[2]) / log(6700 / 5600), 1), "\n")
vv$inicio <- bl$inicio[(seq_len(nrow(vv)) - 1) * w + 1]
cat("G4. ventanas con DE más alta:\n"); print(head(vv[order(-vv$de_dif), ], 6), digits = 5)
cat("G5. periodograma grilla fina en P = 298 (22 años):", signif(Ig[which.min(abs(Pg - 298))], 3),
    "| en P =", Phat, ":", signif(max(Ig), 3), "\n")
cat("G6. años cubiertos por la validación:", round(bloques_a_annos(n - ntr), 1),
    "| ciclos de P =", Phat, "en entrenamiento:", round(ntr / Phat, 2), "\n")

# ---- 8. Revisión (ruta del curso y de Palma) ---------------------------------------
# H1. Criterio de la Clase 04: DE y coeficiente de variación por año calendario
anno_bl <- as.numeric(format(bl$centro[1:ntr], "%Y"))
cnt <- table(anno_bl); ok_a <- as.numeric(names(cnt)[cnt >= 12])       # años con al menos 12 bloques
M <- aggregate(xtr ~ anno_bl, FUN = function(v) c(media = mean(v), de = sd(v)), subset = anno_bl %in% ok_a)
M <- data.frame(anno = M$anno_bl, media = M$xtr[, "media"], de = M$xtr[, "de"]); M$cv <- M$de / M$media
cat("H1. años completos:", nrow(M), "| cor(media, DE) =", round(cor(M$media, M$de), 2),
    "| cor(media, CV) =", round(cor(M$media, M$cv), 2), "| CV entre", round(min(M$cv), 4), "y", round(max(M$cv), 4), "\n")
fit_a <- lm(log(de) ~ log(media), data = M)
cat("    log(DE) ~ log(media) por año: b =", round(coef(fit_a)[2], 2), "(EE", round(summary(fit_a)$coef[2, 2], 2), ")\n")
# H2. Efecto de Box-Cox con lambda = 2 (el tope de BoxCox.lambda)
xb2 <- BoxCox(xtr, lambda = 2)
vv2 <- data.frame(media = tapply(xtr[seq_along(g)], g, mean), de = tapply(c(NA, diff(xb2))[seq_along(g)], g, sd, na.rm = TRUE))
pr2 <- predict(lm(de ~ media, data = vv2), newdata = data.frame(media = c(5600, 6700)))
cat("H2. con lambda = 2: cor(media, DE de diferencias) =", round(cor(vv2$media, vv2$de), 2),
    "| razón DE ajustada 5600/6700 =", round(pr2[1] / pr2[2], 2), "(sin transformar:", round(pr_v[1] / pr_v[2], 2), ")\n")
# H3. Periodograma de la serie sin tendencia lineal y cuadrática
ttr <- 1:ntr
for (grado in 1:2) {
  Z <- if (grado == 1) resid(lm(xtr ~ ttr)) else resid(lm(xtr ~ ttr + I(ttr^2)))
  Zc <- Z - mean(Z)
  Ipal <- function(w) (sum(Zc * cos(w * ttr))^2 + sum(Zc * sin(w * ttr))^2) / (2 * pi * ntr)
  jj <- 1:floor((ntr - 1) / 2); Ij <- sapply(2 * pi * jj / ntr, Ipal)
  o5 <- order(-Ij)[1:5]
  Igf <- sapply(2 * pi / Pg, Ipal)
  cat("H3. tendencia de grado", grado, ": Fourier top-5 j =", jj[o5], "| períodos (bloques) =", round(ntr / jj[o5], 1),
      "| % =", round(100 * Ij[o5] / sum(Ij), 1), "| grilla fina P =", Pg[which.max(Igf)], "\n")
}
# H4. Distribución de las diferencias (Palma sec. 1.9: atípicos y no normalidad)
dx <- diff(xtr); m3 <- mean((dx - mean(dx))^3) / sd(dx)^3; m4 <- mean((dx - mean(dx))^4) / sd(dx)^4 - 3
jb <- length(dx) / 6 * (m3^2 + m4^2 / 4)
cat("H4. diferencias: asimetría =", round(m3, 2), "| curtosis en exceso =", round(m4, 2),
    "| Jarque-Bera p =", signif(pchisq(jb, 2, lower.tail = FALSE), 2), "| Shapiro-Wilk p =", signif(shapiro.test(dx)$p.value, 2), "\n")
cat("    diferencias más negativas (bloque, valor):", paste0(order(dx)[1:4] + 1, " (", round(sort(dx)[1:4]), ")"), "\n")
# H5. Tendencia lineal (solo descriptiva: los EE de MCO no valen con errores correlacionados)
fl <- lm(xtr ~ ttr)
cat("H5. pendiente lineal en entrenamiento:", round(coef(fl)[2] * DIAS_ANNO * 10 / PARAM$largo_bloque, 1),
    "cts/min por década\n")

chk("2 Descripción", "tendencia MCO (cts/min por década)", 49.8, coef(fl)[2] * DIAS_ANNO * 10 / PARAM$largo_bloque, 1)
chk("2 Descripción", "mínimo (bloque 362)", 4895.5, min(xtr), 1)
chk("2 Descripción", "bloque mínimo", 362, which.min(xtr), 0)
chk("3 Dependencia", "ACF rezago 1", 0.970, a$acf[2], 3)
chk("3 Dependencia", "PACF rezago 2", 0.097, pa$acf[2], 3)
chk("3 Dependencia", "pico del periodograma (bloques)", 147.8, Pq, 1)
chk("3 Dependencia", "período anual (bloques)", 13.53, P_anual, 2)
chk("4 Estacionariedad", "cor(DE diferencias, nivel)", -0.73, cor(vv$media, vv$de_dif), 2)
chk("4 Estacionariedad", "lambda Box-Cox", 2, lam_g, 0)
resumen_chk(c("2 Descripción", "3 Dependencia"))

guardar(list(suavizada = s, maximos = mx, minimos = mn, atipicos = o$index, P_grilla = Phat, P_sin_tend = Pq),
        "exploratorio")
cat("Figuras y tablas guardadas en informe/.\n")
