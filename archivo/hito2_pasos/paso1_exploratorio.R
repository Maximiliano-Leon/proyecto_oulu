# EYP3907 - Proyecto Oulu - Hito 2, Paso 1: analisis exploratorio y limpieza
# Entrada: CSV diario de cosmicrays.oulu.fi (Oulu, 1 day, Corrected), 17-09-1964 a 24-09-2026
# Salida: tablas por consola y figuras fig1_*.png
suppressPackageStartupMessages(library(forecast))
args <- commandArgs(trailingOnly = TRUE)
dir_in  <- if (length(args) >= 1) args[1] else "."
dir_out <- if (length(args) >= 2) args[2] else "."
azul <- "#2a78d6"; naranjo <- "#eb6834"; gris <- "#52514e"; grisc <- "grey88"

## ---------- A. Datos diarios y limpieza ----------
d <- read.csv(file.path(dir_in, "oulu_diario_1964-09-17_2026-09-24.csv"), check.names = FALSE)
d$fecha <- as.Date(substr(d$Timestamp, 1, 10))
y  <- d[["CorrectedCountRate[cts/min]"]]
yu <- d[["UncorrectedCountRate[cts/min]"]]
pr <- d[["Pressure[mbar]"]]
cat("A1. filas:", nrow(d), "| 839*27 =", 839 * 27, "| desde", format(min(d$fecha)), "hasta", format(max(d$fecha)), "\n")
cat("    fechas consecutivas:", all(diff(d$fecha) == 1), "| duplicadas:", anyDuplicated(d$fecha) > 0,
    "| NA explicitos:", sum(is.na(y)), "\n")
z <- which(y <= 0)
cat("A2. dias con valor 0 (corregida):", length(z), "\n")
cat("    en esos dias, no corregida = 0:", sum(yu[z] <= 0), "| presion = 0:", sum(pr[z] <= 0), "\n")
cat("    dias 0 en no corregida o presion fuera de esos dias:", sum((yu <= 0 | pr <= 0) & y > 0), "\n")
print(table(format(d$fecha[z], "%Y")))
y[y <= 0] <- NA

# Atipicos diarios: desviacion respecto de una mediana movil de 27 dias (z robusto)
ya <- approx(seq_along(y), y, seq_along(y))$y           # solo para la mediana movil
r  <- y - runmed(ya, 27)
zr <- r / mad(r, na.rm = TRUE)
ext <- order(-abs(zr))[1:8]
cat("A3. dias mas extremos (z robusto vs mediana movil 27 d):\n")
print(data.frame(fecha = d$fecha[ext], tasa = y[ext], z = round(zr[ext], 1)))
cat("    max diario:", max(y, na.rm = TRUE), "el", format(d$fecha[which.max(y)]),
    "| min diario:", min(y, na.rm = TRUE), "el", format(d$fecha[which.min(y)]), "\n")

## ---------- B. Bloques de 27 dias ----------
d$bloque <- (seq_len(nrow(d)) - 1) %/% 27 + 1
bl <- data.frame(
  bloque = 1:839,
  inicio = as.Date(tapply(d$fecha, d$bloque, min)),
  fin    = as.Date(tapply(d$fecha, d$bloque, max)),
  n_dias = as.vector(tapply(y, d$bloque, function(v) sum(!is.na(v)))),
  tasa   = as.vector(tapply(y, d$bloque, mean, na.rm = TRUE)))
bl$centro <- bl$inicio + 13
inc <- bl[bl$n_dias < 27, ]
cat("B1. bloques incompletos:", nrow(inc), "| min dias:", min(bl$n_dias), "(bloque", bl$bloque[which.min(bl$n_dias)], ")\n")
# Sensibilidad: promedio de dias disponibles vs interpolacion lineal diaria
bl$tasa_interp <- as.vector(tapply(ya, d$bloque, mean))
dif <- bl$tasa_interp - bl$tasa
inc$dif <- dif[inc$bloque]
print(inc[, c("bloque", "inicio", "fin", "n_dias", "tasa", "dif")], row.names = FALSE, digits = 6)
cat("    max |dif| interpolacion - promedio:", round(max(abs(dif)), 2), "cts/min",
    "| sd de las diferencias entre bloques consecutivos:", round(sd(diff(bl$tasa)), 2), "\n")
write.csv(bl, file.path(dir_out, "oulu_bloques27.csv"), row.names = FALSE)
old <- read.csv(file.path(dir_in, "oulu_bloques27.csv"))
cat("    coincide con oulu_bloques27.csv:", isTRUE(all.equal(old$tasa, bl$tasa)), "\n")

x  <- ts(bl$tasa)
ntr <- 671; xtr <- window(x, end = ntr); xva <- window(x, start = ntr + 1)
desc <- function(v) c(n = length(v), media = mean(v), de = sd(v), min = min(v), mediana = median(v), max = max(v))
cat("B2. descriptivos\n"); print(round(rbind(total = desc(x), entrenamiento = desc(xtr), validacion = desc(xva)), 1))
cat("    entrenamiento: bloques 1-671 (", format(bl$inicio[1]), "a", format(bl$fin[ntr]),
    ") | validacion: 672-839 (", format(bl$inicio[ntr + 1]), "a", format(bl$fin[839]), ")\n")

## ---------- C. Tendencia y forma del ciclo ----------
s <- runmed(bl$tasa, 13)                      # mediana movil de ~1 anno
loc_ext <- function(v, fun, w = 60) which(sapply(seq_along(v), function(i) {
  j <- max(1, i - w):min(length(v), i + w); v[i] == fun(v[j]) }))
mx <- loc_ext(s, max); mn <- loc_ext(s, min)
mx <- mx[!duplicated(cumsum(c(1, diff(mx) > 1)))]; mn <- mn[!duplicated(cumsum(c(1, diff(mn) > 1)))]
cat("C1. maximos locales de la serie suavizada (minimos solares):\n")
print(data.frame(bloque = mx, fecha = bl$centro[mx], tasa_suav = round(s[mx])))
cat("    minimos locales de la serie suavizada (maximos solares):\n")
print(data.frame(bloque = mn, fecha = bl$centro[mn], tasa_suav = round(s[mn])))
cat("    distancia entre maximos (annos):", round(diff(bl$centro[mx]) / 365.25, 1), "\n")
cat("    distancia entre minimos (annos):", round(diff(bl$centro[mn]) / 365.25, 1), "\n")

## ---------- D. Atipicos en bloques ----------
o <- tsoutliers(x)
cat("D1. tsoutliers (forecast):", length(o$index), "bloques\n")
if (length(o$index)) print(data.frame(bloque = o$index, inicio = bl$inicio[o$index], tasa = round(bl$tasa[o$index], 1),
                                      reemplazo_sugerido = round(o$replacements, 1)))
rb <- bl$tasa - s; zb <- rb / mad(rb)
ob <- which(abs(zb) > 3.5)
cat("D2. |z robusto| > 3.5 respecto de mediana movil de 13 bloques:", length(ob), "\n")
print(data.frame(bloque = ob, inicio = bl$inicio[ob], fin = bl$fin[ob], tasa = round(bl$tasa[ob], 1), z = round(zb[ob], 1)))

## ---------- E. ACF, PACF, periodograma (entrenamiento) ----------
a  <- acf(xtr, lag.max = 300, plot = FALSE)
pa <- pacf(xtr, lag.max = 40, plot = FALSE)
cat("E1. ACF: r(1) =", round(a$acf[2], 3), "| r(12) =", round(a$acf[13], 3),
    "| primer cruce por cero en rezago", which(a$acf[-1] < 0)[1],
    "| minimo", round(min(a$acf), 3), "en rezago", which.min(a$acf) - 1,
    "| max despues del minimo:", round(max(a$acf[(which.min(a$acf)):301]), 3), "en rezago",
    which.max(a$acf[(which.min(a$acf)):301]) + which.min(a$acf) - 2, "\n")
cat("    PACF 1:5 =", round(pa$acf[1:5], 3), "| banda 95% = +-", round(1.96 / sqrt(ntr), 3), "\n")
cat("    PACF significativas (rezago):", which(abs(pa$acf) > 1.96 / sqrt(ntr)), "\n")
sp <- spec.pgram(xtr, taper = 0, detrend = FALSE, demean = TRUE, fast = FALSE, plot = FALSE)
top <- order(-sp$spec)[1:6]
cat("E2. periodograma (frecuencias de Fourier j/671):\n")
print(data.frame(j = round(sp$freq[top] * ntr), frec = round(sp$freq[top], 5), periodo_bloques = round(1 / sp$freq[top], 1),
                 periodo_annos = round(27 / sp$freq[top] / 365.25, 2), ordenada = signif(sp$spec[top], 3),
                 pct_varianza = round(100 * sp$spec[top] / sum(sp$spec), 1)))
# Periodograma en grilla fina (frecuencias no de Fourier) para ubicar el pico
xc <- as.numeric(xtr) - mean(xtr); tt <- seq_along(xc)
Pg <- seq(60, 400, by = 0.1); fg <- 1 / Pg
Ig <- sapply(fg, function(f) (sum(xc * cos(2 * pi * f * tt))^2 + sum(xc * sin(2 * pi * f * tt))^2) / ntr)
Phat <- Pg[which.max(Ig)]
cat("    pico en grilla fina: P =", Phat, "bloques =", round(Phat * 27 / 365.25, 2), "annos\n")
P_anual <- 365.25 / 27; ja <- round(ntr / P_anual)
cat("    zona anual (P = 13.53 bloques, j =", ja, "): ordenada / mediana de j", ja - 10, "a", ja + 10, "=",
    round(sp$spec[ja] / median(sp$spec[(ja - 10):(ja + 10)]), 2), "\n")

## ---------- F. Varianza vs nivel (Box-Cox) ----------
g <- rep(1:floor(ntr / 27), each = 27)[1:(27 * floor(ntr / 27))]
vv <- data.frame(media = tapply(xtr[seq_along(g)], g, mean),
                 de_dif = tapply(c(NA, diff(xtr))[seq_along(g)], g, sd, na.rm = TRUE))
fit_v <- lm(log(de_dif) ~ log(media), data = vv)
b <- coef(fit_v)[2]
cat("F1. log(de de diferencias) ~ log(media), ventanas de 27 bloques: b =", round(b, 2),
    "(EE", round(summary(fit_v)$coef[2, 2], 2), ") -> lambda = 1 - b =", round(1 - b, 2), "\n")
cat("    cor(media, de_dif) =", round(cor(vv$media, vv$de_dif), 2), "\n")
cat("    BoxCox.lambda guerrero:", round(BoxCox.lambda(xtr, method = "guerrero"), 2),
    "| loglik:", round(BoxCox.lambda(xtr, method = "loglik"), 2), "\n")
cat("    max/min de la serie:", round(max(x) / min(x), 3), "\n")

## ---------- Figuras ----------
fig <- function(nombre, w, h, expr) { png(file.path(dir_out, nombre), width = w, height = h, units = "in", res = 220)
  op <- options(OutDec = ","); on.exit({ dev.off(); options(op) }); par(las = 1, cex = 0.8, bty = "l", mgp = c(2.4, 0.6, 0), tcl = -0.3); expr }

fig("fig1_serie.png", 7.2, 3.4, {
  par(mar = c(2.2, 4.2, 1.6, 0.8))
  plot(bl$centro, bl$tasa, type = "n", xlab = "", ylab = "cuentas/min", ylim = c(4850, 7000))
  abline(h = seq(5000, 7000, 500), col = grisc, lwd = 0.8)
  lines(bl$centro, bl$tasa, col = azul, lwd = 1.1)
  lines(bl$centro, s, col = gris, lwd = 1, lty = 1)
  points(bl$centro[o$index], bl$tasa[o$index], pch = 21, bg = naranjo, col = "white", cex = 1.3)
  abline(v = bl$inicio[ntr + 1], lty = 2, col = gris)
  text(bl$inicio[ntr + 1], 6960, "entrenamiento (671) ", adj = 1, cex = 0.8, col = gris)
  text(bl$inicio[ntr + 1], 6960, " validaci\u00f3n (168)", adj = 0, cex = 0.8, col = gris)
  legend("bottomleft", c("promedio de 27 d\u00edas", "mediana m\u00f3vil (13 bloques)", "at\u00edpico (tsoutliers)"),
         col = c(azul, gris, naranjo), lwd = c(1.1, 1, NA), pch = c(NA, NA, 19), bty = "n", cex = 0.8)
  mtext("Oulu, tasa de conteo corregida, bloques de 27 d\u00edas (n = 839)", side = 3, line = 0.3, adj = 0, cex = 0.85)
})

fig("fig1_acf_pacf.png", 7.2, 3.0, {
  par(mfrow = c(1, 2), mar = c(3.4, 3.6, 1.6, 0.6))
  bd <- 1.96 / sqrt(ntr)
  plot(0:300, a$acf, type = "h", col = azul, xlab = "rezago (bloques)", ylab = "ACF", ylim = c(-0.6, 1))
  abline(h = 0, col = gris); abline(h = c(-bd, bd), lty = 2, col = naranjo)
  mtext("ACF, entrenamiento", side = 3, line = 0.3, adj = 0, cex = 0.85)
  plot(1:40, pa$acf, type = "h", col = azul, xlab = "rezago (bloques)", ylab = "PACF", ylim = c(-0.3, 1))
  abline(h = 0, col = gris); abline(h = c(-bd, bd), lty = 2, col = naranjo)
  mtext("PACF, entrenamiento", side = 3, line = 0.3, adj = 0, cex = 0.85)
})

fig("fig1_periodograma.png", 7.2, 3.1, {
  # Normalizacion de Palma (sec. 4.4) y de LSTS::periodogram: I(lambda) = |sum (y_t - ybar) e^{i lambda t}|^2 / (2 pi n),
  # lambda en radianes por bloque. Serie de entrenamiento sin tendencia cuadratica (ruta de la Clase 05 y Palma sec. 10.8).
  ttq <- 1:ntr; Zq <- resid(lm(xtr ~ ttq + I(ttq^2))); Zq <- Zq - mean(Zq)
  Ipq <- function(w) (sum(Zq * cos(w * ttq))^2 + sum(Zq * sin(w * ttq))^2) / (2 * pi * ntr)
  jq <- 1:floor((ntr - 1) / 2); lamq <- 2 * pi * jq / ntr; Iq <- sapply(lamq, Ipq)
  lamg <- 2 * pi / Pg; Iqg <- sapply(lamg, Ipq); Pq <- Pg[which.max(Iqg)]
  par(mfrow = c(1, 2), mar = c(3.4, 4.4, 2.6, 0.6))
  plot(lamq, Iq, type = "l", log = "y", col = azul, xlab = expression("frecuencia " * lambda * " (rad/bloque)"),
       ylab = "periodograma (escala log)", yaxt = "n", xlim = c(0, pi))
  axis(2, at = 10^seq(0, 6, 2), labels = parse(text = paste0("10^", seq(0, 6, 2))))
  mtext("Periodograma, entrenamiento sin tendencia", side = 3, line = 1.3, adj = 0, cex = 0.85)
  k <- lamq <= 0.3
  plot(lamg, Iqg / 1e5, type = "n", xlim = c(0, 0.3), ylim = c(0, max(Iqg) / 1e5 * 1.1),
       xlab = expression("frecuencia " * lambda * " (rad/bloque)"), ylab = expression("periodograma (" %*% 10^5 * ")"))
  yrs <- c(22, 11, 7, 5, 3); axis(3, at = 2 * pi * 27 / (365.25 * yrs), labels = yrs, cex.axis = 0.75, mgp = c(2, 0.3, 0), gap.axis = 0.05)
  lines(lamg, Iqg / 1e5, col = gris, lwd = 1)
  points(lamq[k], Iq[k] / 1e5, pch = 19, col = azul, cex = 0.7)
  abline(v = 2 * pi / Pq, lty = 2, col = naranjo)
  text(2 * pi / Pq, max(Iqg) / 1e5 * 1.05, paste0(" P = ", formatC(Pq, format = "f", digits = 1, decimal.mark = ","), " bloques = ",
       formatC(Pq * 27 / 365.25, format = "f", digits = 1, decimal.mark = ","), " a\u00f1os"), adj = 0, cex = 0.75, col = gris)
  mtext("Zoom (eje superior: per\u00edodo en a\u00f1os)", side = 3, line = 1.3, adj = 0, cex = 0.85)
})

fig("fig1_varianza.png", 4.2, 3.2, {
  par(mar = c(3.6, 4.2, 1.6, 0.6))
  plot(vv$media, vv$de_dif, pch = 19, col = azul, xlab = "media de la ventana (cuentas/min)",
       ylab = "DE de las diferencias (cuentas/min)")
  abline(lm(de_dif ~ media, data = vv), col = gris, lty = 2)
  mtext("Variabilidad vs nivel (ventanas de 27 bloques)", side = 3, line = 0.3, adj = 0, cex = 0.8)
})
cat("Figuras escritas en", dir_out, "\n")

## ---------- Cifras complementarias ----------
iG <- which(d$fecha == as.Date("1989-09-29")); bG <- d$bloque[iG]
cat("G1. dia GLE 1989-09-29 en bloque", bG, ": promedio con el dia =", round(bl$tasa[bG], 1),
    "| sin el dia =", round(mean(y[d$bloque == bG][-which(d$fecha[d$bloque == bG] == as.Date("1989-09-29"))], na.rm = TRUE), 1), "\n")
i91 <- d$fecha >= as.Date("1991-05-26") & d$fecha <= as.Date("1991-07-18")
cat("G2. may-jul 1991 (bloques 362-363): dias bajo 5000 cts/min =", sum(y[i91] < 5000, na.rm = TRUE), "de", sum(i91),
    "| bloques 360-361:", round(bl$tasa[360:361]), "| 364-366:", round(bl$tasa[364:366]), "\n")
pr_v <- predict(lm(de_dif ~ media, data = vv), newdata = data.frame(media = c(5600, 6700)))
cat("G3. DE de diferencias ajustada a 5600 y 6700 cts/min:", round(pr_v, 1), "| razon:", round(pr_v[1] / pr_v[2], 2),
    "| lambda necesaria para igualarlas:", round(1 + log(pr_v[1] / pr_v[2]) / log(6700 / 5600), 1), "\n")
cat("G4. ventanas con DE mas alta:\n")
vv$inicio <- bl$inicio[(seq_len(nrow(vv)) - 1) * 27 + 1]; print(head(vv[order(-vv$de_dif), ], 6), digits = 5)
cat("G5. periodograma grilla fina en P = 298 (22 annos):", signif(Ig[which.min(abs(Pg - 298))], 3), "| en P = 149:", signif(max(Ig), 3), "\n")
cat("G6. annos cubiertos por la validacion:", round(168 * 27 / 365.25, 1), "| ciclos de P = 149 en entrenamiento:", round(ntr / Phat, 2), "\n")

## ---------- H. Revision del paso 1 (ruta del curso y de Palma) ----------
# H1. Criterio de la Clase 04: DE y coeficiente de variacion por anno calendario (entrenamiento)
anno_bl <- as.numeric(format(bl$centro[1:ntr], "%Y"))
cnt <- table(anno_bl); ok_a <- as.numeric(names(cnt)[cnt >= 12])          # annos con al menos 12 bloques
M <- aggregate(xtr ~ anno_bl, FUN = function(v) c(media = mean(v), de = sd(v)), subset = anno_bl %in% ok_a)
M <- data.frame(anno = M$anno_bl, media = M$xtr[, "media"], de = M$xtr[, "de"]); M$cv <- M$de / M$media
cat("H1. annos completos:", nrow(M), "| cor(media, DE) =", round(cor(M$media, M$de), 2),
    "| cor(media, CV) =", round(cor(M$media, M$cv), 2), "| CV entre", round(min(M$cv), 4), "y", round(max(M$cv), 4), "\n")
fit_a <- lm(log(de) ~ log(media), data = M)
cat("    log(DE) ~ log(media) por anno: b =", round(coef(fit_a)[2], 2), "(EE", round(summary(fit_a)$coef[2, 2], 2), ")\n")
# H2. Efecto de Box-Cox con lambda = 2 (el tope de BoxCox.lambda)
xb2 <- BoxCox(xtr, lambda = 2)
vv2 <- data.frame(media = tapply(xtr[seq_along(g)], g, mean), de = tapply(c(NA, diff(xb2))[seq_along(g)], g, sd, na.rm = TRUE))
pr2 <- predict(lm(de ~ media, data = vv2), newdata = data.frame(media = c(5600, 6700)))
cat("H2. con lambda = 2: cor(media, DE de diferencias) =", round(cor(vv2$media, vv2$de), 2),
    "| razon DE ajustada 5600/6700 =", round(pr2[1] / pr2[2], 2), "(sin transformar: ", round(pr_v[1] / pr_v[2], 2), ")\n")
# H3. Periodograma de la serie sin tendencia (ruta de la Clase 05 y de Palma sec. 10.8), normalizacion de Palma
ttr <- 1:ntr
for (grado in 1:2) {
  Z <- if (grado == 1) resid(lm(xtr ~ ttr)) else resid(lm(xtr ~ ttr + I(ttr^2)))
  Zc <- Z - mean(Z)
  Ipal <- function(w) (sum(Zc * cos(w * ttr))^2 + sum(Zc * sin(w * ttr))^2) / (2 * pi * ntr)
  jj <- 1:floor((ntr - 1) / 2); Ij <- sapply(2 * pi * jj / ntr, Ipal)
  o5 <- order(-Ij)[1:5]
  Igf <- sapply(2 * pi / Pg, Ipal)
  cat("H3. tendencia de grado", grado, ": Fourier top-5 j =", jj[o5], "| periodos (bloques) =", round(ntr / jj[o5], 1),
      "| % =", round(100 * Ij[o5] / sum(Ij), 1), "| grilla fina P =", Pg[which.max(Igf)], "\n")
}
# H4. Distribucion de las diferencias (Palma sec. 1.9: atipicos y no normalidad)
dx <- diff(xtr); m3 <- mean((dx - mean(dx))^3) / sd(dx)^3; m4 <- mean((dx - mean(dx))^4) / sd(dx)^4 - 3
jb <- length(dx) / 6 * (m3^2 + m4^2 / 4)
cat("H4. diferencias: asimetria =", round(m3, 2), "| curtosis en exceso =", round(m4, 2),
    "| Jarque-Bera p =", signif(pchisq(jb, 2, lower.tail = FALSE), 2), "| Shapiro-Wilk p =", signif(shapiro.test(dx)$p.value, 2), "\n")
cat("    diferencias mas negativas (bloque, valor):", paste0(order(dx)[1:4] + 1, " (", round(sort(dx)[1:4]), ")"), "\n")
# H5. Tendencia lineal (solo descriptiva: los EE de MCO no son validos con errores correlacionados)
fl <- lm(xtr ~ ttr)
cat("H5. pendiente lineal en entrenamiento:", round(coef(fl)[2] * 135.3, 1), "cts/min por decada (135,3 bloques)\n")
