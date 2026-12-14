# EYP3907 - Proyecto Oulu - Hito 2, Paso 1c: ¿hay un patron en la duracion de los ciclos?
# Entradas: oulu_bloques27.csv (paso 1) y datasets::sunspot.month (R; WDC-SILSO, 1749-01 a 2013-09)
args <- commandArgs(trailingOnly = TRUE)
dir_in  <- if (length(args) >= 1) args[1] else "."
dir_out <- if (length(args) >= 2) args[2] else "."
azul <- "#2a78d6"; naranjo <- "#eb6834"; aqua <- "#1baf7a"; gris <- "#52514e"; grisc <- "grey88"
anno <- function(fecha) as.numeric(format(fecha, "%Y")) + (as.numeric(format(fecha, "%j")) - 0.5) / 365.25

bl <- read.csv(file.path(dir_in, "oulu_bloques27.csv"))
bl$centro <- as.Date(bl$centro); tA <- anno(bl$centro)
x <- bl$tasa; n <- length(x); ntr <- 671

## ---------- A. Epocas del ciclo en Oulu: cruces respecto de un nivel local ----------
ma <- function(v, k) as.numeric(stats::filter(v, rep(1 / k, k), sides = 2))
s13  <- ma(x, 13)                          # suaviza la variabilidad de corto plazo (~1 anno)
base <- ma(x, 149)                          # nivel local: promedio de un ciclo completo
i1 <- min(which(!is.na(base))); i2 <- max(which(!is.na(base)))
base[1:i1] <- base[i1]; base[i2:n] <- base[i2]   # extremos: se extiende el ultimo valor disponible
dev <- s13 - base
cruce <- function(sgn) { i <- which(diff(sign(dev)) == sgn); i <- i[!is.na(i)]
  # interpolacion lineal del instante del cruce
  tA[i] + (tA[i + 1] - tA[i]) * (0 - dev[i]) / (dev[i + 1] - dev[i]) }
baja <- cruce(-2); sube <- cruce(2)       # baja: la tasa cae bajo su nivel (sube la actividad solar)
limpia <- function(v, gap = 3) { k <- v[1]; for (z in v[-1]) if (z - tail(k, 1) > gap) k <- c(k, z); k }
baja <- limpia(baja); sube <- limpia(sube)
cat("A1. cruces hacia abajo (inicio de fase baja):", round(baja, 2), "\n")
cat("    duraciones entre cruces hacia abajo (annos):", round(diff(baja), 2), "\n")
cat("A2. cruces hacia arriba (inicio de fase alta):", round(sube, 2), "\n")
cat("    duraciones entre cruces hacia arriba (annos):", round(diff(sube), 2), "\n")
fases <- data.frame()
for (b in baja) { s <- sube[sube > b][1]; b2 <- baja[baja > b][1]
  fases <- rbind(fases, data.frame(baja = b, sube = s, dur_baja = s - b, dur_alta = b2 - s)) }
cat("A3. fase baja (tasa bajo su nivel) y fase alta siguiente (annos):\n"); print(round(fases, 2))

## ---------- B. Periodograma por ventanas (Palma, sec. 4.9: espectro variable en el tiempo) ----------
W <- 297; paso <- 13; Pg <- seq(80, 260, by = 0.5)
pg_local <- function(v) { v <- v - mean(v); tt <- seq_along(v)
  sapply(1 / Pg, function(f) (sum(v * cos(2 * pi * f * tt))^2 + sum(v * sin(2 * pi * f * tt))^2) / length(v)) }
ini <- seq(1, n - W + 1, by = paso)
loc <- data.frame(ini = ini, centro = tA[ini + (W - 1) / 2], fin_bloque = ini + W - 1,
                  P = sapply(ini, function(i) Pg[which.max(pg_local(x[i:(i + W - 1)]))]))
loc$P_annos <- loc$P * 27 / 365.25; loc$usa_valid <- loc$fin_bloque > ntr
cat("B1. periodo local (ventanas de", W, "bloques = 22 annos, paso", paso, "):\n")
print(round(loc[seq(1, nrow(loc), by = 4), c("centro", "P", "P_annos")], 2), row.names = FALSE)
cat("    rango del periodo local, solo ventanas de entrenamiento:", round(range(loc$P_annos[!loc$usa_valid]), 2), "annos\n")

## ---------- C. Registro de manchas solares 1749-2013 ----------
ss <- datasets::sunspot.month
w13 <- c(0.5, rep(1, 11), 0.5) / 12                       # media movil de 13 meses (suavizado clasico)
sm <- as.numeric(stats::filter(ss, w13, sides = 2)); tm <- as.numeric(time(ss)) + 1 / 24
ext_loc <- function(v, fun, w) which(sapply(seq_along(v), function(i) {
  if (is.na(v[i])) return(FALSE); j <- max(1, i - w):min(length(v), i + w); v[i] == fun(v[j], na.rm = TRUE) }))
imin <- ext_loc(sm, min, 60)
imin <- imin[!duplicated(cumsum(c(1, diff(imin) > 12)))]
imin <- imin[tm[imin] > 1750 & tm[imin] < 2012]
cyc <- data.frame()
for (k in seq_len(length(imin) - 1)) { a <- imin[k]; b <- imin[k + 1]; j <- a - 1 + which.max(sm[a:b])
  cyc <- rbind(cyc, data.frame(ciclo = k, inicio = tm[a], fin = tm[b], max = tm[j], amplitud = sm[j])) }
cyc$largo <- cyc$fin - cyc$inicio; cyc$subida <- cyc$max - cyc$inicio
cat("C1. ciclos completos detectados:", nrow(cyc), "\n"); print(round(cyc, 2), row.names = FALSE)
L <- cyc$largo; A <- cyc$amplitud; R <- cyc$subida; m <- length(L)
ct <- function(a, b) { r <- cor.test(a, b); sprintf("r = %.2f (p = %.3f, n = %d)", r$estimate, r$p.value, length(a)) }
cat("C2. largo: media", round(mean(L), 2), "| DE", round(sd(L), 2), "| min", round(min(L), 2), "| max", round(max(L), 2), "\n")
cat("    largo_n vs amplitud_n:     ", ct(L, A), "\n")
cat("    largo_n vs amplitud_(n+1): ", ct(L[-m], A[-1]), "\n")
cat("    subida_n vs amplitud_n:    ", ct(R, A), "\n")
cat("    largo_n vs largo_(n+1):    ", ct(L[-m], L[-1]), "\n")
cat("    largo vs numero de ciclo:  ", ct(seq_len(m), L), "\n")
par_imp <- ifelse(cyc$ciclo %% 2 == 0, "par", "impar")
tt <- t.test(L ~ par_imp); cat("    largo par vs impar: medias", round(tt$estimate, 2), "| p =", round(tt$p.value, 3), "\n")
ac <- acf(L, lag.max = 8, plot = FALSE)$acf[-1]
cat("    ACF de los largos, rezagos 1-8:", round(ac, 2), "| banda +-", round(1.96 / sqrt(m), 2), "\n")
bt <- Box.test(L, lag = 5, type = "Ljung-Box"); cat("    Ljung-Box (5 rezagos) sobre los largos: p =", round(bt$p.value, 3), "\n")
# Prediccion "ingenua" del largo: ¿mejora usar el largo anterior o la media?
e_media <- L[-1] - cumsum(L)[-m] / seq_len(m - 1); e_ant <- L[-1] - L[-m]
cat("    error cuadratico medio al predecir el largo: con la media de los anteriores",
    round(sqrt(mean(e_media^2)), 2), "| con el largo anterior", round(sqrt(mean(e_ant^2)), 2), "annos\n")

## ---------- D. ¿Cuanto se desfasa un armonico fijo en la validacion? ----------
P <- 149; tt1 <- seq_len(n)
X <- cbind(cos(2 * pi * tt1 / P), sin(2 * pi * tt1 / P))
fit <- lm(x[1:ntr] ~ X[1:ntr, ])
pred <- cbind(1, X) %*% coef(fit)
fase_max <- function(v, idx) idx[which.max(v[idx])]; fase_min <- function(v, idx) idx[which.min(v[idx])]
iv1 <- (ntr + 1):760; iv2 <- 761:n                     # validacion: alrededor del maximo de tasa y del minimo
cat("D1. maximo de tasa en la validacion: armonico", round(tA[fase_max(pred, iv1)], 2),
    "| observado (serie suavizada 13)", round(tA[fase_max(s13, iv1)], 2), "\n")
cat("    minimo de tasa en la validacion: armonico", round(tA[fase_min(pred, iv2)], 2),
    "| observado (serie suavizada 13)", round(tA[fase_min(s13, iv2[iv2 <= max(which(!is.na(s13)))])], 2), "\n")
cat("    cada 1 anno de error en el largo del ciclo equivale a", round(365.25 / 27, 1), "bloques de desfase\n")

## ---------- Figuras ----------
fig <- function(nombre, w, h, expr) { png(file.path(dir_out, nombre), width = w, height = h, units = "in", res = 220)
  op <- options(OutDec = ","); on.exit({ dev.off(); options(op) }); par(las = 1, cex = 0.8, bty = "l", mgp = c(2.4, 0.6, 0), tcl = -0.3); expr }
fig("fig1c_ciclos.png", 7.2, 5.6, {
  layout(matrix(1:3, 3), heights = c(1.15, 1, 1)); par(mar = c(2.2, 4.4, 1.8, 0.8))
  plot(tA, x, type = "n", xlab = "", ylab = "cuentas/min", ylim = c(4850, 7000))
  abline(h = seq(5000, 7000, 500), col = grisc, lwd = 0.8)
  lines(tA, x, col = "grey70", lwd = 0.8); lines(tA, s13, col = azul, lwd = 1.5); lines(tA, base, col = gris, lty = 2)
  abline(v = baja, col = naranjo, lwd = 1); abline(v = tA[ntr + 0.5], col = gris, lty = 3)
  legend("bottomleft", c("media móvil 13 bloques", "nivel local (149 bloques)", "cruce hacia abajo"),
         col = c(azul, gris, naranjo), lty = c(1, 2, 1), lwd = c(1.5, 1, 1), bty = "n", cex = 0.85, ncol = 3)
  mtext("Oulu: épocas del ciclo (cruces de la serie suavizada con su nivel local)", side = 3, line = 0.3, adj = 0, cex = 0.85)
  plot(loc$centro, loc$P_annos, type = "n", xlim = range(tA), ylim = c(8, 15), xlab = "", ylab = "período local (años)")
  abline(h = seq(8, 15, 1), col = grisc, lwd = 0.8); abline(h = 149 * 27 / 365.25, col = naranjo, lty = 2)
  lines(loc$centro, loc$P_annos, col = azul, lwd = 1.5)
  points(loc$centro[loc$usa_valid], loc$P_annos[loc$usa_valid], pch = 1, col = azul, cex = 0.8)
  mtext("Período local: periodograma en ventanas de 22 años (huecos: la ventana toca la validación)", side = 3, line = 0.3, adj = 0, cex = 0.85)
  par(mar = c(3.2, 4.4, 1.8, 0.8))
  plot(cyc$inicio, L, type = "n", xlab = "inicio del ciclo (año)", ylab = "largo (años)", ylim = c(8.5, 14))
  abline(h = seq(9, 14, 1), col = grisc, lwd = 0.8); abline(h = mean(L), col = gris, lty = 2)
  lines(cyc$inicio, L, col = gris); points(cyc$inicio, L, pch = 19, col = ifelse(par_imp == "par", azul, naranjo), cex = 1.1)
  legend("topright", c("ciclo par", "ciclo impar", "media"), pch = c(19, 19, NA), lty = c(NA, NA, 2), col = c(azul, naranjo, gris), bty = "n", cex = 0.85, ncol = 3)
  mtext("Manchas solares 1755-2008: largo de cada ciclo (mínimo a mínimo)", side = 3, line = 0.3, adj = 0, cex = 0.85)
})
fig("fig1c_relaciones.png", 7.2, 2.8, {
  par(mfrow = c(1, 3), mar = c(3.4, 3.8, 1.8, 0.6))
  plot(L, A, pch = 19, col = azul, xlab = "largo del ciclo n (años)", ylab = "amplitud del ciclo n")
  mtext(paste("r =", format(round(cor(L, A), 2), decimal.mark = ",")), side = 3, line = 0.3, adj = 0, cex = 0.8)
  plot(L[-m], A[-1], pch = 19, col = azul, xlab = "largo del ciclo n (años)", ylab = "amplitud del ciclo n+1")
  mtext(paste("r =", format(round(cor(L[-m], A[-1]), 2), decimal.mark = ",")), side = 3, line = 0.3, adj = 0, cex = 0.8)
  plot(L[-m], L[-1], pch = 19, col = azul, xlab = "largo del ciclo n (años)", ylab = "largo del ciclo n+1 (años)")
  mtext(paste("r =", format(round(cor(L[-m], L[-1]), 2), decimal.mark = ",")), side = 3, line = 0.3, adj = 0, cex = 0.8)
})
cat("Figuras escritas en", dir_out, "\n")

## ---------- E. Verificacion: tasa de Oulu vs manchas solares (1964-2013) ----------
ok <- tA <= max(tm[!is.na(ss)])
ssb <- approx(as.numeric(time(ss)) + 1 / 24, as.numeric(ss), xout = tA[ok])$y   # manchas mensuales en el centro de cada bloque
cc <- ccf(ssb, x[ok], lag.max = 40, plot = FALSE)
k0 <- which(cc$lag == 0); kmin <- which.min(cc$acf)
cat("E1. correlacion tasa vs manchas (mismo bloque):", round(cc$acf[k0], 2),
    "| maxima en valor absoluto:", round(cc$acf[kmin], 2), "con la tasa", -cc$lag[kmin], "bloques (",
    round(-cc$lag[kmin] * 27 / 30.44, 1), "meses) despues de las manchas | bloques usados:", sum(ok), "\n")
