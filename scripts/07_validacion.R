# =============================================================================
# 07_validacion.R · Validación y predicción (bloques 672 a 839, 2014-2026)
#
# (1) Origen fijo: desde el último bloque de entrenamiento (671) se pronostican
#     los 168 bloques de validación de una vez (h = 1 a 168). Lo pide la rúbrica.
# (2) Origen móvil (back test): el origen avanza de a un bloque (671, 672, ...)
#     y en cada uno se pronostica a h = 1, 3, 6, 13 y 27 bloques.
#
# Reglas:
# - Todos los parámetros se estiman SOLO con el entrenamiento (script 06). En el
#   back test el modelo "conoce" los datos hasta el origen, pero no se reestima.
# - Intervalos del 95 %. Para A' se usa la t de Student estandarizada (fGarch::qstd).
# - El modelo C usa las manchas solares OBSERVADAS del período pronosticado: es un
#   pronóstico condicional (ex post), no un pronóstico real hacia el futuro.
# - C' usa manchas rezagadas h bloques (un modelo por horizonte): es un pronóstico
#   real, pero solo existe para los horizontes del back test (no para el origen fijo).
# - Referencia ingenua (caminata aleatoria): "el próximo bloque será igual al último
#   observado". Intervalo: +- 1,96 DE(diferencias del entrenamiento) * raíz(h).
# - Fase del ciclo de cada bloque pronosticado: actividad solar "alta" si el
#   promedio anual de manchas supera la mediana del entrenamiento; si no, "baja".
#
# Entrada : datos/procesados/serie.rds y modelos_finales.rds
# Salida  : datos/procesados/validacion.rds · informe/tablas/07_*.csv · informe/figuras/07_*.png
# =============================================================================
if (!exists("RAIZ")) source(if (file.exists("00_configuracion.R")) "00_configuracion.R"
                            else file.path("scripts", "00_configuracion.R"), encoding = "UTF-8")
titulo("07 · Validación y predicción")
suppressPackageStartupMessages(library(fGarch))

serie <- cargar("serie"); mf <- cargar("modelos_finales")
bl <- serie$bloques; ntr <- serie$ntr; n <- nrow(bl)
y  <- as.numeric(serie$x)
val <- (ntr + 1):n; H <- length(val)
nivel <- 0.95; z95 <- qnorm(1 - (1 - nivel) / 2)
modelos <- c(A = "A: armónico + ARMA", Ag = "A': A + GARCH-t", B = "B: ARIMA sin ciclo",
             C = "C: manchas (mismo período)", Cr = "C': manchas rezagadas",
             RW = "Ingenuo: igual al último bloque")
mod_fijo <- setdiff(names(modelos), "Cr")      # C' no tiene versión de origen fijo a 168 bloques
mod_fig  <- c("A", "Ag", "B", "C")             # modelos que se dibujan en la figura de origen fijo

# Fase del ciclo según las manchas observadas (promedio anual, igual que el modelo C)
ssn  <- mf$XC[, "ssn"]
fase <- ifelse(ssn > median(ssn[1:ntr]), "actividad alta", "actividad baja")
cat("Bloques de validación por fase:", paste(names(table(fase[val])), table(fase[val]), sep = " = ", collapse = " | "), "\n")

# ---- Pronóstico desde un origen o, a h = 1..Hmax, con los parámetros del entrenamiento ----
# A, B y C: Arima(model = ...) aplica los coeficientes ya estimados a los datos hasta o.
pron_arima <- function(fit, o, Hmax, X = NULL) {
  f0 <- if (is.null(X)) Arima(y[1:o], model = fit) else Arima(y[1:o], model = fit, xreg = X[1:o, , drop = FALSE])
  p  <- if (is.null(X)) forecast(f0, h = Hmax, level = 100 * nivel)
        else forecast(f0, h = Hmax, level = 100 * nivel, xreg = X[o + (1:Hmax), , drop = FALSE])
  data.frame(media = as.numeric(p$mean), inf = as.numeric(p$lower), sup = as.numeric(p$upper))
}
# A': filtro ARMA(1,1)-GARCH(1,1) con los parámetros del entrenamiento.
# Reproduce exactamente predict() de fGarch (media y error), pero desde cualquier origen.
cfG <- coef(mf$fitG)
qG  <- if (mf$dist_garch == "std") qstd(1 - (1 - nivel) / 2, nu = cfG["shape"]) else z95
eta <- y - mf$detA                                     # serie sin la parte determinista de A
pron_garch <- function(o, Hmax) {
  e <- eta[1:o]; eps <- numeric(o); s2 <- numeric(o)
  eps[1] <- e[1]
  for (t in 2:o) eps[t] <- e[t] - cfG["ar1"] * e[t - 1] - cfG["ma1"] * eps[t - 1]
  s2[1] <- mean(eps^2)
  for (t in 2:o) s2[t] <- cfG["omega"] + cfG["alpha1"] * eps[t - 1]^2 + cfG["beta1"] * s2[t - 1]
  m <- numeric(Hmax); s2f <- numeric(Hmax)
  m[1] <- cfG["ar1"] * e[o] + cfG["ma1"] * eps[o]
  s2f[1] <- cfG["omega"] + cfG["alpha1"] * eps[o]^2 + cfG["beta1"] * s2[o]
  if (Hmax > 1) for (h in 2:Hmax) {
    m[h] <- cfG["ar1"] * m[h - 1]
    s2f[h] <- cfG["omega"] + (cfG["alpha1"] + cfG["beta1"]) * s2f[h - 1]
  }
  psi <- c(1, (cfG["ar1"] + cfG["ma1"]) * cfG["ar1"]^(0:max(0, Hmax - 2)))[1:Hmax]
  ee <- sqrt(sapply(1:Hmax, function(h) sum(psi[1:h]^2 * s2f[h:1])))
  media <- mf$detA[o + (1:Hmax)] + m
  data.frame(media = media, inf = media - qG * ee, sup = media + qG * ee)
}
# Referencia ingenua: caminata aleatoria, con la DE de las diferencias del entrenamiento
de_rw <- sd(diff(y[1:ntr]))
pron_rw <- function(o, Hmax) data.frame(media = rep(y[o], Hmax),
                                        inf = y[o] - z95 * de_rw * sqrt(1:Hmax), sup = y[o] + z95 * de_rw * sqrt(1:Hmax))
pronostica <- function(mod, o, Hmax) switch(mod,
  RW = pron_rw(o, Hmax),
  A  = pron_arima(mf$fitA, o, Hmax, mf$XA),
  Ag = pron_garch(o, Hmax),
  B  = pron_arima(mf$fitB, o, Hmax),
  C  = pron_arima(mf$fitC, o, Hmax, mf$XC))

# Comprobación: el filtro propio reproduce fGarch desde el origen 671
chk_g <- predict(mf$fitG, n.ahead = 5)
stopifnot(isTRUE(all.equal(pron_garch(ntr, 5)$media - mf$detA[ntr + 1:5], chk_g$meanForecast, tolerance = 1e-6)))

metricas <- function(obs, p) data.frame(
  n = length(obs), RMSE = sqrt(mean((obs - p$media)^2)), MAE = mean(abs(obs - p$media)),
  MAPE = 100 * mean(abs(obs - p$media) / obs), sesgo = mean(obs - p$media),
  cobertura = 100 * mean(obs >= p$inf & obs <= p$sup), ancho_medio = mean(p$sup - p$inf))

# =============================================================================
# 1. Origen fijo: h = 1 a 168
# =============================================================================
titulo("1 · Origen fijo (bloque 671, h = 1 a 168)")
fijo <- lapply(mod_fijo, function(m) cbind(modelo = m, bloque = val, h = 1:H, obs = y[val], pronostica(m, ntr, H)))
names(fijo) <- mod_fijo
tab_fijo <- do.call(rbind, lapply(mod_fijo, function(m) cbind(modelo = modelos[[m]], metricas(y[val], fijo[[m]]))))
print(tab_fijo, digits = 4, row.names = FALSE)
guardar_tabla(tab_fijo, "07_tabla_origen_fijo", decimales = 2)

# Las mismas métricas por tramos de horizonte (para ver dónde se pierde cada modelo)
tramos_h <- cut(1:H, c(0, 13, 54, H), labels = c("h <= 13 (1 año)", "h 14-54 (1-4 años)", "h 55-168 (4-12 años)"))
tab_fijo_tramos <- do.call(rbind, lapply(mod_fijo, function(m) do.call(rbind, lapply(levels(tramos_h), function(tr_)
  cbind(modelo = modelos[[m]], tramo = tr_, metricas(y[val][tramos_h == tr_], fijo[[m]][tramos_h == tr_, ]))))))
print(tab_fijo_tramos[, c("modelo", "tramo", "RMSE", "MAPE", "cobertura", "ancho_medio")], digits = 4, row.names = FALSE)
guardar_tabla(tab_fijo_tramos, "07_tabla_origen_fijo_por_horizonte", decimales = 2)

# =============================================================================
# 2. Origen móvil (back test)
# =============================================================================
titulo("2 · Origen móvil (back test)")
hs <- PARAM$horizontes_backtest; Hmax <- max(hs)
origenes <- ntr:(n - min(hs))
t0 <- Sys.time()
bt <- do.call(rbind, lapply(names(modelos), function(m) do.call(rbind, lapply(origenes, function(o) {
  hh <- hs[o + hs <= n]
  if (!length(hh)) return(NULL)
  p <- if (m == "Cr")   # un modelo por horizonte: el de rezago h pronostica h bloques adelante
         do.call(rbind, lapply(hh, function(h) pron_arima(mf$fitCr[[as.character(h)]], o, h, mf$XCr[[as.character(h)]])[h, ]))
       else pronostica(m, o, max(hh))[hh, ]
  data.frame(modelo = m, origen = o, h = hh, bloque = o + hh, obs = y[o + hh], p, fase = fase[o + hh])
}))))
cat("Pronósticos del back test:", nrow(bt), "| tiempo:", round(as.numeric(difftime(Sys.time(), t0, units = "secs"))), "s\n")

resumen_bt <- function(grupos) {
  sp <- split(bt, bt[grupos], drop = TRUE)
  out <- do.call(rbind, lapply(sp, function(d) cbind(d[1, grupos, drop = FALSE], metricas(d$obs, d))))
  out$modelo <- modelos[out$modelo]; rownames(out) <- NULL
  out[do.call(order, out[grupos]), ]
}
tab_bt <- resumen_bt(c("modelo", "h"))
print(tab_bt[, c("modelo", "h", "n", "RMSE", "MAE", "MAPE", "cobertura", "ancho_medio")], digits = 4, row.names = FALSE)
guardar_tabla(tab_bt, "07_tabla_backtest", decimales = 2)

tab_fase <- resumen_bt(c("modelo", "h", "fase"))
print(tab_fase[, c("modelo", "h", "fase", "n", "RMSE", "cobertura", "ancho_medio")], digits = 4, row.names = FALSE)
guardar_tabla(tab_fase, "07_tabla_backtest_por_fase", decimales = 2)

# =============================================================================
# 3. Figuras
# =============================================================================
col_m <- c(A = naranjo, Ag = "#8e44ad", B = gris, C = azul, Cr = aqua, RW = "black")
fechas <- bl$centro; ini <- ntr - 80                     # se muestran los últimos 80 bloques de entrenamiento
guardar_figura("07_fig1_origen_fijo", {
  par(mfrow = c(2, 2), mar = c(2.2, 4.2, 2.9, 0.6))
  for (m in mod_fig) {
    p <- fijo[[m]]
    rango <- range(c(y[ini:n], pmax(pmin(c(p$inf, p$sup), 8000), 4000)))
    plot(fechas[ini:n], y[ini:n], type = "n", ylim = rango, xlab = "", ylab = "cuentas/min")
    polygon(c(fechas[val], rev(fechas[val])), c(p$inf, rev(p$sup)), col = adjustcolor(col_m[m], 0.18), border = NA)
    lines(fechas[ini:n], y[ini:n], col = "grey40", lwd = 0.9)
    lines(fechas[val], p$media, col = col_m[m], lwd = 1.6)
    abline(v = bl$inicio[ntr + 1], lty = 2, col = gris)
    r <- tab_fijo[tab_fijo$modelo == modelos[[m]], ]
    mtext(modelos[[m]], side = 3, line = 1.4, adj = 0, cex = 0.8, font = 2)
    mtext(sprintf("RMSE %.0f · MAPE %.1f %% · cobertura %.0f %% · ancho medio del IC %.0f", r$RMSE, r$MAPE, r$cobertura, r$ancho_medio),
          side = 3, line = 0.4, adj = 0, cex = 0.68, col = gris)
  }
}, ancho = 9, alto = 5.4)

guardar_figura("07_fig2_backtest", {
  par(mfrow = c(1, 2), mar = c(3.6, 4.2, 1.8, 0.6))
  plot(range(hs), c(0, max(tab_bt$RMSE) * 1.05), type = "n", xlab = "horizonte h (bloques de 27 días)", ylab = "RMSE (cuentas/min)", xaxt = "n")
  axis(1, at = hs)
  for (m in names(modelos)) {
    d <- tab_bt[tab_bt$modelo == modelos[[m]], ]
    lines(d$h, d$RMSE, type = "b", pch = ifelse(m == "RW", 4, 19), lty = ifelse(m == "RW", 2, 1), col = col_m[m], lwd = 1.5)
  }
  mtext("Error de pronóstico según el horizonte", side = 3, line = 0.4, adj = 0, cex = 0.85)
  legend("topleft", modelos, col = col_m[names(modelos)], lwd = 1.5, pch = ifelse(names(modelos) == "RW", 4, 19),
         lty = ifelse(names(modelos) == "RW", 2, 1), bty = "n", cex = 0.72)
  plot(range(hs), c(min(78, tab_fase$cobertura), 101), type = "n", xlab = "horizonte h (bloques de 27 días)",
       ylab = "cobertura del IC del 95 % (%)", xaxt = "n")
  axis(1, at = hs); abline(h = 95, lty = 2, col = gris)
  for (m in setdiff(names(modelos), "RW")) for (f_ in c("actividad alta", "actividad baja")) {
    d <- tab_fase[tab_fase$modelo == modelos[[m]] & tab_fase$fase == f_, ]
    lines(d$h, d$cobertura, type = "b", pch = ifelse(f_ == "actividad alta", 19, 1), lty = ifelse(f_ == "actividad alta", 1, 3),
          col = col_m[m], lwd = 1.3)
  }
  mtext("Cobertura según la fase del ciclo", side = 3, line = 0.4, adj = 0, cex = 0.85)
  legend("bottomleft", c("actividad solar alta", "actividad solar baja", "95 % nominal"), pch = c(19, 1, NA), lty = c(1, 3, 2),
         col = c("black", "black", gris), bty = "n", cex = 0.75, ncol = 3)
}, ancho = 9, alto = 3.6)

guardar(list(fijo = fijo, backtest = bt, tab_fijo = tab_fijo, tab_fijo_tramos = tab_fijo_tramos,
             tab_bt = tab_bt, tab_fase = tab_fase, fase = fase), "validacion")
cat("Guardado: datos/procesados/validacion.rds. Tablas y figuras en informe/.\n")
