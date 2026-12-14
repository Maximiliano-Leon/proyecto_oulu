# =============================================================================
# 06_modelos_finales.R · Modelos competidores para la validación
#
#   A  : armónico (P fijo) + intervenciones TC en 362 y 530 + errores ARMA(1,1)
#   A' : el mismo A, con errores ARMA(1,1)-GARCH(1,1) e innovaciones t de Student
#   B  : ARIMA sin ciclo (referencia: tendencia estocástica)
#   C  : regresión sobre el promedio de manchas solares del último año
#        + intervenciones TC en 362 y 530 + errores ARMA(1,1)
#        Usa las manchas del mismo período: es un pronóstico CONDICIONAL (ex post).
#   C' : la misma regresión, pero con las manchas REZAGADAS h bloques: un modelo
#        por horizonte h ("pronóstico directo"). Solo usa manchas ya observadas en
#        el origen, así que es un pronóstico real (sugerencia 2 del profesor).
#
# Todo se estima SOLO con el entrenamiento (bloques 1 a 671).
# Entrada : datos/procesados/serie.rds y modelo_preliminar.rds
# Salida  : datos/procesados/modelos_finales.rds (lo usa la validación)
#           informe/tablas/06_*.csv · informe/figuras/06_*.png
# =============================================================================
if (!exists("RAIZ")) source(if (file.exists("00_configuracion.R")) "00_configuracion.R"
                            else file.path("scripts", "00_configuracion.R"), encoding = "UTF-8")
titulo("06 · Modelos finales")
suppressPackageStartupMessages({
  library(lmtest)
  library(fGarch)
})

serie <- cargar("serie"); prelim <- cargar("modelo_preliminar")
bl <- serie$bloques; ntr <- serie$ntr; n <- nrow(bl)
y   <- as.numeric(serie$x)            # serie completa (la validación se usa solo en las figuras)
tr  <- 1:ntr; xtr <- y[tr]; tt <- 1:n
P   <- prelim$P_hat                   # período estimado en el hito 2 (148,32 bloques)
T1  <- PARAM$T_intervencion; T2 <- PARAM$T_intervencion2
d1  <- prelim$delta                   # delta de la TC de 1991 (0,7)
tc  <- function(T0, delta) ifelse(tt >= T0, delta^(tt - T0), 0)
pct_var <- function(f) 100 * (1 - var(xtr - f) / var(xtr))   # % de la varianza de entrenamiento que explica f

# Ljung-Box de las dos formas (gl = k y gl = k - p - q) y otros diagnósticos
diagnostico <- function(r, nombre, pq, k = PARAM$lag_ljung) {
  r <- as.numeric(r); m <- function(j) mean((r - mean(r))^j)
  data.frame(modelo = nombre,
             LB_p_gl_k = Box.test(r, k, "Ljung-Box")$p.value,
             LB_p_gl_k_menos_pq = Box.test(r, k, "Ljung-Box", fitdf = pq)$p.value,
             LB_r2_p = Box.test(r^2, k, "Ljung-Box")$p.value,
             asimetria = m(3) / m(2)^1.5, curtosis = m(4) / m(2)^2,
             jarque_bera_p = tseries::jarque.bera.test(r)$p.value)
}

# =============================================================================
# Modelo A: armónico + intervenciones + ARMA
# =============================================================================
titulo("A · Armónico + intervenciones + ARMA")
H <- cbind(t = tt, cos = cos(2 * pi * tt / P), sin = sin(2 * pi * tt / P))
x1 <- tc(T1, d1)
ajusta <- function(X, orden = c(1, 0, 1)) Arima(xtr, order = orden, xreg = X[tr, , drop = FALSE])
fila_ic <- function(paso, f) data.frame(paso = paso, AIC = f$aic, BIC = f$bic)

# (1) Segunda intervención en T2 = 530 (octubre-noviembre de 2003): delta por AIC, misma grilla que en 1991
aic_d2 <- sapply(PARAM$grilla_delta, function(dl) ajusta(cbind(H, tc362 = x1, tc530 = tc(T2, dl)))$aic)
d2 <- PARAM$grilla_delta[which.min(aic_d2)]
x2 <- tc(T2, d2)
cat("Grilla de delta para T = 530 (AIC):", paste0(PARAM$grilla_delta, ": ", round(aic_d2, 1)), "-> delta =", d2, "\n")

# (2) ¿Se mantiene la tendencia? (3) Orden ARMA
selA <- rbind(
  fila_ic("hito 2: tendencia + armónico + TC 362", ajusta(cbind(H, tc362 = x1))),
  fila_ic("+ pulso en 530", ajusta(cbind(H, tc362 = x1, p530 = as.numeric(tt == T2)))),
  fila_ic(paste0("+ TC en 530 (delta = ", d2, ")"), ajusta(cbind(H, tc362 = x1, tc530 = x2))),
  fila_ic("+ TC en 530, sin tendencia", ajusta(cbind(H[, -1], tc362 = x1, tc530 = x2))))
XA <- cbind(H[, -1], tc362 = x1, tc530 = x2)              # regresores del modelo A (sin tendencia)
for (o in list(c(1, 0, 0), c(2, 0, 0), c(2, 0, 1)))
  selA <- rbind(selA, fila_ic(paste0("sin tendencia, ARMA(", o[1], ",", o[3], ")"), ajusta(XA, o)))
print(selA, digits = 6, row.names = FALSE)
guardar_tabla(selA, "06_tabla_A_seleccion", decimales = 2)
p_t <- coeftest(ajusta(cbind(H, tc362 = x1, tc530 = x2)))["t", 4]
cat("p-valor de la tendencia con las dos intervenciones:", round(p_t, 3), "-> se quita (BIC menor sin ella)\n")

fitA <- ajusta(XA)
ctA <- coeftest(fitA); print(round(ctA, 3))
guardar_tabla(data.frame(parametro = rownames(ctA), unclass(ctA)[, 1:4], check.names = FALSE), "06_tabla_A_coeficientes", decimales = 4)
cfA <- coef(fitA)
detA <- drop(cbind(1, XA) %*% cfA[c("intercept", colnames(XA))])  # parte determinista de A, para todo t
hcA  <- cfA["cos"] * XA[, "cos"] + cfA["sin"] * XA[, "sin"]

# Estabilidad de A por mitades (1964-1989 y 1989-2014), con P fijo: amplitud, phi y theta.
# Es la cifra "372 y 367 cts/min" del póster. En cada mitad solo entran las intervenciones que caen en ella.
amp_ee <- function(f) {
  c_ <- coef(f); V <- f$var.coef[c("cos", "sin"), c("cos", "sin")]
  a_ <- sqrt(c_["cos"]^2 + c_["sin"]^2); gr <- c(c_["cos"], c_["sin"]) / a_
  c(amplitud = unname(a_), EE_amplitud = sqrt(drop(t(gr) %*% V %*% gr)))
}
mitadA <- function(hh) {
  Xh <- XA[hh, , drop = FALSE]; Xh <- Xh[, colSums(abs(Xh)) > 0, drop = FALSE]
  Arima(xtr[hh], order = c(1, 0, 1), xreg = Xh)
}
fA1 <- mitadA(1:floor(ntr / 2)); fA2 <- mitadA((floor(ntr / 2) + 1):ntr)
zA <- function(k) unname((coef(fA2)[k] - coef(fA1)[k]) / sqrt(fA1$var.coef[k, k] + fA2$var.coef[k, k]))
estA <- data.frame(mitad = c("1964-1989", "1989-2014"),
                   rbind(amp_ee(fA1), amp_ee(fA2)),
                   phi = c(coef(fA1)["ar1"], coef(fA2)["ar1"]), theta = c(coef(fA1)["ma1"], coef(fA2)["ma1"]))
print(estA, digits = 4, row.names = FALSE)
z_amp <- (estA$amplitud[2] - estA$amplitud[1]) / sqrt(sum(estA$EE_amplitud^2))
cat("Diferencia entre mitades (z): amplitud", round(z_amp, 2), "| phi", round(zA("ar1"), 2),
    "| theta", round(zA("ma1"), 2), "\n")
guardar_tabla(estA, "06_tabla_A_estabilidad_mitades", decimales = 3)

# =============================================================================
# Modelo A': errores ARMA(1,1)-GARCH(1,1) sobre eta_t = y_t - parte determinista de A
# =============================================================================
titulo("A' · A con errores ARMA(1,1)-GARCH(1,1)")
# Dos etapas: (1) la parte determinista sale del modelo A; (2) fGarch (como en la
# Clase 18) ajusta ARMA(1,1)-GARCH(1,1) a eta. fGarch no admite regresores.
eta <- xtr - detA[tr]
k_reg <- 1 + ncol(XA)                                       # intercepto + regresores de la etapa 1
ajusta_garch <- function(dist) garchFit(~ arma(1, 1) + garch(1, 1), data = eta, include.mean = FALSE,
                                        cond.dist = dist, trace = FALSE)
g <- list(norm = ajusta_garch("norm"), std = ajusta_garch("std"))
tab_garch <- do.call(rbind, lapply(names(g), function(nm) {
  m <- g[[nm]]; cf <- coef(m); z <- residuals(m, standardize = TRUE)
  k <- length(cf) + k_reg
  data.frame(innovaciones = ifelse(nm == "norm", "normal", "t de Student"),
             ar1 = cf["ar1"], ma1 = cf["ma1"], omega = cf["omega"], alpha1 = cf["alpha1"], beta1 = cf["beta1"],
             nu = if ("shape" %in% names(cf)) cf["shape"] else NA,
             persistencia = cf["alpha1"] + cf["beta1"],
             logLik = -m@fit$llh, AIC = 2 * m@fit$llh + 2 * k, BIC = 2 * m@fit$llh + log(ntr) * k,
             LB_z_p = Box.test(z, PARAM$lag_ljung, "Ljung-Box", fitdf = 2)$p.value,
             LB_z2_p = Box.test(z^2, PARAM$lag_ljung, "Ljung-Box", fitdf = 2)$p.value,
             row.names = NULL)
}))
print(tab_garch, digits = 4, row.names = FALSE)
cat("AIC y BIC cuentan también los", k_reg, "coeficientes de la etapa 1, para compararlos con el modelo A",
    "(AIC =", round(fitA$aic, 1), ").\n")
guardar_tabla(tab_garch, "06_tabla_garch", decimales = 4)
dist_garch <- names(g)[which.min(tab_garch$AIC)]
fitG <- g[[dist_garch]]
pers <- tab_garch$persistencia[which.min(tab_garch$AIC)]
cat("Se elige GARCH con innovaciones", tab_garch$innovaciones[which.min(tab_garch$AIC)], "(menor AIC)",
    "| persistencia alpha1 + beta1 =", round(pers, 3), "\n")
if (pers >= 1) cat("OJO: alpha1 + beta1 >= 1 (tipo IGARCH, Clase 18). La varianza incondicional no existe y la",
                   "varianza pronosticada crece sin límite con el horizonte:\n     los intervalos a largo plazo",
                   "serán muy anchos. Se revisa su cobertura en la validación.\n")

# =============================================================================
# Modelo B: ARIMA sin ciclo (referencia)
# =============================================================================
titulo("B · ARIMA de referencia")
ordB <- arimaorder(prelim$fit_ref_arima)
fitB <- Arima(xtr, order = ordB)
print(fitB)

# =============================================================================
# Modelo C: manchas solares + intervenciones + ARMA
# =============================================================================
titulo("C · Manchas solares + intervenciones + ARMA")
# Promedio de las manchas de los últimos m bloques, incluido el actual (m = 13: un año).
# La heliosfera "integra" la actividad solar de meses previos, por eso la tasa responde
# a un promedio y no solo al valor del mismo bloque.
man <- serie$manchas
ssn_prom <- function(m) sapply(tt, function(i) mean(man$ssn[match((i - m + 1):i, man$bloque)]))
S <- sapply(PARAM$ventanas_manchas, ssn_prom); colnames(S) <- paste0("m", PARAM$ventanas_manchas)
stopifnot(!anyNA(S))
cor_m <- cor(xtr, S[tr, ])
selC <- do.call(rbind, lapply(seq_len(ncol(S)), function(j) {
  f <- ajusta(cbind(ssn = S[, j], tc362 = x1, tc530 = x2))
  data.frame(paso = paste0("promedio de ", PARAM$ventanas_manchas[j], " bloques"), cor_con_tasa = cor_m[j], AIC = f$aic, BIC = f$bic)
}))
m_sel <- PARAM$ventanas_manchas[which.min(selC$AIC)]
ssn <- S[, paste0("m", m_sel)]
XC <- cbind(ssn = ssn, tc362 = x1, tc530 = x2)
extra <- list(
  "sin intervenciones" = ajusta(XC[, "ssn", drop = FALSE]),
  "con tendencia"      = ajusta(cbind(t = tt, XC)),
  "ARMA(1,0)"          = ajusta(XC, c(1, 0, 0)),
  "ARMA(2,1)"          = ajusta(XC, c(2, 0, 1)))
selC <- rbind(selC, data.frame(paso = paste0("m = ", m_sel, ", ", names(extra)), cor_con_tasa = NA,
                               AIC = sapply(extra, `[[`, "aic"), BIC = sapply(extra, `[[`, "bic"), row.names = NULL))
print(selC, digits = 6, row.names = FALSE)
guardar_tabla(selC, "06_tabla_C_seleccion", decimales = 3)
cat("Se usa el promedio de manchas de ", m_sel, " bloques (", round(bloques_a_annos(m_sel), 1), " años), el de menor AIC. ",
    "ARMA(1,0) y ARMA(1,1) quedan casi empatados en BIC: se mantiene ARMA(1,1), como en A.\n", sep = "")

fitC <- ajusta(XC)
ctC <- coeftest(fitC); print(round(ctC, 3))
guardar_tabla(data.frame(parametro = rownames(ctC), unclass(ctC)[, 1:4], check.names = FALSE), "06_tabla_C_coeficientes", decimales = 4)
cfC <- coef(fitC)
detC <- drop(cbind(1, XC) %*% cfC[c("intercept", colnames(XC))])

# =============================================================================
# Modelo C': manchas rezagadas (pronóstico real, un modelo por horizonte)
# =============================================================================
titulo("C' · Manchas rezagadas: un modelo por horizonte")
# Para pronosticar h bloques adelante desde el origen o, el regresor del bloque o + h
# es el promedio de manchas de los m bloques que terminan en o (= (o + h) - h).
# Todo lo que usa ya está observado en el origen.
ssn_rez <- function(L, m = m_sel) sapply(tt, function(i) mean(man$ssn[match((i - L - m + 1):(i - L), man$bloque)]))
hs <- PARAM$horizontes_backtest
XCr <- lapply(hs, function(h) cbind(ssn = ssn_rez(h), tc362 = x1, tc530 = x2)); names(XCr) <- hs
stopifnot(!anyNA(unlist(XCr)))
fitCr <- lapply(XCr, ajusta)
tab_Cr <- do.call(rbind, lapply(names(fitCr), function(h) {
  f <- fitCr[[h]]; b <- coef(f)["ssn"]; eb <- sqrt(f$var.coef["ssn", "ssn"])
  data.frame(rezago_h = as.integer(h), beta_manchas = b, EE = eb, efecto_10_manchas = 10 * b,
             pct_varianza_manchas = pct_var(b * XCr[[h]][tr, "ssn"]), phi = coef(f)["ar1"],
             AIC = f$aic, BIC = f$bic,
             LB_p_gl_k = Box.test(resid(f), PARAM$lag_ljung, "Ljung-Box")$p.value,
             LB_p_gl_k_menos_pq = Box.test(resid(f), PARAM$lag_ljung, "Ljung-Box", fitdf = 2)$p.value, row.names = NULL)
}))
tab_Cr <- rbind(data.frame(rezago_h = 0L, beta_manchas = cfC["ssn"], EE = sqrt(fitC$var.coef["ssn", "ssn"]),
                           efecto_10_manchas = 10 * cfC["ssn"], pct_varianza_manchas = pct_var(cfC["ssn"] * ssn[tr]),
                           phi = cfC["ar1"], AIC = fitC$aic, BIC = fitC$bic,
                           LB_p_gl_k = Box.test(resid(fitC), PARAM$lag_ljung, "Ljung-Box")$p.value,
                           LB_p_gl_k_menos_pq = Box.test(resid(fitC), PARAM$lag_ljung, "Ljung-Box", fitdf = 2)$p.value,
                           row.names = NULL), tab_Cr)
print(tab_Cr, digits = 4, row.names = FALSE)
cat("Rezago 0 = modelo C (manchas del mismo período). Con rezago, la relación se debilita poco a poco:",
    "el Sol sigue explicando gran parte de la variación incluso con manchas de hace 2 años.\n")
guardar_tabla(tab_Cr, "06_tabla_C_rezagado", decimales = 4)

# =============================================================================
# Comparación e interpretación
# =============================================================================
titulo("Comparación de los modelos (entrenamiento)")
zG <- residuals(fitG, standardize = TRUE)
comp <- rbind(
  cbind(diagnostico(resid(fitA), "A: armónico + interv. + ARMA(1,1)", 2), AIC = fitA$aic, BIC = fitA$bic),
  cbind(diagnostico(zG, paste0("A': A con ARMA(1,1)-GARCH(1,1) ", ifelse(dist_garch == "std", "t", "normal")), 2),
        AIC = min(tab_garch$AIC), BIC = tab_garch$BIC[which.min(tab_garch$AIC)]),
  cbind(diagnostico(resid(fitB), paste0("B: ARIMA(", paste(ordB, collapse = ","), ") sin ciclo"), sum(ordB[c(1, 3)])),
        AIC = fitB$aic, BIC = fitB$bic),
  cbind(diagnostico(resid(fitC), paste0("C: manchas (", m_sel, " bloques) + interv. + ARMA(1,1)"), 2), AIC = fitC$aic, BIC = fitC$bic))
comp$pct_varianza_parte_determinista <- c(pct_var(detA[tr]), pct_var(detA[tr]), NA, pct_var(detC[tr]))
comp$nota <- c("", "residuos estandarizados; AIC de dos etapas", "modela la diferencia: AIC no comparable", "")
print(comp, digits = 3, row.names = FALSE)
guardar_tabla(comp, "06_tabla_comparacion", decimales = 4)

caida <- function(om, T0) 100 * -om / (xtr[T0] - om)
interp <- data.frame(
  indicador = c("A: amplitud del ciclo (cts/min)", "A: % de la varianza que explica el ciclo",
                "A: vida media de un choque (bloques)", "A: caída por la intervención de jun-1991 (%)",
                "A: caída por la intervención de oct-2003 (%)",
                "C: efecto de +10 manchas en el promedio anual (cts/min)",
                "C: % de la varianza que explican las manchas",
                "C: diferencia entre el mínimo y el máximo solar del entrenamiento (cts/min)",
                "C: vida media de un choque (bloques)",
                "A': persistencia de la volatilidad (alpha1 + beta1)",
                "A': grados de libertad de la t (colas pesadas si es pequeño)"),
  valor = unname(c(sqrt(cfA["cos"]^2 + cfA["sin"]^2), pct_var(hcA[tr]), log(0.5) / log(cfA["ar1"]),
                   caida(cfA["tc362"], T1), caida(cfA["tc530"], T2),
                   10 * cfC["ssn"], pct_var(cfC["ssn"] * ssn[tr]), cfC["ssn"] * diff(range(ssn[tr])),
                   log(0.5) / log(cfC["ar1"]), sum(coef(fitG)[c("alpha1", "beta1")]),
                   if ("shape" %in% names(coef(fitG))) coef(fitG)["shape"] else NA)))
# Interpretación del modelo de pronóstico A' (modelo final para pronosticar)
cfG <- coef(fitG); sigG <- fitG@sigma.t
alta <- ssn[tr] > median(ssn[tr])                          # misma definición de fase que en la validación
p_ext <- function(q) if (dist_garch == "std") 2 * pstd(-q, nu = cfG["shape"]) else 2 * pnorm(-q)
interp <- rbind(interp, data.frame(
  indicador = c("A': nivel medio de la tasa (cts/min)", "A': período del ciclo (años)",
                "A': amplitud del ciclo (cts/min)", "A': amplitud del ciclo (% del nivel medio)",
                "A': phi del ARMA (persistencia de un choque)", "A': vida media de un choque (bloques)",
                "A': vida media de un choque (meses)",
                "A': sigma_t media con actividad solar alta (cts/min)", "A': sigma_t media con actividad solar baja (cts/min)",
                "A': razón de volatilidad alta / baja",
                "A': prob. de un choque de más de 3 DE (modelo, %)", "A': prob. de un choque de más de 3 DE (si fuera normal, %)"),
  valor = unname(c(cfA["intercept"], bloques_a_annos(P), sqrt(cfA["cos"]^2 + cfA["sin"]^2),
                   100 * sqrt(cfA["cos"]^2 + cfA["sin"]^2) / cfA["intercept"],
                   cfG["ar1"], log(0.5) / log(cfG["ar1"]), log(0.5) / log(cfG["ar1"]) * PARAM$largo_bloque / 30.44,
                   mean(sigG[alta]), mean(sigG[!alta]), mean(sigG[alta]) / mean(sigG[!alta]),
                   100 * p_ext(3), 100 * 2 * pnorm(-3)))))
print(interp, digits = 4, row.names = FALSE)
guardar_tabla(interp, "06_tabla_interpretacion", decimales = 3)

# =============================================================================
# Figuras
# =============================================================================
fechas <- bl$centro; corte <- bl$inicio[ntr + 1]
guardar_figura("06_fig1_ciclo_vs_manchas", {
  par(mar = c(2.2, 4.2, 1.6, 0.8))
  plot(fechas, y, type = "n", xlab = "", ylab = "cuentas/min", ylim = c(4850, 7000))
  abline(h = seq(5000, 7000, 500), col = grisc, lwd = 0.8)
  lines(fechas, y, col = "grey65", lwd = 0.9)
  lines(fechas, detA, col = naranjo, lwd = 1.6)
  lines(fechas, detC, col = azul, lwd = 1.3)
  abline(v = corte, lty = 2, col = gris)
  text(corte, 6960, "entrenamiento ", adj = 1, cex = 0.8, col = gris)
  text(corte, 6960, " validación", adj = 0, cex = 0.8, col = gris)
  legend("bottomleft", c("observada", "A: armónico de período fijo + intervenciones",
                         paste0("C: manchas solares (promedio de ", m_sel, " bloques) + intervenciones")),
         col = c("grey65", naranjo, azul), lwd = c(0.9, 1.6, 1.3), bty = "n", cex = 0.8)
  mtext("Parte determinista de los modelos A y C (en la validación, C usa las manchas observadas)",
        side = 3, line = 0.3, adj = 0, cex = 0.85)
})

sig <- fitG@sigma.t; eps <- residuals(fitG)
guardar_figura("06_fig2_volatilidad", {
  par(mar = c(2.2, 4.2, 1.6, 0.8))
  plot(fechas[tr], eps, type = "l", col = "grey55", lwd = 0.7, xlab = "", ylab = "innovación (cuentas/min)",
       ylim = range(c(eps, 2 * sig, -2 * sig)) * c(1, 1.25))
  lines(fechas[tr], 2 * sig, col = naranjo, lwd = 1.2); lines(fechas[tr], -2 * sig, col = naranjo, lwd = 1.2)
  abline(h = c(-2, 2) * sd(eps), col = azul, lty = 2)
  legend("topleft", c(expression(phantom() %+-% 2 * sigma[t] ~ "(GARCH: se abre en el máximo solar)"),
                       expression(phantom() %+-% 2 ~ "DE (varianza constante)")),
         col = c(naranjo, azul), lty = c(1, 2), lwd = c(1.2, 1), bty = "n", cex = 0.8, horiz = TRUE)
  mtext("A': innovaciones del modelo A y banda de volatilidad GARCH(1,1) (entrenamiento)", side = 3, line = 0.3, adj = 0, cex = 0.85)
})

# ---- Serie sin el ciclo: armónico (A) frente a manchas solares (C) ------------
# Componente cíclica de cada modelo, con coeficientes del entrenamiento:
#   A: A cos(2 pi t / P) + B sin(2 pi t / P)          (período y amplitud fijos)
#   C: beta * (manchas_t - media de entrenamiento)     (sigue al ciclo real)
# Si el ciclo está bien capturado, lo que queda no debería oscilar con período ~11 años.
ciclo_A <- hcA
ciclo_C <- cfC["ssn"] * (ssn - mean(ssn[tr]))
sinA <- y - ciclo_A; sinC <- y - ciclo_C
mm <- function(v) as.numeric(stats::filter(v, rep(1 / 13, 13), sides = 2))   # media móvil de ~1 año
periodo <- ifelse(tt <= ntr, "entrenamiento", "validación")
resumen_sin <- function(v, nombre) do.call(rbind, lapply(c("entrenamiento", "validación"), function(p_)
  data.frame(serie = nombre, periodo = p_, DE = sd(v[periodo == p_]),
             rango_media_movil = diff(range(mm(v)[periodo == p_], na.rm = TRUE)))))
tab_sin <- rbind(resumen_sin(y, "original"), resumen_sin(sinA, "sin ciclo armónico (A)"), resumen_sin(sinC, "sin ciclo de manchas (C)"))
cat("\nSerie sin el ciclo (DE y rango de la media móvil de 13 bloques, en cts/min):\n")
print(tab_sin, digits = 4, row.names = FALSE)
guardar_tabla(tab_sin, "06_tabla_serie_sin_ciclo", decimales = 1)

guardar_figura("06_fig3_serie_sin_ciclo", {
  layout(matrix(1:3, 3), heights = c(1, 1, 1.12))
  yl <- range(c(sinA, sinC)) + c(-30, 30)
  panel <- function(v, col, titulo_) {
    plot(fechas, v, type = "n", xlab = "", ylab = "cuentas/min", ylim = yl)
    abline(h = seq(5000, 7000, 250), col = grisc, lwd = 0.8)
    lines(fechas, v, col = adjustcolor(col, 0.55), lwd = 0.8)
    lines(fechas, mm(v), col = col, lwd = 2)
    abline(v = corte, lty = 2, col = gris)
    mtext(titulo_, side = 3, line = 0.3, adj = 0, cex = 0.85)
  }
  par(mar = c(1.6, 4.2, 1.8, 0.8))
  plot(fechas, ciclo_A, type = "n", xlab = "", ylab = "cuentas/min", ylim = range(c(ciclo_A, ciclo_C)))
  abline(h = 0, col = grisc); abline(v = corte, lty = 2, col = gris)
  lines(fechas, ciclo_C, col = azul, lwd = 1.6); lines(fechas, ciclo_A, col = naranjo, lwd = 1.6)
  legend("bottomleft", c("armónico (período y amplitud fijos)", "manchas solares (ciclo real)"),
         col = c(naranjo, azul), lwd = 1.6, bty = "n", cex = 0.8, horiz = TRUE)
  mtext("(a) Las dos versiones del ciclo: el armónico se desfasa y no capta que los ciclos varían en intensidad",
        side = 3, line = 0.3, adj = 0, cex = 0.85)
  panel(sinA, naranjo, "(b) Serie menos el ciclo armónico: queda una oscilación (línea gruesa: media móvil de 13 bloques)")
  par(mar = c(2.4, 4.2, 1.8, 0.8))
  panel(sinC, azul, "(c) Serie menos el ciclo de manchas solares: queda mucho más plana")
}, alto = 6.6)

# =============================================================================
# Guardar todo lo que necesita la validación
# =============================================================================
guardar(list(
  P = P, delta1 = d1, delta2 = d2, m_manchas = m_sel,
  XA = XA, XC = XC, XCr = XCr,          # regresores para los 839 bloques (C usa manchas observadas; C' rezagadas)
  fitA = fitA, fitG = fitG, dist_garch = dist_garch, fitB = fitB, fitC = fitC, fitCr = fitCr,
  detA = detA, detC = detC, ciclo_A = ciclo_A, ciclo_C = ciclo_C, comparacion = comp, interpretacion = interp),
  "modelos_finales")
cat("Guardado: datos/procesados/modelos_finales.rds. Tablas y figuras en informe/.\n")
