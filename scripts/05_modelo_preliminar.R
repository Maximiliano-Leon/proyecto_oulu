# =============================================================================
# 05_modelo_preliminar.R · Modelo preliminar y diagnóstico inicial
# Regresión armónica + tendencia + intervención de cambio temporal (TC) en
# T = 362, con errores ARMA; competencia ARMA vs ARFIMA; ARIMA de referencia.
#
#   y_t = b0 + b1 t + A cos(2 pi t / P) + B sin(2 pi t / P) + om delta^(t-362) I(t >= 362) + eta_t
#   (1 - phi B) eta_t = (1 + theta B) Z_t
#
# Entrada : datos/procesados/serie.rds (solo entrenamiento)
# Salida  : datos/procesados/modelo_preliminar.rds
#           informe/tablas/05_*.csv · informe/figuras/05_*.png
# Tarda 1-2 minutos (perfil de verosimilitud y simulaciones de memoria larga).
# =============================================================================
if (!exists("RAIZ")) source(if (file.exists("00_configuracion.R")) "00_configuracion.R"
                            else file.path("scripts", "00_configuracion.R"), encoding = "UTF-8")
titulo("05 · Modelo preliminar y diagnóstico")
suppressPackageStartupMessages({
  library(fracdiff)
  library(lmtest)
})

serie <- cargar("serie")
ntr <- serie$ntr
xtr <- as.numeric(serie$xtr)
ttr <- 1:ntr
P0 <- PARAM$P_inicial; T_int <- PARAM$T_intervencion
bloques_decada <- 10 * DIAS_ANNO / PARAM$largo_bloque          # 135,3 bloques

# ---- 1. Intervención TC en T = 362 y período por nls ---------------------------
tc <- function(delta) ifelse(ttr >= T_int, delta^(ttr - T_int), 0)
ajusta_nls <- function(delta) {
  xt <- tc(delta)
  l0 <- lm(xtr ~ ttr + cos(2 * pi * ttr / P0) + sin(2 * pi * ttr / P0) + xt)   # valores iniciales
  st <- setNames(as.list(c(coef(l0), P0)), c("b0", "b1", "A", "B", "om", "P"))
  nls(xtr ~ b0 + b1 * ttr + A * cos(2 * pi * ttr / P) + B * sin(2 * pi * ttr / P) + om * xt, start = st)
}
deltas <- PARAM$grilla_delta
aic_grid <- sapply(deltas, function(dl) AIC(ajusta_nls(dl)))
delta_opt <- deltas[which.min(aic_grid)]
tab_delta <- data.frame(delta = deltas, AIC_nls = aic_grid)
print(tab_delta, row.names = FALSE); cat("-> delta elegido:", delta_opt, "\n")
guardar_tabla(tab_delta, "05_tabla_grilla_delta", decimales = 2)
xt <- tc(delta_opt)

fit_nls <- ajusta_nls(delta_opt)
s_nls <- summary(fit_nls)
print(round(s_nls$coefficients, 4))
guardar_tabla(data.frame(parametro = rownames(s_nls$coefficients), s_nls$coefficients, check.names = FALSE),
              "05_tabla_nls", decimales = 4)
P_hat <- unname(coef(fit_nls)["P"]); P_se <- s_nls$coefficients["P", "Std. Error"]
cat("Período estimado P:", round(P_hat, 2), "(EE", round(P_se, 2), ") bloques =",
    round(bloques_a_annos(P_hat), 2), "años\n")
cat("Vida media de la intervención (bloques):", round(log(0.5) / log(delta_opt), 2), "\n")
chk("5 Modelo", "delta elegido", 0.7, delta_opt, 1)
chk("5 Modelo", "vida media de la TC (bloques)", 1.94, log(0.5) / log(delta_opt), 2)
chk("5 Modelo", "P nls", 148.32, P_hat, 2)
chk("5 Modelo", "EE de P (nls)", 0.69, P_se, 2)
chk("5 Modelo", "P en años", 10.96, bloques_a_annos(P_hat), 2)

# IC 95 % de P por perfil de verosimilitud con errores ARMA(1,1):
# {P : 2 [l(P_hat) - l(P)] <= chi2_{1; 0.95}}. El EE de nls supone errores independientes.
ell <- function(P) Arima(xtr, order = c(1, 0, 1),
                         xreg = cbind(t = ttr, cos = cos(2 * pi * ttr / P), sin = sin(2 * pi * ttr / P), tc = xt))$loglik
op <- optimize(ell, c(140, 160), maximum = TRUE)
fp <- function(P) ell(P) - (op$objective - qchisq(0.95, 1) / 2)
ic_P <- c(uniroot(fp, c(130, op$maximum))$root, uniroot(fp, c(op$maximum, 170))$root)
cat("Perfil de verosimilitud: P =", round(op$maximum, 1), "| IC 95 %: [", round(ic_P[1], 1), ";", round(ic_P[2], 1),
    "] bloques = [", round(bloques_a_annos(ic_P[1]), 1), ";", round(bloques_a_annos(ic_P[2]), 1), "] años\n")
chk("5 Modelo", "IC P perfil, límite inferior", 141.8, ic_P[1], 1)
chk("5 Modelo", "IC P perfil, límite superior", 154.5, ic_P[2], 1)

res_nls <- resid(fit_nls)

# ---- 2. Competencia de dependencia sobre los residuos de nls: Tabla 2 ------------------
mods <- list(
  "AR(1)"         = Arima(res_nls, order = c(1, 0, 0), include.mean = FALSE),
  "AR(2)"         = Arima(res_nls, order = c(2, 0, 0), include.mean = FALSE),
  "ARMA(1,1)"     = Arima(res_nls, order = c(1, 0, 1), include.mean = FALSE),
  "ARMA(2,1)"     = Arima(res_nls, order = c(2, 0, 1), include.mean = FALSE),
  "ARFIMA(1,d,0)" = fracdiff(res_nls, nar = 1, nma = 0),
  "ARFIMA(1,d,1)" = suppressWarnings(fracdiff(res_nls, nar = 1, nma = 1)))  # avisa que no puede calcular los EE
# ARIMA sin ciclo como referencia para la validación. Modela la serie diferenciada:
# su AIC y BIC no son comparables con los demás.
fit_ref_arima <- auto.arima(ts(xtr))
nombre_ref <- paste0("ARIMA(", paste(arimaorder(fit_ref_arima), collapse = ","), ") ref.")
mods[[nombre_ref]] <- fit_ref_arima
# AIC/BIC de fracdiff comparables con Arima (parámetros: AR + MA + d + sigma2)
crit_info <- function(m) {
  if (inherits(m, "fracdiff")) {
    k <- length(m$ar) + length(m$ma) + 2
    c(AIC = -2 * m$log.likelihood + 2 * k, BIC = -2 * m$log.likelihood + log(ntr) * k)
  } else c(AIC = m$aic, BIC = m$bic)
}
comp <- data.frame(modelo = names(mods), t(sapply(mods, crit_info)), row.names = NULL)
print(comp, digits = 6, row.names = FALSE)
guardar_tabla(comp, "05_tabla_comparacion_modelos", decimales = 2)
cat("d estimado: ARFIMA(1,d,0) =", signif(mods[["ARFIMA(1,d,0)"]]$d, 2),
    "| ARFIMA(1,d,1) =", signif(mods[["ARFIMA(1,d,1)"]]$d, 2), "(en el borde: no hay memoria larga)\n")
inf_aic <- c(7846.31, 7836.32, 7834.62, 7830.31, 7847.96, 7836.22, 7879.94)
inf_bic <- c(7855.33, 7849.84, 7848.14, 7848.35, 7861.49, 7854.25, 7893.46)
for (k in seq_len(nrow(comp))) {
  chk("Tabla 2", paste("AIC", comp$modelo[k]), inf_aic[k], comp$AIC[k], 2)
  chk("Tabla 2", paste("BIC", comp$modelo[k]), inf_bic[k], comp$BIC[k], 2)
}

# Variance plot y R/S (Clase 12): estiman d de memoria larga, pero un AR(1) de memoria
# corta con phi = 0,955 da lo mismo, así que no son concluyentes.
varlm <- function(x, m) {
  n <- length(x); n1 <- min(trunc(n / 2), m + 1); s2 <- numeric(n1 - 1)
  for (k in 2:n1) { mm <- trunc(n / k); s2[k - 1] <- var(sapply(1:mm, function(j) mean(x[((j - 1) * k + 1):(j * k)]))) }
  s2
}
d_var <- function(x, m = 10) { b <- lsfit(log(1:m), log(varlm(x, m)[1:m]))$coef; unname((1 + b[2]) / 2) }
rrs <- function(z) { a <- cumsum(z) - seq_along(z) * mean(z); (max(a) - min(a)) / sd(z) }
d_rs <- function(X) {
  n <- length(X); ks <- seq(10, 200, 10)
  K <- unlist(lapply(ks, function(k) rep(k, n - k + 1)))
  RS <- unlist(lapply(ks, function(k) sapply(1:(n - k + 1), function(s) rrs(X[s:(s + k - 1)]))))
  unname(coef(lm(log(RS) ~ log(K)))[2] - 1 / 2)
}
set.seed(3907)
sim_d <- t(replicate(n_sim(PARAM$n_sim_memoria), { a1 <- arima.sim(list(ar = 0.955), n = ntr); c(d_var(a1), d_rs(a1)) }))
tab_memoria <- data.frame(metodo = c("variance plot", "R/S"),
                          d_residuos_nls = c(d_var(res_nls), d_rs(res_nls)),
                          d_AR1_simulado = colMeans(sim_d))
print(tab_memoria, digits = 3, row.names = FALSE)
guardar_tabla(tab_memoria, "05_tabla_memoria_larga")
chk("5 Modelo", "d variance plot (informe: ≈ 0.47)", 0.47, tab_memoria$d_residuos_nls[1], 3, tol = 0.01)
chk("5 Modelo", "d R/S (informe: ≈ 0.47)", 0.47, tab_memoria$d_residuos_nls[2], 3, tol = 0.01)

# ---- 3. Estimación conjunta por máxima verosimilitud (P fijo en P_hat) -------------
X_reg <- cbind(t = ttr, cos = cos(2 * pi * ttr / P_hat), sin = sin(2 * pi * ttr / P_hat), tc = xt)
fit_joint_arma <- Arima(xtr, order = c(1, 0, 1), xreg = X_reg)
cat("--- Regresión + errores ARMA(1,1), estimación conjunta ---\n")
ct_joint <- coeftest(fit_joint_arma)
print(round(ct_joint, 4))
guardar_tabla(data.frame(parametro = rownames(ct_joint), unclass(ct_joint)[, 1:4], check.names = FALSE),
              "05_tabla_modelo_conjunto", decimales = 4)
cf <- coef(fit_joint_arma); se <- sqrt(diag(fit_joint_arma$var.coef))
amp <- unname(sqrt(cf["cos"]^2 + cf["sin"]^2))

# Ciclo y parte determinista ajustados; % de la varianza que explican
hc  <- cf["cos"] * X_reg[, "cos"] + cf["sin"] * X_reg[, "sin"]
det <- cf["intercept"] + cf["t"] * ttr + hc + cf["tc"] * xt
r2  <- function(f) 100 * (1 - var(xtr - f) / var(xtr))
caida_pct <- -cf["tc"] / (xtr[T_int] - cf["tc"]) * 100     # caída de junio de 1991 sobre el nivel sin la intervención
p_b1 <- 2 * pnorm(-abs(cf["t"] / se["t"]))

# Mismo modelo sin tendencia
fit_sin_tend <- Arima(xtr, order = c(1, 0, 1), xreg = X_reg[, -1])

# Fase: máximos del armónico frente a los mínimos solares (manchas solares suavizadas a 13 meses)
fase <- atan2(cf["sin"], cf["cos"])
tmax <- unname(fase / (2 * pi) * P_hat + P_hat * (1:4))
fmax <- serie$bloques$inicio[1] + round((tmax - 1) * PARAM$largo_bloque + 13)
ss <- datasets::sunspot.month; ts_ <- as.numeric(time(ss))
s13 <- stats::filter(as.numeric(ss), c(0.5, rep(1, 11), 0.5) / 12, sides = 2)
fmin <- sapply(list(c(1973, 1979), c(1984, 1989), c(1994, 1999), c(2006, 2011)),
               function(r) { k <- which(ts_ >= r[1] & ts_ < r[2]); ts_[k[which.min(s13[k])]] })
mes  <- function(a) floor(a) * 12 + round((a - floor(a)) * 12)
amax <- as.numeric(format(fmax, "%Y")) + (as.numeric(format(fmax, "%m")) - 1) / 12
tab_fase <- data.frame(max_armonico = format(fmax),
                       min_solar = sprintf("%d-%02d", floor(fmin), round((fmin - floor(fmin)) * 12) + 1),
                       distancia_meses = abs(mes(amax) - mes(fmin)))
print(tab_fase, row.names = FALSE)

derivados <- data.frame(
  indicador = c("phi", "EE phi", "vida media de un choque (bloques)", "theta", "EE theta",
                "amplitud", "amplitud (% de la media)", "A", "EE A", "B", "EE B",
                "% varianza: ciclo", "% varianza: ciclo + tendencia + intervención",
                "omega", "EE omega", "caída % junio 1991", "beta1", "beta1 por década", "tendencia en 168 bloques", "p de beta1",
                "AIC con tendencia", "AIC sin tendencia", "BIC con tendencia", "BIC sin tendencia"),
  valor = unname(c(cf["ar1"], se["ar1"], log(0.5) / log(cf["ar1"]), cf["ma1"], se["ma1"],
                   amp, 100 * amp / mean(xtr), cf["cos"], se["cos"], cf["sin"], se["sin"],
                   r2(hc), r2(det), cf["tc"], se["tc"], caida_pct, cf["t"], cf["t"] * bloques_decada, cf["t"] * 168, p_b1,
                   fit_joint_arma$aic, fit_sin_tend$aic, fit_joint_arma$bic, fit_sin_tend$bic)))
print(derivados, digits = 5, row.names = FALSE)
guardar_tabla(derivados, "05_tabla_modelo_conjunto_derivados")

chk("5 Modelo", "phi", 0.955, cf["ar1"], 3); chk("5 Modelo", "EE phi", 0.012, se["ar1"], 3)
chk("5 Modelo", "vida media del choque (bloques)", 15, log(0.5) / log(cf["ar1"]), 0)
chk("5 Modelo", "theta", -0.149, cf["ma1"], 3); chk("5 Modelo", "EE theta", 0.044, se["ma1"], 3)
chk("5 Modelo", "amplitud", 356.0, amp, 1); chk("5 Modelo", "amplitud % de la media", 5.8, 100 * amp / mean(xtr), 1)
chk("5 Modelo", "A", 352.1, cf["cos"], 1); chk("5 Modelo", "EE A", 59.2, se["cos"], 1)
chk("5 Modelo", "B", -52.0, cf["sin"], 1); chk("5 Modelo", "EE B", 61.0, se["sin"], 1)
chk("5 Modelo", "% varianza ciclo", 50.6, r2(hc), 1); chk("5 Modelo", "% varianza ciclo+tend+interv", 57.7, r2(det), 1)
chk("5 Modelo", "máx. armónico a ≤ 12 meses del mín. solar (1 = sí)", 1, max(tab_fase$distancia_meses) <= 12, 0)
chk("5 Modelo", "omega", -659.5, cf["tc"], 1); chk("5 Modelo", "EE omega", 76.7, se["tc"], 1)
chk("5 Modelo", "caída % junio 1991", 11.9, caida_pct, 1)
chk("5 Modelo", "beta1", 0.427, cf["t"], 3); chk("5 Modelo", "beta1 por década", 57.8, cf["t"] * bloques_decada, 1)
chk("5 Modelo", "p de beta1", 0.122, p_b1, 3)
chk("5 Modelo", "AIC sin tendencia", 7805.5, fit_sin_tend$aic, 1); chk("5 Modelo", "AIC con tendencia", 7805.4, fit_joint_arma$aic, 1)
chk("5 Modelo", "tendencia en 168 bloques", 72, cf["t"] * 168, 0)

# ---- 4. Diagnóstico de residuos -----------------------------------------------------
# Ljung-Box de las dos formas (sugerencia del profesor):
#   gl = k          (convención del curso, fitdf = 0)
#   gl = k - p - q  (descontando los coeficientes ARMA estimados)
fit_joint_arma21 <- Arima(xtr, order = c(2, 0, 1), xreg = X_reg)
lb <- function(r, k, pq) Box.test(r, lag = k, type = "Ljung-Box", fitdf = pq)
diag_res <- function(fit, nombre, pq) {
  r <- as.numeric(resid(fit)); k <- PARAM$lag_ljung
  m <- function(j) mean((r - mean(r))^j)
  data.frame(modelo = nombre, rezagos = k,
             LB_p_gl_k = lb(r, k, 0)$p.value, LB_p_gl_k_menos_pq = lb(r, k, pq)$p.value, gl_k_menos_pq = k - pq,
             LB_p_min_3a36_gl_k = min(sapply(PARAM$rango_lb, function(j) lb(r, j, 0)$p.value)),
             # con gl = k - p - q solo tienen sentido los rezagos k > p + q (si no, quedan 0 o menos gl)
             LB_p_min_3a36_gl_k_menos_pq = min(sapply(PARAM$rango_lb[PARAM$rango_lb > pq], function(j) lb(r, j, pq)$p.value)),
             LB_r2_p = lb(r^2, k, 0)$p.value,
             asimetria = m(3) / m(2)^1.5, curtosis = m(4) / m(2)^2,
             jarque_bera_p = tseries::jarque.bera.test(r)$p.value, shapiro_p = shapiro.test(r)$p.value,
             residuo_362 = r[362], residuo_530 = r[530])
}
tab_diag <- rbind(diag_res(fit_joint_arma, "Regresión + ARMA(1,1)", 2),
                  diag_res(fit_joint_arma21, "Regresión + ARMA(2,1)", 3))
print(t(tab_diag[, -1]), digits = 3)
guardar_tabla(tab_diag, "05_tabla_diagnostico", decimales = 4)

# Heterocedasticidad según la fase del ciclo ajustado (armónico < 0: tasa baja, máximo solar)
r <- as.numeric(resid(fit_joint_arma))
de_fase <- c(max_solar = sd(r[hc < 0]), min_solar = sd(r[hc > 0]))
p_bp <- bptest(r ~ X_reg[, "cos"] + X_reg[, "sin"])$p.value
cat("DE de los residuos: cerca del máximo solar =", round(de_fase[1], 1), "| cerca del mínimo solar =", round(de_fase[2], 1),
    "| Breusch-Pagan contra cos y sin: p =", signif(p_bp, 2), "\n")
guardar_tabla(data.frame(indicador = c("DE residuos cerca del máximo solar", "DE residuos cerca del mínimo solar",
                                       "p Breusch-Pagan contra cos y sin"),
                         valor = c(de_fase, p_bp)), "05_tabla_varianza_por_fase", decimales = 4)

d11 <- tab_diag[1, ]; d21 <- tab_diag[2, ]
chk("6 Diagnóstico", "Ljung-Box 20 rezagos (p, gl = 18)", 0.499, d11$LB_p_gl_k_menos_pq, 3)
chk("6 Diagnóstico", "gl Ljung-Box", 18, d11$gl_k_menos_pq, 0)
chk("6 Diagnóstico", "LB p mín. rezagos 3–36 ≥ 0.10 (1 = sí)", 1, d11$LB_p_min_3a36_gl_k_menos_pq >= 0.10, 0)
chk("6 Diagnóstico", "residuo bloque 362", 12.2, d11$residuo_362, 1)
chk("6 Diagnóstico", "ARMA(2,1) LB (p)", 0.78, d21$LB_p_gl_k_menos_pq, 2)
chk("6 Diagnóstico", "ARMA(2,1) LB r² (p)", 0.002, d21$LB_r2_p, 3)
chk("6 Diagnóstico", "asimetría", -1.21, d11$asimetria, 2); chk("6 Diagnóstico", "curtosis", 8.29, d11$curtosis, 2)
chk("6 Diagnóstico", "residuo bloque 530", -519, d11$residuo_530, 0)
chk("6 Diagnóstico", "DE r cerca del máximo solar", 97.9, de_fase[1], 1)
chk("6 Diagnóstico", "DE r cerca del mínimo solar", 56.3, de_fase[2], 1)
chk("6 Diagnóstico", "LB r² (p)", 0.0088, d11$LB_r2_p, 4)

# ---- 5. Estabilidad por mitades (1964-1989 y 1989-2014), P fijo, errores ARMA(1,1) ----
ajusta_tramo <- function(hh, extra = NULL) {
  tt <- ttr[hh]; Xh <- cbind(tt = tt, cos = cos(2 * pi * tt / P_hat), sin = sin(2 * pi * tt / P_hat))
  if (any(xt[hh] > 0)) Xh <- cbind(Xh, tc = xt[hh])
  if (!is.null(extra)) Xh <- cbind(Xh, extra[hh, , drop = FALSE])
  Arima(xtr[hh], order = c(1, 0, 1), xreg = Xh)
}
amp_se <- function(f) {
  c_ <- coef(f); V <- f$var.coef[c("cos", "sin"), c("cos", "sin")]
  a_ <- sqrt(c_["cos"]^2 + c_["sin"]^2); gr <- c(c_["cos"], c_["sin"]) / a_
  c(amp = unname(a_), EE = sqrt(drop(t(gr) %*% V %*% gr)))
}
zdif <- function(a, b, k) unname((coef(b)[k] - coef(a)[k]) / sqrt(a$var.coef[k, k] + b$var.coef[k, k]))
mitad <- floor(ntr / 2)
h1 <- ajusta_tramo(1:mitad); h2 <- ajusta_tramo((mitad + 1):ntr)
# Segunda mitad modelando también marzo de 1991 (bloque 359) y octubre de 2003 (bloque 530)
h2p <- ajusta_tramo((mitad + 1):ntr, cbind(p359 = as.numeric(ttr == 359), p530 = as.numeric(ttr == 530)))
h2t <- ajusta_tramo((mitad + 1):ntr, cbind(tc359 = ifelse(ttr >= 359, 0.7^(ttr - 359), 0),
                                           tc530 = ifelse(ttr >= 530, 0.7^(ttr - 530), 0)))
tab_mitades <- data.frame(mitad = c("1964-1989", "1989-2014"),
                          amplitud = c(amp_se(h1)[1], amp_se(h2)[1]), EE_amplitud = c(amp_se(h1)[2], amp_se(h2)[2]),
                          phi = c(coef(h1)["ar1"], coef(h2)["ar1"]), theta = c(coef(h1)["ma1"], coef(h2)["ma1"]))
print(tab_mitades, digits = 4, row.names = FALSE)
z_mitades <- c(z_theta = zdif(h1, h2, "ma1"), z_theta_con_pulsos = zdif(h1, h2p, "ma1"),
               z_theta_con_TC = zdif(h1, h2t, "ma1"), z_phi = zdif(h1, h2, "ar1"))
print(round(z_mitades, 2))
guardar_tabla(tab_mitades, "05_tabla_estabilidad_mitades", decimales = 3)
chk("6 Diagnóstico", "amplitud 1.ª mitad", 361.6, tab_mitades$amplitud[1], 1)
chk("6 Diagnóstico", "amplitud 2.ª mitad", 386.6, tab_mitades$amplitud[2], 1)
chk("6 Diagnóstico", "phi 1.ª mitad", 0.917, tab_mitades$phi[1], 3); chk("6 Diagnóstico", "phi 2.ª mitad", 0.932, tab_mitades$phi[2], 3)
chk("6 Diagnóstico", "theta 1.ª mitad", -0.01, tab_mitades$theta[1], 2); chk("6 Diagnóstico", "theta 2.ª mitad", -0.25, tab_mitades$theta[2], 2)
chk("6 Diagnóstico", "z theta", -2.7, z_mitades["z_theta"], 1)

# ---- 6. Figura de diagnóstico (Figura 3 del informe) ----------------------------------------
banda <- 1.96 / sqrt(ntr)
guardar_figura("05_fig1_diagnostico", {
  par(mfrow = c(1, 3), mar = c(4.4, 4.4, 1.6, 0.5), mgp = c(3, 0.5, 0))
  for (k in 1:2) {
    ak <- acf(if (k == 1) r else r^2, lag.max = 36, plot = FALSE)$acf[-1]
    plot(1:36, ak, type = "h", lwd = 2, col = azul, ylim = c(-0.1, 0.12), xlab = "rezago (bloques)", ylab = "ACF",
         main = if (k == 1) expression("(a) ACF de" ~ r[t]) else expression("(b) ACF de" ~ r[t]^2), font.main = 1, adj = 0)
    abline(h = 0); abline(h = c(-banda, banda), lty = 2, col = gris)
  }
  qq <- qqnorm(r / sqrt(fit_joint_arma$sigma2), plot.it = FALSE)
  plot(qq$x, qq$y, pch = 16, cex = 0.4, col = azul, xlab = "cuantil teórico N(0,1)", ylab = "cuantil muestral",
       main = "(c) QQ normal", font.main = 1, adj = 0)
  abline(0, 1, lty = 2, col = gris)
}, ancho = 9, alto = 3)

# ---- 7. Guardar modelos para la validación ------------------------------------------------
guardar(list(delta = delta_opt, P_hat = P_hat, ic_P = ic_P, xt = xt, X_reg = X_reg,
             fit_nls = fit_nls, fit_joint_arma = fit_joint_arma, fit_joint_arma21 = fit_joint_arma21,
             fit_sin_tend = fit_sin_tend, fit_ref_arima = fit_ref_arima,
             comparacion = comp, diagnostico = tab_diag, de_fase = de_fase, mitades = tab_mitades),
        "modelo_preliminar")
resumen_chk(c("5 Modelo", "Tabla 2", "6 Diagnóstico"))
cat("Guardado: datos/procesados/modelo_preliminar.rds. Tablas y figuras en informe/.\n")
