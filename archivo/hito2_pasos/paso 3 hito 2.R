# EYP3907 - Proyecto Oulu - Hito 2, Paso 3: Modelo preliminar y diagnostico inicial
suppressPackageStartupMessages({
  library(forecast)
  library(fracdiff)
  library(moments)
  library(lmtest)
})

bl <- read.csv("oulu_bloques27.csv")[1:839, ]
ntr <- 671
xtr <- as.numeric(bl$tasa[1:ntr])
ttr <- 1:ntr

cat("================ 1. INTERVENCION TC (T=362) Y REGRESION NLS ================\n")

# Grilla para delta en intervencion de cambio temporal T = 362 (junio 1991)
T_int <- 362
deltas <- c(0.3, 0.5, 0.7, 0.9)
aic_grid <- numeric(length(deltas))

for (i in seq_along(deltas)) {
  xt_cand <- ifelse(ttr >= T_int, deltas[i]^(ttr - T_int), 0)
  fit_tmp <- lm(xtr ~ ttr + cos(2 * pi * ttr / 148) + sin(2 * pi * ttr / 148) + xt_cand)
  aic_grid[i] <- AIC(fit_tmp)
}
delta_opt <- deltas[which.min(aic_grid)]
cat("AIC grilla delta (0.3, 0.5, 0.7, 0.9):", round(aic_grid, 1), "-> delta elegido:", delta_opt, "\n")

xt <- ifelse(ttr >= T_int, delta_opt^(ttr - T_int), 0)

# Valores iniciales desde MCO con P = 148 para estimar P libre con nls
lm_init <- lm(xtr ~ ttr + cos(2 * pi * ttr / 148) + sin(2 * pi * ttr / 148) + xt)
ci <- coef(lm_init)

fit_nls <- nls(
  xtr ~ b0 + b1 * ttr + A * cos(2 * pi * ttr / P) + B * sin(2 * pi * ttr / P) + om * xt,
  start = list(b0 = ci[1], b1 = ci[2], A = ci[3], B = ci[4], P = 148, om = ci[5])
)
s_nls <- summary(fit_nls)
print(round(s_nls$coefficients, 4))

P_hat <- coef(fit_nls)["P"]
P_se  <- s_nls$coefficients["P", "Std. Error"]
cat("Periodo estimado P:", round(P_hat, 2), "(EE", round(P_se, 2), ") bloques =",
    round(P_hat * 27 / 365.25, 2), "annos\n")
cat("Vida media intervencion (bloques):", round(log(0.5) / log(delta_opt), 2), "\n\n")

# Residuos de nls para identificar estructura de dependencia
res_nls <- resid(fit_nls)

cat("================ 2. COMPETENCIA ARMA VS ARFIMA SOBRE RESIDUOS ================\n")

# Candidatos ARMA sobre los mismos residuos (para comparar AIC y BIC validamente)
m_ar1    <- Arima(res_nls, order = c(1, 0, 0), include.mean = FALSE)
m_ar2    <- Arima(res_nls, order = c(2, 0, 0), include.mean = FALSE)
m_arma11 <- Arima(res_nls, order = c(1, 0, 1), include.mean = FALSE)
m_arma21 <- Arima(res_nls, order = c(2, 0, 1), include.mean = FALSE)

# Candidato ARFIMA(1, d, 0) y ARFIMA(1, d, 1) sobre los mismos residuos
m_arf10  <- fracdiff(res_nls, nar = 1, nma = 0)
m_arf11  <- fracdiff(res_nls, nar = 1, nma = 1)

# Funcion auxiliar para AIC/BIC de fracdiff comparable con Arima
aic_fd <- function(m) -2 * m$log.likelihood + 2 * (length(m$ar) + length(m$ma) + 2)
bic_fd <- function(m, n) -2 * m$log.likelihood + log(n) * (length(m$ar) + length(m$ma) + 2)

comp <- data.frame(
  Modelo = c("AR(1)", "AR(2)", "ARMA(1,1)", "ARMA(2,1)", "ARFIMA(1,d,0)", "ARFIMA(1,d,1)"),
  AIC    = round(c(AIC(m_ar1), AIC(m_ar2), AIC(m_arma11), AIC(m_arma21), aic_fd(m_arf10), aic_fd(m_arf11)), 2),
  BIC    = round(c(BIC(m_ar1), BIC(m_ar2), BIC(m_arma11), BIC(m_arma21), bic_fd(m_arf10, ntr), bic_fd(m_arf11, ntr)), 2)
)
print(comp, row.names = FALSE)
cat("Parametro d estimado en ARFIMA(1,d,0):", round(m_arf10$d, 4), "(EE:", round(m_arf10$stderror.dpq[1], 4), ")\n")
ee_arf11 <- suppressWarnings(as.numeric(m_arf11$stderror.dpq[1]))
cat("Parametro d estimado en ARFIMA(1,d,1):", round(m_arf11$d, 4),
    "(EE:", ifelse(is.na(ee_arf11), "NA - colineal con ARMA", round(ee_arf11, 4)), ")\n\n")
cat("================ 3. REESTIMACION CONJUNTA Y MODELO DE REFERENCIA ================\n")

# Regresores armonicos evaluados en P_hat
X_reg <- cbind(
  t   = ttr,
  cos = cos(2 * pi * ttr / P_hat),
  sin = sin(2 * pi * ttr / P_hat),
  tc  = xt
)

# Reestimacion conjunta regresión + errores ARMA (ejemplo con ARMA(1,1) y AR(2); ajusta segun ganador)
fit_joint_arma <- Arima(xtr, order = c(1, 0, 1), xreg = X_reg)
cat("--- Reestimacion conjunta Regresion + ARMA(1,1) ---\n")
print(round(coeftest(fit_joint_arma), 4))

# Interpretacion en contexto
A_hat <- coef(fit_joint_arma)["cos"]
B_hat <- coef(fit_joint_arma)["sin"]
amp   <- sqrt(A_hat^2 + B_hat^2)
pend_dec <- coef(fit_joint_arma)["t"] * 135.3
cat("Amplitud ciclo:", round(amp, 1), "cts/min | Pendiente por decada:", round(pend_dec, 1), "cts/min\n")

# Modelo ARIMA de referencia sin ciclo (para validar en Hito 3)
fit_ref_arima <- auto.arima(xtr)
cat("\n--- Modelo ARIMA de referencia sin ciclo ---\n")
print(fit_ref_arima)

cat("\n================ 4. DIAGNOSTICO INICIAL DE RESIDUOS ================\n")

diag_res <- function(r, nombre, p_plus_q) {
  lb  <- Box.test(r, lag = 20, type = "Ljung-Box", fitdf = p_plus_q)
  lb2 <- Box.test(r^2, lag = 20, type = "Ljung-Box", fitdf = 0)
  jb  <- jarque.test(as.numeric(r))
  sw  <- shapiro.test(as.numeric(r))
  cat(sprintf("[%s]\n", nombre))
  cat("  Ljung-Box (lag 20) p-valor:", signif(lb$p.value, 3), "\n")
  cat("  Normalidad: asimetria =", round(skewness(r), 2), "| curtosis =", round(kurtosis(r), 2),
      "| JB p =", signif(jb$p.value, 3), "| SW p =", signif(sw$p.value, 3), "\n")
  cat("  Efectos ARCH (Ljung-Box r^2 lag 20) p-valor:", signif(lb2$p.value, 3), "\n")
  cat("  Residuo bloque 362 (jun-1991):", round(r[362], 1), "| bloque 530 (oct-2003):", round(r[530], 1), "\n\n")
}

r_arma   <- resid(fit_joint_arma)
r_arfima <- resid(m_arf10) # residuos del modelo ARFIMA

diag_res(r_arma,   "Regresion + ARMA(1,1)", p_plus_q = 2)
diag_res(r_arfima, "Regresion + ARFIMA(1,d,0)", p_plus_q = 2)

# Heterocedasticidad de Breusch-Pagan en la regresion base
cat("Breusch-Pagan regresion base p-valor:", signif(bptest(lm_init)$p.value, 3), "\n")

# Inestabilidad de parametros: dividir entrenamiento en dos mitades (1..335 y 336..671)
mitad1 <- 1:335
mitad2 <- 336:671
f_m1 <- lm(xtr[mitad1] ~ ttr[mitad1] + cos(2 * pi * ttr[mitad1] / P_hat) + sin(2 * pi * ttr[mitad1] / P_hat))
f_m2 <- lm(xtr[mitad2] ~ ttr[mitad2] + cos(2 * pi * ttr[mitad2] / P_hat) + sin(2 * pi * ttr[mitad2] / P_hat))
amp1 <- sqrt(coef(f_m1)[3]^2 + coef(f_m1)[4]^2)
amp2 <- sqrt(coef(f_m2)[3]^2 + coef(f_m2)[4]^2)
cat("Estabilidad mitades entrenamiento -> Amplitud M1 (1964-89):", round(amp1, 1),
    "| Amplitud M2 (1989-2014):", round(amp2, 1), "cts/min\n")

# Figura 2 para el informe: ACF de residuos, ACF de residuos^2 y QQ-plot
png("fig2_diagnostico.png", width = 9, height = 3, units = "in", res = 220)
par(mfrow = c(1, 3), mar = c(4, 4, 1.2, 0.4), las = 1, cex = 0.78, bty = "l")
acf(r_arma, lag.max = 25, main = "ACF residuos", xlab = "rezago (bloques)", ylab = "ACF", col = "#2a78d6")
acf(r_arma^2, lag.max = 25, main = "ACF residuos al cuadrado", xlab = "rezago (bloques)", ylab = "ACF (r^2)", col = "#eb6834")
qqnorm(r_arma, main = "QQ-plot residuos", xlab = "cuantiles teóricos", ylab = "cuantiles muestrales", pch = 19, cex = 0.6, col = "#2a78d6")
qqline(r_arma, col = "#52514e", lty = 2)
dev.off()
cat("Figura fig2_diagnostico.png generada.\n")
