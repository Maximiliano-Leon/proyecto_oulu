# EYP3907 - Proyecto Oulu - Hito 2, Paso 2: Estacionariedad y tendencia
suppressPackageStartupMessages({
  library(urca)
  library(tseries)
  library(forecast)
})

# Cargar serie de 839 bloques y recortar estrictamente a entrenamiento (1 a 671)
bl <- read.csv("oulu_bloques27.csv")[1:839, ]
ntr <- 671
xtr <- ts(bl$tasa[1:ntr])
ttr <- 1:ntr

cat("================ 1. PRUEBAS DE RAIZ UNITARIA Y ESTACIONARIEDAD ================\n")

# A. Serie en niveles (xtr)
adf_drift <- ur.df(xtr, type = "drift", lags = 20, selectlags = "AIC")
adf_trend <- ur.df(xtr, type = "trend", lags = 20, selectlags = "AIC")
kpss_mu   <- ur.kpss(xtr, type = "mu", lags = "short")
kpss_tau  <- ur.kpss(xtr, type = "tau", lags = "short")

cat("--- A. Serie en niveles ---\n")
cat("ADF (drift) stat:", round(adf_drift@teststat[1], 3), "| vc 5%:", adf_drift@cval[1, 2], "| lags:", adf_drift@lags, "\n")
cat("ADF (trend) stat:", round(adf_trend@teststat[1], 3), "| vc 5%:", adf_trend@cval[1, 2], "| lags:", adf_trend@lags, "\n")
cat("KPSS (mu)   stat:", round(kpss_mu@teststat, 3),   "| vc 5%:", kpss_mu@cval[2], "\n")
cat("KPSS (tau)  stat:", round(kpss_tau@teststat, 3),  "| vc 5%:", kpss_tau@cval[2], "\n")
cat("ndiffs (kpss / adf / pp):", ndiffs(xtr, test = "kpss"), ndiffs(xtr, test = "adf"), ndiffs(xtr, test = "pp"), "\n\n")

# B. Residuos de regresion armonica preliminar (P = 148)
fit_harm <- lm(xtr ~ ttr + cos(2 * pi * ttr / 148) + sin(2 * pi * ttr / 148))
res_harm <- resid(fit_harm)

adf_res  <- ur.df(res_harm, type = "none", lags = 20, selectlags = "AIC")

kpss_res <- ur.kpss(res_harm, type = "mu", lags = "short")

cat("--- B. Residuos regresion armonica (P = 148) ---\n")
cat("ADF (none)  stat:", round(adf_res@teststat[1], 3),  "| vc 5%:", adf_res@cval[1, 2], "| lags:", adf_res@lags, "\n")
cat("KPSS (mu)   stat:", round(kpss_res@teststat, 3),  "| vc 5%:", kpss_res@cval[2], "\n")
cat("ndiffs residuos (kpss / adf / pp):", ndiffs(res_harm, test = "kpss"), ndiffs(res_harm, test = "adf"), ndiffs(res_harm, test = "pp"), "\n\n")

# C. Serie diferenciada (1 - B)y_t
dx <- diff(xtr)
adf_dx  <- ur.df(dx, type = "none", lags = 20, selectlags = "AIC")
kpss_dx <- ur.kpss(dx, type = "mu", lags = "short")

cat("--- C. Serie diferenciada (1 - B)y_t ---\n")
cat("ADF (none)  stat:", round(adf_dx@teststat[1], 3), "| vc 5%:", adf_dx@cval[1, 2], "| lags:", adf_dx@lags, "\n")
cat("KPSS (mu)   stat:", round(kpss_dx@teststat, 3), "| vc 5%:", kpss_dx@cval[2], "\n")
cat("Prueba t media cero (deriva) en diff(xtr): p-valor =", round(t.test(dx)$p.value, 4), "\n\n")

cat("================ 2. ARGUMENTOS DETERMINISTA VS ESTOCASTICA ================\n")

# 1. Varianza por decada en entrenamiento (si es I(1), la varianza crece con t)
decadas <- cut(1:ntr, breaks = seq(0, 680, by = 135), labels = c("64-74", "74-84", "84-94", "94-04", "04-14"))
cat("DE por bloques de ~10 annos:", round(tapply(xtr, decadas, sd), 1), "\n")

# 2. Chequeo de sobrediferenciacion sobre los residuos armonicos (Palma sec. 1.5 / Clase 05)
razon_var <- var(diff(res_harm)) / var(res_harm)
r1_diff   <- acf(diff(res_harm), lag.max = 1, plot = FALSE)$acf[2]
arima_sob <- Arima(res_harm, order = c(1, 1, 1))
cat("Sobrediferenciacion residuos armonicos:\n")
cat("  Var(diff(res)) / Var(res) [cerca de 2 indica sobredif]:", round(razon_var, 3), "\n")
cat("  ACF rezago 1 de diff(res) [cerca de -0.5 indica sobredif]:", round(r1_diff, 3), "\n")
cat("  Coeficiente MA(1) en ARIMA(1,1,1) sobre residuos:", round(coef(arima_sob)["ma1"], 3), "\n")
