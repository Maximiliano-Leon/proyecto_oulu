# =============================================================================
# 04_estacionariedad.R · Raíz unitaria, estacionariedad y tipo de tendencia
# Entrada : datos/procesados/serie.rds (solo entrenamiento)
# Salida  : datos/procesados/estacionariedad.rds · informe/tablas/04_*.csv
# Tarda 1-2 minutos por las simulaciones (PARAM$rapido = TRUE para probar).
# =============================================================================
if (!exists("RAIZ")) source(if (file.exists("00_configuracion.R")) "00_configuracion.R"
                            else file.path("scripts", "00_configuracion.R"), encoding = "UTF-8")
titulo("04 · Estacionariedad y tendencia")

serie <- cargar("serie")
ntr <- serie$ntr
xtr <- ts(as.numeric(serie$xtr))
ttr <- 1:ntr
bl  <- serie$bloques
lags <- PARAM$lags_adf; P0 <- PARAM$P_inicial

# ---- 1. Pruebas de raíz unitaria (ADF) y estacionariedad (KPSS): Tabla 1 -----
adf  <- function(z, type, sel = "AIC") ur.df(z, type = type, lags = lags, selectlags = sel)
kpss <- function(z, type) ur.kpss(z, type = type, lags = "short")

# (i) Serie en niveles
adf_drift <- adf(xtr, "drift"); adf_trend <- adf(xtr, "trend")
kpss_mu   <- kpss(xtr, "mu");   kpss_tau  <- kpss(xtr, "tau")
nd <- c(kpss = ndiffs(xtr, test = "kpss"), adf = ndiffs(xtr, test = "adf"), pp = ndiffs(xtr, test = "pp"))
cat("ndiffs en niveles (kpss / adf / pp):", nd, "\n")

# (ii) Residuos de la regresión armónica preliminar: y - (constante + tendencia + armónico de P0), por MCO
Zh <- cbind(1, ttr, cos(2 * pi * ttr / P0), sin(2 * pi * ttr / P0))
res_harm <- resid(lm(xtr ~ Zh - 1))
adf_res  <- adf(res_harm, "none"); kpss_res <- kpss(res_harm, "mu")
cat("ndiffs residuos armónicos (kpss / adf / pp):", ndiffs(res_harm, test = "kpss"), ndiffs(res_harm, test = "adf"),
    ndiffs(res_harm, test = "pp"), "\n")

# (iii) Primera diferencia (1 - B) y_t
dx <- diff(xtr)
adf_dx <- adf(dx, "none"); kpss_dx <- kpss(dx, "mu")
p_deriva <- t.test(dx)$p.value
cat("Prueba t de media cero (deriva) en la diferencia: p =", round(p_deriva, 4), "\n")

# ---- 2. Valores críticos simulados para los residuos armónicos (fila ii) ------
# Los críticos tabulados de ADF y KPSS no sirven para residuos de una regresión:
# a cada serie simulada se le quita lo mismo que a la real (constante, tendencia y
# armónico de P0). Caminata aleatoria bajo H0 del ADF; ruido blanco bajo H0 del KPSS.
nrep <- n_sim(PARAM$n_sim_criticos)
H <- diag(ntr) - Zh %*% solve(crossprod(Zh), t(Zh))      # proyector a los residuos de MCO
set.seed(SEMILLA)
adf_aic <- replicate(nrep, ur.df(as.vector(H %*% cumsum(rnorm(ntr))), type = "none", lags = lags, selectlags = "AIC")@teststat[1])
adf_bic <- replicate(nrep, ur.df(as.vector(H %*% cumsum(rnorm(ntr))), type = "none", lags = lags, selectlags = "BIC")@teststat[1])
kps_sim <- replicate(nrep, ur.kpss(as.vector(H %*% rnorm(ntr)), type = "mu", lags = "short")@teststat)
adf_res_bic <- adf(res_harm, "none", "BIC")
crit <- data.frame(
  prueba = c("ADF (rezagos por AIC)", "ADF (rezagos por BIC)", "KPSS mu"),
  estadistico = c(adf_res@teststat[1], adf_res_bic@teststat[1], kpss_res@teststat),
  critico_simulado_5 = c(quantile(adf_aic, 0.05), quantile(adf_bic, 0.05), quantile(kps_sim, 0.95)),
  p_simulado = c(mean(adf_aic <= adf_res@teststat[1]), mean(adf_bic <= adf_res_bic@teststat[1]),
                 mean(kps_sim >= kpss_res@teststat)),
  replicas = nrep)
cat("Críticos simulados para los residuos armónicos (", nrep, "réplicas):\n"); print(crit, digits = 4, row.names = FALSE)
guardar_tabla(crit, "04_tabla_criticos_simulados", decimales = 4)

# ---- 3. Tabla 1 ------------------------------------------------------------------
fila <- function(serie_eval, prueba, obj, critico = NULL) {
  es_adf <- is(obj, "ur.df")
  cv <- if (!is.null(critico)) critico else if (es_adf) obj@cval[1, 2] else obj@cval[2]
  data.frame(serie = serie_eval, prueba = prueba, estadistico = obj@teststat[1], critico_5 = cv,
             tipo_critico = if (is.null(critico)) "tabulado" else "simulado",
             rezagos = if (es_adf) obj@lags else obj@lag)
}
tab_estac <- rbind(
  fila("(i) niveles", "ADF constante", adf_drift),
  fila("(i) niveles", "ADF tendencia", adf_trend),
  fila("(i) niveles", "KPSS mu", kpss_mu),
  fila("(i) niveles", "KPSS tau", kpss_tau),
  fila("(ii) residuos armónicos", "ADF sin constante", adf_res, crit$critico_simulado_5[1]),
  fila("(ii) residuos armónicos", "KPSS mu", kpss_res, crit$critico_simulado_5[3]),
  fila("(iii) primera diferencia", "ADF sin constante", adf_dx),
  fila("(iii) primera diferencia", "KPSS mu", kpss_dx))
# ADF rechaza H0 (raíz unitaria) si estadístico < crítico; KPSS rechaza H0 (estacionaria) si estadístico > crítico
tab_estac$rechaza_H0 <- ifelse(grepl("ADF", tab_estac$prueba),
                               tab_estac$estadistico < tab_estac$critico_5,
                               tab_estac$estadistico > tab_estac$critico_5)
print(tab_estac, digits = 4, row.names = FALSE)
guardar_tabla(tab_estac, "04_tabla_estacionariedad")

chk("Tabla 1", "ADF const. niveles", -2.643, adf_drift@teststat[1], 3)
chk("Tabla 1", "ADF tend. niveles", -2.809, adf_trend@teststat[1], 3)
chk("Tabla 1", "KPSS mu niveles", 0.851, kpss_mu@teststat, 3)
chk("Tabla 1", "KPSS tau niveles", 0.460, kpss_tau@teststat, 3)
chk("Tabla 1", "ADF residuos armónicos", -3.464, adf_res@teststat[1], 3)
chk("Tabla 1", "KPSS residuos armónicos", 0.995, kpss_res@teststat, 3)
chk("Tabla 1", "ADF diferencia", -14.272, adf_dx@teststat[1], 3)
chk("Tabla 1", "KPSS diferencia", 0.052, kpss_dx@teststat, 3)
chk("Tabla 1", "crítico simulado ADF (ii)", -3.49, crit$critico_simulado_5[1], 2)
chk("Tabla 1", "crítico simulado KPSS (ii)", 0.145, crit$critico_simulado_5[3], 3)
chk("4 Estacionariedad", "p ADF residuos (AIC), informe redondea 0.0525", 0.053, crit$p_simulado[1], 4, tol = 0.0006)
chk("4 Estacionariedad", "p ADF residuos (BIC)", 0.010, crit$p_simulado[2], 3)
chk("4 Estacionariedad", "ndiffs KPSS", 1, nd["kpss"], 0)
chk("4 Estacionariedad", "ndiffs ADF", 0, nd["adf"], 0)
chk("4 Estacionariedad", "ndiffs PP", 0, nd["pp"], 0)
chk("4 Estacionariedad", "p prueba t de deriva", 0.885, p_deriva, 3)

# ---- 4. ¿Tendencia determinista o estocástica? ------------------------------------
# (a) DE por tramos de 135 bloques (~10 años). En una caminata aleatoria la DE total
#     es mucho mayor que la DE dentro de cada tramo; se compara con 5000 caminatas.
tramos <- cut(ttr, c(0, 135, 270, 405, 540, ntr))
de_tramo <- tapply(xtr, tramos, sd)
razon <- sd(xtr) / mean(de_tramo)
set.seed(SEMILLA)
r_rw <- replicate(n_sim(PARAM$n_sim_tramos), { w <- cumsum(rnorm(ntr)); sd(w) / mean(tapply(w, tramos, sd)) })
cat("DE por tramos de ~10 años:", round(de_tramo, 1), "\n")
cat("Razón DE total / DE media por tramo: datos =", round(razon, 2), "| mediana en caminatas =", round(median(r_rw), 2),
    "| P(caminata <= datos) =", round(mean(r_rw <= razon), 4), "\n")
chk("4 Estacionariedad", "DE mínima por tramo", 232.0, min(de_tramo), 1)
chk("4 Estacionariedad", "DE máxima por tramo", 399.5, max(de_tramo), 1)

# (b) Sobrediferenciación de los residuos armónicos (Palma sec. 1.5 / Clase 05)
razon_var <- var(diff(res_harm)) / var(res_harm)
r1_diff   <- acf(diff(res_harm), lag.max = 1, plot = FALSE)$acf[2]
arima_sob <- Arima(res_harm, order = c(1, 1, 1))
ma1 <- coef(arima_sob)["ma1"]; ma1_ee <- sqrt(arima_sob$var.coef["ma1", "ma1"])
cat("Sobrediferenciación de los residuos armónicos:\n")
cat("  Var(diff(res)) / Var(res) [cerca de 2 indica sobrediferenciación]:", round(razon_var, 3), "\n")
cat("  ACF rezago 1 de diff(res) [cerca de -0.5 indica sobrediferenciación]:", round(r1_diff, 3), "\n")
cat("  MA(1) en ARIMA(1,1,1) sobre los residuos:", round(ma1, 3), "(EE", round(ma1_ee, 3), ")\n")
chk("4 Estacionariedad", "theta ARIMA(1,1,1) residuos", -0.852, ma1, 3)
chk("4 Estacionariedad", "EE theta ARIMA(1,1,1)", 0.061, ma1_ee, 3)

# (c) La tasa vuelve a niveles parecidos en cada mínimo solar, y los ciclos no tienen
#     un largo fijo (por eso no se usa diferenciación estacional): máximos locales de
#     la media móvil de 13 bloques, su nivel y su separación.
mm13 <- as.numeric(stats::filter(xtr, rep(1 / 13, 13), sides = 2))
k <- extremos_locales(mm13, max, 50)
picos <- data.frame(bloque = k, centro = bl$centro[k], media_movil = round(mm13[k], 1))
print(picos, row.names = FALSE)
sep <- diff(picos$bloque)
cat("Separación entre máximos:", min(sep), "a", max(sep), "bloques =",
    round(bloques_a_annos(min(sep)), 1), "a", round(bloques_a_annos(max(sep)), 1), "años\n")
guardar_tabla(picos, "04_tabla_maximos_media_movil", decimales = 1)
chk("4 Estacionariedad", "nivel mín. de los máximos (media móvil)", 6460, min(picos$media_movil), 0)
chk("4 Estacionariedad", "nivel máx. de los máximos (media móvil)", 6815, max(picos$media_movil), 0)
chk("4 Estacionariedad", "separación mínima (bloques)", 136, min(sep), 0)
chk("4 Estacionariedad", "separación máxima (bloques)", 164, max(sep), 0)

guardar_tabla(data.frame(
  indicador = c(paste("DE tramo", seq_along(de_tramo)), "razón DE total / DE por tramo",
                "mediana de la razón en caminatas", "P(caminata <= datos)",
                "Var(diff(res))/Var(res)", "ACF(1) de diff(res)", "MA(1) de ARIMA(1,1,1) en residuos",
                "EE del MA(1)", "p prueba t deriva"),
  valor = c(as.numeric(de_tramo), razon, median(r_rw), mean(r_rw <= razon), razon_var, r1_diff, ma1, ma1_ee, p_deriva)),
  "04_tabla_determinista_vs_estocastica", decimales = 4)

guardar(list(res_harm = res_harm, tabla = tab_estac, criticos = crit, picos = picos), "estacionariedad")
resumen_chk(c("Tabla 1", "4 Estacionariedad"))
