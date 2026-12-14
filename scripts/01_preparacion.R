# =============================================================================
# 01_preparacion.R · Lectura y limpieza de la serie diaria; bloques de 27 días
# Entrada : datos/originales/oulu_diario.csv
#           (cosmicrays.oulu.fi, Oulu, 1 day, Corrected, 17-09-1964 a 24-09-2026)
#           datos/originales/SN_d_tot_V2.0.csv
#           (WDC-SILSO, número diario total de manchas solares, V2.0)
# Salida  : datos/procesados/serie.rds (lo usan todos los scripts siguientes)
#           datos/procesados/oulu_bloques27.csv (serie de bloques)
#           informe/tablas/01_*.csv
# =============================================================================
if (!exists("RAIZ")) source(if (file.exists("00_configuracion.R")) "00_configuracion.R"
                            else file.path("scripts", "00_configuracion.R"), encoding = "UTF-8")
titulo("01 · Preparación de los datos")

# ---- 1. Leer la serie diaria -------------------------------------------------
d <- read.csv(ARCHIVO_DIARIO, check.names = FALSE)
d$fecha <- as.Date(substr(d$Timestamp, 1, 10))
y  <- d[["CorrectedCountRate[cts/min]"]]     # variable de análisis
yu <- d[["UncorrectedCountRate[cts/min]"]]
pr <- d[["Pressure[mbar]"]]
L  <- PARAM$largo_bloque
cat("A1. filas:", nrow(d), "| desde", format(min(d$fecha)), "hasta", format(max(d$fecha)), "\n")
cat("    fechas consecutivas:", all(diff(d$fecha) == 1), "| duplicadas:", anyDuplicated(d$fecha) > 0,
    "| NA explícitos:", sum(is.na(y)), "\n")

# ---- 2. Días con valor 0 (falla de registro) -> NA, sin imputar ---------------
z <- which(y <= 0)
cat("A2. días con valor 0 (corregida):", length(z), "\n")
cat("    en esos días, no corregida = 0:", sum(yu[z] <= 0), "| presión = 0:", sum(pr[z] <= 0), "\n")
cat("    días 0 en no corregida o presión fuera de esos días:", sum((yu <= 0 | pr <= 0) & y > 0), "\n")
ceros_por_anno <- as.data.frame(table(anno = format(d$fecha[z], "%Y")), responseName = "dias_cero")
print(ceros_por_anno, row.names = FALSE)
guardar_tabla(ceros_por_anno, "01_dias_cero_por_anno")
y[y <= 0] <- NA

# ---- 3. Días atípicos: desviación respecto de una mediana móvil (z robusto) --
ya <- approx(seq_along(y), y, seq_along(y))$y           # interpolada, solo para la mediana móvil
r  <- y - runmed(ya, PARAM$ventana_diaria)
zr <- r / mad(r, na.rm = TRUE)
ext <- order(-abs(zr))[1:8]
dias_extremos <- data.frame(fecha = d$fecha[ext], tasa = y[ext], z = round(zr[ext], 1))
cat("A3. días más extremos (z robusto vs mediana móvil de", PARAM$ventana_diaria, "días):\n")
print(dias_extremos, row.names = FALSE)
guardar_tabla(dias_extremos, "01_dias_extremos", decimales = 1)
cat("    máx diario:", max(y, na.rm = TRUE), "el", format(d$fecha[which.max(y)]),
    "| mín diario:", min(y, na.rm = TRUE), "el", format(d$fecha[which.min(y)]), "\n")

# ---- 4. Bloques de 27 días consecutivos -----------------------------------------
# Promedio de los días válidos de cada bloque. Los días que sobran al final
# (si el total no es múltiplo de 27) quedan fuera.
n_bl <- nrow(d) %/% L
d$bloque <- (seq_len(nrow(d)) - 1) %/% L + 1
d$bloque[d$bloque > n_bl] <- NA
bl <- data.frame(
  bloque = seq_len(n_bl),
  inicio = as.Date(tapply(d$fecha, d$bloque, min)),
  fin    = as.Date(tapply(d$fecha, d$bloque, max)),
  n_dias = as.vector(tapply(y, d$bloque, function(v) sum(!is.na(v)))),
  tasa   = as.vector(tapply(y, d$bloque, mean, na.rm = TRUE)))
bl$centro <- bl$inicio + (L - 1) / 2
cat("B1. bloques:", n_bl, "| días fuera del último bloque:", nrow(d) - n_bl * L, "\n")

inc <- bl[bl$n_dias < L, ]
cat("    bloques incompletos:", nrow(inc), "| mín días válidos:", min(bl$n_dias),
    "(bloque", bl$bloque[which.min(bl$n_dias)], ")\n")
# Sensibilidad: promedio de días disponibles vs interpolación lineal diaria
bl_interp <- as.vector(tapply(ya, d$bloque, mean))
inc$dif_interpolacion <- (bl_interp - bl$tasa)[inc$bloque]
print(inc[, c("bloque", "inicio", "fin", "n_dias", "tasa", "dif_interpolacion")], row.names = FALSE, digits = 6)
cat("    máx |dif| interpolación - promedio:", round(max(abs(bl_interp - bl$tasa)), 2), "cts/min",
    "| DE de las diferencias entre bloques consecutivos:", round(sd(diff(bl$tasa)), 2), "\n")
guardar_tabla(inc, "01_bloques_incompletos", decimales = 2)

# ---- 5. Partición entrenamiento / validación ---------------------------------
ntr <- floor(PARAM$prop_entrena * n_bl)
x   <- ts(bl$tasa)
xtr <- window(x, end = ntr)
xva <- window(x, start = ntr + 1)
cat("B2. entrenamiento: bloques 1-", ntr, " (", format(bl$inicio[1]), " a ", format(bl$fin[ntr]),
    ") | validación: ", ntr + 1, "-", n_bl, " (", format(bl$inicio[ntr + 1]), " a ", format(bl$fin[n_bl]), ")\n", sep = "")

depuracion <- data.frame(
  paso = c("Días en el archivo", "Días con valor 0 (recodificados NA)", "Días válidos",
           "Bloques de 27 días", "Bloques incompletos", "Bloques de entrenamiento", "Bloques de validación"),
  n = c(nrow(d), length(z), sum(!is.na(y)), n_bl, nrow(inc), ntr, n_bl - ntr))
print(depuracion, row.names = FALSE)
guardar_tabla(depuracion, "01_depuracion")

chk("1 Datos", "días con tasa 0", 42, length(z), 0)
chk("1 Datos", "N bloques", 839, n_bl, 0)
chk("1 Datos", "bloques con días faltantes", 23, nrow(inc), 0)
chk("1 Datos", "mínimo de días válidos", 22, min(bl$n_dias), 0)
chk("1 Datos", "cambio máx. con interpolación", 23.6, max(abs(bl_interp - bl$tasa)), 1)
chk("1 Datos", "n entrenamiento", 671, ntr, 0)
chk("1 Datos", "media entrenamiento", 6143.0, mean(xtr), 1)
chk("1 Datos", "DE entrenamiento", 358.5, sd(xtr), 1)
resumen_chk("1 Datos")

# ---- 6. Manchas solares en los mismos bloques de 27 días ---------------------
# Fuente: WDC-SILSO, Royal Observatory of Belgium, Brussels, DOI: 10.24414/qnza-ac80.
# Sin encabezado, separador ";": año; mes; día; año decimal; número de manchas;
# DE; n.º de observaciones; definitivo (1) / provisorio (0). Faltante = -1.
sm <- utils::read.csv2(ARCHIVO_MANCHAS, header = FALSE, strip.white = TRUE)
sm$fecha <- as.Date(sprintf("%d-%02d-%02d", sm$V1, sm$V2, sm$V3))
sm$ssn <- ifelse(sm$V5 < 0, NA, sm$V5)
# Mismo corte que Oulu: bloque 1 parte el 17-09-1964. Se guardan también bloques
# anteriores (<= 0) para poder promediar hacia atrás desde el comienzo de la serie.
sm$bloque <- as.numeric(sm$fecha - bl$inicio[1]) %/% L + 1
sm <- sm[sm$bloque >= 1 - PARAM$rezago_previo & sm$bloque <= n_bl, ]
manchas <- data.frame(
  bloque      = sort(unique(sm$bloque)),
  ssn         = as.vector(tapply(sm$ssn, sm$bloque, mean, na.rm = TRUE)),
  n_dias      = as.vector(tapply(sm$ssn, sm$bloque, function(v) sum(!is.na(v)))),
  provisorios = as.vector(tapply(sm$V8 == 0, sm$bloque, sum)))
stopifnot(all(manchas$n_dias == L))                        # bloques completos, sin faltantes
bl$ssn <- manchas$ssn[match(bl$bloque, manchas$bloque)]
cat("C1. manchas solares: bloques", min(manchas$bloque), "a", max(manchas$bloque), "(incluye", PARAM$rezago_previo,
    "anteriores a 1964) | días faltantes: 0 | días provisorios:", sum(manchas$provisorios),
    "(desde", format(min(sm$fecha[sm$V8 == 0])), ")\n")
cat("    correlación tasa de Oulu vs manchas del mismo bloque (entrenamiento):",
    round(cor(bl$tasa[1:ntr], bl$ssn[1:ntr]), 3), "\n")

# ---- 7. Guardar ----------------------------------------------------------------
d$tasa <- y
serie <- list(
  diario = d[, c("fecha", "bloque", "tasa")],   # tasa diaria con NA donde había 0
  diario_interp = ya,                           # tasa diaria interpolada (solo auxiliar)
  bloques = bl,
  manchas = manchas,                            # manchas por bloque, desde 40 bloques antes de 1964
  ntr = ntr, x = x, xtr = xtr, xva = xva
)
guardar(serie, "serie")
write.csv(bl, file.path(DIR_PROC, "oulu_bloques27.csv"), row.names = FALSE)
cat("Guardado: datos/procesados/serie.rds y oulu_bloques27.csv (", n_bl, "bloques)\n")
