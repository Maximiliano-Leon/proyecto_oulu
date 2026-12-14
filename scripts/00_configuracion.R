# =============================================================================
# 00_configuracion.R
# Configuración común: paquetes, rutas, parámetros y funciones auxiliares.
# Todos los demás scripts lo cargan al comienzo; no hace falta correrlo aparte.
# =============================================================================

# ---- 1. Paquetes ------------------------------------------------------------
paquetes <- c("forecast", "urca", "tseries", "fracdiff", "lmtest", "fGarch")
faltan <- paquetes[!vapply(paquetes, requireNamespace, logical(1), quietly = TRUE)]
if (length(faltan) > 0) {
  message("Instalando paquetes faltantes: ", paste(faltan, collapse = ", "))
  install.packages(faltan, repos = "https://cloud.r-project.org")
}
suppressPackageStartupMessages({
  library(forecast)   # Arima, auto.arima, tsoutliers, BoxCox, ndiffs
  library(urca)       # ur.df (ADF) y ur.kpss (KPSS)
})
# tseries, fracdiff, lmtest y fGarch se llaman con el prefijo paquete:: o se cargan en el script que los usa.

# ---- 2. Rutas ---------------------------------------------------------------
# La carpeta raíz es "proyecto_oulu". Se detecta sola si se abre el archivo
# proyecto_oulu.Rproj o si el directorio de trabajo es la raíz, "scripts" o "scripts/extras".
encontrar_raiz <- function() {
  candidatos <- c(getwd(), dirname(getwd()), dirname(dirname(getwd())))
  if (requireNamespace("rstudioapi", quietly = TRUE)) {
    ruta_script <- tryCatch(rstudioapi::getSourceEditorContext()$path,
                            error = function(e) "")
    if (length(ruta_script) == 1 && nzchar(ruta_script)) {
      candidatos <- c(candidatos, dirname(dirname(ruta_script)), dirname(dirname(dirname(ruta_script))))
    }
  }
  for (d in candidatos) {
    if (file.exists(file.path(d, "datos", "originales", "oulu_diario.csv"))) {
      return(normalizePath(d))
    }
  }
  stop("No encuentro 'datos/originales/oulu_diario.csv'. Abre 'proyecto_oulu.Rproj' ",
       "o fija el directorio de trabajo en la carpeta 'proyecto_oulu'.")
}
RAIZ <- encontrar_raiz()
ruta <- function(...) file.path(RAIZ, ...)

ARCHIVO_DIARIO  <- ruta("datos", "originales", "oulu_diario.csv")
ARCHIVO_MANCHAS <- ruta("datos", "originales", "SN_d_tot_V2.0.csv")   # SILSO, número diario de manchas (V2.0)
DIR_PROC <- ruta("datos", "procesados")   # resultados intermedios (.rds y bloques en .csv)
DIR_FIG  <- ruta("informe", "figuras")    # figuras para el informe (.png)
DIR_TAB  <- ruta("informe", "tablas")     # tablas para el informe (.csv)
for (d in c(DIR_PROC, DIR_FIG, DIR_TAB)) dir.create(d, recursive = TRUE, showWarnings = FALSE)

# ---- 3. Semilla y parámetros (todas las decisiones están aquí) --------------
SEMILLA <- 2026

PARAM <- list(
  # Preparación
  largo_bloque     = 27,     # días por bloque (rotación solar)
  prop_entrena     = 0.80,   # partición entrenamiento / validación (80/20, respeta el orden)
  ventana_diaria   = 27,     # mediana móvil (días) para detectar días atípicos
  # Exploratorio
  ventana_suave    = 13,     # mediana / media móvil de ~1 año (13 bloques)
  ventana_extremos = 60,     # bloques a cada lado para buscar máximos y mínimos locales
  z_atipico        = 3.5,    # |z robusto| desde el que un bloque se marca como atípico
  lag_acf          = 300,    # rezagos de la ACF
  lag_pacf         = 40,     # rezagos de la PACF
  grilla_P         = seq(60, 400, by = 0.1),  # períodos (bloques) del periodograma en grilla fina
  # Ciclos
  ventana_nivel    = 149,    # nivel local: media móvil de un ciclo completo (bloques)
  ventana_espectro = 297,    # periodograma por ventanas: 297 bloques = 22 años
  paso_espectro    = 13,
  # Estacionariedad
  lags_adf         = 20,     # rezagos máximos de ADF (se eligen por AIC)
  # Modelo preliminar
  P_inicial        = 148,    # período inicial del ciclo (bloques) para nls
  T_intervencion   = 362,    # bloque de la intervención de cambio temporal (junio 1991)
  grilla_delta     = c(0.3, 0.5, 0.7, 0.9),
  lag_ljung        = 20,
  # Modelos finales
  T_intervencion2  = 530,    # segunda intervención TC (tormentas de octubre-noviembre de 2003)
  rezago_previo    = 40,     # bloques de manchas anteriores a 1964 que se guardan (para promedios hacia atrás)
  ventanas_manchas = c(1, 3, 6, 13, 27),  # promedios de manchas de los últimos m bloques (incluido el actual)
  # Validación
  horizontes_backtest = c(1, 3, 6, 13, 27),  # bloques: 1 mes, 3 meses, ~6 meses, 1 año, 2 años
  rango_lb         = 3:36,   # rezagos en que se revisa Ljung-Box
  # Simulaciones
  rapido           = FALSE,  # TRUE: menos réplicas (para probar; los valores simulados cambian)
  n_sim_criticos   = 2000,   # críticos simulados de ADF y KPSS para los residuos armónicos
  n_sim_tramos     = 5000,   # razón DE total / DE por tramo bajo una caminata aleatoria
  n_sim_memoria    = 100     # AR(1) simulados para el variance plot y R/S
)
n_sim <- function(n) if (isTRUE(PARAM$rapido)) max(20, n %/% 10) else n

DIAS_ANNO <- 365.25
bloques_a_annos <- function(b) b * PARAM$largo_bloque / DIAS_ANNO

# Colores de las figuras
azul <- "#2a78d6"; naranjo <- "#eb6834"; aqua <- "#1baf7a"; gris <- "#52514e"; grisc <- "grey88"

# ---- 4. Funciones auxiliares -----------------------------------------------
guardar <- function(objeto, nombre) saveRDS(objeto, file.path(DIR_PROC, paste0(nombre, ".rds")))
cargar  <- function(nombre) readRDS(file.path(DIR_PROC, paste0(nombre, ".rds")))
existe  <- function(nombre) file.exists(file.path(DIR_PROC, paste0(nombre, ".rds")))

# Tablas en formato de Excel en español (separador ";" y coma decimal)
guardar_tabla <- function(x, nombre, decimales = 3) {
  x <- as.data.frame(x)
  num <- vapply(x, is.numeric, logical(1))
  x[num] <- lapply(x[num], round, digits = decimales)
  archivo <- file.path(DIR_TAB, paste0(nombre, ".csv"))
  utils::write.csv2(x, archivo, row.names = FALSE, fileEncoding = "UTF-8")
  invisible(archivo)
}

# Figuras PNG con el estilo común del informe (coma decimal, ejes en "L").
# Uso: guardar_figura("nombre", { codigo del gráfico }, ancho, alto)
guardar_figura <- function(nombre, codigo, ancho = 7.2, alto = 3.4) {
  archivo <- file.path(DIR_FIG, paste0(nombre, ".png"))
  grDevices::png(archivo, width = ancho, height = alto, units = "in", res = 220)
  op <- options(OutDec = ",")
  on.exit({ grDevices::dev.off(); options(op) })
  par(las = 1, cex = 0.8, bty = "l", mgp = c(2.4, 0.6, 0), tcl = -0.3)
  codigo
  invisible(archivo)
}

# Fecha -> año fraccionario
anno_frac <- function(fecha) as.numeric(format(fecha, "%Y")) + (as.numeric(format(fecha, "%j")) - 0.5) / DIAS_ANNO

# Máximos o mínimos locales de v en una ventana de +-w (devuelve índices)
extremos_locales <- function(v, fun, w) which(sapply(seq_along(v), function(i) {
  if (is.na(v[i])) return(FALSE)
  j <- max(1, i - w):min(length(v), i + w)
  v[i] == fun(v[j], na.rm = TRUE)
}))

# Periodograma en una grilla de frecuencias f (ciclos por bloque), serie centrada
periodograma_grilla <- function(v, f) {
  v <- v - mean(v); tt <- seq_along(v)
  sapply(f, function(fr) (sum(v * cos(2 * pi * fr * tt))^2 + sum(v * sin(2 * pi * fr * tt))^2) / length(v))
}

# Asimetría y curtosis (curtosis sin restar 3: igual que moments::kurtosis; normal = 3)
asimetria <- function(x) { x <- x - mean(x); mean(x^3) / mean(x^2)^1.5 }
curtosis  <- function(x) { x <- x - mean(x); mean(x^4) / mean(x^2)^2 }

# ---- 5. Verificación contra el informe del hito 2 --------------------------
# chk() registra cada cifra del informe junto al valor que calcula el script.
# 00_ejecutar_todo.R guarda la tabla en informe/tablas/00_verificacion_hito2.csv.
VERIF <- data.frame(seccion = character(), cifra = character(), informe = numeric(),
                    script = numeric(), coincide = logical())
chk <- function(seccion, cifra, informe, valor, dig = 1, tol = 0) {
  valor <- as.numeric(valor)[1]
  v <- round(valor, dig)
  ok <- if (tol > 0) abs(valor - informe) <= tol else isTRUE(all.equal(v, as.numeric(informe), tolerance = 1e-9))
  fila <- data.frame(seccion = seccion, cifra = cifra, informe = informe, script = v, coincide = ok)
  VERIF <<- rbind(VERIF[!(VERIF$seccion == seccion & VERIF$cifra == cifra), , drop = FALSE], fila)
  invisible(v)
}
resumen_chk <- function(secciones) {
  v <- VERIF[VERIF$seccion %in% secciones, ]
  cat(sprintf("Verificación con el informe del hito 2: coinciden %d de %d cifras.\n", sum(v$coincide), nrow(v)))
  if (any(!v$coincide)) print(v[!v$coincide, ], row.names = FALSE)
}

titulo <- function(texto) cat("\n", strrep("=", 70), "\n ", texto, "\n", strrep("=", 70), "\n", sep = "")
