# =============================================================================
# 00_ejecutar_todo.R · Corre el análisis completo en orden
#
# Cómo usarlo:
#   1. Abrir "proyecto_oulu.Rproj" (en la carpeta "proyecto_oulu") con RStudio.
#   2. Abrir este archivo y presionar "Source" (o correr source("scripts/00_ejecutar_todo.R")).
# Los paquetes que falten se instalan solos. Cada script también se puede correr
# por separado, en orden, porque guarda sus resultados en datos/procesados/.
# =============================================================================
# Las variables de este archivo empiezan con "." para que los scripts no las pisen.
.inicio <- Sys.time()
.base <- if (file.exists("01_preparacion.R")) "." else "scripts"

.scripts <- c("00_configuracion.R",
             "01_preparacion.R",        # serie diaria: limpieza y bloques de 27 días
             "02_exploratorio.R",       # descripción, atípicos, ACF/PACF, periodograma, varianza
             "03_ciclos.R",             # duración de los ciclos y manchas solares
             "04_estacionariedad.R",    # ADF, KPSS, determinista vs estocástica
             "05_modelo_preliminar.R",  # regresión armónica + intervención + ARMA, diagnóstico
             "06_modelos_finales.R",    # competidores: armónico, GARCH, ARIMA, manchas solares
             "07_validacion.R",         # origen fijo y back test de origen móvil
             "08_figuras_poster.R")     # figuras del póster (poster/figuras)

for (.s in .scripts) {
  .t0 <- Sys.time()
  source(file.path(.base, .s), encoding = "UTF-8")
  cat(sprintf("\n[%s listo en %.1f min]\n", .s, as.numeric(difftime(Sys.time(), .t0, units = "mins"))))
}

titulo("Verificación con el informe del hito 2")
utils::write.csv2(VERIF, file.path(DIR_TAB, "00_verificacion_hito2.csv"), row.names = FALSE, fileEncoding = "UTF-8")
resumen_chk(unique(VERIF$seccion))
cat("Tabla completa en informe/tablas/00_verificacion_hito2.csv\n")

writeLines(capture.output(sessionInfo()), file.path(RAIZ, "informe", "sessionInfo.txt"))
cat(sprintf("\nAnálisis completo en %.1f minutos. Tablas en informe/tablas y figuras en informe/figuras.\n",
            as.numeric(difftime(Sys.time(), .inicio, units = "mins"))))
