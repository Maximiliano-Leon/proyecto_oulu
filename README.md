# Rayos cósmicos de Oulu y ciclo solar

Proyecto de **Series de Tiempo (EYP3907 / EYP290i, PUC Chile, 2026-2)**.
Integrantes: Cristóbal Honorato, Maximiliano León, Benjamín Mondaca y Diego Rodríguez.

**Pregunta:** ¿cuánto de la variación de los rayos cósmicos explica el ciclo solar, y hasta qué horizonte se puede pronosticar?

**Modelo final A′:** armónico de período fijo ($\hat P$ = 10,96 años) + intervenciones de cambio temporal en 1991 y 2003 + errores ARMA(1,1)-GARCH(1,1) con innovaciones *t*. Se compara en validación (20 % final, 168 bloques) con el modelo sin GARCH (A), un ARIMA(0,1,2) sin ciclo (B), regresiones sobre manchas solares (C y C′) y el pronóstico ingenuo.

## Cómo reproducir

1. Abrir `proyecto_oulu.Rproj` en RStudio.
2. Abrir `scripts/00_ejecutar_todo.R` y presionar **Source**.

Corre todo en unos 3 minutos e instala los paquetes que falten (`forecast`, `urca`, `tseries`, `fracdiff`, `lmtest`, `fGarch`). Las tablas quedan en `informe/tablas/` (CSV con `;` y coma decimal) y las figuras en `informe/figuras/`. Al final verifica las cifras del informe del Hito 2.

El detalle de cada script y de cada decisión está en [`bitacora.md`](bitacora.md).

## Estructura

```
datos/originales/    datos tal como se descargaron (no se modifican)
datos/procesados/    serie en bloques de 27 días (los .rds los crean los scripts)
scripts/             00_configuracion.R ... 08_figuras_poster.R, en orden
informe/tablas/      tablas que generan los scripts
informe/figuras/     figuras que generan los scripts
informe/hito2/       informe del Hito 2 (main.tex) y hito2_reproducible.Rmd
poster/              póster en A0 (poster.tex, poster.pdf) y declaración de uso de IA
archivo/             código de hitos anteriores, solo como respaldo
```

## Datos y fuentes

- **Oulu Neutron Monitor**, tasa diaria corregida por presión y eficiencia, 17-09-1964 a 24-09-2026. Sodankylä Geophysical Observatory, University of Oulu, <https://cosmicrays.oulu.fi/> (*Oulu, 1 day, Corrected*, CSV).
- **Número diario de manchas solares** V2.0. *Source: WDC-SILSO, Royal Observatory of Belgium, Brussels*, DOI: [10.24414/qnza-ac80](https://doi.org/10.24414/qnza-ac80). Los valores desde el 1-jul-2026 son provisorios.

Los datos pertenecen a sus fuentes; se incluyen solo para que el análisis sea reproducible y deben citarse como arriba.

## Referencia

Palma, W. (2016). *Time Series Analysis*. John Wiley & Sons.
