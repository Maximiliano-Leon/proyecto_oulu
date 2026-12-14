# Oulu Cosmic Rays and the Solar Cycle: Time Series Modeling

**English** · [Español](#es)

Group project for EYP3907 / EYP290i Time Series, Pontificia Universidad Católica de Chile, second semester 2026. The final deliverable is a poster (`poster/poster.pdf`, in Spanish).

**Team:** Cristóbal Honorato, Maximiliano León, Benjamín Mondaca and Diego Rodríguez.

When the Sun is active, its magnetic field deflects galactic cosmic rays, so the rate measured on Earth drops. The project asks **how much of the variation in cosmic rays the solar cycle explains, and how far ahead the rate can be forecast**, using 62 years of data from the Oulu neutron monitor (Finland).

## Key findings

- **The Sun explains between half and three quarters of the variation.** A fixed 10.96-year cycle explains 50% of the training variance; observed sunspot numbers explain 76%, because real cycles last 9 to 14 years and a fixed period drifts out of phase.
- **The final model beats every genuine forecast.** Model A′ (harmonic cycle + interventions for the 1991 and 2003 solar storms + ARMA(1,1)-GARCH(1,1) errors with *t* innovations) has the lowest error of all models that use no future information, at every horizon from one month to two years.
- **One month ahead, nothing beats the naive forecast; two years ahead, A′ cuts the error by 44%.** At 27 days every model has an RMSE of 56–59 counts/min (under 1% of the rate). At two years, A′ has an RMSE of 215 versus 384 for "same as the last block".
- **Volatility follows the Sun.** The conditional standard deviation is 1.5 times larger when the Sun is active (95 vs. 62 counts/min), so A′'s one-month intervals adapt to the phase of the cycle: they cover 96% of the cases with an active Sun and 98% with a quiet Sun.

![Forecast error by horizon and one-month 95% intervals in validation](poster/figuras/p5_pronostico.png)

## Data

- **Oulu Neutron Monitor**, daily pressure- and efficiency-corrected count rate, 17 September 1964 to 24 September 2026. Sodankylä Geophysical Observatory, University of Oulu, <https://cosmicrays.oulu.fi/> (*Oulu, 1 day, Corrected*, CSV). 42 days without data are treated as missing.
- **Daily sunspot number** V2.0. *Source: WDC-SILSO, Royal Observatory of Belgium, Brussels*, DOI: [10.24414/qnza-ac80](https://doi.org/10.24414/qnza-ac80). Values from 1 July 2026 onward are provisional.
- The daily series is averaged into **839 blocks of 27 days** (one solar rotation). The first 80% (671 blocks, 1964–2014) is used for fitting and the last 20% (168 blocks, 2014–2026) for validation.

The data belong to their sources; they are included only to make the analysis reproducible and should be cited as above.

## Model and validation

**Final model A′.** Mean: a harmonic of fixed period (P̂ = 10.96 years, amplitude ±344 counts/min, ±5.6% of the level) plus temporary-change interventions for the Forbush decreases of June 1991 (−11.8%) and October 2003 (−8.9%). Errors: ARMA(1,1) with φ = 0.974 (a deviation loses half its effect in about 23 months) and GARCH(1,1) volatility with Student-*t* innovations (ν = 4.4). ADF and KPSS disagreed, so the decision to keep a deterministic cycle without differencing was based on the stable spread over time and on the overdifferencing that the first difference produced (MA(1) = −0.85).

**Competitors.** A (A′ without GARCH), B (ARIMA(0,1,2) with no cycle), C (regression on sunspots observed in the same period, an explanatory model that cannot forecast), C′ (sunspots lagged by the forecast horizon, a genuine forecast) and the naive forecast.

All parameters are estimated on the training set only. Fixed origin (168 blocks ahead), in counts/min:

| Model | RMSE | MAE | MAPE | 95% coverage |
|---|---|---|---|---|
| A: harmonic + ARMA | 244 | 205 | 3.2% | 96% |
| **A′: A + GARCH-t (final)** | **228** | **187** | **2.9%** | 100% |
| B: ARIMA with no cycle | 419 | 369 | 5.8% | 100% |
| C: sunspots, same period (not a forecast) | 178 | 153 | 2.4% | 96% |
| Naive (last block) | 416 | 367 | 5.8% | 100% |

Rolling origin (RMSE in counts/min, forecasting 1 to 27 blocks from each validation block):

| Horizon | A′ | C′ (lagged sunspots) | B | Naive |
|---|---|---|---|---|
| 1 month | 57 | 58 | 59 | 59 |
| 6 months | 116 | 129 | 143 | 142 |
| 1 year | 152 | 187 | 218 | 217 |
| 2 years | 215 | 336 | 386 | 384 |

**Limitations.** The fixed period drifts out of phase in long or short cycles; volatility persistence is α₁ + β₁ = 1.01, so intervals beyond about six months are too wide to be useful (hence A′'s 100% coverage at the fixed origin); extreme drops are more frequent than rises, while the *t* distribution is symmetric; and the model is estimated in two stages.

## How to run

1. Open `proyecto_oulu.Rproj` in RStudio.
2. Open `scripts/00_ejecutar_todo.R` and click **Source**.

It runs in about 3 minutes and installs any missing packages (`forecast`, `urca`, `tseries`, `fracdiff`, `lmtest`, `fGarch`). Tables are written to `informe/tablas/` (CSV with `;` separators and decimal commas) and figures to `informe/figuras/`. At the end, the script checks the figures reported in the Hito 2 report: 104 of 106 match, and `bitacora.md` explains the other two.

Each script and each decision is documented in [`bitacora.md`](bitacora.md) (in Spanish).

## Files

```
datos/originales/    data as downloaded (never modified)
datos/procesados/    series in 27-day blocks (the .rds files are created by the scripts)
scripts/             00_configuracion.R ... 08_figuras_poster.R, in order
informe/tablas/      tables produced by the scripts
informe/figuras/     figures produced by the scripts
informe/hito2/       Hito 2 report (main.tex) and hito2_reproducible.Rmd
poster/              A0 poster (poster.tex, poster.pdf) and AI use statement
archivo/             code from earlier milestones, kept only as a backup
bitacora.md          project log: decisions, checks and results
```

## AI use statement

The team used ChatGPT (OpenAI) and Claude (Anthropic) to debug R and LaTeX code, to clarify course methods (periodogram, ADF/KPSS, interventions, ARFIMA, GARCH-t) and to edit the wording of text written by the team. All code was reviewed and run locally by the team, explanations were checked against the course material, and the research question, data preparation, model selection, interpretation and conclusions are the team's own work. Full statement: [`poster/Declaracion_Uso_IA.pdf`](poster/Declaracion_Uso_IA.pdf) (in Spanish).

## Reference

Palma, W. (2016). *Time Series Analysis*. John Wiley & Sons.

---

<a id="es"></a>

# Rayos cósmicos de Oulu y ciclo solar: modelamiento de series de tiempo

[English](#oulu-cosmic-rays-and-the-solar-cycle-time-series-modeling) · **Español**

Proyecto grupal de EYP3907 / EYP290i Series de Tiempo, Pontificia Universidad Católica de Chile, segundo semestre 2026. El entregable final es un póster (`poster/poster.pdf`).

**Integrantes:** Cristóbal Honorato, Maximiliano León, Benjamín Mondaca y Diego Rodríguez.

Con el Sol activo, su campo magnético desvía los rayos cósmicos galácticos, y la tasa que se mide en la Tierra baja. El proyecto pregunta **cuánto de la variación de los rayos cósmicos explica el ciclo solar, y hasta qué horizonte se puede pronosticar**, con 62 años de datos del monitor de neutrones de Oulu (Finlandia).

## Hallazgos principales

- **El Sol explica entre la mitad y tres cuartos de la variación.** Un ciclo fijo de 10,96 años explica el 50 % de la varianza del entrenamiento; las manchas solares observadas, el 76 %, porque los ciclos reales duran entre 9 y 14 años y un período fijo se desfasa.
- **El modelo final le gana a todo pronóstico real.** El modelo A′ (ciclo armónico + intervenciones por las tormentas solares de 1991 y 2003 + errores ARMA(1,1)-GARCH(1,1) con innovaciones *t*) tiene el menor error entre los modelos que no usan información futura, en todos los horizontes, de un mes a dos años.
- **A un mes nadie supera al pronóstico ingenuo; a dos años, A′ reduce el error un 44 %.** A 27 días todos los modelos tienen un RMSE de 56 a 59 cuentas/min (menos del 1 % de la tasa). A dos años, A′ tiene un RMSE de 215 frente a 384 del «igual al último bloque».
- **La volatilidad sigue al Sol.** La desviación estándar condicional es 1,5 veces mayor con el Sol activo (95 frente a 62 cuentas/min), así que los intervalos de A′ a un mes se adaptan a la fase del ciclo: cubren el 96 % de los casos con el Sol activo y el 98 % con el Sol tranquilo.

![Error de pronóstico según el horizonte e intervalos del 95 % a un mes en la validación](poster/figuras/p5_pronostico.png)

## Datos

- **Oulu Neutron Monitor**, tasa diaria corregida por presión y eficiencia, 17-09-1964 a 24-09-2026. Sodankylä Geophysical Observatory, University of Oulu, <https://cosmicrays.oulu.fi/> (*Oulu, 1 day, Corrected*, CSV). Los 42 días sin registro se tratan como faltantes.
- **Número diario de manchas solares** V2.0. *Source: WDC-SILSO, Royal Observatory of Belgium, Brussels*, DOI: [10.24414/qnza-ac80](https://doi.org/10.24414/qnza-ac80). Los valores desde el 1-jul-2026 son provisorios.
- La serie diaria se promedia en **839 bloques de 27 días** (una rotación solar). El primer 80 % (671 bloques, 1964–2014) se usa para ajustar y el último 20 % (168 bloques, 2014–2026) para validar.

Los datos pertenecen a sus fuentes; se incluyen solo para que el análisis sea reproducible y deben citarse como arriba.

## Modelo y validación

**Modelo final A′.** Media: armónico de período fijo (P̂ = 10,96 años, amplitud ±344 cuentas/min, ±5,6 % del nivel) más intervenciones de cambio temporal por las disminuciones de Forbush de junio de 1991 (−11,8 %) y octubre de 2003 (−8,9 %). Errores: ARMA(1,1) con φ = 0,974 (un desvío pierde la mitad de su efecto en unos 23 meses) y volatilidad GARCH(1,1) con innovaciones *t* de Student (ν = 4,4). ADF y KPSS no coincidieron, así que la decisión de mantener un ciclo determinista sin diferenciar se basó en que la dispersión no crece en el tiempo y en que la primera diferencia sobrediferencia (MA(1) = −0,85).

**Competidores.** A (A′ sin GARCH), B (ARIMA(0,1,2) sin ciclo), C (regresión sobre las manchas del mismo período: explica, pero no puede pronosticar), C′ (manchas rezagadas según el horizonte: pronóstico real) y el pronóstico ingenuo.

Todos los parámetros se estiman solo con el entrenamiento. Origen fijo (168 bloques adelante), en cuentas/min:

| Modelo | RMSE | MAE | MAPE | Cobertura 95 % |
|---|---|---|---|---|
| A: armónico + ARMA | 244 | 205 | 3,2 % | 96 % |
| **A′: A + GARCH-t (final)** | **228** | **187** | **2,9 %** | 100 % |
| B: ARIMA sin ciclo | 419 | 369 | 5,8 % | 100 % |
| C: manchas del mismo período (no es pronóstico) | 178 | 153 | 2,4 % | 96 % |
| Ingenuo (último bloque) | 416 | 367 | 5,8 % | 100 % |

Origen móvil (RMSE en cuentas/min, pronosticando de 1 a 27 bloques desde cada bloque de la validación):

| Horizonte | A′ | C′ (manchas rezagadas) | B | Ingenuo |
|---|---|---|---|---|
| 1 mes | 57 | 58 | 59 | 59 |
| 6 meses | 116 | 129 | 143 | 142 |
| 1 año | 152 | 187 | 218 | 217 |
| 2 años | 215 | 336 | 386 | 384 |

**Limitaciones.** El período fijo se desfasa en ciclos largos o cortos; la persistencia de la volatilidad es α₁ + β₁ = 1,01, así que los intervalos a más de unos seis meses son demasiado anchos para ser útiles (de ahí la cobertura del 100 % de A′ en el origen fijo); las caídas extremas son más frecuentes que las alzas, y la *t* es simétrica; y el modelo se estima en dos etapas.

## Cómo reproducir

1. Abrir `proyecto_oulu.Rproj` en RStudio.
2. Abrir `scripts/00_ejecutar_todo.R` y presionar **Source**.

Corre todo en unos 3 minutos e instala los paquetes que falten (`forecast`, `urca`, `tseries`, `fracdiff`, `lmtest`, `fGarch`). Las tablas quedan en `informe/tablas/` (CSV con `;` y coma decimal) y las figuras en `informe/figuras/`. Al final verifica las cifras del informe del Hito 2: coinciden 104 de 106, y `bitacora.md` explica las otras dos.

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
bitacora.md          bitácora del proyecto: decisiones, verificaciones y resultados
```

## Declaración de uso de IA

El grupo usó ChatGPT (OpenAI) y Claude (Anthropic) para depurar código en R y LaTeX, aclarar métodos del curso (periodograma, ADF/KPSS, intervenciones, ARFIMA, GARCH-t) y mejorar la redacción de textos escritos por el grupo. Todo el código fue revisado y ejecutado localmente por el grupo, las explicaciones se contrastaron con el material del curso, y la pregunta, la preparación de los datos, la selección de modelos, la interpretación y las conclusiones son de autoría del grupo. Declaración completa: [`poster/Declaracion_Uso_IA.pdf`](poster/Declaracion_Uso_IA.pdf).

## Referencia

Palma, W. (2016). *Time Series Analysis*. John Wiley & Sons.
