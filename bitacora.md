# Bitácora del proyecto final · Series de Tiempo EYP3907

**Datos:** monitor de neutrones de Oulu (Finlandia), tasa de conteo diaria corregida, 17-09-1964 a 24-09-2026 · **Fuente:** cosmicrays.oulu.fi (Oulu, 1 day, Corrected)

En este documento se explica, en corto, qué son los datos, qué hace cada script y por qué tomamos cada decisión. Se va completando a medida que avanzamos.

---

## 1. Los datos en un minuto

- **Qué es:** cuentas por minuto de neutrones secundarios producidos por rayos cósmicos. Cuando el Sol está más activo, su campo magnético desvía más rayos cósmicos y **la tasa baja**: la serie es un espejo invertido del ciclo solar de unos 11 años.
- **Archivo:** `datos/originales/oulu_diario.csv`, con **22.653 días** consecutivos y estas columnas: fecha, año fraccionario, tasa sin corregir, **tasa corregida (la que se modela)** y presión.
- **Faltantes:** 42 días traen tasa y presión iguales a 0 (falla de registro). No hay fechas repetidas ni saltos.
- **Manchas solares:** `datos/originales/SN_d_tot_V2.0.csv`, el número diario total de manchas de SILSO (V2.0), desde 1818. Se descargó en sidc.be/SILSO/datafiles → «Total sunspot number» → «Daily total sunspot number» → CSV. No tiene encabezado, usa «;» como separador y marca los faltantes con −1, aunque desde 1964 no hay ninguno. Los valores desde el 1 de julio de 2026 son **provisorios** (86 días, al final de la validación). Cita: *Source: WDC-SILSO, Royal Observatory of Belgium, Brussels, DOI: 10.24414/qnza-ac80*.
- **Unidad de análisis:** bloques de **27 días** (rotación solar), lo que da 839 bloques exactos. Entrenamiento: bloques 1–671 (1964-09-17 a 2014-04-24). Validación: 672–839 (2014-04-25 a 2026-09-24).

---

## 2. Cómo está organizada la carpeta

```
proyecto_oulu/
├── proyecto_oulu.Rproj       ← abrir esto en RStudio
├── bitacora.md               ← este documento
├── datos/
│   ├── originales/           ← oulu_diario.csv (no se modifica)
│   └── procesados/           ← lo crean los scripts (.rds y oulu_bloques27.csv)
├── scripts/                  ← código R, en orden
├── informe/
│   ├── figuras/              ← PNG para el informe (los crean los scripts)
│   ├── tablas/               ← CSV para el informe (separador ";", coma decimal)
│   └── hito2/                ← informe del hito 2 (main.tex) y hito2_reproducible.Rmd, que recalcula todas sus cifras
└── archivo/                  ← código y datos anteriores, solo como respaldo
```

**Para correr todo:** abrir `proyecto_oulu.Rproj` → abrir `scripts/00_ejecutar_todo.R` → «Source». Instala los paquetes que falten y toma unos 3 minutos (lo más lento son las simulaciones del script 04). Para probar rápido, poner `rapido = TRUE` en `PARAM`; los valores simulados cambian. Cada script también se puede correr solo, en orden.

| Script | Qué hace | Lo que deja |
|---|---|---|
| `00_configuracion.R` | Paquetes, rutas, **todos los parámetros** y funciones comunes | — |
| `01_preparacion.R` | Lee la serie diaria, pasa los 0 a NA, revisa días extremos, arma los bloques de 27 días y separa entrenamiento y validación | `serie.rds`, `oulu_bloques27.csv`, tablas `01_*` |
| `02_exploratorio.R` | Descriptivos, ciclo suavizado, atípicos, ACF/PACF, periodograma, varianza y Box-Cox | `exploratorio.rds`, tablas y figuras `02_*` |
| `03_ciclos.R` | Fases del ciclo en Oulu, período local, largo de los ciclos de manchas solares y desfase de un armónico fijo | tablas y figuras `03_*` |
| `04_estacionariedad.R` | Tabla 1: ADF y KPSS (niveles, residuos armónicos con críticos simulados, diferencia); tendencia determinista o estocástica (DE por tramos frente a caminatas, sobrediferenciación, máximos de la media móvil) | `estacionariedad.rds`, tablas `04_*` |
| `05_modelo_preliminar.R` | Intervención TC (T = 362), `nls` con P libre e IC de P por perfil, Tabla 2 (ARMA vs ARFIMA, variance plot y R/S), modelo conjunto y sus derivados, diagnóstico (Ljung-Box con gl = k y gl = k − p − q, varianza por fase), estabilidad por mitades y Figura 3 | `modelo_preliminar.rds`, tablas y figura `05_*` |
| `06_modelos_finales.R` | Los competidores para la validación: A (armónico), A' (A con GARCH), B (ARIMA sin ciclo), C (manchas del mismo período) y C' (manchas rezagadas, un modelo por horizonte); selección, diagnóstico, estabilidad de A por mitades, comparación e interpretación | `modelos_finales.rds`, tablas (incluida `06_tabla_A_estabilidad_mitades`) y figuras `06_*` |
| `07_validacion.R` | Pronóstico de origen fijo (h = 1 a 168) y back test de origen móvil (h = 1, 3, 6, 13 y 27), con RMSE, MAE, MAPE y cobertura del IC del 95 %, también según la fase del ciclo | `validacion.rds`, tablas y figuras `07_*` |
| `08_figuras_poster.R` | Figuras del póster en tamaño legible (A0). No hace análisis nuevos: redibuja resultados de 01 a 07 | `poster/figuras/p*.png` |
| `extras/extra_serie_sin_ciclo.R` | **Extra (no se corre con `00_ejecutar_todo.R`):** la serie y su ACF después de restar el ciclo, con el armónico de A y con las manchas de C. Se corre aparte, después del análisis principal | tabla y figuras `extra_*` |

Para cambiar una decisión (por ejemplo, el bloque de la intervención o la partición), se cambia **solo** en `PARAM` dentro de `00_configuracion.R` y se vuelve a correr todo.

**Paquetes:** forecast, urca, tseries, fracdiff, lmtest, fGarch (el mismo de las Clases 17 y 18). La asimetría y la curtosis se calculan con funciones propias (en `00_configuracion.R`) y Jarque-Bera con `tseries::jarque.bera.test`, así que ya no hace falta `moments`.

---

## 3. Decisiones y por qué

**D1 · Serie diaria como fuente única.** Todo parte de `oulu_diario.csv`. El archivo `Datos.csv` (promedios de 27 días ya hechos) tenía una fila con ceros y otra corrida en un día (1989-04-30 y 1989-05-01). Al armar los bloques desde los datos diarios, ese problema desaparece y se sabe cuántos días válidos tiene cada bloque.

**D2 · Días con 0 → NA, sin imputar.** Son 42 días con presión 0, así que corresponden a una falla de registro y no a un conteo real. El promedio de cada bloque usa solo los días válidos. Hay 23 bloques incompletos, y el que tiene menos conserva 22 de 27 días. Si se interpolaran esos días, el promedio cambiaría como máximo en 23,6 cts/min, cuando la DE entre bloques consecutivos es 82,2.

**D3 · Bloques de 27 días.** Así se suaviza el efecto de la rotación solar y se reduce el ruido diario sin perder el ciclo de 11 años.

**D4 · Partición 80/20 respetando el orden.** Hay 671 bloques de entrenamiento y 168 de validación. Todo lo que se estima (ACF, periodograma, pruebas, modelos) usa **solo** el entrenamiento.

**D5 · Atípicos: se conservan.** `tsoutliers` marca los bloques 362–363 (mayo–julio de 1991), que se modelan con una intervención. El bloque 530 (tormentas de octubre de 2003) es candidato a una segunda intervención.

**D6 · Sin Box-Cox.** La variabilidad es mayor cuando el nivel es bajo (cor = −0,73), al revés de lo que corrige Box-Cox, y λ queda pegado en la cota 2.

**D7 · Ciclo determinista con errores estacionarios** en vez de una caminata aleatoria. Las razones: la DE por décadas está acotada, diferenciar los residuos armónicos sobrediferencia (MA(1) = −0,852) y la tasa vuelve a niveles parecidos en cada mínimo solar. El ARIMA sin ciclo, que `auto.arima` elige como ARIMA(0,1,2), queda como referencia.

**D8 · Modelo preliminar (hito 2):** tendencia + armónico con P estimado por `nls` (P = 148,32 bloques = 10,96 años) + intervención TC con δ = 0,7 + errores ARMA(1,1). El ARMA(2,1) queda como competidor.

**D9 · Segunda intervención en T = 530 (octubre–noviembre de 2003, las «tormentas de Halloween»).** Ya estaba anunciada en el hito 2. Baja el AIC de 7805 a 7754. Se usa una TC, porque funciona mejor que un pulso (AIC 7764), y su δ se elige con la misma grilla que en 1991, lo que da δ = 0,5. Representa una caída de 8,9 % sobre el nivel esperado.

**D10 · Se quita la tendencia lineal.** Con las dos intervenciones, el AIC queda igual con y sin tendencia (7754,0 frente a 7754,2), el BIC la descarta (7794,6 frente a 7790,2) y su p-valor es 0,11. Además, extrapolar una tendencia 12 años hacia la validación es arriesgado. Se mantiene ARMA(1,1): el ARMA(2,1) baja un poco el AIC, pero no el BIC.

**D11 · A' = A con errores ARMA(1,1)-GARCH(1,1) e innovaciones t de Student.** Se estima en dos etapas: la parte determinista viene de A, y `fGarch::garchFit` ajusta el ARMA-GARCH a η_t = y_t − parte determinista, como en la Clase 18. La t de Student gana claramente a la normal (AIC 7584 frente a 7657, con ν ≈ 4,4, o sea colas pesadas), y con ella los residuos al cuadrado quedan sin estructura (Ljung-Box de z² con p = 0,99). **Ojo:** α₁ + β₁ = 1,013 ≥ 1, un comportamiento tipo IGARCH. La varianza incondicional no existe y los intervalos a largo plazo se ensanchan sin límite, así que hay que revisarlo en la validación. La banda de ±2σ_t (`06_fig2`) se abre en cada máximo solar y se cierra en los mínimos: es la heterocedasticidad del hito 2, ahora modelada.

**D12 · C = regresión sobre el promedio de manchas solares del último año (13 bloques, incluido el actual) + las dos intervenciones + ARMA(1,1).** Responde a la sugerencia 2 del profesor. El promedio de 13 bloques gana por AIC a los de 1, 3, 6 y 27. Tiene sentido físico: la heliosfera «integra» la actividad solar de los meses anteriores. Las manchas explican el **76,5 %** de la varianza del entrenamiento, frente al **50,4 %** del armónico. Cada 10 manchas más en el promedio anual bajan la tasa en unos 46 cts/min. C tiene el menor AIC de los modelos sobre la serie original (7712, frente a 7754 de A). Le queda algo de efecto ARCH (Ljung-Box de r² con p = 0,001). **Importante para la validación:** C necesita las manchas del mismo período, así que en la validación usa las manchas *observadas*. Es un pronóstico *condicional* (ex post), útil para medir cuánto explica el Sol, pero no un pronóstico real hacia el futuro. Hay que decirlo en el póster.

---

## 4. Verificación y pendientes

**Verificación automática.** Los scripts calculan **todas** las cifras del informe del hito 2. Cada una se registra con `chk()` y, al final de `00_ejecutar_todo.R`, se compara con el valor del informe y se guarda en `informe/tablas/00_verificacion_hito2.csv`. Coinciden **104 de 106**. Las dos que no coinciden son los límites del IC de P por perfil: el script da [141,5; 154,7] y el informe dice [141,8; 154,5]. No hay código guardado de la cifra original y la conclusión no cambia (10,5 a 11,4 años). **En el informe final hay que usar [141,5; 154,7].**

**Ljung-Box de las dos formas (sugerencia del profesor).** `05_tabla_diagnostico.csv` trae el p-valor con gl = k (convención del curso) y con gl = k − p − q (como en el avance), para el modelo ARMA(1,1) y el ARMA(2,1). Con 20 rezagos y el ARMA(1,1): p = 0,630 con gl = 20 y p = 0,499 con gl = 18.

**`informe/hito2/hito2_reproducible.Rmd`.** Es el Rmd que armó el grupo para reproducir el informe. Hace los mismos cálculos que los scripts, y quedó como una verificación independiente: también da 104 de 106. **La fuente principal son los scripts.** Si se cambia algo, se cambia en ellos.

**D14 · C' = manchas rezagadas, un modelo por horizonte (pronóstico real).** C necesita las manchas del mismo período que pronostica, así que no puede pronosticar de verdad. C' sigue la sugerencia literal del profesor («número de manchas solares *rezagado*»): para pronosticar h bloques adelante usa el promedio anual de manchas que termina h bloques antes. Así, desde el origen solo se usan manchas ya observadas. Como cada horizonte necesita su propio rezago, se ajusta un modelo para cada h = 1, 3, 6, 13 y 27 (*pronóstico directo*). Por construcción, C' no tiene versión de origen fijo a 168 bloques: se evalúa solo en el back test. Al aumentar el rezago, la relación se debilita (`06_tabla_C_rezagado.csv`): las manchas explican el 76 % de la varianza con rezago 0 y con rezago 1, el 70 % con 6, el 57 % con 13 y solo el 19 % con 27 (2 años).

**Extra · ¿Por qué se desfasa el armónico?** Porque los ciclos no tienen un largo fijo: en las manchas solares de 1755 a 2008 duran entre 9,0 y 13,6 años, y en Oulu el período local va de 9,4 a 12,8 años (script 03). El armónico supone 10,96 años siempre, así que el error se acumula de un ciclo al siguiente. `extra_serie_sin_ciclo.R` lo muestra restando el ciclo de dos formas (`extra_fig1` y `extra_fig2`):
- **Menos el armónico:** quita el 50 % de la varianza del entrenamiento, pero el residuo conserva ondas lentas, como los pozos de 1982–84 y 1989–92 (ciclos más profundos que el promedio) o el máximo de 2009 (un mínimo solar muy profundo). En la ACF desaparece la oscilación de unos 148 rezagos, pero el decaimiento sigue siendo lento: r(13) = 0,64 y el primer cruce por cero recién llega en el rezago 124.
- **Menos las manchas:** quita el 76 % de la varianza y el residuo queda mucho más plano. La ACF decae rápido (r(13) = 0,42, primer cruce por cero en el rezago 43) y casi no queda oscilación. Lo que sobra son sobre todo «escalones» cerca de cada máximo solar, porque la tasa responde a las manchas con un retraso que no es igual en todos los ciclos.

**D13 · Diseño de la validación.** Todos los parámetros se estiman **solo con el entrenamiento**. En el back test, en cada origen el modelo «conoce» los datos observados hasta ese bloque, pero no se reestima, así que ningún dato de validación entra en los coeficientes. Los intervalos son del 95 %: para A' se usa la t estandarizada (`fGarch::qstd`) con el error de pronóstico del ARMA-GARCH, calculado con un filtro propio que reproduce exactamente `predict()` de fGarch. La fase de cada bloque pronosticado se define con las manchas observadas: actividad «alta» si el promedio anual supera la mediana del entrenamiento (68 bloques de validación) y «baja» en el resto (100 bloques).

**Resultados de la validación**

*Origen fijo* (168 bloques, de 2014 a 2026):

| Modelo | RMSE | MAPE | Cobertura | Ancho medio del IC |
|---|---|---|---|---|
| A: armónico + ARMA | 244 | 3,2 % | 96 % | 923 |
| A': A + GARCH-t | 228 | 2,9 % | 100 % | 2742 |
| B: ARIMA sin ciclo | 419 | 5,8 % | 100 % | 2380 |
| C: manchas solares + ARMA (ex post) | **178** | **2,4 %** | 96 % | **634** |
| C': manchas rezagadas | no aplica* | | | |
| Ingenuo: igual al último bloque | 416 | 5,8 % | 100 % | 2965 |

\* C' necesita un modelo por horizonte, con manchas rezagadas h bloques. Para el origen fijo serían 168 modelos, y los de más de unos 2 años usarían manchas de un ciclo solar anterior, que ya no informan del actual. Por eso C' se evalúa solo en el back test (h = 1 a 27).

- Como anticipó el profesor, a horizontes largos el origen fijo mide sobre todo el **desfase del ciclo**. A predice el máximo de 2019, pero el real fue cerca de 2020, y luego cae antes de tiempo (`07_fig1`). B pronostica una línea plana y su intervalo se abre sin límite.
- A' tiene cobertura del 100 %, pero solo porque su intervalo mide en promedio 2742 cts/min, por la persistencia α₁ + β₁ > 1. Un intervalo así es inútil.
- C es el mejor, pero usa las manchas observadas: es un pronóstico **condicional**.
- Todos los modelos tienen sesgo positivo: la tasa observada quedó por encima de lo pronosticado, porque el ciclo solar 24 fue más débil de lo normal y entraron más rayos cósmicos.

*Origen móvil* (RMSE en cts/min):

| h (bloques) | A | A' | B | C (ex post) | C' (rezagado) | Ingenuo |
|---|---|---|---|---|---|---|
| 1 (1 mes) | 57 | 57 | 59 | 56 | 58 | 59 |
| 3 | 92 | 91 | 102 | 92 | 93 | 100 |
| 6 | 119 | 116 | 143 | 116 | 129 | 142 |
| 13 (1 año) | 162 | 152 | 218 | 153 | 187 | 217 |
| 27 (2 años) | 227 | 215 | 386 | 184 | 336 | 384 |

- **Referencia ingenua** (caminata aleatoria: «el próximo bloque será igual al último»; intervalo ±1,96·DE de las diferencias del entrenamiento·√h). A 27 días (h = 1), **ningún modelo la supera de forma relevante**: todos están entre 56 y 59 cts/min, menos del 1 % de la tasa. La tasa es muy persistente, así que el último valor ya resume el estado del Sol, y lo que queda son eventos impredecibles, como las disminuciones de Forbush. B (ARIMA(0,1,2)) es prácticamente igual al ingenuo en todos los horizontes, porque sus coeficientes MA son pequeños.
- A corto plazo (h ≤ 3) **todos los modelos son prácticamente iguales**: manda la parte ARMA, es decir, «el próximo bloque se parece al actual». **El aporte a corto plazo está en los intervalos:** a h = 1, A' cubre el 95,6 % con actividad alta y el 98 % con actividad baja, con un ancho que se adapta (324 y 179 cts/min). Los modelos con varianza constante usan siempre el mismo ancho (unos 300), así que en la fase tranquila sobran.
- Desde h = 6 el ciclo marca la diferencia: B, que no tiene ciclo, se queda atrás. A 2 años, el error de B duplica al de C.
- Entre los modelos que pronostican de verdad (A, A', B y C'), A' tiene el menor error en todos los horizontes.
- **C' frente a C:** hasta h = 3 son iguales. Desde h = 6, C' empeora rápido, y a 2 años su error (336) se acerca al de B (386). Las manchas son un excelente indicador del **estado actual** del Sol, pero las de hace dos años dicen poco de hoy, porque en dos años el ciclo cambia mucho de fase. **El armónico gana a largo plazo porque «conoce» la forma del ciclo**, aunque se desfase. Por eso C (ex post) es tan bueno: el problema de pronosticar a largo plazo es, en el fondo, el problema de pronosticar el ciclo solar.

*Cobertura según la fase* (`07_tabla_backtest_por_fase.csv` y `07_fig2`): confirma la sugerencia del profesor. Los modelos con varianza constante (A, B y C) **se quedan cortos con actividad solar alta**: por ejemplo, C cubre el 91 % a h = 3 y el 90 % a h = 27, y B solo el 82 % a h = 27. En cambio, **sobran con actividad baja**: cubren el 100 % con el mismo ancho. A' adapta el ancho a la fase (a h = 1, 324 cts/min con actividad alta y 179 con baja) y a corto plazo cubre cerca del 95 % en ambas fases (95,6 % y 98 % a h = 1; 97 % y 95 % a h = 3). A más largo plazo se ensancha de más, por la persistencia mayor que 1.

**D15 · Modelo final (decisión del grupo, 12 de diciembre).** El análisis se centra en **A' para pronosticar**, y **C se presenta como modelo explicativo**.
- **Por qué A':** es el que menos se equivoca entre todos los modelos que no usan información futura (A, B, C' y el ingenuo), en todos los horizontes del back test y en el origen fijo. Además, es el único cuyos intervalos se adaptan a la fase del ciclo: a corto plazo cubre cerca del 95 % tanto con el Sol activo como con el Sol tranquilo.
- **Por qué C solo como explicativo:** responde la pregunta «¿cuánto explica el Sol?» (76,5 % de la varianza, sin desfase), pero necesita las manchas del mismo período, así que no es un pronóstico real. Su versión con manchas rezagadas, C', pierde contra A' desde unos 6 meses.
- **Limitaciones de A' que hay que declarar:** (1) el ciclo de período fijo se desfasa, porque los ciclos reales duran entre 9 y 14 años; (2) la persistencia de la volatilidad es α₁ + β₁ = 1,013 ≥ 1, así que los intervalos a más de unos 6 meses son demasiado anchos para ser útiles; (3) a 27 días no le gana de forma relevante al pronóstico ingenuo, aunque sí mide mejor su incertidumbre; (4) se estima en dos etapas: primero la parte determinista con `Arima` y luego ARMA-GARCH con `fGarch` sobre lo que queda.

**Interpretación de A' en contexto** (`06_tabla_interpretacion.csv`, filas «A'»). El modelo es

y_t = 6161 + 344·cos(2πt/P + fase) + TC(1991) + TC(2003) + η_t, con η_t ~ ARMA(1,1)-GARCH(1,1) t de Student y P = 148,3 bloques (10,96 años).

- **Nivel y ciclo:** la tasa oscila en torno a **6161 cts/min**, con un ciclo solar de **10,96 años** y una amplitud de **±344 cts/min** (±5,6 % del nivel). Los mínimos de la tasa coinciden con los máximos de actividad solar.
- **Eventos solares:** las disminuciones de Forbush de junio de 1991 y octubre de 2003 bajaron la tasa en un **11,8 %** y un **8,9 %**. Se recuperan rápido: la mitad del efecto desaparece en 52 días (1991) y en 27 días (2003).
- **Memoria:** φ = 0,974. Una perturbación que no es parte del ciclo pierde la mitad de su efecto en unos **26 bloques (~23 meses)**: la tasa «recuerda» los desvíos durante casi dos años.
- **Volatilidad:** con el Sol activo, la desviación estándar condicional es en promedio **95 cts/min**, y con el Sol tranquilo, **62 cts/min**, o sea, **1,5 veces mayor** en la fase activa. Es la heterocedasticidad detectada en el hito 2, ahora modelada.
- **Colas pesadas:** con una t de ν = 4,4 grados de libertad, un choque de más de 3 desviaciones estándar tiene una probabilidad de **1,3 %** por bloque, casi **5 veces** más que si fuera normal (0,27 %). Son las tormentas solares.
- **C (explicativo):** cada 10 manchas más en el promedio anual bajan la tasa en **46 cts/min**. Entre el mínimo y el máximo solar del entrenamiento, eso equivale a unos **1065 cts/min**. Las manchas explican el **76,5 %** de la varianza, frente al 50,4 % del armónico.
---

## 5. Qué cambió respecto del código anterior

| Antes | Ahora |
|---|---|
| `Codigo/paso1_exploratorio.R` | `01_preparacion.R` + `02_exploratorio.R` |
| `Codigo/paso1c_ciclos.R` | `03_ciclos.R` |
| `Codigo/paso 2 hito 2.R` | `04_estacionariedad.R` |
| `Codigo/paso 3 hito 2.R` y los cálculos de `hito2_reproducible.Rmd` | `04_estacionariedad.R` y `05_modelo_preliminar.R` |
| `Analisis PF2.R`, `Analisis_PF2_informe.R` (usaban `Datos.csv` y el modelo ARIMA(0,1,1) del hito 1) | quedan en `archivo/hito1/` y no forman parte del análisis |

- Los scripts ya no dependen del directorio de trabajo ni de `commandArgs`: las rutas se arman desde la raíz del proyecto.
- El paso 1 buscaba `oulu_diario_1964-09-17_2026-09-24.csv`; ahora lee `datos/originales/oulu_diario.csv`.
- Los pasos 2 y 3 leían `oulu_bloques27.csv` desde la carpeta de trabajo; ahora toman la serie de `serie.rds`, que genera el script 01.
- Los parámetros que estaban repetidos en varios scripts (671, 148, 362, la grilla de δ, 27, 13, 149…) están una sola vez en `PARAM`.
- La estabilidad por mitades ahora usa errores ARMA(1,1), como el informe (361,6 y 386,6). El paso 3 anterior usaba MCO y daba 348,6 y 398,2.
- La grilla de δ se elige con el AIC del `nls`, como el informe, y el pico del periodograma se busca en frecuencias continuas (147,8 bloques).
- Las figuras usan el nombre `NN_figK_*.png` y las tablas `NN_tabla_*.csv`, igual que en el proyecto de psicometría.
- El análisis reproduce 104 de las 106 cifras del informe del hito 2 (ver `00_verificacion_hito2.csv`).
