graphics.off()

# 1. Datos y limpieza ===================================================

Data <- read.csv('Datos.csv')
colnames(Data) <- c("Timestamp", "time", "U", "C", "P")   ## U: sin corregir, C: corregido, P: presion
Data$date <- as.Date(substr(Data$Timestamp, 1, 10))
str(Data)

## Datos faltantes: NA, ceros (faltante codificado) y fechas duplicadas
colSums(is.na(Data))                              ## NA por columna
colSums(Data[, c("U", "C", "P")] == 0)            ## ceros por columna
sum(duplicated(Data$date))                        ## fechas repetidas

## ¿La serie es equiespaciada? (requisito de todo lo que sigue)
paso <- as.numeric(diff(Data$date))
table(paso)                        ## 27 dias casi siempre... salvo un 1 y un 26
Data[c(27, paso) != 27 | Data$C == 0, ]

## 1989-04-30 viene con ceros (dato faltante codificado como 0, NO es un conteo)
## y al dia siguiente (1989-05-01) esta el promedio real de ese bloque, en una
## fila fuera de la grilla (verificado con la serie diaria: 5413.5).
## Solucion: el valor del 01-may ocupa el lugar del 30-abr y se elimina la
## fila extra --> 839 obs. equiespaciadas
i0 <- which(Data$C == 0)
Data[i0, c("U", "C", "P")] <- Data[i0 + 1, c("U", "C", "P")]
Data <- Data[-(i0 + 1), ]
rownames(Data) <- NULL
table(as.numeric(diff(Data$date)))   ## ahora todo 27
n <- nrow(Data)
Data$t <- 1:n                       
n                                    

## Particion 80/20 respetando el orden temporal.
ntr   <- floor(0.8 * n)             
Train <- Data[1:ntr, ]
Test  <- Data[(ntr + 1):n, ]         
range(Train$date); range(Test$date)

X  <- ts(Train$C)                    
dX <- diff(X)                        

# 2. Descripcion de la serie ============================================

round(c(n = length(X), media = mean(X), de = sd(X), min = min(X), max = max(X)), 1)

par(bty = "n", las = 1, mfrow = c(1,1))
plot(C ~ time, data = Data, type = "l", col = "gray50", xlab = "", ylab = "cuentas/min")
lines(C ~ time, data = Train, col = "blue")
abline(v = Data$time[ntr], lty = 2)

## Valores atipicos: saltos de mas de 4 desviaciones
z <- (dX - median(dX)) / mad(dX)
atip <- which(abs(z) > 4) + 1
length(atip)                         ## cantidad de saltos atipicos
data.frame(fecha = Train$date[atip], C = Train$C[atip],
           salto = as.numeric(dX)[atip - 1], z = round(as.numeric(z)[atip - 1], 1))
## Se concentran en maximos solares (1982, 1989, 1991, 2001, 2003) y son
## casi todos caidas bruscas: plausiblemente eventos fisicos reales, no
## errores de medicion. NO se eliminan.

# 3. Dependencia y ciclo ================================================

## ACF y PACF
r  <- acf(X, lag.max = 300, plot = FALSE)$acf[-1]
c(rho1 = r[1], rezago.max = 99 + which.max(r[100:220]))   
round(pacf(X, lag.max = 5, plot = FALSE)$acf[1:5], 3)     

fig_acf_pacf <- function() {
  par(bty = "n", las = 1, mfrow = c(1,2), mar = c(4, 4, 2, 0.8))
  acf(X, lag.max = 300, ylim = c(-1, 1), main = "")
  title("(a) ACF", adj = 0, font.main = 1)
  pacf(X, lag.max = 30, ylim = c(-1, 1), main = "")
  title("(b) PACF", adj = 0, font.main = 1)
}
fig_acf_pacf()

## ACF: decae muy lento y oscila con periodo ~146 rezagos
## PACF: una barra dominante en el rezago 1 --> AR(1) con phi ~ 1

## Periodograma
Z   <- Train$C - mean(Train$C)       ## centrar con la media de entrenamiento
aux <- LSTS::periodogram(Z, plot = FALSE)
per <- 2*pi/aux$lambda               ## periodo en observaciones
ar1 <- forecast::Arima(Z, order = c(1,0,0), include.mean = FALSE)
f.ar1 <- LSTS::spectral.density(ar = ar1$coef[1], sd = sqrt(ar1$sigma2),
                                lambda = aux$lambda)

## Periodos dominantes, en observaciones y en años
i <- rev(order(aux$periodogram))[1:6]
cbind(obs   = per[i],
      years = per[i] * 27/365.25,
      prop  = aux$periodogram[i] / sum(aux$periodogram))

## Periodograma
fig_periodograma <- function() {
  par(bty = "n", las = 1, mfrow = c(1,2), mar = c(4, 4, 2, 0.8))
  ## (a) todas las frecuencias
  plot(aux$lambda, aux$periodogram, type = "l", col = "gray50",
       xlab = expression(omega), ylab = "")
  lines(aux$lambda, f.ar1, col = "red", lwd = 2)
  title("(a) periodograma", adj = 0, font.main = 1)
  legend("topright", bty = "n", cex = 0.8,
         legend = c("periodograma", "f del AR(1) ajustado"),
         col = c("gray50", "red"), lwd = c(1, 2))
  ## (b) zoom a las frecuencias bajas, donde esta el ciclo
  plot(aux$lambda, aux$periodogram, type = "l", col = "gray50",
       xlim = c(0, 0.3), xlab = expression(omega), ylab = "")
  lines(aux$lambda, f.ar1, col = "red", lwd = 2)
  abline(v = 2*pi / (11 * 365.25/27), lty = 2, col = "blue")
  title("(b) zoom: frecuencias bajas", adj = 0, font.main = 1)
  legend("topright", bty = "n", cex = 0.8,
         legend = "periodo de 11 años", col = "blue", lty = 2)
}
fig_periodograma()

# 4. Estacionariedad y transformaciones =================================

## 4.1 Varianza: ¿Box-Cox? (Clase 04) -----------------------------------
M <- aggregate(C ~ trunc(time), data = Train,
               FUN = function(x) c(mean = mean(x), sd = sd(x)))
M <- data.frame(year = M[,1], M[,2])
cor(M$mean, M$sd)   
forecast::BoxCox.lambda(ts(Train$C, frequency = 13))

## 4.2 Media: ¿tendencia deterministica o estocastica? ------------------
## (a) Regresion sobre el tiempo (Clase 03) y sus residuos
modelo <- lm(C ~ t, data = Train)
summary(modelo)             ## pendiente significativa, R2 ~ 0.04
par(bty = "n", las = 1, mfrow = c(1,1))
acf(resid(modelo), lag.max = 60, main = "ACF residuos de lm(C ~ t)")
## Los residuos conservan una ACF de decaimiento muy lento: no son errores
## no sistematicos, asi que la recta no describe el comportamiento de la serie.

## (b) Pruebas de raiz unitaria )
tseries::adf.test(X)        ## H0: raiz unitaria (incluye tendencia) --> no se rechaza
tseries::kpss.test(X)       ## H0: estacionaria                      --> se rechaza
forecast::ndiffs(X, test = "adf"); forecast::ndiffs(X, test = "kpss")
## --> tendencia estocastica: se diferencia, no se incluye t como regresor

## (c) Serie diferenciada
tseries::adf.test(dX)       ## se rechaza raiz unitaria
tseries::kpss.test(dX)      ## no se rechaza estacionariedad  --> d = 1
round(acf(dX, lag.max = 5, plot = FALSE)$acf[2:6], 3)    ## rezago 1 ~ -0.11 y poco mas
round(pacf(dX, lag.max = 5, plot = FALSE)$acf[1:5], 3)
## --> candidatos ARIMA(0,1,1), ARIMA(1,1,0), ARIMA(2,1,0)

## (d) ¿Sobrediferenciacion?
c(sd.serie = sd(X), sd.diferencia = sd(dX))
## la variabilidad CAE en vez de duplicarse: la diferencia era lo correcto

## 4.3 Estacionalidad y ciclo -------------------------------------------
## ¿Estacionalidad anual? (1 año = 365.25/27 = 13.5 obs)
k <- which.min(abs(per - 365.25/27))
c(periodo = per[k], prop = aux$periodogram[k] / sum(aux$periodogram))
## ~0.05% de la variabilidad: NO hay estacionalidad anual --> no SARIMA

## Regresion armonica: ¿el ciclo de ~11 años es fijo?
## Puntos de partida tomados del periodograma (sin contar el peak en n)
cand <- i[per[i] < ntr/2]
p0   <- per[cand[1]]
## Primero con periodo fijo (lineal)...
mod_a <- lm(C ~ sin(2*pi*t/p0) + cos(2*pi*t/p0), data = Train)
## ...y luego dejando que nls estime el periodo (partiendo de lm)
mod_1 <- nls(C ~ b0 + a1*sin(2*pi*t/p1) + b1*cos(2*pi*t/p1), data = Train,
             start = list(b0 = unname(coef(mod_a)[1]), a1 = unname(coef(mod_a)[2]),
                          b1 = unname(coef(mod_a)[3]), p1 = p0))
coef(mod_1)["p1"] * 27/365.25           ## ~11.1 años

## Segundo armonico: el peak mas alto con periodo mayor que el primero
p20   <- per[cand[per[cand] > 1.3 * coef(mod_1)["p1"]][1]]
r1    <- resid(mod_1)
mod_b <- lm(r1 ~ sin(2*pi*t/p20) + cos(2*pi*t/p20), data = Train)
mod_2 <- nls(C ~ b0 + a1*sin(2*pi*t/p1) + b1*cos(2*pi*t/p1) +
               a2*sin(2*pi*t/p2) + b2*cos(2*pi*t/p2), data = Train,
             start = c(as.list(coef(mod_1)),
                       list(a2 = unname(coef(mod_b)[2]), b2 = unname(coef(mod_b)[3]), p2 = p20)))
coef(mod_2)[c("p1", "p2")] * 27/365.25  ## ~11.1 y ~16.5 años

R2 <- function(m) 1 - sum(resid(m)^2)/sum(Z^2)
c(R2.1 = R2(mod_1), R2.2 = R2(mod_2))                     ## ~0.51 y ~0.59
acf(resid(mod_1), lag.max = 1, plot = FALSE)$acf[2]       ## rho(1) ~ 0.93
## La sinusoide explica la mitad de la variabilidad, pero los residuos

## FIGURA para el informe: serie, corte de validacion y regresion armonica
fig_serie <- function() {
  par(bty = "n", las = 1, mfrow = c(1,1), mar = c(2.5, 4.5, 0.5, 0.5))
  plot(C ~ time, data = Data, type = "l", col = "gray50", lwd = 1.5,
       xlab = "", ylab = "cuentas/min")
  lines(C ~ time, data = Train, col = "blue", lwd = 1.5)
  lines(fitted(mod_1) ~ Train$time, col = "red", lwd = 2)
  abline(v = Data$time[ntr], lty = 2)
  legend("bottomleft", horiz = TRUE, bty = "n", cex = 0.8,
         legend = c("Entrenamiento", "Validación", "Armónico (11,1 años)"),
         col = c("blue", "gray50", "red"), lwd = c(1.5, 1.5, 2))
}
fig_serie()

# 5. Modelo preliminar y diagnostico ====================================

## Candidatos sugeridos por ACF/PACF (seccion 4.2)
ordenes <- list("AR(1)"        = c(1,0,0),
                "ARIMA(0,1,0)" = c(0,1,0),
                "ARIMA(0,1,1)" = c(0,1,1),
                "ARIMA(1,1,0)" = c(1,1,0),
                "ARIMA(2,1,0)" = c(2,1,0))
ajustes <- lapply(ordenes, function(o) forecast::Arima(X, order = o))
tabla <- t(sapply(names(ajustes), function(nm) {
  m <- ajustes[[nm]]
  k <- sum(ordenes[[nm]][c(1,3)])
  c(AIC = m$aic, BIC = m$bic,
    LjungBox.p = Box.test(resid(m), lag = 20, type = "Ljung-Box", fitdf = k)$p.value)
}))
round(tabla, 3)                       ## Tabla 2 del informe
## AR(1) y la caminata aleatoria dejan autocorrelacion en los residuos.
## ARIMA(0,1,1) tiene el menor BIC y residuos sin autocorrelacion.

fit <- ajustes[["ARIMA(0,1,1)"]]
fit                                   ## theta ~ -0.13 (lejos de -1)

## Limitaciones detectadas
e <- resid(fit)
shapiro.test(e)                                    ## normalidad: se rechaza (colas pesadas)
Box.test(e^2, lag = 12, type = "Ljung-Box")        ## efecto ARCH: se rechaza
## --> la media queda bien modelada, pero hay colas pesadas y volatilidad
## condicional. Para la entrega final: competidor con componente GARCH, o
## regresion armonica con errores ARMA.
