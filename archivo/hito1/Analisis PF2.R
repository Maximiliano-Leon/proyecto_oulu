Data <- read.csv('Datos.csv')

colnames(Data) <- c("Timestamp", "time", "U", "C", "P")   ## U: sin corregir, C: corregido, P: presion
Data$date <- as.Date(substr(Data$Timestamp, 1, 10))
str(Data)
head(Data); tail(Data)
summary(Data[, c("U", "C", "P")])

## ¿La serie es equiespaciada? (requisito de todo lo que sigue)
table(diff(Data$date))          ## 27 dias casi siempre... salvo un 1 y un 26
Data[c(0, diff(Data$date)) != 27 | Data$C == 0, ]

## 1989-04-30 viene con ceros (dato faltante codificado como 0, NO es un conteo)
## y al dia siguiente (1989-05-01) hay una observacion fuera de la grilla.
## Solucion: el valor del 01-may ocupa el lugar del 30-abr (1 dia de desfase
## frente a un paso de 27) y se elimina la fila extra --> 839 obs. equiespaciadas
i0 <- which(Data$C == 0)
Data[i0, c("U", "C", "P")] <- Data[i0 + 1, c("U", "C", "P")]
Data <- Data[-(i0 + 1), ]
rownames(Data) <- NULL
table(diff(Data$date))          ## ahora todo 27
n <- nrow(Data)
Data$t <- 1:n
n

# Columna a modelar ==========================================
X <- ts(Data$C)

par(bty = "n", las = 1, mfrow = c(1,1))
plot(C ~ time, data = Data, type = "l", col = "blue", lwd = 2,
     xlab = "", ylab = "cuentas/min",
     main = "Conteo corregido por presion, cada 27 dias")
abline(h = mean(Data$C), lty = 2)
abline(v = seq(1965, 2025, 5), lty = 2, col = "gray")


## Estacionaridad en media y varianza ##########

## Medias y desviaciones por bloques
n_bloques <- 8 # 
tam <- floor(n / n_bloques) #8 bloques con 104 observaciones cada uno, aprox 7,7 años
medias <- sapply(1:n_bloques, function(i) mean(X[1:tam + (i - 1) * tam]))
desv   <- sapply(1:n_bloques, function(i) sd(X[1:tam + (i - 1) * tam]))
par(bty = "n", las = 1, mfrow = c(1,2))
plot(medias, type = "b", pch = 19, xlab = "Bloque", ylab = "Media", ylim = range(X))
abline(h = mean(X), lty = 2)
plot(desv, type = "b", pch = 19, xlab = "Bloque", ylab = "Desv. estandar", ylim = c(0, 500))
## las medias de bloque se mueven ~500 cuentas: la serie NO fluctua en torno
## a un nivel fijo en ventanas de pocos años (domina el ciclo)
#los cambios no son monotonos (no hay tendencia)
# No parece haber comportamiento estacionario


## ¿Heterocedasticidad tipo Box-Cox? (Clase 04): cv y sd vs media por año
cv <- function(x){sd(x)/mean(x)}
M <- aggregate(C ~ trunc(time), data = Data, FUN = function(x) c(mean = mean(x), sd = sd(x), cv = cv(x)))
M <- data.frame(year = M[,1], M[,2])
par(mfrow = c(1,2))
plot(cv ~ year, data = M, type = "b")
plot(sd ~ mean, data = M, pch = 19)
cor(M$mean, M$sd)   ## ~ -0.68: la variabilidad es MAYOR cuando el nivel es BAJO
## Box-Cox esta pensado para sd creciente con el nivel (AirPassengers).
## Aqui la relacion es inversa y depende de la fase del ciclo:
forecast::BoxCox.lambda(ts(Data$C, frequency = 13))
## si lambda sale pegado al borde superior (2), la transformacion no esta
## resolviendo el problema --> se trabaja en la escala original
## La serie es heterocedástica #####

## ¿Tendencia deterministica? Regresion sobre el tiempo
modelo <- lm(C ~ t, data = Data)
summary(modelo)          ## pendiente "significativa" pero R2 ~ 0.06
lmtest::bptest(modelo)  
## No hay evidencia confiable de tendencia determinística lineal. No se incluye t como regresor en el modelo.


## Dependencia serial --> ACF y PACF ###################

par(bty = "n", las = 1, mfrow = c(1,3))
acf(X, lag.max = 300, ylim = c(-1,+1), main = "ACF (300 rezagos)")
acf(X, lag.max = 30,  ylim = c(-1,+1), main = "ACF (30 rezagos)")
pacf(X, lag.max = 30, ylim = c(-1,+1), main = "PACF")
## ACF: parte en 0.975, decae casi lineal y oscila con periodo ~148 rezagos
## PACF: una barra ~0.975 en el rezago 1 y el resto practicamente en la banda
## --> la firma del AR(1) con phi ~ 1 


## Componente ciclica ##############

Z <- Data$C - mean(Data$C) #centrar
par(op); par(bty = "n", las = 1)
aux <- LSTS::periodogram(Z)
i <- rev(order(aux$periodogram))[1:6]
## Periodos dominantes, en observaciones y en años
cbind(obs   = 2*pi/aux$lambda[i],
      years = 2*pi/aux$lambda[i] * 27/365.25,
      prop  = aux$periodogram[i] / sum(aux$periodogram))
## ~140 obs (10.3 años) y sus vecinos (12.4 años): el ciclo solar de ~11 años.
## El periodograma solo evalua frecuencias 2*pi*j/n: el periodo real cae ENTRE
## dos de ellas y la energia se reparte (leakage). El peak en n (62 años) es
## el nivel de largo plazo, no un ciclo. Tambien aparece ~21 años.

## Regresion armonica. Primero con periodo fijo (lineal)...
p0 <- 2*pi/aux$lambda[i[1]]
mod_a <- lm(C ~ sin(2*pi*t/p0) + cos(2*pi*t/p0), data = Data)
## ...y luego dejando que nls estime el periodo (partiendo de lm)
mod_1 <- nls(C ~ b0 + a1*sin(2*pi*t/p1) + b1*cos(2*pi*t/p1), data = Data,
             start = list(b0 = coef(mod_a)[1], a1 = coef(mod_a)[2],
                          b1 = coef(mod_a)[3], p1 = p0))
coef(mod_1)["p1"] * 27/365.25           ## ~11.1 años
## Segundo armonico: ciclo de ~21 años
mod_2 <- nls(C ~ b0 + a1*sin(2*pi*t/p1) + b1*cos(2*pi*t/p1) +
               a2*sin(2*pi*t/p2) + b2*cos(2*pi*t/p2), data = Data,
             start = c(as.list(coef(mod_1)), list(a2 = 10, b2 = 10, p2 = 280)))
coef(mod_2)[c("p1", "p2")] * 27/365.25  ## ~11.1 y ~20.9 años
R2 <- function(m) 1 - sum(resid(m)^2)/sum(Z^2)

summary(mod_2)
c(R2.1 = R2(mod_1), R2.2 = R2(mod_2))   ## ~0.54 y ~0.58

plot(C ~ time, data = Data, type = "l", col = "gray", xlab = "", ylab = "cuentas/min")
lines(fitted(mod_1) ~ Data$time, col = "red", lwd = 2)
lines(fitted(mod_2) ~ Data$time, col = "blue", lwd = 2)
legend("bottomleft", c("1 armonico", "2 armonicos"), col = c("red", "blue"), lwd = 2, bty = "n")

## Diagnostico de residuos armonicos
Z2 <- resid(mod_2)
par(mfrow = c(1,2))
plot(ts(Z2)); acf(Z2, lag.max = 60)
## rho(1) ~ 0.94: queda casi toda la dependencia.
#Los resiudos tienen estructura por lo que una sinusoide fija no basta

# Conculusiones hasta el momento:
# Hay un componente cíclico con periodo medio de 11,1 años
# Pareciese que los ciclos no son fijos 



