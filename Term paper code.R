#################
#   Libraries   #
#################

library(dynlm)
library(forecast)
library(fredr)
library(lmtest)
library(readxl)
library(sandwich)
library(TS)
fredr_set_key("7c6e8e6ff2f88a8fe147034495ef31a0")


#################################
#   Import and transform data   #
#################################

# REAL EXCHANGE RATE DATA
gdp_sek <- fredr("CPMNACSCAB1GQSE")                                             # GDP in SEK 1993:Q1 - 2023:Q3
gdp_sek <- ts(gdp_sek[,3], start = c(1993, 1), frequency = 4)
er <- fredr("CCUSMA02SEQ618N")                                                  # Exchange rate SEK/USD
er <- window(ts(er[,3], start = c(1957, 1), frequency = 4), 
             start = c(1993, 1), end = c(2023, 3))

# TRADE BALANCE DATA
data <- read_excel("country.xlsx")                                              # Trade data 1985:M1 - 2023:M12 for Sweden (Nov-23 and Dec-23 = 0)

# Transform variable export 
export <- ts(c(t(data[data$CTYNAME == "Sweden", 4:15])),                        # Export data (from Sweden to USA) as monthly time series
             start = c(1985, 1), frequency = 12)                                
export <- window(aggregate(export, nfrequency = 4, sum),                        # Transform into quarterly data 1993:Q1 - 2023:Q3
                 start = c(1993, 1), end = c(2023, 3))
# Transform variable import
import <- ts(c(t(data[data$CTYNAME == "Sweden", 17:28])),                       # Import data (from USA to Sweden) as monthly time series
             start = c(1985, 1), frequency = 12)
import <- window(aggregate(import, nfrequency = 4, sum),                        # Transform into quarterly data 1993:Q1 - 2023:Q3
                 start = c(1993, 1), end = c(2023, 3))

gdp_usd <- gdp_sek / er                                                         # Swedish nominal GDP expressed in USD
tb_share <- (export - import) / gdp_usd                                         # Trade balance (to US) as share of GDP in Sweden


##################################################################
#   Plot, inspect and assert order of integration of the data.   #
##################################################################

ts.plot(tb_share, main = "Trade balance as share of GDP",
        ylab = "Levels")                                                 
ts.plot(er, main = "Real exchange rate SEK/USD",
        ylab = "Levels")
ADF.test(tb_share)                                                              # All Tau > and all Phi < than the critical values
ADF.test(er)                                                                    # All Tau > and all Phi < than the critical values
# Fail to reject unit root in both - data not stationary.

d.tb <- diff(tb_share)                                                          # Differentiate trade balance data
d.er <- diff(er)                                                                # Differentiate exchange rate data

ts.plot(d.tb, main = "Trade balance as share of GDP",
        ylab = "Differences")                                    
ts.plot(d.er, main = "Real exchange rate SEK/USD",
        ylab = "Differences")                                         
ADF.test(d.tb)                                                                  # Drift and trend on 5% level, but not 10% level. 
ADF.test(d.er)                                                                  # All Tau < and Phi > than the critical values
# Reject unit root in both - data is stationary when I(1).
# No drift, no trend.

KPSS.test(d.tb)                                                                 # Smaller statistics than critical value
KPSS.test(d.er)                                                                 # Smaller statistics than critical value
# Fail to reject H0 of trend stationary series. Data is stationary when I(1).


#######################################################
#   Engle-Granger ADF test for cointregration since   #
#   both variables are integrated of order 1.         #
#######################################################

lm <- dynlm(tb_share ~ er)                                                      # Fit linear regression model
ADF.test(residuals(lm))                                                         # All Tau > and all Phi < than the critical values
# Fail to reject H0 of a unit root - no cointegration in data.
lm
lm2 <- dynlm(er ~ tb_share)                                                     # Fit linear regression model
ADF.test(residuals(lm2))                                                        # All Tau > and all Phi < than the critical values
# Fail to reject H0 of a unit root - no cointegration in data.


##################################################
#   Selecting VAR-model.                         #
#   Testing for autocorrelation and normality.   #
##################################################

x <- ts.intersect(d.tb, d.er)

VARselect(x, type = "none")                                                     # AIC chooses lag order 4
var.m <- VAR(x, p = 4, type = "none")
var.resid <- residuals(var.m)
cov(var.resid)

serial.test(var.m)                                                              # Portmanteau test: P-value: 0.4752.
# Fail to reject H0 of no autocorrelation in residuals. 
normality.test(var.m)$jb.mul$JB                                                 # Jarque-Bera test: P-value: very low
# Reject H0 of normally distributed residuals.


# Try to remove outliers to improve Jarque-Bera test 
p01er <- quantile(d.er, 0.01)
p99er <- quantile(d.er, 0.99)

outlier.dummy <- ifelse(d.er < p01er | d.er > p99er, 1, 0)                      # Creates dummies for values < 1st percentile and > 99th percentile
d.er.no.outliers <- ifelse(outlier.dummy == 1, mean(d.er), d.er)

p01tb <- quantile(d.tb, 0.01)
p99tb <- quantile(d.tb, 0.99)

outlier.dummy <- ifelse(d.tb < p01tb | d.tb > p99tb, 1, 0)                      # Creates dummies for values < 1st percentile and > 99th percentile
d.tb.no.outliers <- ifelse(outlier.dummy == 1, mean(d.tb), d.tb)

y <- ts.intersect(d.tb.no.outliers, d.er.no.outliers)
VARselect(y, type = "none")
var.m.no.outliers <- VAR(y, p = 5, type = "none")                               # Estimate new VAR-model with outliers removed.

serial.test(var.m.no.outliers)                                                  # No autocorrelation
normality.test(var.m.no.outliers)$jb.mul$JB                                     # Normally distributed residuals


###############################
#   Selecting ARIMA-models.   #
###############################

# TRADE BALANCE
auto.arima(d.tb)                                                                # ARIMA(0,0,2)(0,1,1)[4] for trade balance
arima.tb <- arima(d.tb, c(0,0,2), seasonal = list(order = c(0, 1, 1), period = 4))
LjungBox(arima.tb, lags = 1:8)                                                  # No autocorrelation
jarque.bera.test(residuals(arima.tb))                                           # Not normally distributed residuals

# Try model again on trade balance data with removed outliers
arima.tb <- arima(d.tb.no.outliers, c(0,0,2), seasonal = list(order = c(0, 1, 1), period = 4))
LjungBox(arima.tb, lags = 1:8)                                                  # No autocorrelation
jarque.bera.test(residuals(arima.tb))                                           # Normally distributed residuals


# REAL EXCHANGE RATE
auto.arima(d.er)                                                                # AR(1) with zero mean for real exchange rate
arima.er <- arima(d.er, c(1,0,0))
LjungBox(arima.er, lags = 1:8)                                                  # No autocorrelation
jarque.bera.test(residuals(arima.er))                                           # Normally distributed residuals

# Try model again on real exchange data with removed outliers
arima.er <- arima(d.er.no.outliers, c(1,0,0))
LjungBox(arima.er, lags = 1:8)                                                  # No autocorrelation
jarque.bera.test(residuals(arima.er))                                           # Normally distributed residuals


#################################################################
#   Pseudo-out-of-sample forecasts for horizons = 1, 2, 4, 8.   #
#   Origin = 2007:Q4. Stop = 2021:Q3.                           #
#################################################################

hmax      <- 8   
h         <- c(1, 2, 4, 8)
origin    <- 2007 + 3/4                                                         # First origin = 2008:Q1
n.origins <- length(window(d.tb, start = origin)) - hmax - 1                    # Same for all models
mat       <- ts(matrix(NA, nrow = n.origins, ncol = hmax),                      # Empty matrix to store forecasts
                start = c(2008, 1), frequency = 4)
columns   <- c("3 months", "6 months", "1 year", "2 years")                     # Column names

# VAR-MODEL FORECASTS (2 VARIABLES)
var.tb <- mat
var.er <- mat

for (i in 1:n.origins){                                                         
  Origin      <- origin + (i - 1) / 4
  Data        <- window(x, end = Origin)
  M           <- VAR(Data, p = 4, type = "none")
  f           <- predict(M, n.ahead = hmax)$fcst
  var.tb[i, ] <- f$d.tb[, "fcst"]
  var.er[i, ] <- f$d.er[, "fcst"]
}

d.tb.var.f <- var.tb[,h]; colnames(d.tb.var.f) <- columns                       # VAR forecasts - Trade balance
d.er.var.f <- var.er[,h]; colnames(d.er.var.f) <- columns                       # VAR forecasts - Real exchange rate 


# ARIMA(0,0,2)(0,1,1)[4] FORECASTS FOR TRADE BALANCE
arima.tb <- mat

for (i in 1:n.origins){                                                         
  Origin        <- origin + (i - 1) / 4
  Data          <- window(d.tb, end = Origin)
  M             <- arima(Data, order = c(0, 0, 2), 
                         seasonal = list(order = c(0, 1, 1), period = 4))
  f             <- forecast(M, h = hmax)$mean
  arima.tb[i, ] <- f
}

d.tb.arima.f <- arima.tb[,h]; colnames(d.tb.arima.f) <- columns                 # ARIMA forecasts on trade balance


# AR(1) FORECASTS FOR REAL EXCHANGE RATE
ar.er <- mat

for (i in 1:n.origins){                                                         
  Origin     <- origin + (i - 1) / 4
  Data       <- window(d.er, end = Origin)
  M          <- arima(Data, order = c(1, 0, 0))
  f          <- forecast(M, h = hmax)$mean
  ar.er[i, ] <- f
}

d.er.ar1.f <- ar.er[,h]; colnames(d.er.ar1.f) <- columns                        # AR(1) forecasts on real exchange rates


#################################################
#   Forecast evaluation: Newey-West estimator   #
#################################################

# Real outcomes by horizon - trade balance
tb.o1 <- window(d.tb, start = 2008, end = c(2021, 4))                           # Outcomes h = 1
tb.o2 <- window(d.tb, start = c(2008, 2), end = c(2022, 1))                     # Outcomes h = 2
tb.o4 <- window(d.tb, start = c(2008, 4), end = c(2022, 3))                     # Outcomes h = 4
tb.o8 <- window(d.tb, start = c(2009, 4), end = c(2023, 3))                     # Outcomes h = 8

tb.o <- ts(matrix(NA, nrow = 56, ncol = 4), start = c(2008), frequency = 4)
colnames(tb.o) <- columns
tb.o[,1:4] <- c(tb.o1, tb.o2, tb.o4, tb.o8)                                     # Matrix with real outcomes (trade balance)

# Real outcomes by horizon - real exchange rate
er.o1 <- window(d.er, start = 2008, end = c(2021, 4))                           # Outcomes h = 1
er.o2 <- window(d.er, start = c(2008, 2), end = c(2022, 1))                     # Outcomes h = 2
er.o4 <- window(d.er, start = c(2008, 4), end = c(2022, 3))                     # Outcomes h = 4
er.o8 <- window(d.er, start = c(2009, 4), end = c(2023, 3))                     # Outcomes h = 8

er.o <- ts(matrix(NA, nrow = 56, ncol = 4), start = c(2008), frequency = 4)
colnames(er.o) <- columns
er.o[,1:4] <- c(er.o1, er.o2, er.o4, er.o8)                                     # Matrix with real outcomes (real exchange rate)                               

# Calculating forecast errors
fe.tb.var   <- tb.o - d.tb.var.f 
fe.er.var   <- er.o - d.er.var.f
fe.tb.arima <- tb.o - d.tb.arima.f 
fe.er.ar1   <- er.o - d.er.ar1.f

# Newey-West test
bias.test <- function(h, FE) {                                                 
  require(dynlm); require(lmtest); require(sandwich)
  model  <- dynlm(FE[, h] ~ 1)
  matrix <- NeweyWest(model, lag = h - 1)
  round(coeftest(model, vcov. = matrix)[[4]], 2)
}

# VAR trade balance
var.tb <- apply(t(1:4), 2, bias.test, fe.tb.var)
# VAR real exchange rate
var.er <- apply(t(1:4), 2, bias.test, fe.er.var)
# NW test on ARIMA trade balance
arima.tb <- apply(t(1:4), 2, bias.test, fe.tb.arima)
# VAR real exchange rate
ar1.er <- apply(t(1:4), 2, bias.test, fe.er.ar1)

NW.m <- matrix(NA, nrow = 4, ncol = 4); rownames(NW.m) <- columns; colnames(NW.m) <- c("NX VAR", "NX ARIMA", "RER VAR", "RER AR(1)")
NW.m[,] <- c(var.tb, arima.tb, var.er, ar1.er)
t(NW.m)                                                                         # High p-values; no bias.


######################
#   Compare models   #
######################

# Comparing models for forecasting trade balance
tb.1  <- dynlm(I(fe.tb.var[, 1]^2 - fe.tb.arima[, 1]^2) ~ 1)                    # h = 1
dmtb1 <- coeftest(tb.1, vcov. = NeweyWest(tb.1, lag = 1))                       # Fail to reject null of equal precision. P-value: 0.7831.

tb.2  <- dynlm(I(fe.tb.var[, 2]^2 - fe.tb.arima[, 2]^2) ~ 1)                    # h = 2
dmtb2 <- coeftest(tb.2, vcov. = NeweyWest(tb.2, lag = 1))                       # Fail to reject null of equal precision. P-value: 0.744.

tb.4  <- dynlm(I(fe.tb.var[, 3]^2 - fe.tb.arima[, 3]^2) ~ 1)                    # h = 4
dmtb4 <- coeftest(tb.4, vcov. = NeweyWest(tb.4, lag = 1))                       # Fail to reject null of equal precision. P-value: 0.5165.

tb.8  <- dynlm(I(fe.tb.var[, 4]^2 - fe.tb.arima[, 4]^2) ~ 1)                    # h = 8
dmtb8 <- coeftest(tb.8, vcov. = NeweyWest(tb.8, lag = 1))                       # Fail to reject null of equal precision. P-value: 0.43.

# Comparing models for forecasting real exchange rate
er.1  <- dynlm(I(fe.er.var[, 1]^2 - fe.er.ar1[, 1]^2) ~ 1)                      # h = 1
dmer1 <- coeftest(er.1, vcov. = NeweyWest(er.1, lag = 1))                       # Fail to reject null of equal precision. P-value: 0.1092.

er.2  <- dynlm(I(fe.er.var[, 2]^2 - fe.er.ar1[, 2]^2) ~ 1)                      # h = 2
dmer2 <- coeftest(er.2, vcov. = NeweyWest(er.2, lag = 1))                       # Fail to reject null of equal precision. P-value: 0.3231.

er.4  <- dynlm(I(fe.er.var[, 3]^2 - fe.er.ar1[, 3]^2) ~ 1)                      # h = 4
dmer4 <- coeftest(er.4, vcov. = NeweyWest(er.4, lag = 1))                       # Fail to reject null of equal precision. P-value: 0.2778.

er.8  <- dynlm(I(fe.er.var[, 4]^2 - fe.er.ar1[, 4]^2) ~ 1)                      # h = 8
dmer8 <- coeftest(er.8, vcov. = NeweyWest(er.8, lag = 1))                       # Fail to reject null of equal precision. P-value: 0.8599.

DM.m <- matrix(NA, nrow = 2, ncol = 4); rownames(DM.m) <- c("NX", "RER"); colnames(DM.m) <- columns
DM.m[1,] <- c(dmtb1[,4], dmtb2[,4], dmtb4[,4], dmtb8[,4])
DM.m[2,] <- c(dmer1[,4], dmer2[,4], dmer4[,4], dmer8[,4])
DM.m

