
#########******* Projet realisé par Sow Achta Demba ****** #############"
#LIBRAIRIE

# Installer les packages 
install.packages('PerformanceAnalytics')
install.packages('quantmod')
install.packages('MASS')
install.packages('mvtnorm')
install.packages('mnormt')
install.packages('rugarch')
install.packages('car')
install.packages('FinTS')
install.packages('fGarch')
install.packages('urca')
install.packages('rmgarch')
install.packages('tseries')
#options(digits=4)

# Charger les librairies
library(PerformanceAnalytics)
library(tseries)
library(quantmod)
library(rugarch)
library(car)
library(FinTS)
library(utils)
library(fGarch)
library(urca)
library(rmgarch)

# Parametrer les chiffres apres la virgule '
options(digits=4)

# Téléchargement des données de Tesla
symbol.vec = c("TSLA")
loadSymbols(symbol.vec, from ="2012-12-31", to = "2022-12-31")
colnames(TSLA)
start(TSLA)
end(TSLA)

# Selectionnons les prix ajustes de la série : 
TSLA= TSLA[, "TSLA.Adjusted", drop=F]
plot(TSLA)

# Graphique du prix ajusté
dataToPlot1 = cbind(TSLA)
colnames(dataToPlot1) = c("CoursTesla") 
plot.zoo(dataToPlot1, main="Evolution du cours de TSLA", col=c("green"))
plot.zoo(TSLA, main="Evolution du cours", col=c("green"))

# Regardons la presence de valeurs manquantes 
sapply(TSLA,function(TSLA.Adjusted) sum(is.na(TSLA.Adjusted)))  
# Aucune valeur manquante dans notre série

# calculate log-returns for GARCH analysis
TSLA.ret = CalculateReturns(TSLA, method="log")

# Enlever la 1ère valeur manquante
TSLA.ret = TSLA.ret[-1,]
colnames(TSLA.ret) ="TSLA"
plot(TSLA.ret)
# Histogramme et densité de la série (rendement)
hist(TSLA.ret,xlim = c(-0.06,0.06),breaks = 100, main="Densité des actionS de TSLA", col="pink", freq = FALSE, lwd=5)
d=density(TSLA.ret)
lines(d,col="red")

#' # visualize data de notre base Tesla
plot(TSLA)
hist(TSLA,main="Histogram of TSLA",freq=FALSE, col="pink")
hist(TSLA.ret,main="Histogram of TSLA.ret",freq=FALSE, col="red")


# Statistiques descriptives 
table.Stats(TSLA.ret)

#Graphique
options(repr.plot.res = 300, repr.plot.height = 5) 
candleChart(TSLA, type = "line", theme = "white", show.grid = T)

# Test de racine unitaire "KPSS" : H0: abscence de racine unitaire = stationarité
summary(ur.kpss(TSLA,type="tau")) 
#' test-statistic is: 4.822>2  rejet ho significatifité du test non stationnaire
# à voir on rejette ou pas : notre action est presistant 

# Test de racine unitaire "ADF" : H0: racine unitaire = non stationnarité 
df=ur.df(TSLA.ret,type="trend",lags=30)
summary(df)
#' on remarque que jusqu'au 30ème retard la p-value de notre série est > 5% 

# hypothèse nulle rejeté jusqu'à l'ordre ? donc stationnarité à 5 %

# Graphiques des rendement, rendements au carré et rendements absolus

#' 
dataToPlot = cbind(TSLA.ret, TSLA.ret^2, abs(TSLA.ret)) 
colnames(dataToPlot) = c("Returns", "Returns^2", "abs(Returns)") 
plot.zoo(dataToPlot, main="TSLA Daily Returns", col="green")

# Graphiques d'ACF des rendement, rendements au carré et rendements absolus
par(mfrow=c(3,2))
acf(TSLA.ret, plot=TRUE, main="TESLA Returns")
pacf(TSLA.ret,plot=TRUE, main="TESLA Returns")
acf(TSLA.ret^2,plot=TRUE, main="TESLA Returns^2")
pacf(TSLA.ret^2,plot=TRUE, main="TESLA Returns^2")
acf(abs(TSLA.ret),plot=TRUE, main="TESLA abs(Returns)")
pacf(abs(TSLA.ret),plot=TRUE, main="TESLA abs(Returns)")
par(mfrow=c(1,1))

#' On teste l'effet de notre rendement qu carré
# Ljung box sur les rendement au carré : on rejette l'hypo de non Auto-Correlation
Box.test(coredata(TSLA.ret), type="Ljung-Box", lag = 24)
Box.test(coredata(TSLA.ret^2), type="Ljung-Box", lag = 24)
Box.test(coredata(abs(TSLA.ret)), type="Ljung-Box", lag = 24)
#' à voir : "on rejette tres forte l'hypothese d'autocorellation on a une volatilité non constante"

for(i in 1:24){
  ljung.test <- Box.test(TSLA.ret^2,lag=i,type=c("Ljung-Box"))
  print(ljung.test)}

# Engle's LM test
ArchTest(TSLA.ret)
ArchTest(TSLA.ret^2)
ArchTest(abs(TSLA.ret))
# à verifier: notre p-value =2e-16 < 0,05 donc on rejette HO : présence d'effet ARCH


######### Estimer un ARCH(1) de la série "tesla" avec la distribution de Student:

# ARCH(1) avec seulement une constante 
arch11.st.spec = ugarchspec(variance.model = list(garchOrder=c(1,0)), mean.model = list(armaOrder=c(0,0)), distribution.model = "sstd")
TSLA.arch11.st.fit = ugarchfit(spec=arch11.st.spec, data=TSLA.ret,solver.control=list(trace = 1))
TSLA.arch11.st.fit

arch11.st.spec = ugarchspec(variance.model = list(garchOrder=c(1,0)), mean.model = list(armaOrder=c(0,0)), fixed.pars=list(mu =0.001510, omega=0.001271 , alpha1=0.193887, skew=0.987459, shape=3.093212))
set.seed(123)
arch11.st.sim = ugarchpath(arch11.st.spec, n.sim=1000)

# Représenter l'ACF des séries simulées et la volatilité conditionnelle
par(mfrow=c(3,1))
plot(arch11.st.sim, which=2)
plot(arch11.st.sim, which=1)
par(mfrow=c(1,1))

par(mfrow=c(3,1))
acf(arch11.st.sim@path$seriesSim,plot=TRUE, main="Returns")
#pacf(arch11.st.sim@path$seriesSim,plot=TRUE, main="Returns")
acf(arch11.st.sim@path$seriesSim^2,plot=TRUE, main="Returns^2")
#pacf(arch11.st.sim@path$seriesSim^2,plot=TRUE, main="Returns^2")
acf(abs(arch11.st.sim@path$seriesSim),plot=TRUE, main="abs(Returns)")
#pacf(abs(arch11.st.sim@path$seriesSim),plot=TRUE, main="abs(Returns)")
par(mfrow=c(1,1))
########## Estimer un ARCH(1) de la série "TESLA" avec la distribution normale :

arch11.spec = ugarchspec(variance.model = list(garchOrder=c(1,0)),
                         mean.model = list(armaOrder=c(0,0)))
TSLA.arch11.fit = ugarchfit(spec=arch11.spec, data=TSLA.ret,
                           solver.control=list(trace = 1))

# ugarchfiT pour estimer les paramètres 
TSLA.arch11.fit

# specify arch(1) model ' a voir notre mu et autre
arch11.spec = ugarchspec(variance.model = list(garchOrder=c(1,0)), mean.model = list(armaOrder=c(0,0)), fixed.pars=list(mu =0.0017038, omega=0.0012777 , alpha1=0.1955544))

#arch11.spec

#modele_arch1_norm <- garchFit(formula=~garch(1,0),data=TSLA.ret,trace=F,cond.dist=c("norm"))
#summary(modele_arch1_norm)

set.seed(123)
arch11.sim = ugarchpath(arch11.spec, n.sim=1000)

# Représenter l'ACF des séries simulées et la volatilité conditionnelle
par(mfrow=c(3,1))
plot(arch11.sim, which=2)
plot(arch11.sim, which=1)
par(mfrow=c(1,1))

par(mfrow=c(3,1))
acf(arch11.sim@path$seriesSim,plot=TRUE, main="Returns")
#pacf(arch11.sim@path$seriesSim,plot=TRUE, main="Returns")
acf(arch11.sim@path$seriesSim^2,plot=TRUE, main="Returns^2")
#pacf(arch11.sim@path$seriesSim^2,plot=TRUE, main="Returns^2")
acf(abs(arch11.sim@path$seriesSim),plot=TRUE, main="abs(Returns)")
#pacf(abs(arch11.sim@path$seriesSim),plot=TRUE, main="abs(Returns)")
par(mfrow=c(1,1))

# il ya encore autocorrelation des residus dans les rendements au carre et en valeur absolue
#plot(TSLA.arch11.fit)


# qqplot returns with Normal dist and st dist returns
par(mfrow=c(2,1))
qqPlot(arch11.sim@path$seriesSim, main="ARCH(1) TESLA norm-QQplot Returns",col='purple')
qqPlot(arch11.st.sim@path$seriesSim, main="ARCH(1) TESLA st-QQplot Returns",col='pink')
par(mfrow=c(1,1))

# 0 '
par(mfrow=c(2,1))
plot(TSLA.arch11.fit, which=9)
plot(TSLA.arch11.st.fit, which=8)
par(mfrow=c(2,2))


#####################################################################


#' A Verifier si on n'a pas des auto on s'arrete

##### Estimer un ARCH(2) de la série "TSLA" avec la distribution de Student

# On specifier ARCH(2) avec seulement une constante 
arch2.st.spec = ugarchspec(variance.model = list(garchOrder=c(2,0)), 
                           mean.model = list(armaOrder=c(0,0)),
                           distribution.model = "sstd")
TSLA.arch2.st.fit = ugarchfit(spec=arch2.st.spec, data=TSLA.ret,solver.control=list(trace = 1)) 

#ugarchfiT pour estimer les paramètres
TSLA.arch2.st.fit

# specifier arch(2) model
arch2.st.spec = ugarchspec(variance.model = list(garchOrder=c(2,0)), 
                           mean.model = list(armaOrder=c(0,0)),
                           fixed.pars=list(mu = 0.002007 , omega=0.000941 , alpha1=  0.166246, alpha2=0.257518 , skew=1.003361  , shape=3.355494 ))

arch2.st.spec
modele_arch2_st <- garchFit(formula=~garch(2,0),data=TSLA.ret,trace=F,cond.dist=c("std"))
summary(modele_arch2_st)

set.seed(123)
arch2.st.sim = ugarchpath(arch2.st.spec, n.sim=1000)

par(mfrow=c(3,2))
acf(arch2.st.sim@path$seriesSim, plot=TRUE, main="Returns")
pacf(arch2.st.sim@path$seriesSim, plot=TRUE, main="Returns")
acf(arch2.st.sim@path$seriesSim^2,plot=TRUE, main="Returns^2")
pacf(arch2.st.sim@path$seriesSim^2,plot=TRUE, main="Returns^2")
acf(abs(arch2.st.sim@path$seriesSim), plot=TRUE, main="abs(Returns)")
pacf(abs(arch2.st.sim@path$seriesSim), plot=TRUE, main="abs(Returns)")
par(mfrow=c(1,1))
# 

#' A VERIFIER "il y a encore autocorrelation des residus


###### Estimer un ARCH(2) de la série "TSLA" avec la distribution normale

arch2.spec = ugarchspec(variance.model = list(garchOrder=c(2,0)),
                        mean.model = list(armaOrder=c(0,0)))
TSLA.arch2.fit = ugarchfit(spec=arch2.spec, data=TSLA.ret,
                          solver.control=list(trace = 1))

#ugarchfiT pour estimer les paramètres
TSLA.arch2.fit

#' on constate qu'on a toujours un problème de convergence avec la normal de notre série
# specifier arch(2) model
arch2.spec = ugarchspec(variance.model = list(garchOrder=c(2,0)), 
                        mean.model = list(armaOrder=c(0,0)),
                        fixed.pars=list(mu =0.002049, omega=0.000867 , alpha1=0.113648, alpha2=0.225007 ))

arch2.spec
modele_arch2_norm <- garchFit(formula=~garch(2,0),data=TSLA.ret,trace=F,cond.dist=c("norm"))
summary(modele_arch2_norm)

# faisons la simulation de notre ARCH2
set.seed(123)
arch2.sim = ugarchpath(arch2.spec, n.sim=1000)

par(mfrow=c(3,2))
acf(arch2.sim@path$seriesSim,plot=TRUE, main="Returns")
#pacf(arch2.sim@path$seriesSim,plot=TRUE, main="Returns")
acf(arch2.sim@path$seriesSim^2,plot=TRUE, main="Returns^2")
#pacf(arch2.sim@path$seriesSim^2,plot=TRUE, main="Returns^2")
acf(abs(arch2.sim@path$seriesSim), plot=TRUE, main="abs(Returns)")
#pacf(abs(arch2.sim@path$seriesSim), plot=TRUE, main="abs(Returns)")
par(mfrow=c(1,1))


par(mfrow=c(1,2))
qqPlot(arch2.sim@path$seriesSim, main="ARCH(2) TESLA norm-QQplot Returns")
qqPlot(arch2.st.sim@path$seriesSim, main="ARCH(2) TESLA st-QQplot Returns")
par(mfrow=c(2,2))

#plot(TSLA.arch2.fit, which=1)
######################################################################

###### Estimer un ARCH(3) de la série "TSLA" avec la distribution de Student

# specifier ARCH(3) avec seulement une constante 
arch3.st.spec = ugarchspec(variance.model = list(garchOrder=c(3,0)), 
                           mean.model = list(armaOrder=c(0,0)),
                           distribution.model = "sstd")
TSLA.arch3.st.fit = ugarchfit(spec=arch3.st.spec, data=TSLA.ret, solver.control=list(trace = 1))

#ugarchfiT pour estimer les paramètres
TSLA.arch3.st.fit

# specifier arch(3) model
arch3.st.spec = ugarchspec(variance.model = list(garchOrder=c(3,0)), 
                           mean.model = list(armaOrder=c(0,0)),
                           fixed.pars=list(mu =  0.001748  , omega=0.000795 , alpha1= 0.140745 , alpha2=0.229569, alpha3=0.154836, skew=0.992569  , shape=3.488087 ))

arch3.st.spec

modele_arch3_st <- garchFit(formula=~garch(3,0),data=TSLA.ret,trace=F,cond.dist=c("std"))
summary(modele_arch3_st)
#' Simulation ARCH3
set.seed(123)
arch3.st.sim = ugarchpath(arch3.st.spec, n.sim=1000)
# graphique des autocorrelation partielle et totale

par(mfrow=c(3,2))
acf(arch3.st.sim@path$seriesSim,plot=TRUE, main="Returns")
pacf(arch3.st.sim@path$seriesSim,plot=TRUE, main="Returns")
acf(arch3.st.sim@path$seriesSim^2, plot=TRUE, main="Returns^2")
pacf(arch3.st.sim@path$seriesSim^2, plot=TRUE, main="Returns^2")
acf(abs(arch3.st.sim@path$seriesSim), plot=TRUE, main="abs(Returns)")
pacf(abs(arch3.st.sim@path$seriesSim), plot=TRUE, main="abs(Returns)")
par(mfrow=c(1,1))
# il y a encore autocorrelation des residus dans les rendements au carre et en valeur absolue mais un peu moins significative

###### Estimer un ARCH(3) de la série "TSLA" avec la distribution normale

arch3.spec = ugarchspec(variance.model = list(garchOrder=c(3,0)),
                        mean.model = list(armaOrder=c(0,0)))
TSLA.arch3.fit = ugarchfit(spec=arch3.spec, data=TSLA.ret,
                          solver.control=list(trace = 1))

# ugarchfiT pour estimer les paramètres
TSLA.arch3.fit

# specifier arch(3) model
arch3.spec = ugarchspec(variance.model = list(garchOrder=c(3,0)), 
                       mean.model = list(armaOrder=c(0,0)),
                        fixed.pars=list(mu =0.001617, omega=0.000760 , alpha1=0.090883, alpha2=0.199341, alpha3=0.133950 ))

arch3.spec

# simulation de notre serie
set.seed(123)
arch3.sim = ugarchpath(arch3.spec, n.sim=1000)

par(mfrow=c(3,2))
acf(arch3.sim@path$seriesSim, plot=TRUE, main="Returns")
pacf(arch3.sim@path$seriesSim, plot=TRUE, main="Returns")
acf(arch3.sim@path$seriesSim^2,plot=TRUE, main="Returns^2")
pacf(arch3.sim@path$seriesSim^2,plot=TRUE, main="Returns^2")
acf(abs(arch3.sim@path$seriesSim), plot=TRUE, main="abs(Returns)")
pacf(abs(arch3.sim@path$seriesSim), plot=TRUE, main="abs(Returns)")
par(mfrow=c(1,1))


par(mfrow=c(1,2))
qqPlot(arch3.sim@path$seriesSim, main="ARCH(3) TESLA norm-QQplot Returns",col='pink')
qqPlot(arch3.st.sim@path$seriesSim,  main="ARCH(3) TESLA st-QQplot Returns",col='red')
par(mfrow=c(2,2))

plot(TSLA.arch3.fit, which=1)
#' on remarque que les residus au carré restent toujours auto corrélé cependant il nous plusieurs retard pour effacer cette auto correlation 
#continuer apres le ARCH1 ne change rien, toujours autocorrelation des residus, il faudrait trop de retards pour l'effacer, on passe au GARCH(1,1)


#######################################

#### Estimate GARCH(1,1)


#### Estimate GARCH(1,1) "TESLA" avec une distributionde student

# specify GARCH(1) model with only constant in mean equation

garch11.st.spec = ugarchspec(variance.model = list(garchOrder=c(1,1)), 
                             mean.model = list(armaOrder=c(0,0)),
                             distribution.model = "sstd")
TSLA.garch11.st.fit = ugarchfit(spec=garch11.st.spec, data=TSLA.ret, solver.control=list(trace = 1)) 
TSLA.garch11.st.fit


# use extractor functions

# unconditional mean in mean equation
uncmean(TSLA.garch11.st.fit)

# unconditional variance: omega/(alpha1 + beta1)
uncvariance(TSLA.garch11.st.fit)

# persistence: alpha1 + beta1
persistence(TSLA.garch11.st.fit)

#' On a 0.9967 notre serie de tesla est très persistente

# half-life:
halflife(TSLA.garch11.st.fit)

#' pour converger vers la il lui faut 210.1 (presque 11 mois de jours ouvert)


# residuals: eps(t)
plot.ts(residuals(TSLA.garch11.st.fit), ylab="eps(t)", col="red")
abline(h=0)

# sigma(t) = conditional volatility
plot.ts(sigma(TSLA.garch11.st.fit), ylab="sigma(t)", col="purple")

#### simulate GARCH(1,1) process

# specify Garch(1,1) model

garch11.st.spec = ugarchspec(variance.model = list(garchOrder=c(1,1)), 
                            mean.model = list(armaOrder=c(0,0)),
                             fixed.pars=list(mu = 0.001398 , omega=0.000012 , alpha1=0.045775 , beta1=0.950892 , skew=0.982249  , shape=3.660383 ))

garch11.st.spec


set.seed(123)
garch11.st.sim = ugarchpath(garch11.st.spec, n.sim=1000)


# use the plot method to plot simulated series and conditional volatilities
par(mfrow=c(2,1))
plot(garch11.st.sim, which=2)
plot(garch11.st.sim, which=1)
par(mfrow=c(1,1))

par(mfrow=c(3,2))
acf(garch11.st.sim@path$seriesSim,plot=TRUE, main="Returns")
pacf(garch11.st.sim@path$seriesSim,plot=TRUE, main="Returns")
acf(garch11.st.sim@path$seriesSim^2,plot=TRUE, main="Returns^2")
pacf(garch11.st.sim@path$seriesSim^2,plot=TRUE, main="Returns^2")
acf(abs(garch11.st.sim@path$seriesSim),plot=TRUE, main="abs(Returns)")
pacf(abs(garch11.st.sim@path$seriesSim),plot=TRUE, main="abs(Returns)")
par(mfrow=c(1,1))

# illustrate plot method
#plot(TSLA.garch11.st.fit)

# use qqPlot() function from car package
#qqPlot(garch11.st.sim@path$seriesSim, ylab="GARCH(1,1) TESLA st-QQplot Returns",col='purple')

#### Estimate GARCH(1,1) "TSLA" avec une distribution normale

# specify GARCH(1,1) model with only constant in mean equation
garch11.spec = ugarchspec(variance.model = list(garchOrder=c(1,1)), 
                          mean.model = list(armaOrder=c(0,0)))
TSLA.garch11.fit = ugarchfit(spec=garch11.spec, data=TSLA.ret,
                            solver.control=list(trace = 1))                          


# show garch fit
TSLA.garch11.fit

# residuals: eps(t)
plot.ts(residuals(TSLA.garch11.fit), ylab="eps(t)", col="red")
abline(h=0)

# sigma(t) = conditional volatility
plot.ts(sigma(TSLA.garch11.fit), ylab="sigma(t)", col="red")


## simulate GARCH(1,1) process

# specify GARCH(1,1) model
garch11.spec = ugarchspec(variance.model = list(garchOrder=c(1,1)), 
                          mean.model = list(armaOrder=c(0,0)),
                          fixed.pars=list(mu =0.001111 , omega=0.000012, alpha1=0.040088,
                                          beta1 =0.951300))

set.seed(123)
garch11.sim = ugarchpath(garch11.spec, n.sim=1000)

# use the plot method to plot simulated series and conditional volatilities
par(mfrow=c(2,1))
plot(garch11.sim, which=2)
plot(garch11.sim, which=1)
par(mfrow=c(1,1))

par(mfrow=c(3,2))
acf(garch11.sim@path$seriesSim, plot=TRUE, main="Returns")
pacf(garch11.sim@path$seriesSim, plot=TRUE, main="Returns")
acf(garch11.sim@path$seriesSim^2, plot=TRUE, main="Returns^2")
pacf(garch11.sim@path$seriesSim^2, plot=TRUE, main="Returns^2")
acf(abs(garch11.sim@path$seriesSim), plot=TRUE,main="abs(Returns)")
pacf(abs(garch11.sim@path$seriesSim), plot=TRUE,main="abs(Returns)")
par(mfrow=c(1,1))

# illustrate plot method 0 '
#plot(TSLA.garch11.fit)

par(mfrow=c(2,2))
plot(TSLA.garch11.fit, which=1)
plot(TSLA.garch11.fit, which=9)
plot(TSLA.garch11.st.fit, which=1)
plot(TSLA.garch11.st.fit, which=9)
par(mfrow=c(1,1))



##############################################################################
# Engle-Ng sign bias test
signbias(TSLA.arch11.st.fit)
signbias(TSLA.arch11.fit)
signbias(TSLA.arch2.st.fit)
# on a un probleme de convergence avec la normal
#signbias(TSLA.arch2.fit)
signbias(TSLA.arch3.st.fit)
signbias(TSLA.arch3.fit)

signbias(TSLA.garch11.st.fit)
signbias(TSLA.garch11.fit)

#############################################################################

#### Asymmetric garch

# Engle-Ng sign bias test
signbias(TSLA.garch11.st.fit)

# Nelson's egarch model
egarch1.spec = ugarchspec(variance.model=list(model="eGARCH",
                                              garchOrder=c(1,1)),
                          mean.model=list(armaOrder=c(0,0)))

TSLA.egarch1.fit = ugarchfit(egarch1.spec, TSLA.ret)

TSLA.egarch1.fit


#### GJR garch model
gjrgarch1.spec = ugarchspec(variance.model=list(model="gjrGARCH",
                                                garchOrder=c(1,1)),
                            mean.model=list(armaOrder=c(0,0)))

TSLA.gjrgarch1.fit = ugarchfit(gjrgarch1.spec, TSLA.ret)
TSLA.gjrgarch1.fit


# TESLA
nic.TSLA.garch1 = newsimpact(TSLA.garch11.st.fit)
nic.TSLA.egarch1 = newsimpact(TSLA.egarch1.fit)
nic.TSLA.gjrgarch1 = newsimpact(TSLA.gjrgarch1.fit)

# compare information criteria
model.list = list(garch1 = TSLA.garch11.st.fit,
                  egarch1 = TSLA.egarch1.fit,
                  gjrgarch1 = TSLA.gjrgarch1.fit)
info.mat = sapply(model.list, infocriteria)
rownames(info.mat) = rownames(infocriteria(TSLA.garch11.st.fit))
info.mat

# show news impact curve from estimated garch(1,1) and egarch(1,1)
par(mfrow=c(2,2))
plot(nic.TSLA.garch1$zx, type="l", lwd=2, col="blue", main="GARCH(1,1)", 
     nic.TSLA.garch1$zy, ylab=nic.TSLA.garch1$yexpr, xlab=nic.TSLA.garch1$xexpr)
plot(nic.TSLA.egarch1$zx, type="l", lwd=2, col="purple", main="EGARCH(1,1)", 
     nic.TSLA.egarch1$zy, ylab=nic.TSLA.egarch1$yexpr, xlab=nic.TSLA.egarch1$xexpr)
plot(nic.TSLA.gjrgarch1$zx, type="l", lwd=2, col="pink", main="GjrGARCH(1,1)", 
     nic.TSLA.gjrgarch1$zy, ylab=nic.TSLA.gjrgarch1$yexpr, xlab=nic.TSLA.gjrgarch1$xexpr)
par(mfrow=c(1,1))


######## VAR
####Forecast 

TSLA.garch11.fcst = ugarchforecast(TSLA.garch11.st.fit, n.ahead=100)
TSLA.garch11.fcst

#' d'après cette prevision, on remarque que jusqu'a T=100 periode le sigma de la serie TESLA augmente


#########################************ RENAULT *************############################


# Télécharger les données de RENAULT
symbol.vec = c("RNLSY")
loadSymbols(symbol.vec, from ="2012-12-31", to = "2022-12-31")
colnames(RNLSY)
start(RNLSY)
end(RNLSY)

# Selectionner les prix ajustes de la série : 
RNLSY = RNLSY[, "RNLSY.Adjusted", drop=F]
plot(RNLSY)

# Graphique du prix ajusté
dataToPlot1 = cbind(RNLSY)
colnames(dataToPlot1) = c("CoursRenault") 
plot.zoo(dataToPlot1, main="Evolution du cours Renault", col=c("red"))
plot.zoo(RNLSY, main="Evolution du cours", col=c("red"))


# Regarder la presence de valeurs manquantes 
sapply(RNLSY,function(RNLSY.Adjusted) sum(is.na(RNLSY.Adjusted)))  
# Aucune valeur manquante dans notre série

# calculate log-returns for GARCH analysis
RNLSY.ret = CalculateReturns(RNLSY, method="log")

# Enlever la 1ère valeur manquante
RNLSY.ret = RNLSY.ret[-1,]
colnames(RNLSY.ret) ="RNLSY"
plot(RNLSY.ret)

# Statistiques descriptives 
table.Stats(RNLSY.ret)

# Histogramme et densité de la série (rendement)
hist(RNLSY.ret,xlim = c(-0.06,0.06),breaks = 150, main="Densité des actions Renault", col="yellow", freq = FALSE, lwd=5)
d=density(RNLSY.ret)
lines(d,col="red")

#Graphique
options(repr.plot.res = 300, repr.plot.height = 5) 
candleChart(RNLSY, type = "line", theme = "white", show.grid = T)

# Test de racine unitaire "KPSS" : H0: abscence de racine unitaire = stationarité
summary(ur.kpss(RNLSY,type="tau")) 
# On rejette pas H0 

# Test de racine unitaire "ADF" : H0: racine unitaire = non stationnarité 
df=ur.df(RNLSY.ret,type="trend",lags=30)
summary(df)

# Graphiques des rendement, rendements au carré et rendements absolus
dataToPlot = cbind(RNLSY.ret, RNLSY.ret^2, abs(RNLSY.ret)) 
colnames(dataToPlot) = c("Returns", "Returns^2", "abs(Returns)") # On les renomme
plot.zoo(dataToPlot, main="RNLSY Daily Returns", col="red")

# Graphiques d'ACF des rendement, rendements au carré et rendements absolus
par(mfrow=c(3,2))
acf(RNLSY.ret, plot=TRUE, main="Renault Returns")
pacf(RNLSY.ret, plot=TRUE, main="Renault Returns")
acf(RNLSY.ret^2, plot=TRUE,  main="Renault Returns^2")
pacf(RNLSY.ret^2, plot=TRUE,  main="Renault Returns^2")
acf(abs(RNLSY.ret), plot=TRUE,  main="Renault abs(Returns)")
pacf(abs(RNLSY.ret), plot=TRUE,  main="Renault abs(Returns)")
par(mfrow=c(1,1))

# Lyung box sur les rendement au carré : on rejette l'hypo de non AC : on a de l'effet garch
#
Box.test(coredata(RNLSY.ret), type="Ljung-Box", lag = 24)
Box.test(coredata(RNLSY.ret^2), type="Ljung-Box", lag = 24)
Box.test(coredata(abs(RNLSY.ret)), type="Ljung-Box", lag = 24)
#' à voir : "on rejette tres forte l'hypothese d'autocorellation on a une volatilité non constante"

for(i in 1:24){
  ljung.test <- Box.test(RNLSY.ret^2,lag=i,type=c("Ljung-Box"))
  print(ljung.test)}

# Engle's LM test
ArchTest(RNLSY.ret)
ArchTest(RNLSY.ret^2)
ArchTest(abs(RNLSY.ret))


#' A verifier
# p-value = 0.02 < 0,05 donc on rejette HO : présence d'effet ARCH


######### Estimer un ARCH(1) de la série "RNLSY" avec la distribution de Student:

# ARCH(1) avec seulement une constante 
arch11.st.spec = ugarchspec(variance.model = list(garchOrder=c(1,0)), 
                            mean.model = list(armaOrder=c(0,0)),
                            distribution.model = "sstd")
RNLSY.arch11.st.fit = ugarchfit(spec=arch11.st.spec, data=RNLSY.ret, solver.control=list(trace = 1))

# ugarchfiT pour estimer les paramètres
RNLSY.arch11.st.fit

# Modèle ARCH(1)
#

arch11.st.spec = ugarchspec(variance.model = list(garchOrder=c(1,0)), 
                            mean.model = list(armaOrder=c(0,0)),
                            fixed.pars=list(mu = -0.000163 , omega=0.000577 , alpha1= 0.388480  , skew=0.996139  , shape=3.364085 ))

modele_arch1_st <- garchFit(formula=~garch(1,0),data=RNLSY.ret,trace=F,cond.dist=c("std"))
summary(modele_arch1_st)

class(arch11.st.spec) # GARCH(1,0)= ARCH(1)
summary(arch11.st.spec)
set.seed(123)

arch11.st.sim = ugarchpath(arch11.st.spec, n.sim=1000) # On resimule les rendements à partir de ce modèle
#arch11.st.spec

# Représenter les séries simulées et la volatilité conditionnelle
par(mfrow=c(2,1))
plot(arch11.st.sim, which=2)
plot(arch11.st.sim, which=1)
par(mfrow=c(1,1))

# AC de nos séries simulées
par(mfrow=c(3,1))
acf(arch11.st.sim@path$seriesSim, plot=TRUE, main="Returns")
acf(arch11.st.sim@path$seriesSim^2, plot=TRUE, main="Returns^2")
acf(abs(arch11.st.sim@path$seriesSim), plot=TRUE, main="abs(Returns)")
par(mfrow=c(1,1))
# il ya encore autocorrelation des residus 

qqPlot(arch11.st.sim@path$seriesSim, xlab="ARCH(1) Renault st-QQplot Returns")

########## Estimer un ARCH(1) de la série "RNLSY" avec la distribution normale :  

arch11.spec = ugarchspec(variance.model = list(garchOrder=c(1,0)),
                         mean.model = list(armaOrder=c(0,0)))
RNLSY.arch11.fit = ugarchfit(spec=arch11.spec, data=RNLSY.ret,
                             solver.control=list(trace = 1)) 

# ugarchfiT pour estimer les paramètres
RNLSY.arch11.fit

# specify arch(1) model
arch11.spec = ugarchspec(variance.model = list(garchOrder=c(1,0)), 
                         mean.model = list(armaOrder=c(0,0)),
                         fixed.pars=list(mu =0.000064, omega=0.000498 , alpha1=0.482647 ))

arch11.spec

#modele_arch1_norm <- garchFit(formula=~garch(1,0),data=RNLSY.ret,trace=F,cond.dist=c("norm"))
#summary(modele_arch1_norm)

set.seed(123)
arch11.sim = ugarchpath(arch11.spec, n.sim=1000)

# Représenter l'ACF des séries simulées et la volatilité conditionnelle
par(mfrow=c(2,1))
plot(arch11.sim, which=2)
plot(arch11.sim, which=1)
par(mfrow=c(1,1))

par(mfrow=c(3,1))
acf(arch11.sim@path$seriesSim, plot=TRUE, main="Returns")
acf(arch11.sim@path$seriesSim^2, plot=TRUE, main="Returns^2")
acf(abs(arch11.sim@path$seriesSim), plot=TRUE, main="abs(Returns)")
par(mfrow=c(1,1))
# il ya encore autocorrelation des residus dans les rendements au carre et en valeur absolue
#plot(RNLSY.arch11.fit)

qqPlot(arch11.sim@path$seriesSim, main="ARCH(1) Renault norm-QQplot Returns")
# se rapporche plus de la normale

# qqplot returns with Normal dist and st dist returns
par(mfrow=c(1,2))
qqPlot(arch11.sim@path$seriesSim, main="ARCH(1) Renault norm-QQplot Returns")
qqPlot(arch11.st.sim@path$seriesSim, main="ARCH(1) Renault st-QQplot Returns")
par(mfrow=c(2,2))

par(mfrow=c(1,2))
plot(RNLSY.arch11.fit, which=10)
plot(RNLSY.arch11.st.fit, which=8)
par(mfrow=c(2,2))


#####################################################################


##### Estimer un ARCH(2) de la série "RNLSY" avec la distribution de Student

# On specifier ARCH(2) avec seulement une constante 
arch2.st.spec = ugarchspec(variance.model = list(garchOrder=c(2,0)), 
                           mean.model = list(armaOrder=c(0,0)),
                           distribution.model = "sstd")
RNLSY.arch2.st.fit = ugarchfit(spec=arch2.st.spec, data=RNLSY.ret, solver.control=list(trace = 1)) 

#ugarchfiT pour estimer les paramètres
RNLSY.arch2.st.fit

# specifier arch(2) model
arch2.st.spec = ugarchspec(variance.model = list(garchOrder=c(2,0)), 
                           mean.model = list(armaOrder=c(0,0)),
                           fixed.pars=list(mu =-0.000156 , omega=0.000412  , alpha1=0.265578  , alpha2=0.325911 , skew=0.994261  , shape=3.711770 ))

arch2.st.spec
modele_arch2_st <- garchFit(formula=~garch(2,0),data=RNLSY.ret,trace=F,cond.dist=c("std"))
summary(modele_arch2_st)

set.seed(123)
arch2.st.sim = ugarchpath(arch2.st.spec, n.sim=1000)

par(mfrow=c(3,1))
acf(arch2.st.sim@path$seriesSim, plot=TRUE, main="Returns")
acf(arch2.st.sim@path$seriesSim^2,plot=TRUE, main="Returns^2")
acf(abs(arch2.st.sim@path$seriesSim), plot=TRUE, main="abs(Returns)")
par(mfrow=c(1,1))
# il y a encore autocorrelation des residus


###### Estimer un ARCH(2) de la série "RNLSY" avec la distribution normale : 

arch2.spec = ugarchspec(variance.model = list(garchOrder=c(2,0)),
                        mean.model = list(armaOrder=c(0,0)))
RNLSY.arch2.fit = ugarchfit(spec=arch2.spec, data=RNLSY.ret,
                            solver.control=list(trace = 1)) 

# ugarchfiT pour estimer les paramètres
RNLSY.arch2.fit

# specifier arch(2) model
arch2.spec = ugarchspec(variance.model = list(garchOrder=c(2,0)), 
                        mean.model = list(armaOrder=c(0,0)),
                        fixed.pars=list(mu =0.032554, omega=0.000004 , alpha1=0.570719, alpha2=0.421362 ))

arch2.spec
#modele_arch2_norm <- garchFit(formula=~garch(2,0),data=RNLSY.ret,trace=F,cond.dist=c("norm"))
#summary(modele_arch2_norm)


set.seed(123)
arch2.sim = ugarchpath(arch2.spec, n.sim=1000)

par(mfrow=c(3,1))
acf(arch2.sim@path$seriesSim, plot=TRUE, main="Returns")
acf(arch2.sim@path$seriesSim^2, plot=TRUE, main="Returns^2")
acf(abs(arch2.sim@path$seriesSim), plot=TRUE, main="abs(Returns)")
par(mfrow=c(1,1))


par(mfrow=c(1,2))
qqPlot(arch2.sim@path$seriesSim, main="ARCH(2) Renault norm-QQplot Returns")
qqPlot(arch2.st.sim@path$seriesSim, main="ARCH(2) Renault st-QQplot Returns")
par(mfrow=c(2,2))

par(mfrow=c(1,2))
plot(RNLSY.arch2.fit, which=10)
plot(RNLSY.arch2.st.fit, which=10)
par(mfrow=c(2,2))

# on remarque que les residus sont oujours corrélés
######################################################################

###### Estimer un ARCH(3) de la série "Renault" avec la distribution de Student

# specifier ARCH(3) avec seulement une constante 
arch3.st.spec = ugarchspec(variance.model = list(garchOrder=c(3,0)), 
                           mean.model = list(armaOrder=c(0,0)),
                           distribution.model = "sstd")
RNLSY.arch3.st.fit = ugarchfit(spec=arch3.st.spec, data=RNLSY.ret, solver.control=list(trace = 1)) 

#ugarchfiT pour estimer les paramètres
RNLSY.arch3.st.fit

# specifier arch(3) model
arch3.st.spec = ugarchspec(variance.model = list(garchOrder=c(3,0)), 
                           mean.model = list(armaOrder=c(0,0)),
                           fixed.pars=list(mu = -0.000327  , omega=0.000340 , alpha1= 0.211085 , alpha2=0.293345, alpha3=0.172562, skew=0.984557  , shape=3.905396 ))

arch3.st.spec

modele_arch3_st <- garchFit(formula=~garch(3,0),data=RNLSY.ret,trace=F,cond.dist=c("std"))
summary(modele_arch3_st)

set.seed(123)
arch3.st.sim = ugarchpath(arch3.st.spec, n.sim=1000)

par(mfrow=c(3,1))
acf(arch3.st.sim@path$seriesSim, plot=TRUE,  main="Returns")
acf(arch3.st.sim@path$seriesSim^2,plot=TRUE,  main="Returns^2")
acf(abs(arch3.st.sim@path$seriesSim), plot=TRUE, main="abs(Returns)")
par(mfrow=c(1,1))

###### Estimer un ARCH(3) de la série "RNLSY" avec la distribution normale

arch3.spec = ugarchspec(variance.model = list(garchOrder=c(3,0)),
                        mean.model = list(armaOrder=c(0,0)))
RNLSY.arch3.fit = ugarchfit(spec=arch3.spec, data=RNLSY.ret,
                            solver.control=list(trace = 1))

# ugarchfiT pour estimer les paramètres
RNLSY.arch3.fit

# specifier arch(3) model
arch3.spec = ugarchspec(variance.model = list(garchOrder=c(3,0)), 
                        mean.model = list(armaOrder=c(0,0)),
                        fixed.pars=list(mu =-0.000332, omega=0.000341 , alpha1=0.220215, alpha2=0.191609, alpha3=0.201602 ))

arch3.spec

set.seed(123)
arch3.sim = ugarchpath(arch3.spec, n.sim=1000)

par(mfrow=c(3,1))
acf(arch3.sim@path$seriesSim, plot=TRUE, main="Returns")
acf(arch3.sim@path$seriesSim^2, plot=TRUE, main="Returns^2")
acf(abs(arch3.sim@path$seriesSim), plot=TRUE,  main="abs(Returns)")
par(mfrow=c(1,1))


par(mfrow=c(1,2))
qqPlot(arch3.sim@path$seriesSim, main="ARCH(3) Renault norm-QQplot Returns")
qqPlot(arch3.st.sim@path$seriesSim, main="ARCH(3) Renault st-QQplot Returns")
par(mfrow=c(2,2))

par(mfrow=c(1,2))
plot(RNLSY.arch3.fit, which=10)
plot(RNLSY.arch3.st.fit, which=10)
par(mfrow=c(2,2))
#continuer apres le ARCH1 ne change rien, toujours autocorrelation des residus, il faudrait trop de retards pour l'effacer, on passe au GARCH(1,1)


#######################################

#### Estimate GARCH(1,1)


#### Estimate GARCH(1,1) "Renault" avec une distributionde student

# specify GARCH(1) model with only constant in mean equation

garch11.st.spec = ugarchspec(variance.model = list(garchOrder=c(1,1)), 
                             mean.model = list(armaOrder=c(0,0)),
                             distribution.model = "sstd")
RNLSY.garch11.st.fit = ugarchfit(spec=garch11.st.spec, data=RNLSY.ret,solver.control=list(trace = 1)) 
RNLSY.garch11.st.fit


# use extractor functions

# unconditional mean in mean equation
uncmean(RNLSY.garch11.st.fit)

# unconditional variance: omega/(alpha1 + beta1)
uncvariance(RNLSY.garch11.st.fit)

# persistence: alpha1 + beta1
persistence(RNLSY.garch11.st.fit)
#'La cours de renault est persistente soit une coefficient de 0.9849

# half-life:
halflife(RNLSY.garch11.st.fit)

# residuals: eps(t)
plot.ts(residuals(RNLSY.garch11.st.fit), ylab="eps(t)", col="red")
abline(h=0)

# sigma(t) = conditional volatility
plot.ts(sigma(RNLSY.garch11.st.fit), ylab="sigma(t)", col="red")

#### simulate GARCH(1,1) process

# specify Garch(1,1) model

garch11.st.spec = ugarchspec(variance.model = list(garchOrder=c(1,1)), 
                             mean.model = list(armaOrder=c(0,0)),
                             fixed.pars=list(mu = -0.000444 , omega= 0.000013 , alpha1=0.097350 , beta1=0.887663 , skew=0.954940  , shape=5.163588 ))

garch11.st.spec


set.seed(123)
garch11.st.sim = ugarchpath(garch11.st.spec, n.sim=1000)


# use the plot method to plot simulated series and conditional volatilities
par(mfrow=c(2,1))
plot(garch11.st.sim, which=2)
plot(garch11.st.sim, which=1)
par(mfrow=c(1,1))

par(mfrow=c(3,1))
acf(garch11.st.sim@path$seriesSim, plot=TRUE, main="Returns")
acf(garch11.st.sim@path$seriesSim^2, plot=TRUE, main="Returns^2")
acf(abs(garch11.st.sim@path$seriesSim), plot=TRUE, main="abs(Returns)")
par(mfrow=c(1,1))


# use qqPlot() function from car package
qqPlot(garch11.st.sim@path$seriesSim, ylab="GARCH(1,1) Renault st-QQplot Returns")

#### Estimate GARCH(1,1) "RNLSY" avec une distribution normale

# specify GARCH(1,1) model with only constant in mean equation
garch11.spec = ugarchspec(variance.model = list(garchOrder=c(1,1)), 
                          mean.model = list(armaOrder=c(0,0)))
RNLSY.garch11.fit = ugarchfit(spec=garch11.spec, data=RNLSY.ret,
                              solver.control=list(trace = 1))                          


# show garch fit
RNLSY.garch11.fit

# residuals: eps(t)
plot.ts(residuals(RNLSY.garch11.fit), ylab="eps(t)", col="red")
abline(h=0)

# sigma(t) = conditional volatility
plot.ts(sigma(RNLSY.garch11.fit), ylab="sigma(t)", col="red")


## simulate GARCH(1,1) process

# specify GARCH(1,1) model
garch11.spec = ugarchspec(variance.model = list(garchOrder=c(1,1)), 
                          mean.model = list(armaOrder=c(0,0)),
                          fixed.pars=list(mu =-0.000147, omega=0.000016, alpha1=0.104792, beta1 =0.875815))
set.seed(123)
garch11.sim = ugarchpath(garch11.spec, n.sim=1000)

# use the plot method to plot simulated series and conditional volatilities
par(mfrow=c(2,1))
plot(garch11.sim, which=2)
plot(garch11.sim, which=1)
par(mfrow=c(1,1))

par(mfrow=c(3,1))
acf(garch11.sim@path$seriesSim, plot=TRUE, main="Returns")
acf(garch11.sim@path$seriesSim^2, plot=TRUE, main="Returns^2")
acf(abs(garch11.sim@path$seriesSim), plot=TRUE, main="abs(Returns)")
par(mfrow=c(1,1))


par(mfrow=c(2,2))
plot(RNLSY.garch11.fit, which=9)
plot(RNLSY.garch11.fit, which=1)
plot(RNLSY.garch11.st.fit, which=9)
plot(RNLSY.garch11.st.fit, which=8)
par(mfrow=c(1,1))


##############################################################################
# Engle-Ng sign bias test
signbias(RNLSY.arch11.st.fit)
signbias(RNLSY.arch11.fit)
signbias(RNLSY.arch2.st.fit)
signbias(RNLSY.arch2.fit)
signbias(RNLSY.arch3.st.fit)
signbias(RNLSY.arch3.fit)

signbias(RNLSY.garch11.st.fit)
signbias(RNLSY.garch11.fit)

#############################################################################


#### Asymmetric garch

# Engle-Ng sign bias test
signbias(RNLSY.garch11.st.fit)

# Nelson's egarch model
egarch1.spec = ugarchspec(variance.model=list(model="eGARCH",
                                              garchOrder=c(1,1)),
                          mean.model=list(armaOrder=c(0,0)))

RNLSY.egarch1.fit = ugarchfit(egarch1.spec, RNLSY.ret)

RNLSY.egarch1.fit


#### GJR garch model
gjrgarch1.spec = ugarchspec(variance.model=list(model="gjrGARCH",
                                                garchOrder=c(1,1)),
                            mean.model=list(armaOrder=c(0,0)))

RNLSY.gjrgarch1.fit = ugarchfit(gjrgarch1.spec, RNLSY.ret)
RNLSY.gjrgarch1.fit


#Renault
nic.RNLSY.garch1 = newsimpact(RNLSY.garch11.st.fit)
nic.RNLSY.egarch1 = newsimpact(RNLSY.egarch1.fit)
nic.RNLSY.gjrgarch1 = newsimpact(RNLSY.gjrgarch1.fit)

# compare information criteria
model.list = list(garch1 = RNLSY.garch11.st.fit,
                  egarch1 = RNLSY.egarch1.fit,
                  gjrgarch1 = RNLSY.gjrgarch1.fit)
info.mat = sapply(model.list, infocriteria)
rownames(info.mat) = rownames(infocriteria(RNLSY.garch11.st.fit))
info.mat

# show news impact curve from estimated garch(1,1) and egarch(1,1)
par(mfrow=c(2,2))
plot(nic.RNLSY.garch1$zx, type="l", lwd=2, col="blue", main="GARCH(1,1)", 
     nic.RNLSY.garch1$zy, ylab=nic.RNLSY.garch1$yexpr, xlab=nic.RNLSY.garch1$xexpr)
plot(nic.RNLSY.egarch1$zx, type="l", lwd=2, col="blue", main="EGARCH(1,1)", 
     nic.RNLSY.egarch1$zy, ylab=nic.RNLSY.egarch1$yexpr, xlab=nic.RNLSY.egarch1$xexpr)
plot(nic.RNLSY.gjrgarch1$zx, type="l", lwd=2, col="blue", main="GjrGARCH(1,1)", 
     nic.RNLSY.gjrgarch1$zy, ylab=nic.RNLSY.gjrgarch1$yexpr, xlab=nic.RNLSY.gjrgarch1$xexpr)
par(mfrow=c(1,1))


######## VAR
####Forecast 

RNLSY.garch11.fcst = ugarchforecast(RNLSY.garch11.st.fit, n.ahead=100)
RNLSY.garch11.fcst
#' jusqu'à l'horizon 100 la cour de renault croit et on remarque que la coef de la serie est negatif

#########################************ Volkswagen *************############################


# Télécharger les données de Volkswagen
symbol.vec = c("VWAGY")
loadSymbols(symbol.vec, from ="2012-12-31", to = "2022-12-31")
colnames(VWAGY)
start(VWAGY)
end(VWAGY)

# Selectionner les prix ajustes de la série : 
VWAGY = VWAGY[, "VWAGY.Adjusted", drop=F]
plot(VWAGY)

# Graphique du prix ajusté
dataToPlot1 = cbind(VWAGY)
colnames(dataToPlot1) = c("CoursBMW") 
plot.zoo(dataToPlot1, main="Evolution du cours VWAGY Group", col=c("purple"))
plot.zoo(VWAGY, main="Evolution du cours", col=c("pink"))


# Regarder la presence de valeurs manquantes 
sapply(VWAGY,function(VWAGY.Adjusted) sum(is.na(VWAGY.Adjusted)))  
# Aucune valeur manquante dans notre série

# calculate log-returns for GARCH analysis
VWAGY.ret = CalculateReturns(VWAGY, method="log")

# Enlever la 1ère valeur manquante
VWAGY.ret = VWAGY.ret[-1,]
colnames(VWAGY.ret) ="VWAGY"
plot(VWAGY.ret)

# Statistiques descriptives 
table.Stats(VWAGY.ret)

# Histogramme et densité de la série (rendement)
hist(VWAGY.ret,xlim = c(-0.06,0.06),breaks = 150, main="Densité des actions Volkswagen", col="purple", freq = FALSE, lwd=5)
d=density(VWAGY.ret)
lines(d,col="red")

#Graphique
options(repr.plot.res = 300, repr.plot.height = 5) 
candleChart(VWAGY, type = "line", theme = "white", show.grid = T)

# Test de racine unitaire "KPSS" : H0: abscence de racine unitaire = stationarité
summary(ur.kpss(VWAGY,type="tau")) 
# On rejette pas H0 

# Test de racine unitaire "ADF" : H0: racine unitaire = non stationnarité 
df=ur.df(VWAGY.ret,type="trend",lags=30)
summary(df)

# Graphiques des rendement, rendements au carré et rendements absolus
dataToPlot = cbind(VWAGY.ret, VWAGY.ret^2, abs(VWAGY.ret)) 
colnames(dataToPlot) = c("Returns", "Returns^2", "abs(Returns)") # On les renomme
plot.zoo(dataToPlot, main="VWAGY Daily Returns", col="red")

# Graphiques d'ACF des rendement, rendements au carré et rendements absolus
par(mfrow=c(3,2))
acf(VWAGY.ret, plot=TRUE, main="Volkswagen Returns")
pacf(VWAGY.ret, plot=TRUE, main="Volkswagen Returns")
acf(VWAGY.ret^2, plot=TRUE,  main="Volkswagen Returns^2")
pacf(VWAGY.ret^2, plot=TRUE,  main="Volkswagen Returns^2")
acf(abs(VWAGY.ret), plot=TRUE,  main="Volkswagen abs(Returns)")
pacf(abs(VWAGY.ret), plot=TRUE,  main="Volkswagen abs(Returns)")
par(mfrow=c(1,1))

# Lyung box sur les rendement au carré : on rejette l'hypo de non AC : on a de l'effet garch
Box.test(coredata(VWAGY.ret), type="Ljung-Box", lag = 24)
Box.test(coredata(VWAGY.ret^2), type="Ljung-Box", lag = 24)
Box.test(coredata(abs(VWAGY.ret)), type="Ljung-Box", lag = 24)

# methode 2
for(i in 1:24){
  ljung.test <- Box.test(VWAGY.ret^2,lag=i,type=c("Ljung-Box"))
  print(ljung.test)}

# Engle's LM test
ArchTest(VWAGY.ret)
ArchTest(VWAGY.ret^2)
ArchTest(abs(VWAGY.ret))

#' A verifier
# p-value = 0.02 < 0,05 donc on rejette HO : présence d'effet ARCH


######### Estimer un ARCH(1) de la série "Volkswagen" avec la distribution de Student:

# ARCH(1) avec seulement une constante 
arch11.st.spec = ugarchspec(variance.model = list(garchOrder=c(1,0)), 
                            mean.model = list(armaOrder=c(0,0)),
                            distribution.model = "sstd")
VWAGY.arch11.st.fit = ugarchfit(spec=arch11.st.spec, data=VWAGY.ret, solver.control=list(trace = 1))

# ugarchfiT pour estimer les paramètres
VWAGY.arch11.st.fit

# Modèle ARCH(1)
#

arch11.st.spec = ugarchspec(variance.model = list(garchOrder=c(1,0)), 
                            mean.model = list(armaOrder=c(0,0)),
                            fixed.pars=list(mu =0.000174 , omega=0.000316 , alpha1=0.366053   , skew=1.058388  , shape=4.757584 ))

modele_arch1_st <- garchFit(formula=~garch(1,0),data=VWAGY.ret,trace=F,cond.dist=c("std"))
summary(modele_arch1_st)

class(arch11.st.spec) # GARCH(1,0)= ARCH(1)
summary(arch11.st.spec)
set.seed(123)

arch11.st.sim = ugarchpath(arch11.st.spec, n.sim=1000) # On resimule les rendements à partir de ce modèle
#arch11.st.spec

# Représenter les séries simulées et la volatilité conditionnelle
par(mfrow=c(2,1))
plot(arch11.st.sim, which=2)
plot(arch11.st.sim, which=1)
par(mfrow=c(1,1))

# AC de nos séries simulées
par(mfrow=c(3,1))
acf(arch11.st.sim@path$seriesSim, plot=TRUE, main="Returns")
acf(arch11.st.sim@path$seriesSim^2, plot=TRUE, main="Returns^2")
acf(abs(arch11.st.sim@path$seriesSim), plot=TRUE, main="abs(Returns)")
par(mfrow=c(1,1))
# il ya encore autocorrelation des residus 

qqPlot(arch11.st.sim@path$seriesSim, xlab="ARCH(1) VWAGY st-QQplot Returns")

########## Estimer un ARCH(1) de la série "GM" avec la distribution normale :  

arch11.spec = ugarchspec(variance.model = list(garchOrder=c(1,0)),
                         mean.model = list(armaOrder=c(0,0)))
VWAGY.arch11.fit = ugarchfit(spec=arch11.spec, data=VWAGY.ret,solver.control=list(trace = 1))

# ugarchfiT pour estimer les paramètres
VWAGY.arch11.fit

# specify arch(1) model
arch11.spec = ugarchspec(variance.model = list(garchOrder=c(1,0)), 
                         mean.model = list(armaOrder=c(0,0)),
                         fixed.pars=list(mu =0.000084, omega=0.000294 , alpha1=0.417888 ))

arch11.spec

modele_arch1_norm <- garchFit(formula=~garch(1,0),data=VWAGY.ret,trace=F,cond.dist=c("norm"))
summary(modele_arch1_norm)

set.seed(123)
arch11.sim = ugarchpath(arch11.spec, n.sim=1000)

# Représenter l'ACF des séries simulées et la volatilité conditionnelle
par(mfrow=c(2,1))
plot(arch11.sim, which=2)
plot(arch11.sim, which=1)
par(mfrow=c(1,1))

par(mfrow=c(3,1))
acf(arch11.sim@path$seriesSim, plot=TRUE, main="Returns")
acf(arch11.sim@path$seriesSim^2, plot=TRUE, main="Returns^2")
acf(abs(arch11.sim@path$seriesSim), plot=TRUE, main="abs(Returns)")
par(mfrow=c(1,1))
# il ya encore autocorrelation des residus dans les rendements au carre et en valeur absolue
#plot(VWAGY.arch11.fit)

qqPlot(arch11.sim@path$seriesSim, main="ARCH(1) volkswagen norm-QQplot Returns")
# se rapporche plus de la normale

# qqplot returns with Normal dist and st dist returns
par(mfrow=c(1,2))
qqPlot(arch11.sim@path$seriesSim, main="ARCH(1) Volkswagen norm-QQplot Returns")
qqPlot(arch11.st.sim@path$seriesSim, main="ARCH(1) Volkswagen st-QQplot Returns")
par(mfrow=c(2,2))

par(mfrow=c(1,2))
plot(VWAGY.arch11.fit, which=10)
plot(VWAGY.arch11.st.fit, which=10)
par(mfrow=c(2,2))


#####################################################################


##### Estimer un ARCH(2) de la série "Volkswagen" avec la distribution de Student

# On specifier ARCH(2) avec seulement une constante 
arch2.st.spec = ugarchspec(variance.model = list(garchOrder=c(2,0)), 
                           mean.model = list(armaOrder=c(0,0)),
                           distribution.model = "sstd")
VWAGY.arch2.st.fit = ugarchfit(spec=arch2.st.spec, data=VWAGY.ret, solver.control=list(trace = 1)) 

#ugarchfiT pour estimer les paramètres
VWAGY.arch2.st.fit

# specifier arch(2) model
arch2.st.spec = ugarchspec(variance.model = list(garchOrder=c(2,0)), 
                           mean.model = list(armaOrder=c(0,0)),
                           fixed.pars=list(mu =0.000440 , omega=0.000259  , alpha1=0.305109  , alpha2=0.170062 , skew=1.070611  , shape=5.332736 ))

arch2.st.spec
modele_arch2_st <- garchFit(formula=~garch(2,0),data=VWAGY.ret,trace=F,cond.dist=c("std"))
summary(modele_arch2_st)

set.seed(123)
arch2.st.sim = ugarchpath(arch2.st.spec, n.sim=1000)

par(mfrow=c(3,1))
acf(arch2.st.sim@path$seriesSim, plot=TRUE, main="Returns")
acf(arch2.st.sim@path$seriesSim^2,plot=TRUE, main="Returns^2")
acf(abs(arch2.st.sim@path$seriesSim), plot=TRUE, main="abs(Returns)")
par(mfrow=c(1,1))
# il y a encore autocorrelation des residus


###### Estimer un ARCH(2) de la série "Volkswagen" avec la distribution normale : 

arch2.spec = ugarchspec(variance.model = list(garchOrder=c(2,0)),
                        mean.model = list(armaOrder=c(0,0)))
VWAGY.arch2.fit = ugarchfit(spec=arch2.spec, data=VWAGY.ret,
                            solver.control=list(trace = 1)) 

# ugarchfiT pour estimer les paramètres
VWAGY.arch2.fit

# specifier arch(2) model
arch2.spec = ugarchspec(variance.model = list(garchOrder=c(2,0)), 
                        mean.model = list(armaOrder=c(0,0)),
                        fixed.pars=list(mu =0.000618, omega=0.000235 , alpha1=0.363055, alpha2=0.179266 ))

arch2.spec
modele_arch2_norm <- garchFit(formula=~garch(2,0),data=VWAGY.ret,trace=F,cond.dist=c("norm"))
summary(modele_arch2_norm)


set.seed(123)
arch2.sim = ugarchpath(arch2.spec, n.sim=1000)

par(mfrow=c(3,1))
acf(arch2.sim@path$seriesSim, plot=TRUE, main="Returns")
acf(arch2.sim@path$seriesSim^2, plot=TRUE, main="Returns^2")
acf(abs(arch2.sim@path$seriesSim), plot=TRUE, main="abs(Returns)")
par(mfrow=c(1,1))


par(mfrow=c(1,2))
qqPlot(arch2.sim@path$seriesSim, main="ARCH(2) Volkswagen norm-QQplot Returns")
qqPlot(arch2.st.sim@path$seriesSim, main="ARCH(2) Volkswagen st-QQplot Returns")
par(mfrow=c(2,2))

par(mfrow=c(1,2))
plot(VWAGY.arch2.fit, which=10)
plot(VWAGY.arch2.st.fit, which=10)
par(mfrow=c(2,2))

# on remarque que les residus sont oujours corrélés
######################################################################

###### Estimer un ARCH(3) de la série "Volkswagen" avec la distribution de Student

# specifier ARCH(3) avec seulement une constante 
arch3.st.spec = ugarchspec(variance.model = list(garchOrder=c(3,0)), 
                           mean.model = list(armaOrder=c(0,0)),
                           distribution.model = "sstd")
VWAGY.arch3.st.fit = ugarchfit(spec=arch3.st.spec, data=VWAGY.ret, solver.control=list(trace = 1)) 

#ugarchfiT pour estimer les paramètres
VWAGY.arch3.st.fit

# specifier arch(3) model
arch3.st.spec = ugarchspec(variance.model = list(garchOrder=c(3,0)), 
                           mean.model = list(armaOrder=c(0,0)),
                           fixed.pars=list(mu = 0.000385  , omega=0.000221 , alpha1= 0.261953 , alpha2=0.109454, alpha3=0.176179, skew=1.063703  , shape=5.623761 ))

arch3.st.spec

modele_arch3_st <- garchFit(formula=~garch(3,0),data=VWAGY.ret,trace=F,cond.dist=c("std"))
summary(modele_arch3_st)

set.seed(123)
arch3.st.sim = ugarchpath(arch3.st.spec, n.sim=1000)

par(mfrow=c(3,1))
acf(arch3.st.sim@path$seriesSim, plot=TRUE,  main="Returns")
acf(arch3.st.sim@path$seriesSim^2,plot=TRUE,  main="Returns^2")
acf(abs(arch3.st.sim@path$seriesSim), plot=TRUE, main="abs(Returns)")
par(mfrow=c(1,1))

###### Estimer un ARCH(3) de la série "Volkswagen" avec la distribution normale

arch3.spec = ugarchspec(variance.model = list(garchOrder=c(3,0)),
                        mean.model = list(armaOrder=c(0,0)))
VWAGY.arch3.fit = ugarchfit(spec=arch3.spec, data=VWAGY.ret,
                            solver.control=list(trace = 1))

# ugarchfiT pour estimer les paramètres
VWAGY.arch3.fit

# specifier arch(3) model
arch3.spec = ugarchspec(variance.model = list(garchOrder=c(3,0)), 
                        mean.model = list(armaOrder=c(0,0)),
                        fixed.pars=list(mu =0.000508, omega=0.000208 , alpha1=0.330273, alpha2=0.121297, alpha3=0.133816 ))

arch3.spec

set.seed(123)
arch3.sim = ugarchpath(arch3.spec, n.sim=1000)

par(mfrow=c(3,1))
acf(arch3.sim@path$seriesSim, plot=TRUE, main="Returns")
acf(arch3.sim@path$seriesSim^2, plot=TRUE, main="Returns^2")
acf(abs(arch3.sim@path$seriesSim), plot=TRUE,  main="abs(Returns)")
par(mfrow=c(1,1))


par(mfrow=c(1,2))
qqPlot(arch3.sim@path$seriesSim, main="ARCH(3) Volkswagen norm-QQplot Returns")
qqPlot(arch3.st.sim@path$seriesSim, main="ARCH(3) Volkswagen st-QQplot Returns")
par(mfrow=c(2,2))

par(mfrow=c(1,2))
plot(VWAGY.arch3.fit, which=10)
plot(VWAGY.arch3.st.fit, which=10)
par(mfrow=c(2,2))
#continuer apres le ARCH1 ne change rien, toujours autocorrelation des residus, il faudrait trop de retards pour l'effacer, on passe au GARCH(1,1)


#######################################

#### Estimate GARCH(1,1)


#### Estimate GARCH(1,1) "Volkswagen" avec une distribution de student

# specify GARCH(1) model with only constant in mean equation

garch11.st.spec = ugarchspec(variance.model = list(garchOrder=c(1,1)), 
                             mean.model = list(armaOrder=c(0,0)),
                             distribution.model = "sstd")
VWAGY.garch11.st.fit = ugarchfit(spec=garch11.st.spec, data=VWAGY.ret,solver.control=list(trace = 1)) 
VWAGY.garch11.st.fit


# use extractor functions

# unconditional mean in mean equation
uncmean(VWAGY.garch11.st.fit)

# unconditional variance: omega/(alpha1 + beta1)
uncvariance(VWAGY.garch11.st.fit)

# persistence: alpha1 + beta1
persistence(VWAGY.garch11.st.fit)

# half-life:
halflife(VWAGY.garch11.st.fit)

# residuals: eps(t)
plot.ts(residuals(VWAGY.garch11.st.fit), ylab="eps(t)", col="red")
abline(h=0)

# sigma(t) = conditional volatility
plot.ts(sigma(VWAGY.garch11.st.fit), ylab="sigma(t)", col="red")

#### simulate GARCH(1,1) process

# specify Garch(1,1) model

garch11.st.spec = ugarchspec(variance.model = list(garchOrder=c(1,1)), 
                             mean.model = list(armaOrder=c(0,0)),
                             fixed.pars=list(mu = 0.000328 , omega= 0.000013 , alpha1=0.104956 , beta1=0.870011 , skew=1.044670  , shape=6.187602 ))

garch11.st.spec


set.seed(123)
garch11.st.sim = ugarchpath(garch11.st.spec, n.sim=1000)


# use the plot method to plot simulated series and conditional volatilities
par(mfrow=c(2,1))
plot(garch11.st.sim, which=2)
plot(garch11.st.sim, which=1)
par(mfrow=c(1,1))

par(mfrow=c(3,1))
acf(garch11.st.sim@path$seriesSim, plot=TRUE, main="Returns")
acf(garch11.st.sim@path$seriesSim^2, plot=TRUE, main="Returns^2")
acf(abs(garch11.st.sim@path$seriesSim), plot=TRUE, main="abs(Returns)")
par(mfrow=c(1,1))


# use qqPlot() function from car package
qqPlot(garch11.st.sim@path$seriesSim, ylab="GARCH(1,1) volkswagen st-QQplot Returns")

#### Estimate GARCH(1,1) "VWAGY" avec une distribution normale

# specify GARCH(1,1) model with only constant in mean equation
garch11.spec = ugarchspec(variance.model = list(garchOrder=c(1,1)), 
                          mean.model = list(armaOrder=c(0,0)))
VWAGY.garch11.fit = ugarchfit(spec=garch11.spec, data=VWAGY.ret,
                              solver.control=list(trace = 1))                          


# show garch fit
VWAGY.garch11.fit

# residuals: eps(t)
plot.ts(residuals(VWAGY.garch11.fit), ylab="eps(t)", col="red")
abline(h=0)

# sigma(t) = conditional volatility
plot.ts(sigma(VWAGY.garch11.fit), ylab="sigma(t)", col="red")


## simulate GARCH(1,1) process

# specify GARCH(1,1) model
garch11.spec = ugarchspec(variance.model = list(garchOrder=c(1,1)), 
                          mean.model = list(armaOrder=c(0,0)),
                          fixed.pars=list(mu =0.000489, omega=0.000018, alpha1=0.144716, beta1 =0.823427))
set.seed(123)
garch11.sim = ugarchpath(garch11.spec, n.sim=1000)

# use the plot method to plot simulated series and conditional volatilities
par(mfrow=c(2,1))
plot(garch11.sim, which=2)
plot(garch11.sim, which=1)
par(mfrow=c(1,1))

par(mfrow=c(3,1))
acf(garch11.sim@path$seriesSim, plot=TRUE, main="Returns")
acf(garch11.sim@path$seriesSim^2, plot=TRUE, main="Returns^2")
acf(abs(garch11.sim@path$seriesSim), plot=TRUE, main="abs(Returns)")
par(mfrow=c(1,1))


par(mfrow=c(2,2))
plot(VWAGY.garch11.fit, which=9)
plot(VWAGY.garch11.fit, which=1)
plot(VWAGY.garch11.st.fit, which=9)
plot(VWAGY.garch11.st.fit, which=8)
par(mfrow=c(1,1))


##############################################################################
# Engle-Ng sign bias test
signbias(VWAGY.arch11.st.fit)
signbias(VWAGY.arch11.fit)
signbias(VWAGY.arch2.st.fit)
signbias(VWAGY.arch2.fit)
signbias(VWAGY.arch3.st.fit)
signbias(VWAGY.arch3.fit)

signbias(VWAGY.garch11.st.fit)
signbias(VWAGY.garch11.fit)

#############################################################################


#### Asymmetric garch

# Engle-Ng sign bias test
signbias(VWAGY.garch11.st.fit)

# Nelson's egarch model
egarch1.spec = ugarchspec(variance.model=list(model="eGARCH",
                                              garchOrder=c(1,1)),
                          mean.model=list(armaOrder=c(0,0)))

VWAGY.egarch1.fit = ugarchfit(egarch1.spec, VWAGY.ret)

VWAGY.egarch1.fit

# Nelson's egarch model with student
egarch1.st.spec = ugarchspec(variance.model=list(model="eGARCH",
                                                 garchOrder=c(1,1)),
                             mean.model=list(armaOrder=c(0,0)),distribution.model = "sstd")

VWAGY.egarch1.st.fit = ugarchfit(egarch1.st.spec, VWAGY.ret)

VWAGY.egarch1.st.fit


#### GJR garch model
gjrgarch1.spec = ugarchspec(variance.model=list(model="gjrGARCH",
                                                garchOrder=c(1,1)),
                            mean.model=list(armaOrder=c(0,0)))

VWAGY.gjrgarch1.fit = ugarchfit(gjrgarch1.spec, VWAGY.ret)
VWAGY.gjrgarch1.fit


#Volkswagen
nic.VWAGY.garch1 = newsimpact(VWAGY.garch11.st.fit)
nic.VWAGY.egarch1 = newsimpact(VWAGY.egarch1.fit)
nic.VWAGY.gjrgarch1 = newsimpact(VWAGY.gjrgarch1.fit)

# compare information criteria
model.list = list(garch1 = VWAGY.garch11.st.fit,
                  egarch1 = VWAGY.egarch1.fit,
                  gjrgarch1 = VWAGY.gjrgarch1.fit)
info.mat = sapply(model.list, infocriteria)
rownames(info.mat) = rownames(infocriteria(VWAGY.garch11.st.fit))
info.mat

# show news impact curve from estimated garch(1,1) and egarch(1,1)
par(mfrow=c(2,2))
plot(nic.VWAGY.garch1$zx, type="l", lwd=2, col="blue", main="GARCH(1,1)", 
     nic.VWAGY.garch1$zy, ylab=nic.VWAGY.garch1$yexpr, xlab=nic.VWAGY.garch1$xexpr)
plot(nic.VWAGY.egarch1$zx, type="l", lwd=2, col="blue", main="EGARCH(1,1)", 
     nic.VWAGY.egarch1$zy, ylab=nic.VWAGY.egarch1$yexpr, xlab=nic.VWAGY.egarch1$xexpr)
plot(nic.VWAGY.gjrgarch1$zx, type="l", lwd=2, col="blue", main="GjrGARCH(1,1)", 
     nic.VWAGY.gjrgarch1$zy, ylab=nic.VWAGY.gjrgarch1$yexpr, xlab=nic.VWAGY.gjrgarch1$xexpr)
par(mfrow=c(1,1))


######## VAR
####Forecast 

VWAGY.garch11.fcst = ugarchforecast(VWAGY.garch11.st.fit, n.ahead=100)
VWAGY.garch11.fcst

# jusqu'à l'horizon 100 la serie croit et on constate avec un coef de 0.0003276 constant
##############*********************************************###################

#### Critères de selection 

#TSLA
ARCHlist <- list(TSLA.arch11.st.fit,TSLA.arch2.st.fit,TSLA.arch3.st.fit)
info.mat = sapply(ARCHlist, infocriteria)
rownames(info.mat) = rownames(infocriteria(ARCHlist[[1]]))
info.mat

#RNLSY
ARCHlist <- list(RNLSY.arch11.st.fit,RNLSY.arch2.st.fit,RNLSY.arch3.st.fit)
info.mat = sapply(ARCHlist, infocriteria)
rownames(info.mat) = rownames(infocriteria(ARCHlist[[1]]))
info.mat

# VWAGY
ARCHlist <- list(VWAGY.arch11.st.fit,VWAGY.arch2.st.fit,VWAGY.arch3.st.fit)
info.mat = sapply(ARCHlist, infocriteria)
rownames(info.mat) = rownames(infocriteria(ARCHlist[[1]]))
info.mat

####################

# Combiner les series et representer leurs rendements

TSLA_RNLSY_VWAGY.ret = cbind(TSLA.ret,RNLSY.ret,VWAGY.ret)
colnames(TSLA_RNLSY_VWAGY.ret) = c("TSLA.ret", "RNLSY.Ret","VWAGY.ret")
plot.zoo (abs(TSLA_RNLSY_VWAGY.ret), main="Rendement & volatilté des séries", col=c("red","blue","green"))


# compute summary statistics
table.Stats(TSLA_RNLSY_VWAGY.ret)

# Graphique combiné des ACF des rendements
par(mfrow=c(3,3))
acf(TSLA.ret, main="TESLA Returns")
acf(RNLSY.ret, main="RENAULT Returns")
acf(VWAGY.ret, main="Volkswagen Returns")

acf(TSLA.ret^2, main="TESLA Returns^2")
acf(RNLSY.ret^2, main="Renault Returns^2")
acf(VWAGY.ret^2, main="Volkswagen Returns^2")

acf(abs(TSLA.ret), main="TESLA abs(Returns)")
acf(abs(RNLSY.ret), main="Renault abs(Returns)")
acf(abs(VWAGY.ret), main="Volkswagen abs(Returns)")
par(mfrow=c(1,1))
####################

#plot

par(mfrow=c(3,1))
plot(TSLA.garch11.fcst, which=1)
plot(RNLSY.garch11.fcst, which=1)
plot(VWAGY.garch11.fcst, which=1)

plot(TSLA.garch11.fcst, which=3)
plot(TSLA.garch11.fcst, which=3)
plot(VWAGY.garch11.fcst, which=3)

par(mfrow=c(1,1))

#rolling estimation of GARCH(1,1)

TSLA.garch11.roll = ugarchroll(garch11.spec, TSLA.ret, n.ahead=1,
                              forecast.length = 1000,
                              refit.every=20, refit.window="moving")

RNLSY.garch11.roll = ugarchroll(garch11.spec, RNLSY.ret, n.ahead=1,
                              forecast.length = 1000,
                              refit.every=20, refit.window="moving")

VWAGY.garch11.roll = ugarchroll(garch11.spec, VWAGY.ret, n.ahead=1,
                               forecast.length = 1000,
                               refit.every=20, refit.window="moving")

# Problème de convergence donc on prend le 2e meilleur modèle : le egarch

#rolling estimation of EGARCH(1,1)

TSLA.egarch1.roll = ugarchroll(egarch1.spec, TSLA.ret, n.ahead=1,
                              forecast.length = 1000,
                              refit.every=20, refit.window="moving")

RNLSY.egarch1.roll = ugarchroll(egarch1.spec, RNLSY.ret, n.ahead=1,
                              forecast.length = 1000,
                              refit.every=20, refit.window="moving")

VWAGY.egarch1.roll = ugarchroll(egarch1.spec, VWAGY.ret, n.ahead=1,
                               forecast.length = 1000,
                               refit.every=20, refit.window="moving")

#

VWAGY.egarch1.st.roll = ugarchroll(egarch1.st.spec, VWAGY.ret, n.ahead=1,
                                forecast.length = 1000,
                                refit.every=20, refit.window="moving")


#rolling estimation of EGARCH(1,1) and GJR-GARCH(1,1)

TSLA.gjrgarch11.roll = ugarchroll(egarch1.spec, TSLA.ret, n.ahead=1,
                               forecast.length = 1000,
                               refit.every=20, refit.window="moving")

RNLSY.gjrgarch11.roll = ugarchroll(gjrgarch1.spec, RNLSY.ret, n.ahead=1,
                                 forecast.length = 1000,
                                 refit.every=20, refit.window="moving")

VWAGY.gjrgarch11.roll = ugarchroll(gjrgarch1.spec, VWAGY.ret, n.ahead=1,
                                  forecast.length = 1000,
                                  refit.every=20, refit.window="moving")


# VaR plot
# selon les critères d'information

par(mfrow = c(3,1))
plot(TSLA.egarch1.roll, which =4)
plot(TSLA.egarch1.roll, which =5)
plot(RNLSY.egarch1.roll, which =4)
plot(RNLSY.egarch1.roll, which =5)
  plot(VWAGY.egarch1.st.roll, which =4)
plot(VWAGY.egarch1.st.roll, which =5)
par(mfrow=c(1,1))


# show backtesting report
report(VWAGY.egarch1.st.roll, type="VaR")
report(VWAGY.egarch1.st.roll, type="fpm")


# another way to predict VaR and backtesting
VWAGY.egarch1.st.fit1 = ugarchfit(egarch1.st.spec, data = VWAGY.ret[1:1000, 1, drop = FALSE])
setfixed(egarch1.st.spec)<-as.list(coef(VWAGY.egarch1.st.fit))
filt = ugarchfilter(egarch1.st.spec, VWAGY.ret[1001:2264, 1, drop = FALSE], n.old = 1000)
actual = VWAGY.ret[1001:2264,1]
# location+scale invariance allows to use [mu + sigma*q(p,0,1,skew,shape)]
VaR = fitted(filt) + sigma(filt)*qdist("std", p=0.05, mu = 0, sigma = 1, 
                                       shape=coef(VWAGY.egarch1.st.fit1)["shape"])
print(VaRTest(0.05, as.numeric(actual), as.numeric(VaR)))


#################################################


## selon les NIC

par(mfrow = c(3,1))
plot(TSLA.gjrgarch11.roll, which =4)
plot(RNLSY.gjrgarch11.roll, which =4)
plot(VWAGY.gjrgarch11.roll, which =4)
par(mfrow=c(1,1))