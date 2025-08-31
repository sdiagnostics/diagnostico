####################################################################
##Para usar esta función son necesarios los siguientes paquetes   ##
####################################################################
require(gamlss)
###################################################################
##Descripción                                                     ##
##                                                                ##
##Esta función pretende detectar individuos con peso despropor-   ##
##cional en los valores estimados de los efectos fijos. Esta      ##  
##función estará disponible para varias distribuciones de la      ##
##familia exponencial con diferentes funciones de enlace.         ## 
##Argumentos                                                      ##  
##                                                                ##  
##  model   Un MLGM ajustado mediante la función gamlss() y re(). ##
##          Por ejemplo, para un modelo de intercepto aleatorio,  ##
##          tenemos                                               ##  
##          model<-gamlss(response ~ cov1 + cov2 + cov3 +         ##  
##          re(random=~1|factor),  data= ..., family= ...).       ##  
##                                                                ##  
##  data    Conjunto de datos usado para ajustar el modelo        ##
##                                                                ##  
####################################################################
curvatura.mlgm.gamlss=function(model,data){
  a<-model
  dat<-data
  diagi<-function(a){
    if(length(a)==1)
    {
      da<-as.matrix(a)
    }
    else{da<-diag(a)}
    return(da)
  }
  ####################################################################
  ##Esta función permite extraer la matriz de varianza - covariaza  ##
  ##   estimada para el modelo ajustado por medio de la función     ## 
  ##                           gamlss()                             ##              
  ####################################################################
  getSigmab <- function(obj) 
  {
    vc <- VarCorr(obj)
    suppressWarnings(storage.mode(vc) <- "numeric")
    if(ncol(vc)>2){
      variances<-diag(vc[,"Variance"][1:length(vc[,"Variance"])-1])
      covariance<-prod(vc[,"StdDev"][1:length(vc[,"StdDev"])-1])*
        vc[,"Corr"][!is.na(vc[,"Corr"])]
      variances[1,2]<-covariance
      variances[2,1]<-variances[1,2]
      covariancematrix<-variances
    } else {
      covariancematrix<-diagi(vc[,"Variance"][1:length(vc[,"Variance"])-1])
    }
    return(covariancematrix)  
  }
  ########Elementos del modelo
  Y<-as.matrix(a$y)#Variable respuesta
  del<-as.vector(which(is.na(coef(a))))
  X<-model.matrix(a)[,-del]##Matriz de diseño
  beta<-coef(a)[!is.na(coef(a))]##Efectos fijos
  p<-length(beta)##Número de efectos fijos
  d<-getSigmab(getSmo(a))##Matriz de varianza-covarianza
  q<-ncol(d)##Dimensión efectos aleatorios
  NT<-nrow(Y)##Número total de observaciones
  piij<-fitted(a,"mu")## Mu ajustado
  ####################################################################
  ##Extracción de los efectos aleatorios predichos del modelo ajus- ##
  ##      tado y construcción de la matriz de diseño Z              ##
  ####################################################################
  if(ncol(ranef(getSmo(a)))>1)
  {
    slopeglmm<-names(ranef(getSmo(a)))[2]
    interceptglmm<-names(a$mu.coefSmo[[1]]$coefficients$random)
    zetas<-cbind(rep(1,NT),dat[,colnames(dat)==slopeglmm])
  } else {
    interceptglmm<-names(a$mu.coefSmo[[1]]$coefficients$random)
    zetas<-as.matrix(rep(1,NT))
  }
  dim(zetas)
  cluster<-rle(as.vector(dat[,colnames(dat)==interceptglmm]))$lengths
  k<-length(cluster)
  u<-matrix(unlist(ranef(getSmo(a))),ncol=nrow(d))
  u<-lapply(1:k,function(i){u[i,]})
  
  ###################################################################
  ##Función para obtener las observaciones de forma separada para  ##
  ##                          cada individuo                       ## 
  ###################################################################
  pos<-c(0,cumsum(cluster))
  divisor<-function(A){
    if(ncol(A)!=1)
    {
      spt<-function(i,A){B<-A[(pos[i]+1):pos[i+1],]
      B<-as.matrix(B)
      if(ncol(B)==1){B<-t(B)}
      else{B<-B}
      return(as.matrix(B))}
      lis<-lapply(1:k,spt,A=A)}
    else{
      spt<-function(i,A){B<-A[(pos[i]+1):pos[i+1],]
      return(B)}
      lis<-lapply(1:k,spt,A=A)
    }
    return(lis)}
  Zi<-divisor(zetas)
  Zi<-lapply(Zi, as.matrix)
  
  Z=direct_sum(Zi)
  ####################################################################
  ##Componentes requerido para calcular la courvatura normal        ## 
  ##                     conformal                                  ##         
  ####################################################################
  ##   Poisson con diferentes enlaces                               ##
  ####################################################################
  if(a$family[1]=="PO"){
    phi<-1
    V=diagi(piij)
    D<-diagi(as.vector(Y)-piij)
    if(a$mu.link=="log"){    
      W<-V
      M<-diagi(rep(0,length(Y)))
      P<-D%*%M-W
    }
    if(a$mu.link=="identity"){
      W<-diagi(piij^(-1))
      M<-diagi(-piij^(-2))
      P<-D%*%M-W
    }
    if(a$mu.link=="sqrt"){
      W<-4*diagi(rep(1,length(Y)))
      M<-diagi(-2*piij^(-1))
      P<-D%*%M-W
    }
  }
  ################################################################
  ##               Bernoulli con enlace canónico.               ##
  ################################################################
  if(a$family[1]=="BI")
  {D<-diagi(as.vector(Y)-piij)
  phi<-1
  V<-diagi(piij*(1-piij))
  if(a$mu.link=="logit")
  {
    W<-V
    M<-diagi(rep(0,length(Y)))
    P<-D%*%M-W
  }
  }
  ################################################################
  ##   Gama con diferentes enlaces                              ##     
  ################################################################
  if(a$family[1]=="GA")
  {
    phi<-1/(coef(a,"sigma"))^2
    D<-diagi(as.vector(Y)-piij)
    V<-diagi(piij^2)
    if(a$mu.link=="log")
    {
      W<-diagi(rep(1,length(Y)))
      M<-diagi(-piij^(-1))
      P<-D%*%M-W
    }
    if(a$mu.link=="inverse")
    {
      W<-V
      M<-diagi(rep(0,length(Y)))
      P<-D%*%M-W
    }
    if(a$mu.link=="identity")
    {
      W<-diagi(piij^(-2))
      M<-diagi(-2*piij^(-3))
      P<-D%*%M-W
    }
  }
  ###Matriz Lambda
  lambda=t(Z)%*%P%*%Z-as.double((d^(-1)))*diag(ncol(Z))
  ###Hessiana para efectos fijos
  Lbetabeta=phi*t(X)%*%P%*%(P^(-1)-phi*Z%*%solve(lambda)%*%t(Z))%*%P%*%X
  ####Esquema 1 de perturbacion: Ponderacion de casos
  yu<-divisor(Y-piij)
  yu<-lapply(yu, as.matrix)
  DD=direct_sum(yu)
  Delta=phi*t(X)%*%W^(1/2)%*%V^(-1/2)%*%DD
  -phi*t(X)%*%P%*%Z%*%solve(lambda)%*%t(Z)%*%
    W^(1/2)%*%V^(-1/2)%*%DD
  #########CURVATURA Cook
  Cdbeta=diag(t(Delta)%*%solve(Lbetabeta)%*%Delta)
  Cdbeta
  ########CURVATURA Poon Poon 
  num=t(Delta)%*%solve(Lbetabeta)%*%Delta
  Bdbeta=diag(num/sqrt(sum(diag(num%*%num))))
  Bdbeta
  #######Grafico para deteccion de individuos
  #if(!(missing(type))){
  #if(type=="subjects"){
  par(mfrow=c(1,1))
  par(mar = c(5.1, 5.1, 4.1, 2.1))
  plot(1:k,Bdbeta,ylab=expression(B[i](beta)),xlab="Individuos",
       ylim=c(min(Bdbeta)-0.000001,1),
       cex=.60,cex.lab=1, cex.axis=0.8, cex.main=1.2,main="",pch=19 )
  #abline(cuttoflogconf,0,lty=2)
  identify(1:k,as.vector(ILTOTALconf),n=7,cex=0.7)
  #}
  #
  #}
}
