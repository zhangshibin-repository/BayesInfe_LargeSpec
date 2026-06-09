###################################################
# Defining discrete Fourier transform
dft.f<-function(x.m,n,p){
  N<-floor(n/2)*2
  res<-matrix(numeric(N*p),nr=p)
  for(i in 1:N){
    omega<-2*pi*(-floor(n/2)+i)/n
    res[,i]<-numeric(p)
    for(j in 1:n){
      res[,i]<-res[,i]+x.m[,j]*exp(-1i*omega*j)
    }  
  }
 (2*pi*n)^(-1/2)*res
  #   (2*pi*n)^(-1/2)*res[,-N/2]
}
##########
# Defining spectral windows.
# Parzen window
# W<-function(omega,m.v){ 3*m.v*(sinc(m.v*omega/4)/sinc(omega/4))^4/(8*pi) }
# Daniell window
# W<-function(omega,m.v){ m.v*ind.f(omega,-pi/m.v,pi/m.v)/(2*pi) }
# Bartlett window
 W<-function(omega,m.v){ m.v*(sinc(m.v*omega/2)/sinc(omega/2))^2/(2*pi) }
###
sinc<-function(x) {
  if (x==0) res<-1 else res<-sin(x)/x
  res
}
ind.f<-function(x,a,b){
  if ((x>=a)&(x<=b)) res<-1 else res<-0
  res
}
###
weights.f<-function(m.v,n){
N<-floor(n/2)*2
weights<-numeric(N)
for(i in 1:N) weights[i]<-W(2*pi*(-floor(n/2)+i)/n,m.v)
weights
# weights[-N]
}
####
center.ind<-function(lambda,n){
  center.appr<-floor(n*lambda/(2*pi))
  if (abs(center.appr-n*lambda/(2*pi))<abs(center.appr+1-n*lambda/(2*pi))) center<-center.appr else center<-center.appr+1
  center
}
#############################################################################
# The following scripts contain the functions for spectral estimate
#############################################################################
est.S<-function(S.a,nb,p){
  # S.a is p x p*n.it matrix
res<-matrix(numeric(p^2),nr=p)
for(i in 1:nb){ res<-res+S.a[,(i-1)*p+1:p] }
res/nb
}
#############################################################################
# computing the mode of a series number
get_mode <- function(x) {
  ux <- unique(x)
res<-ux[which.max(tabulate(match(x, ux)))]
res
}
##############################################################################
# Estimating the spectral density matrix using the smoothed spectral estimator
spe.f<-function(weights,center.v,yn.a,n,p){
  res<-matrix(numeric(p^2),nr=p,nc=p); N<-2*floor(n/2)
  for(l in 1:N){
    if(center.v+l<=N) L<-center.v+l else L<-(center.v+l)%%N
    res<-res+yn.a[,L]%*%t(Conj(yn.a[,L]))*weights[l]
  }
  2*pi*res/n
}
###############################################################################
# Computing the optimal m by leave-one-out cross-validation
m.opt<-function(lambda,yn.a,n,p){
  N<-2*floor(n/2); res<-numeric(N-4)
  for(i in 1:(N-4)) res[i]<-hatR(i+2,lambda,yn.a,n,p)
  res<-c(rep(10^8,times=2),res,rep(10^8,times=2))
  which.min(res)
}
###  
hatR<-function(m.v,lambda,yn.a,n,p){
  weights<-weights.f(m.v,n)
  center.v<-center.ind(lambda,n)
  res<-0; N<-2*floor(n/2)
  for(l in 1:N){
    if(center.v+l<=N) L<-center.v+l else L<-(center.v+l)%%N
    res.hu<-(yn.a[,L]%*%t(Conj(yn.a[,L]))-spe.f(weights,center.v,yn.a,n,p))/(1-2*pi*weights[l]/n)
    res<-res+sum(res.hu*Conj(res.hu))
  }
  Re(res)/N
}
###
