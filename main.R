rm(list=ls(all=TRUE))
library(MASS)
library(Matrix)
library(GIGrvg)
source("basicfunc.R")
source("m.MH.R")
source("avG.R")
#######################################################
  n.it<-3000; burnin<-2000
# n.it is the whole iteration 
  ################################################################
  x.m<-yourdata
  # yourdata is the p-variate time series, which should be a p X n matrix 
  p<-nrow(x.m); n<-ncol(x.m)
  alpha<-1; zeta<-10^4
  varsigma2.v<-10^2*n^(-2/3)*p^(-4)
  lambda.v<-2*pi*10/n 
  # lambda.v is the frequency point at which the spectral density matrix is targeted to estimate
  ################################################################
  yn.a<-dft.f(x.m,n,p)
  #######################
  beta.v<-m.opt(lambda.v,yn.a,n,p)
  m.l<-max(2,floor(0.5*beta.v)); m.u<-3*beta.v 
    m.a<-numeric(n.it - burnin)
    S_sum<-matrix(0,p,p)
    m.v<-beta.v; S.v<-diag(p)
    Delta2.v<-matrix(rexp(p^2),nr=p); diag(Delta2.v)<-0; Xi.v<-rAV(Delta2.v,p)
    Tau2.v<-matrix(rexp(p^2),nr=p); diag(Tau2.v)<-0; Eta.v<-rAV(Tau2.v,p)
    ###
    idx <- 0
    for(j in 2:n.it){
      mS.v<-mS.MH(lambda,m.v,S.v,beta.v,Delta2.v,Tau2.v,yn.a,varsigma2.v,m.l,m.u,alpha,n,p,zeta)
      m.v<-mS.v$m; S.v<-mS.v$S
      Delta2.v<-rDelta2(S.v,varsigma2.v,Xi.v,p); Xi.v<-rAV(Delta2.v,p)
      Tau2.v<-rTau2(S.v,varsigma2.v,Eta.v,p); Xi.v<-rAV(Tau2.v,p)
      if(j>burnin) {idx<-idx+1; S_sum<-S_sum+S.v; m.a[idx]<-m.v}
    }
    Se.a<-S_sum/(n.it-burnin) # S is a p x p matrix
    m.e<-mean(m.a); m.m<-get_mode(m.a)
###########
# In the output, Se.a is the Bayesian estimate of spectral density matrix at frequency lambda.v
# m.e is the posterior mean of bandwidth parameter m, and m.m is its posterior mode.

