source("BG.R")
###############################################
# Sampling m
###
mS.MH<-function(lambda,m.c,S.c,beta.v,Delta2.v,Tau2.v,yn.a,varsigma2.v,m.l,m.u,alpha,n,p,zeta){
  m.pr<-rmv(m.c,m.l,m.u)
  S.pr<-rbG.S(lambda,m.pr,yn.a,S.c,Delta2.v,Tau2.v,varsigma2.v,alpha,n,p,zeta)
  ap.v<-ap.f(m.c,m.pr,beta.v,m.l,m.u)
  u<-runif(1)
  if(u<ap.v) {m.p<-m.pr; S.p<-S.pr} else {m.p<-m.c; S.p<-S.c}
list(m=m.p, S=S.p)
}
##
rmv<-function(m.c,m.l,m.u){
  gam<-0.1
  u<-runif(1)
  if(u<gam) res<-sample(m.l:m.u,1) else{
  if((m.c!=m.u)&(m.c!=m.l)) res<-sample(c(m.c,m.c+1,m.c-1), size=1) 
  if(m.c==m.u) res<-sample(c(m.c,m.c-1), size=1, prob=c(1,2)/3)
  if(m.c==m.l) res<-sample(c(m.c,m.c+1), size=1, prob=c(1,2)/3)
  }
  res
}
##########
q.f<-function(m.c,m.pr,m.l,m.u){
#  q2.f(m.c,m.pr,m.l,m.u)
 gam<-0.2
 gam*q1.f(m.pr,m.l,m.u)+(1-gam)*q2.f(m.c,m.pr,m.l,m.u)
}
###
q1.f<-function(m.pr,m.l,m.u){
 (m.u-m.l+1)^(-1)
}
###
q2.f<-function(m.c,m.pr,m.l,m.u){
  if((m.c!=m.u)&(m.c!=m.l)) res<-1/3 
  if(m.c==m.u) {if(m.pr<m.c) res<-2/3 else res<-1/3 }
  if(m.c==m.l) {if(m.pr>m.c) res<-2/3 else res<-1/3 }
  res
}
##########
ap.f<-function(m.c,beta.v,m.pr,m.l,m.u){
  ratio1<-exp(sum(log(1:m.c))-sum(log(1:m.pr))+(m.pr-m.c)*log(beta.v))
  ratio2<-q.f(m.pr,m.c,m.l,m.u)/q.f(m.c,m.pr,m.l,m.u)
  min(ratio1*ratio2,1)
}
