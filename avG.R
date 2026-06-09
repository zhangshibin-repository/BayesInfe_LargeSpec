##################################################################
# The functions for sampling parameters via auxilary variable Gibbs sampler
##################################################################
##################################################################
# The functions for sampling Xi2 and varsigma2
###
rDelta2<-function(S.v,varsigma2.v,Xi.v,p){
res<-matrix(numeric(),nr=p,nc=p)
  for(i in 1:(p-1)){
    for(j in (i+1):p){
    res[i,j]<-res[j,i]<-1/rgamma(1,1,(abs(S.v[i,j])^2+Re(S.v[i,j]^2))/(2*varsigma2.v)+1/Xi.v[i,j]) 
    }
  }
res
}
###
rTau2<-function(S.v,varsigma2.v,Eta.v,p){
  res<-matrix(numeric(),nr=p,nc=p)
  for(i in 1:(p-1)){
    for(j in (i+1):p){
      res[i,j]<-res[j,i]<-1/rgamma(1,1,(abs(S.v[i,j])^2-Re(S.v[i,j]^2))/(2*varsigma2.v)+1/Eta.v[i,j]) 
    }
  }
  res
}
###
rAV<-function(Delta2.v,p){
res<-matrix(numeric(),nr=p,nc=p)
  for(i in 1:(p-1)){
    for(j in (i+1):p){
      res[i,j]<-res[j,i]<-rav(Delta2.v[i,j])
    }
  }
res 
}
##################################################################
rav<-function(sigma2.v){
1/rgamma(1,1/2,1/sigma2.v+1)
}
