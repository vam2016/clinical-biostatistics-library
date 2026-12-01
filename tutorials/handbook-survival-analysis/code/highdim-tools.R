# Reused teaching proximal-gradient solver. Requires continuous event times (no ties).
# First column is an unpenalized clinical covariate; remaining columns penalized.
lossfun<-function(X,time,event){
 o<-order(time,decreasing=TRUE);X<-X[o,,drop=FALSE];event<-event[o];nn<-nrow(X)
 function(b,gradient=FALSE){
  eta<-drop(X%*%b);shift<-max(eta);r<-exp(eta-shift);S<-cumsum(r)
  v<-sum(event*(log(S)+shift-eta))/nn
  if(!gradient)return(v)
  g<-drop(crossprod(X,r*rev(cumsum(rev(event/S)))-event))/nn
  list(value=v,gradient=g)
 }
}
fitprox<-function(X,time,event,lambda,mix,start=NULL,tol=1e-6){
 loss<-lossfun(X,time,event);pen<-c(0,rep(1,ncol(X)-1));b<-if(is.null(start))rep(0,ncol(X)) else start
 y<-b;momentum<-1;step<-1
 smooth<-function(v,gr=FALSE){a<-loss(v,gr);if(gr){a$value<-a$value+lambda*(1-mix)/2*sum(pen*v*v);a$gradient<-a$gradient+lambda*(1-mix)*pen*v;a}else a+lambda*(1-mix)/2*sum(pen*v*v)}
 for(it in 1:6000){
  a<-smooth(y,TRUE)
  repeat{
   raw<-y-step*a$gradient;nextb<-sign(raw)*pmax(abs(raw)-step*lambda*mix*pen,0);diff<-nextb-y
   if(smooth(nextb)<=a$value+sum(a$gradient*diff)+sum(diff*diff)/(2*step)+1e-12)break
   step<-step/2
  }
  g<-smooth(nextb,TRUE)$gradient;active<-abs(nextb)>1e-8
  kkt<-max(c(abs(g[pen==0]),abs(g[active&pen==1]+lambda*mix*sign(nextb[active&pen==1])),pmax(abs(g[!active&pen==1])-lambda*mix,0)))
  if(kkt<tol){b<-nextb;break}
  m<-(1+sqrt(1+4*momentum^2))/2;y<-nextb+(momentum-1)/m*(nextb-b);b<-nextb;momentum<-m
 }
 if(kkt>=tol)stop('Proximal fit failed KKT tolerance')
 list(coef=b,kkt=kkt,iterations=it)
}
