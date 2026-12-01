(function(g){'use strict';
const Z=1.959963984540054;
const lgamma=x=>{
 const c=[676.5203681218851,-1259.1392167224028,771.3234287776531,-176.6150291621406,12.507343278686905,-0.13857109526572012,9.984369578019572e-6,1.5056327351493116e-7];
 if(x<.5)return Math.log(Math.PI)-Math.log(Math.sin(Math.PI*x))-lgamma(1-x);
 x-=1;let a=.99999999999980993;for(let i=0;i<c.length;i++)a+=c[i]/(x+i+1);let t=x+7.5;return .5*Math.log(2*Math.PI)+(x+.5)*Math.log(t)-t+Math.log(a);
};
function logKernel(y,n,p){if(p===0)return y===0?0:-Infinity;if(p===1)return y===n?0:-Infinity;return y*Math.log(p)+(n-y)*Math.log1p(-p)}
function pmf(y,n,p){if(y<0||y>n)return 0;return Math.exp(lgamma(n+1)-lgamma(y+1)-lgamma(n-y+1)+logKernel(y,n,p))}
function tail(y,n,p,side='upper'){let s=0;for(let k=0;k<=n;k++)if(side==='upper'?k>=y:k<=y)s+=pmf(k,n,p);return Math.min(1,s)}
function midTail(y,n,p,side='upper'){return Math.max(0,tail(y,n,p,side)-.5*pmf(y,n,p))}
function bisect(f,lo,hi){let a=f(lo);for(let i=0;i<64;i++){let m=(lo+hi)/2,b=f(m);if(a*b<=0)hi=m;else{lo=m;a=b}}return (lo+hi)/2}
function betaCF(a,b,x){let qab=a+b,qap=a+1,qam=a-1,c=1,d=1-qab*x/qap;const tiny=1e-300;if(Math.abs(d)<tiny)d=tiny;d=1/d;let h=d;for(let m=1;m<=250;m++){let m2=2*m,aa=m*(b-m)*x/((qam+m2)*(a+m2));d=1+aa*d;if(Math.abs(d)<tiny)d=tiny;c=1+aa/c;if(Math.abs(c)<tiny)c=tiny;d=1/d;h*=d*c;aa=-(a+m)*(qab+m)*x/((a+m2)*(qap+m2));d=1+aa*d;if(Math.abs(d)<tiny)d=tiny;c=1+aa/c;if(Math.abs(c)<tiny)c=tiny;d=1/d;let del=d*c;h*=del;if(Math.abs(del-1)<3e-14)break}return h}
function pbeta(x,a,b){if(x<=0)return 0;if(x>=1)return 1;let bt=Math.exp(lgamma(a+b)-lgamma(a)-lgamma(b)+a*Math.log(x)+b*Math.log1p(-x));return x<(a+1)/(a+b+2)?bt*betaCF(a,b,x)/a:1-bt*betaCF(b,a,1-x)/b}
function qbeta(q,a,b){return bisect(x=>pbeta(x,a,b)-q,0,1)}
function dbeta(x,a,b){return Math.exp((a-1)*Math.log(x)+(b-1)*Math.log1p(-x)+lgamma(a+b)-lgamma(a)-lgamma(b))}
function normalTail(z){
 // Q(1/2,z^2/2)/2: series near zero, continued fraction in the tail.
 z=Math.abs(z);if(!Number.isFinite(z))return 0;if(z===0)return .5;
 let x=z*z/2,a=.5,logFactor=-x+a*Math.log(x)-lgamma(a);
 if(x<a+1){let ap=a,sum=1/a,term=sum;for(let i=1;i<250;i++){ap++;term*=x/ap;sum+=term;if(Math.abs(term)<Math.abs(sum)*1e-15)break}return .5*(1-sum*Math.exp(logFactor))}
 let b=x+1-a,c=1e300,d=1/b,h=d;
 for(let i=1;i<250;i++){let an=-i*(i-a);b+=2;d=an*d+b;if(Math.abs(d)<1e-300)d=1e-300;c=b+an/c;if(Math.abs(c)<1e-300)c=1e-300;d=1/d;let delta=d*c;h*=delta;if(Math.abs(delta-1)<1e-15)break}
 return .5*Math.exp(logFactor)*h;
}
function lr(y,n,p){return Math.max(0,2*(logKernel(y,n,y/n)-logKernel(y,n,p)))}
function intervals(y,n){let p=y/n,se=Math.sqrt(p*(1-p)/n),d=1+Z*Z/n,c=(p+Z*Z/(2*n))/d,h=Z*Math.sqrt(p*(1-p)/n+Z*Z/(4*n*n))/d,nt=n+Z*Z,pt=(y+Z*Z/2)/nt,ht=Z*Math.sqrt(pt*(1-pt)/nt);return {
 wald:[p-Z*se,p+Z*se],wilson:[Math.max(0,c-h),Math.min(1,c+h)],ac:[Math.max(0,pt-ht),Math.min(1,pt+ht)],lr:[y===0?0:bisect(v=>lr(y,n,v)-Z*Z,1e-15,p),y===n?1:bisect(v=>lr(y,n,v)-Z*Z,p,1-1e-15)],exact:[y===0?0:qbeta(.025,y,n-y+1),y===n?1:qbeta(.975,y+1,n-y)],mid:[y===0?0:bisect(v=>midTail(y,n,v)-.025,0,1),y===n?1:bisect(v=>midTail(y,n,v,'lower')-.025,0,1)]}}
function tests(y,n,p0){let p=y/n,zs=(p-p0)/Math.sqrt(p0*(1-p0)/n),zw=(p-p0)/Math.sqrt(p*(1-p)/n),G=lr(y,n,p0);return {score:zs,scoreP:2*normalTail(zs),wald:zw,waldP:Number.isFinite(zw)?2*normalTail(zw):null,lr:G,lrP:2*normalTail(Math.sqrt(G))}}
function coverage(n,p,bounds){return bounds.reduce((v,ci,y)=>v+(ci[0]<=p+1e-12&&ci[1]>=p-1e-12?pmf(y,n,p):0),0)}
g.CDA={Z,lgamma,logKernel,pmf,tail,midTail,bisect,pbeta,qbeta,dbeta,normalTail,lr,intervals,tests,coverage};
})(typeof window!=='undefined'?window:globalThis);
