/* Analytic teaching figures for real chapters 13–14. No network or clinical claims. */
(function(g){'use strict';
const B='var(--series-1)',O='var(--series-2)',G='var(--series-3)',gray='var(--ink-3)';
const f=(x,n=4)=>Number(x).toFixed(n),seq=(a,b,n=180)=>Array.from({length:n+1},(_,i)=>a+(b-a)*i/n);
function plot(id,x,y,xLabel,yLabel,extra={}){return new g.Handbook.Chart(document.getElementById(id),{height:330,xDomain:x,yDomain:y,xLabel,yLabel,...extra}).setScales(x,y).axes();}
function read(id,s){document.getElementById(id).innerHTML=s;}function out(id,s){document.getElementById(id).textContent=s;}
function register(id,input,fn){(g.__viz=g.__viz||[]).push(()=>{const box=document.getElementById(id);if(!box)return;const el=document.getElementById(input),draw=()=>fn(Number(el.value));el.addEventListener('input',draw);box.__redraw=draw;draw();});}
function ic(delta,d){return{AIC:2-2*delta,BIC:Math.log(d)-2*delta};}
register('c13-ic','c13-events',d=>{
 out('c13-events-out',f(d,0));const c=plot('c13-ic-plot',[0,4],[-8,6],'新增项提高的部分对数似然 Δℓ','加入后准则 − 加入前准则');const x=seq(0,4);c.line(x.map(x=>[x,ic(x,d).AIC]),{color:B,width:2.5});c.line(x.map(x=>[x,ic(x,d).BIC]),{color:O,width:2.5});c.hline(0,{color:gray,dash:'4 4'});c.vline(1,{color:B,dash:'3 5'});c.vline(Math.log(d)/2,{color:O,dash:'3 5'});
 read('c13-ic-readout',`AIC需 Δℓ&gt;1；事件BIC需 Δℓ&gt;${f(Math.log(d)/2)}。<br>若 Δℓ=1.8：ΔAIC=${f(ic(1.8,d).AIC)}、ΔBIC=${f(ic(1.8,d).BIC)}。${d>Math.exp(2)?'当前BIC每自由度罚得更重。':'当前事件很少，BIC罚项并不比AIC大。'} 这是一项固定比较，不是整个搜索流程的错误率校正。`);
});
function calibration(base){const xs=[-1,0,1],truth=xs.map(x=>Math.exp(-.2*5*Math.exp(.7*x))),pred=xs.map(x=>Math.exp(-base*5*Math.exp(.7*x)));const irreducible=truth.reduce((s,p)=>s+p*(1-p),0)/3,mse=truth.reduce((s,p,i)=>s+(pred[i]-p)**2,0)/3;let C=0;for(let i=0;i<3;i++)for(let j=0;j<3;j++){const li=Math.exp(.7*xs[i]),lj=Math.exp(.7*xs[j]);C+=(i===j?.5:Math.max(li,lj)/(li+lj))/9;}return{xs,truth,pred,Brier:irreducible+mse,excess:mse,C};}
register('c13-calibration','c13-baseline',base=>{
 out('c13-baseline-out',f(base,2));const z=calibration(base),c=plot('c13-calibration-plot',[-1.3,1.3],[0,1],'协变量 X','5年生存概率',{xTickValues:[-1,0,1],xFormat:x=>String(x)});c.line(z.xs.map((x,i)=>[x,z.truth[i]]),{color:B,width:2.5});c.dots(z.xs.map((x,i)=>[x,z.truth[i]]),{color:B,r:5});c.line(z.xs.map((x,i)=>[x,z.pred[i]]),{color:O,dash:'6 4'});c.dots(z.xs.map((x,i)=>[x,z.pred[i]]),{color:O,r:5});
 read('c13-calibration-readout',`总体全时间C=${f(z.C,6)}，不随预测基线改变；这是三层指数机制的解析概率，评分并列赋半分。<br>5年期望Brier=${f(z.Brier,6)}，超过真实概率预测的损失=${f(z.excess,6)}。这里无删失、无抽样误差；橙线变动并未改变任何人的风险排序。`);
});
function falsePositive(m,alpha=.05){return-Math.expm1(m*Math.log1p(-alpha));}
register('c13-noise','c13-tests',m=>{
 out('c13-tests-out',f(m,0));const c=plot('c13-noise-plot',[1,100],[0,1],'独立真零假设检验数','至少一个 P < .05 的概率');c.line(seq(1,100,99).map(n=>[n,falsePositive(n)]),{color:B,width:2.5});c.dots([[m,falsePositive(m)]],{color:O,r:6});c.vline(m,{color:O,dash:'4 4'});c.hline(.05,{color:gray,dash:'4 4'});
 read('c13-noise-readout',`m=${m}：1−.95^m=${f(falsePositive(m),6)}；最小P值的中位数约${f(1-Math.pow(.5,1/m),6)}。<br>若改用每项 .05/m 的Bonferroni阈值，独立情形下至少一次越界约${f(falsePositive(m,.05/m),6)}。实际逐步Cox的比较结构不同，不能直接照搬此处的精确概率。`);
});
function posterior(p,bf){return bf*p/(1-p+bf*p);}
register('c14-odds','c14-prior',p=>{
 out('c14-prior-out',f(p,2));const c=plot('c14-odds-plot',[0,1],[0,1],'先验 P(M1)','后验 P(M1 | y)');[.1,1,10].forEach((bf,i)=>{const color=[B,O,G][i];c.line(seq(0,1).map(x=>[x,posterior(x,bf)]),{color,width:2.5});c.dots([[p,posterior(p,bf)]],{color,r:5});});c.vline(p,{color:gray,dash:'4 4'});
 read('c14-odds-readout',`先验${f(p,2)}时，BF=.1 / 1 / 10 对应后验 ${[.1,1,10].map(bf=>f(posterior(p,bf),6)).join(' / ')}。<br>BF=1不改变赔率；BF本身不等于模型概率。本图仅含两个模型；加入其他候选后需重新归一化。`);
});
function logFactorial(n){let s=0;for(let k=2;k<=n;k++)s+=Math.log(k);return s;}
function logm(d,Y,b){return Math.log(b)+logFactorial(d)-(d+1)*Math.log(b+Y);}
function gammaModels(b){const logBF=logm(4,18,b)+logm(2,26,b)-logm(6,44,b),bf=Math.exp(logBF),w=bf/(1+bf);return{bf,w,logBF};}
function gammaS(t,m,b){return m===0?Math.pow((b+44)/(b+44+t),7):Math.pow((b+26)/(b+26+t),3);}
register('c14-bma','c14-rate',b=>{
 out('c14-rate-out',f(b,1));const z=gammaModels(b),c=plot('c14-bma-plot',[0,20],[0,1],'未来事件时间','X=1 的后验预测生存概率'),tt=seq(0,20),ss=(t)=>(1-z.w)*gammaS(t,0,b)+z.w*gammaS(t,1,b);c.line(tt.map(t=>[t,gammaS(t,0,b)]),{color:B,width:2.5});c.line(tt.map(t=>[t,gammaS(t,1,b)]),{color:O,width:2.5});c.line(tt.map(t=>[t,ss(t)]),{color:G,width:3,dash:'6 4'});
 read('c14-bma-readout',`BF10=${f(z.bf,6)}；P(M1|y)=${f(z.w,6)}；BMA S(5)=${f(ss(5),6)}。<br>当前先验平均风险率为1/b=${f(1/b,4)}，并非只有“宽窄”改变。模型权重重新计算，不能把改先验当作仅仅更换图形颜色。`);
});
function inclusion(beta,p=.2,tau=.1,slab=1){const logOdds=Math.log(p/(1-p))+Math.log(tau/slab)+beta*beta/2*(1/(tau*tau)-1/(slab*slab));return 1/(1+Math.exp(-logOdds));}
register('c14-ssvs','c14-inclusion',p=>{
 out('c14-inclusion-out',f(p,2));const c=plot('c14-ssvs-plot',[-.65,.65],[0,1],'当前 β','给定 β 的 slab 条件概率');c.line(seq(-.65,.65).map(b=>[b,inclusion(b,p)]),{color:B,width:2.5});c.hline(.5,{color:gray,dash:'4 4'});[0,.2,.4].forEach(b=>c.dots([[b,inclusion(b,p)]],{color:O,r:4}));
 read('c14-ssvs-readout',`β=0 / .2 / .4 时条件slab概率分别为 ${[0,.2,.4].map(b=>f(inclusion(b,p),6)).join(' / ')}。<br>这里固定当前系数，只更新成分指示；完整PIP还需在联合后验中对β等量积分。连续spike没有精确0点质量。`);
});
const normalLog=(u,s=.6)=>-.5*Math.log(2*Math.PI)-Math.log(s)-u*u/(2*s*s);
function logJoint(m,rates){const D=m?[4,2]:[6],Y=m?[18,26]:[44];return Math.log(.5)+rates.reduce((s,l,i)=>s+D[i]*Math.log(l)-Y[i]*l+Math.log(5)-5*l,0);}
function splitRate(u,lambda=.15){const rates=[lambda*Math.exp(u),lambda*Math.exp(-u)],jac=2*lambda,logR=logJoint(1,rates)-logJoint(0,[lambda])-normalLog(u)+Math.log(jac);return{rates,jac,R:Math.exp(logR),birth:Math.min(1,Math.exp(logR)),death:Math.min(1,Math.exp(-logR)),withoutJac:Math.min(1,Math.exp(logR)/jac)};}
register('c14-rj','c14-u',u=>{
 out('c14-u-out',f(u,2));const z=splitRate(u),c=plot('c14-rj-plot',[-1.2,1.2],[0,.55],'辅助量 u','拆分后的风险率');[B,O].forEach((color,k)=>{c.line(seq(-1.2,1.2).map(v=>[v,splitRate(v).rates[k]]),{color,width:2.5});c.dots([[u,z.rates[k]]],{color,r:6});});c.vline(u,{color:gray,dash:'4 4'});
 read('c14-rj-readout',`λ0=${f(z.rates[0],6)}、λ1=${f(z.rates[1],6)}；逆变换几何均值=.15；|J|=${f(z.jac,2)}。<br>正向未截断比R=${f(z.R,6)}，拆分接受概率=${f(z.birth,6)}；相同位置的合并接受概率=${f(z.death,6)}。若误漏Jacobian，拆分接受率会变成${f(z.withoutJac,6)}，目标不再正确。`);
});
g.HSA1314={ic,calibration,falsePositive,posterior,logm,gammaModels,gammaS,inclusion,splitRate};
})(typeof window!=='undefined'?window:globalThis);
