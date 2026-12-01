/* Analytic teaching figures for real chapters 2–4. All data are teaching constructions. */
(function (global) {
'use strict';
const f=(x,n=4)=>Number(x).toFixed(n), blue='var(--series-1)', orange='var(--series-2)';
const seq=(a,b,n=150)=>Array.from({length:n+1},(_,i)=>a+(b-a)*i/n);
const sum=a=>a.reduce((s,x)=>s+x,0);
function logGamma(z){
 const c=[676.5203681218851,-1259.1392167224028,771.32342877765313,-176.61502916214059,12.507343278686905,-.13857109526572012,9.984369578019572e-6,1.5056327351493116e-7];
 if(z<.5)return Math.log(Math.PI)-Math.log(Math.sin(Math.PI*z))-logGamma(1-z);
 z-=1;let x=.99999999999980993;c.forEach((v,i)=>x+=v/(z+i+1));const t=z+7.5;
 return .5*Math.log(2*Math.PI)+(z+.5)*Math.log(t)-t+Math.log(x);
}
function gammaDensity(x,a,b){return Math.exp(a*Math.log(b)-logGamma(a)+(a-1)*Math.log(x)-b*x);}
function posterior(w){
 const grid=seq(-7,7,7000), lp=grid.map(b=>{
 const e=Math.exp(b), A1=4+5*w,A2=3+2*w;
 const B1=5+17+17*e+w*(20.5+28.5*e),B2=5+7+4*e+w*(2.5+18*e);
 return b*(3+w)-A1*Math.log(B1)-A2*Math.log(B2)-b*b/4.5;
 });
 const max=Math.max(...lp),p=lp.map(v=>Math.exp(v-max)),s=sum(p);p.forEach((_,i)=>p[i]/=s);
 let c=0;const quant=q=>{let a=0;for(let i=0;i<p.length;i++){a+=p[i];if(a>=q)return grid[i];}return 7;};
 return {grid,p,mean:sum(p.map((v,i)=>v*grid[i])),low:quant(.025),median:quant(.5),high:quant(.975),prob:sum(p.filter((_,i)=>grid[i]<-1e-9))};
}
function G(x,r){return r===0?x:Math.log1p(r*x)/r;}
function dynamicSurvival(t,sigma,event){
 if(sigma===0)return Math.exp(-.08*(t-2));
 let num=0,den=0;
 for(let j=0;j<=640;j++){
  const z=-8+j*.025,e=Math.exp(sigma*z),weight=Math.exp(-z*z/2-.24*e)*(event?.12*e:1);
  num+=weight*Math.exp(-.08*t*e);den+=weight*Math.exp(-.16*e);
 }
 return num/den;
}
function chart(host,x,y,xDomain,yDomain,xLabel,yLabel){return new global.Handbook.Chart(host,{height:310,xDomain,yDomain,xLabel,yLabel}).setScales(x,y).axes();}
function register(id,control,draw){
 (global.__viz=global.__viz||[]).push(()=>{
  const box=document.getElementById(id);if(!box)return;
  const input=document.getElementById(control), redraw=()=>draw(Number(input.value));
  input.addEventListener('input',redraw);box.__redraw=redraw;redraw();
 });
}
function out(id,value){document.getElementById(id).textContent=value;}
function read(id,value){document.getElementById(id).innerHTML=value;}
register('c2-gamma','c2-strength',b=>{
 out('c2-strength-out',f(b,0));const a=.2*b,ap=a+5,bp=b+45,x=seq(.0001,.8,280),p=x.map(v=>gammaDensity(v,a,b)),q=x.map(v=>gammaDensity(v,ap,bp));
 const c=chart(document.getElementById('c2-gamma-plot'),x,p.concat(q),[0,.8],[0,Math.max(...p,...q)*1.12],'风险率 λ（每年）','概率密度');
 c.line(x.map((v,i)=>[v,p[i]]),{color:blue});c.line(x.map((v,i)=>[v,q[i]]),{color:orange,dash:'6 4'});
 read('c2-gamma-readout',`先验 Gamma(${f(a,0)}, ${f(b,0)}) → 后验 Gamma(${f(ap,0)}, ${f(bp,0)})（shape, rate）。<br>后验均值 ${f(ap/bp)} /年，SD ${f(Math.sqrt(ap)/bp)} /年；5 年后验预测生存 ${f(Math.pow(bp/(bp+5),ap))}。密度图仅显示 0–0.8 范围。`);
});
register('c2-jump','c2-q',q=>{
 out('c2-q-out',f(q,2));const x=seq(0,5,5),p=x.map(k=>Math.pow(1-q,k)),a=x.map(k=>Math.exp(-k*q));
 const c=chart(document.getElementById('c2-jump-plot'),x,p,[0,5],[0,1],'经过的区间数','生存概率');
 c.step(x.map((v,i)=>[v,p[i]]),{color:blue});c.line(x.map((v,i)=>[v,a[i]]),{color:orange,dash:'6 4'});
 read('c2-jump-readout',`五段后：正确乘积 ${f(p[5],6)}；指数近似 ${f(a[5],6)}；绝对差 ${f(a[5]-p[5],6)}。<br>若要用指数得到相同生存，每段强度增量应为 −log(1−q) = ${f(-Math.log1p(-q))}，而非 q。`);
});
let basePost;
register('c2-borrow','c2-w',w=>{
 out('c2-w-out',f(w,2));if(!basePost)basePost=posterior(0);const p=posterior(w),x=p.grid,sel=x.map((_,i)=>i).filter(i=>i%5===0),ys=sel.map(i=>p.p[i]/.002).concat(sel.map(i=>basePost.p[i]/.002));
 const c=chart(document.getElementById('c2-borrow-plot'),x,ys,[-4,4],[0,Math.max(...ys)*1.12],'log HR：β','后验密度');
 // Show only the displayed domain; numerical integration still spans [-7,7].
 const ids=sel.filter(i=>x[i]>=-4&&x[i]<=4);
 c.line(ids.map(i=>[x[i],basePost.p[i]/.002]),{color:blue});c.line(ids.map(i=>[x[i],p.p[i]/.002]),{color:orange,dash:'6 4'});c.vline(0,{color:'var(--ink-3)',dash:'3 4'});
 read('c2-borrow-readout',`β 后验均值 ${f(p.mean)}，HR 中位数 ${f(Math.exp(p.median))}；95% 等尾可信区间约 (${f(Math.exp(p.low))}, ${f(Math.exp(p.high))})。<br>P(HR&lt;1 | 当前+历史、w) = ${f(p.prob)}。这是教学资料中的方向冲突；增加权重不等于验证了历史可比性。`);
});
register('c3-change','c3-theta',theta=>{
 out('c3-theta-out',f(theta,0));const x=seq(0,1800,180),y=x.map(t=>.00175*t-.00255*Math.max(t-theta,0));
 const c=chart(document.getElementById('c3-change-plot'),x,y,[0,1800],[-1.4,1],'随访（天）','累计风险差 Bx');
 c.line(x.map((v,i)=>[v,y[i]]),{color:blue});c.vline(theta,{color:orange,dash:'6 4'});c.hline(0,{color:'var(--ink-3)',dash:'3 4'});
 read('c3-change-readout',`变点前风险率差 +0.00175/天，变点后 −0.00080/天。<br>变点时累计差 ${f(.00175*theta)}；模型累计差约在 ${f(.00255*theta/.0008,1)} 天归零。这是折线模型的代数外推，需另查随访支持。`);
});
register('c3-aft','c3-b',b=>{
 out('c3-b-out',f(b,2));const x=seq(0,16),p=x.map(t=>Math.exp(-Math.pow(t/4,1.4))),q=x.map(t=>Math.exp(-Math.pow(t/(4*Math.exp(b)),1.4)));
 const c=chart(document.getElementById('c3-aft-plot'),x,p,[0,16],[0,1],'时间','生存概率');c.line(x.map((v,i)=>[v,p[i]]),{color:blue});c.line(x.map((v,i)=>[v,q[i]]),{color:orange});
 read('c3-aft-readout',`加号约定 b=${f(b,2)}；原书 3.2 负号约定 β=${f(-b,2)}。<br>所有分位点时间比 exp(b)=${f(Math.exp(b))}；此 Weibull 特例 HR=exp(−1.4b)=${f(Math.exp(-1.4*b))}。`);
});
register('c3-quantile','c3-kappa',k=>{
 out('c3-kappa-out',f(k,2));const x=seq(.05,.9),y=x.map(t=>.3+k*Math.log(-Math.log1p(-t)));
 const c=chart(document.getElementById('c3-quantile-plot'),x,y,[0,1],[-.65,1.25],'条件分位点 τ','log 时间比 b(τ)');c.hline(.3,{color:blue});c.line(x.map((v,i)=>[v,y[i]]),{color:orange});
 read('c3-quantile-readout',`0.25 / 0.50 / 0.75 分位点时间比：${[.25,.5,.75].map(t=>f(Math.exp(.3+k*Math.log(-Math.log1p(-t))))).join(' / ')}。<br>κ=0 才回到共同 AFT 时间比 ${f(Math.exp(.3))}；各组内分位数仍单调，组间相交并非分位数次序错误。`);
});
register('c4-family','c4-r',r=>{
 out('c4-r-out',f(r,2));const x=seq(0,4),hr=x.map(a=>2*(1+r*a)/(1+2*r*a)),cr=x.map(a=>a===0?2:G(2*a,r)/G(a,r));
 const c=chart(document.getElementById('c4-family-plot'),x,hr,[0,4],[1,2.1],'累计输入 Λ','效应比');c.line(x.map((v,i)=>[v,hr[i]]),{color:blue});c.line(x.map((v,i)=>[v,cr[i]]),{color:orange,dash:'6 4'});
 read('c4-family-readout',`在 Λ=1：HR=${f(2*(1+r)/(1+2*r))}；累计风险比=${f(G(2,r)/G(1,r))}；S0=${f(Math.exp(-G(1,r)))}、S1=${f(Math.exp(-G(2,r)))}。<br>${r===1?'当前为 PO：失效 OR 恒为 2。':r===0?'当前为 PH：HR 恒为 2。':'当前参数下通常既不保持常 HR，也不保持常失效 OR。'}`);
});
register('c4-info','c4-k',k=>{
 out('c4-k-out',f(k,0));const x=seq(0,19,190),y=x.map(v=>Math.sqrt(20/(400-v*v))),se=Math.sqrt(20/(400-k*k));
 const c=chart(document.getElementById('c4-info-plot'),x,y,[0,19],[0,.8],'交叉信息 k','β 的标准误');c.hline(1/Math.sqrt(20),{color:blue});c.line(x.map((v,i)=>[v,y[i]]),{color:orange});c.dots([[k,se]],{color:orange,r:5});
 read('c4-info-readout',`固定基线 SE=${f(1/Math.sqrt(20))}；联合估计 SE=${f(se)}；比值 ${f(se*Math.sqrt(20))}。<br>有效信息 20−k²/20=${f(20-k*k/20)}。k 接近 20 时矩阵趋近奇异，不能继续套稳定正态近似。`);
});
register('c4-dynamic','c4-sigma',sigma=>{
 out('c4-sigma-out',f(sigma,2));const x=seq(2,12,100),p=x.map(t=>dynamicSurvival(t,sigma,false)),q=x.map(t=>dynamicSurvival(t,sigma,true));
 const c=chart(document.getElementById('c4-dynamic-plot'),x,p,[2,12],[0,1],'预测时刻（已活到 t₀=2）','条件死亡生存概率');c.line(x.map((v,i)=>[v,p[i]]),{color:blue});c.line(x.map((v,i)=>[v,q[i]]),{color:orange});
 read('c4-dynamic-readout',`t=8：尚未复发 ${f(dynamicSurvival(8,sigma,false),5)}；在 2 时复发 ${f(dynamicSurvival(8,sigma,true),5)}。<br>事件密度中的 exp(b) 已计入更新。σ=0 时两条曲线重合；本例复发不直接改变死亡强度。`);
});
global.HSA234={logGamma,gammaDensity,posterior,G,dynamicSurvival};
})(typeof window!=='undefined'?window:globalThis);
