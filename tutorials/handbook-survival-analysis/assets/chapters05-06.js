/* Chapters 5–6: analytic teaching displays, with original table data explicitly separated. */
(function(g){'use strict';
const f=(x,n=4)=>Number(x).toFixed(n),seq=(a,b,n=160)=>Array.from({length:n+1},(_,i)=>a+(b-a)*i/n);
const B='var(--series-1)',O='var(--series-2)',G='var(--series-3)',gray='var(--ink-3)';
const soft=(z,t)=>Math.sign(z)*Math.max(0,Math.abs(z)-t);
function shrink(z,l,a){return soft(z,l*a)/(1+l*(1-a));}
function unified(t,l,q=.3){const s=Math.exp(-.4*t);return l===0?Math.pow(q,1-s):Math.pow(Math.pow(q,l)+(1-Math.pow(q,l))*s,1/l);}
function tail(t,tau){const A=u=>.4+.6*Math.exp(-.5*u),v=A(tau),r=.3*Math.exp(-.5*tau)/(v-.1);return t<=tau?A(t):.1+(v-.1)*Math.exp(-r*(t-tau));}
// Table 5.1: each method has [estimate, lower, upper] for train/internal/external, in 0–1.
const table=[
 ['单变量 AIC',[[.898,.856,.940],[.578,.475,.681],[.635,.479,.792]]],
 ['单变量 BIC',[[.830,.771,.888],[.607,.508,.705],[.632,.485,.780]]],
 ['Ridge AIC',[[.879,.833,.925],[.698,.607,.788],[.659,.509,.808]]],
 ['Ridge BIC',[[.825,.765,.885],[.694,.597,.792],[.661,.517,.806]]],
 ['Lasso AIC',[[.801,.737,.866],[.580,.479,.681],[.602,.457,.746]]],
 ['Lasso BIC',[[.500,.303,.697],[.500,.283,.717],[.500,.218,.782]]],
 ['弹性网络 AIC',[[.833,.775,.891],[.696,.599,.792],[.667,.520,.813]]],
 ['弹性网络 BIC',[[.823,.763,.884],[.694,.595,.792],[.661,.517,.805]]],
 ['自适应 Lasso AIC',[[.670,.584,.756],[.582,.482,.683],[.571,.414,.728]]],
 ['自适应 Lasso BIC',[[.500,.303,.697],[.500,.283,.717],[.500,.218,.782]]],
 ['PCR AIC',[[1,1,1],[.637,.544,.730],[.619,.471,.767]]],
 ['PCR BIC',[[.861,.811,.911],[.745,.667,.823],[.621,.456,.786]]]
];
function plot(host,xDomain,yDomain,xLabel,yLabel,extra={}){return new g.Handbook.Chart(host,{height:320,xDomain,yDomain,xLabel,yLabel,...extra}).setScales(xDomain,yDomain).axes();}
function out(id,s){document.getElementById(id).textContent=s;}
function read(id,s){document.getElementById(id).innerHTML=s;}
function register(id,input,fn){(g.__viz=g.__viz||[]).push(()=>{const box=document.getElementById(id);if(!box)return;const el=document.getElementById(input),draw=()=>fn(Number(el.value));el.addEventListener('input',draw);box.__redraw=draw;draw();});}
register('c5-shrink','c5-lambda',l=>{
 out('c5-lambda-out',f(l,2));const x=seq(-3,3),c=plot(document.getElementById('c5-shrink-plot'),[-3,3],[-3,3],'无惩罚二次解 z','收缩后的系数 b');
 c.line([[-3,-3],[3,3]],{color:gray,dash:'3 5',width:1});
 for(const[a,color,dash]of[[0,B,null],[1,O,null],[.5,G,'6 4']])c.line(x.map(z=>[z,shrink(z,l,a)]),{color,dash});
 read('c5-shrink-readout',`在 z=1.2：Ridge=${f(shrink(1.2,l,0))}；Lasso=${f(shrink(1.2,l,1))}；弹性网络=${f(shrink(1.2,l,.5))}。<br>Lasso 在 |z|≤λ=${f(l,2)} 的整个区间恰好为零；图中的 Ridge 惩罚为 λb²/2。`);
});
register('c5-pca','c5-angle',angle=>{
 out('c5-angle-out',f(angle,0));const a=angle*Math.PI/180,cs=Math.cos(a),sn=Math.sin(a),x=seq(0,2*Math.PI,99).slice(0,99),points=x.map(t=>[Math.sqrt(18)*Math.cos(t),Math.sqrt(2)*Math.sin(t)]);
 const c=plot(document.getElementById('c5-pca-plot'),[-4.6,4.6],[-2,2],'Z1（高方差方向 / PC1）','Z2（低方差方向）');
 c.hline(0,{color:gray,dash:'5 5'});c.dots(points.filter(p=>cs*p[0]+sn*p[1]>=0),{color:O,r:3});c.dots(points.filter(p=>cs*p[0]+sn*p[1]<0),{color:B,r:3});
 c.line([[-1.7*cs,-1.7*sn],[1.7*cs,1.7*sn]],{color:G,width:3});
 const fraction=9*cs*cs/(9*cs*cs+sn*sn);
 read('c5-pca-readout',`PC1 始终解释 90% 的变量方差；真 log 风险 η=cos(θ)Z1+sin(θ)Z2。<br>PC1 可保留的线性风险方差比例为 ${f(100*fraction,1)}%。θ=90° 时为零：解释变量的大方差可以完全错过风险方向。夹角指变量坐标中的角度。`);
});
register('c5-validation','c5-method',i=>{
 const[name,rows]=table[i],c=plot(document.getElementById('c5-validation-plot'),[.6,3.4],[.2,1.02],'评价资料','Cτ 及 95% 区间',{xTickValues:[1,2,3],xFormat:v=>['训练','内部','外部'][v-1]||''});
 c.hline(.5,{color:gray,dash:'4 4'});c.line(rows.map((r,j)=>[j+1,r[0]]),{color:B});
 rows.forEach((r,j)=>{let x=j+1;c.line([[x,r[1]],[x,r[2]]],{color:O,width:2});c.line([[x-.06,r[1]],[x+.06,r[1]]],{color:O});c.line([[x-.06,r[2]],[x+.06,r[2]]],{color:O});});c.dots(rows.map((r,j)=>[j+1,r[0]]),{color:B,r:5});
 read('c5-validation-readout',`${name}：训练 ${f(rows[0][0],3)}，内部 ${f(rows[1][0],3)}，外部 ${f(rows[2][0],3)}。<br>训练−外部的点估计差 ${f(rows[0][0]-rows[2][0],3)}；外部 95% 区间 (${f(rows[2][1],3)}, ${f(rows[2][2],3)})。这些区间不能直接当成两个方法差异的区间。`);
});
register('c6-mixture','c6-q',q=>{
 out('c6-q-out',f(q,2));const x=seq(0,20),c=plot(document.getElementById('c6-mixture-plot'),[0,20],[0,1],'随访时间','生存概率');
 c.line(x.map(t=>[t,Math.exp(-.3*t)]),{color:B});c.line(x.map(t=>[t,q+(1-q)*Math.exp(-.3*t)]),{color:O});c.hline(q,{color:G,dash:'6 4'});
 const su=Math.exp(-1.5),S=q+(1-q)*su,w=(1-q)*su/S;
 read('c6-mixture-readout',`π=1−q=${f(1-q,2)}。5 时总体 S=${f(S)}；已无事件活到 5 时的治愈条件概率=${f(1-w)}。<br>此时总体风险为 ${f(.3*w)}，易感者风险仍为 0.3。两者不同；未发生事件者不全是治愈者。`);
});
register('c6-tail','c6-tau',tau=>{
 out('c6-tau-out',f(tau,1));const x=seq(0,24,240),c=plot(document.getElementById('c6-tail-plot'),[0,24],[0,1],'随访时间','总体生存概率');
 c.line(x.map(t=>[t,.4+.6*Math.exp(-.5*t)]),{color:B,width:3});c.line(x.map(t=>[t,tail(t,tau)]),{color:O,dash:'6 4'});c.vline(tau,{color:gray,dash:'3 5'});
 read('c6-tail-readout',`截止 τ=${f(tau,1)} 时两个模型均有 S(τ)=${f(.4+.6*Math.exp(-.5*tau))}，此前的曲线和事件密度一致。<br>蓝模型治愈比例 .4；橙模型 .1。单凭该观察窗口不能区分它们；模型约束与额外随访才提供进一步信息。`);
});
register('c6-unify','c6-transform',l=>{
 out('c6-transform-out',f(l,2));const x=seq(0,20),c=plot(document.getElementById('c6-unify-plot'),[0,20],[0,1],'随访时间','总体生存概率');
 c.line(x.map(t=>[t,unified(t,1)]),{color:B,dash:'5 5'});c.line(x.map(t=>[t,unified(t,0)]),{color:O,dash:'5 5'});c.line(x.map(t=>[t,unified(t,l)]),{color:G,width:3});
 const t=Math.log(5)/.4;
 read('c6-unify-readout',`在 SH=.2（t=${f(t,3)}）时，当前 S=${f(unified(t,l))}；混合端 .4400，PHC 端 ${f(Math.pow(.3,.8))}。<br>全部曲线的无限时间平台都是 .3，但达到平台的形态不同；PHC 端的 SH 不是总体易感者条件生存。`);
});
register('c6-relative','c6-background',b=>{
 out('c6-background-out',f(b,2));const x=seq(0,20),rel=t=>Math.exp(-1+Math.exp(-.5*t)),c=plot(document.getElementById('c6-relative-plot'),[0,20],[0,1],'随访时间','生存概率 / 相对生存');
 c.line(x.map(t=>[t,rel(t)]),{color:B});c.line(x.map(t=>[t,Math.exp(-b*t)*rel(t)]),{color:O});c.line(x.map(t=>[t,Math.exp(-b*t)]),{color:G,dash:'6 4'});
 read('c6-relative-readout',`t=10：相对生存 ${f(rel(10),5)}；全因生存 ${f(Math.exp(-10*b)*rel(10),5)}；预期背景生存 ${f(Math.exp(-10*b),5)}。<br>相对平台 exp(−1)=${f(Math.exp(-1))}。${b>0?'背景风险长期持续时，全因生存最终仍趋零。':'当前教学背景风险为零，因此全因与相对生存重合。'}`);
});
g.HSA56={shrink,unified,tail,table};
})(typeof window!=='undefined'?window:globalThis);
