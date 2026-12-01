/* Chapters 10–12: analytic teaching examples and separately attributed original table12.9. */
(function(g){'use strict';
const f=(x,n=4)=>Number(x).toFixed(n),seq=(a,b,n=160)=>Array.from({length:n+1},(_,i)=>a+(b-a)*i/n);
const B='var(--series-1)',O='var(--series-2)',G='var(--series-3)',gray='var(--ink-3)';
function plot(id,x,y,xLabel,yLabel,extra={}){return new g.Handbook.Chart(document.getElementById(id),{height:330,xDomain:x,yDomain:y,xLabel,yLabel,...extra}).setScales(x,y).axes();}
function read(id,s){document.getElementById(id).innerHTML=s;}function out(id,s){const e=document.getElementById(id);if(e)e.textContent=s;}
function register(id,input,fn){(g.__viz=g.__viz||[]).push(()=>{const box=document.getElementById(id);if(!box)return;const el=document.getElementById(input),draw=()=>fn(Number(el.value));el.addEventListener('input',draw);box.__redraw=draw;draw();});}
const toy=[{id:1,t:2,s:2},{id:2,t:3,s:0},{id:3,t:4,s:1},{id:4,t:5,s:1},{id:5,t:6,s:2},{id:6,t:7,s:0}];
function aj(d,t){let S=1,F=0,R=0,prev=0;for(const u of [...new Set(d.filter(x=>x.s>0&&x.t<=t).map(x=>x.t))].sort((a,b)=>a-b)){R+=(u-prev)*S;prev=u;const Y=d.filter(x=>x.t>=u).length,dall=d.filter(x=>x.t===u&&x.s>0).length,d1=d.filter(x=>x.t===u&&x.s===1).length;F+=S*d1/Y;S*=1-dall/Y;}R+=(t-prev)*S;return{S,F,R};}
function pseudo(i,t=5){const a=aj(toy,t),b=aj(toy.filter((_,k)=>k!==i),t);return{a,b,F:6*a.F-5*b.F,S:6*a.S-5*b.S,R:6*a.R-5*b.R};}
register('c10-jackknife','c10-id',i=>{
 const z=pseudo(i),c=plot('c10-jackknife-plot',[.5,3.5],[-.25,1.3],'计算对象','CIF / 留一伪值',{xTickValues:[1,2,3],xFormat:x=>['完整估计','删人后估计','所选人伪值'][x-1]||''});c.hline(0,{color:gray,dash:'4 4'});c.hline(1,{color:gray,dash:'4 4'});[[1,z.a.F,B],[2,z.b.F,O],[3,z.F,G]].forEach(([x,y,color])=>c.dots([[x,y]],{color,r:7}));
 read('c10-jackknife-readout',`${i+1}号：完整 F̂=${f(z.a.F,6)}；删去后 F̂−i=${f(z.b.F,6)}。<br>Yi=6×${f(z.a.F,6)}−5×${f(z.b.F,6)}=${f(z.F,6)}；同人的生存伪值=${f(z.S,6)}，RMST₅伪值=${f(z.R,6)}。伪值不是个人概率或填补状态。`);
});
function occupancy(t,c){const a=.3,b=.05,k=a+b;if(Math.abs(k-c)<1e-8)return a*t*Math.exp(-k*t);return a/(k-c)*(Math.exp(-c*t)-Math.exp(-k*t));}
function qas(t,c){const integ=(r)=>-Math.expm1(-r*t)/r,k=.35,a=.3;const v=Math.abs(k-c)<1e-8?a*(1-(1+k*t)*Math.exp(-k*t))/(k*k):a/(k-c)*(integ(c)-integ(k));return .5*integ(k)+v;}
register('c10-occupation','c10-exit',c0=>{
 out('c10-exit-out',f(c0,2));const x=seq(0,20),c=plot('c10-occupation-plot',[0,20],[0,1],'时间','状态概率 / 累计恢复概率');c.line(x.map(t=>[t,occupancy(t,c0)]),{color:B,width:3});c.line(x.map(t=>[t,.3/.35*(-Math.expm1(-.35*t))]),{color:O,width:2.5});c.line(x.map(t=>[t,Math.exp(-.35*t)]),{color:G,dash:'6 4'});
 read('c10-occupation-readout',`t=5：当前好状态=${f(occupancy(5,c0),6)}，曾恢复=${f(.3/.35*(-Math.expm1(-1.75)),6)}；未恢复且存活=${f(Math.exp(-1.75),6)}。<br>好状态可在恢复后退出，故占据概率可下降。若未恢复效用.5、好状态效用1，QAS₁₀均值=${f(qas(10,c0),6)} 时间单位；效用为教学设定。`);
});
function profile(z,j,mode){return[-2.8,-1.2,.4][j]+(mode>=2?[.65,.25,-.15][j]:.5)*z+((mode===1||mode===3)?.35*z*z:0);}
register('c10-profile','c10-profile-mode',mode=>{
 const c=plot('c10-profile-plot',[-2,2],[-4.5,2.5],'协变量 z','log[−log S(t|z)]',{xTickValues:[-2,-1,0,1,2]}),x=seq(-2,2);[B,O,G].forEach((color,j)=>c.line(x.map(z=>[z,profile(z,j,mode)]),{color,width:2.5}));
 const messages=['三条直线平行，形状与线性PH一致；这里只展示规定的真均值，不能替代统计检验。','跨时间仍平行，但对z弯曲：非线性主效应与PH可以同时存在。','每条对z线性，斜率随时间改变：提示时间变化，不能用一个共同β概括。','轮廓弯曲且斜率随时间改变；应同时考虑变量函数与时间交互。'];
 read('c10-profile-readout',messages[mode]+'<br>实际资料需先平滑概率均值，再作变换；不能对超出0–1的单个伪值直接取对数。');
});
function linkCompare(p){return{OR:2*p/(1+p),RR:2*p,sHR:1-(1-p)**2};}
register('c11-links','c11-base',p=>{
 out('c11-base-out',f(p,2));const z=linkCompare(p),c=plot('c11-links-plot',[.5,3.5],[0,1.5],'给定比值的尺度','比较组CIF',{xTickValues:[1,2,3],xFormat:x=>['OR=2','概率比=2','sHR=2'][x-1]||''});c.hline(1,{color:gray,dash:'4 4'});[[1,z.OR,B],[2,z.RR,O],[3,z.sHR,G]].forEach(([x,y,color])=>c.dots([[x,y]],{color,r:7}));
 read('c11-links-readout',`参照 ${f(p,2)}：OR模型 ${f(z.OR)}；log概率比模型 ${f(z.RR)}；比例亚分布模型 ${f(z.sHR)}。<br>${z.RR>1?'当前log模型预测超过1，不是合法概率，必须限制适用协变量支持或重新设定模型。':'当前三个数均在0–1；不代表三种模型的时间形状和联合相容性已自动满足。'}`);
});
function Gleft(d,u){let Gc=1;for(const v of [...new Set(d.filter(x=>x.s===0&&x.t<u).map(x=>x.t))].sort((a,b)=>a-b)){const y=d.filter(x=>x.t>=v).length,dc=d.filter(x=>x.t===v&&x.s===0).length;Gc*=1-dc/y;}return Gc;}
function response(t){return toy.map(d=>(d.t<=t&&d.s===1)?1/Gleft(toy,d.t):0);}
register('c11-response','c11-time',t=>{
 out('c11-time-out',f(t,0));const vals=response(t),avg=vals.reduce((a,b)=>a+b,0)/6,z=aj(toy,t),c=plot('c11-response-plot',[.5,6.5],[0,1.5],'患者编号','IPCW响应',{xTickValues:[1,2,3,4,5,6],xFormat:x=>String(x)});c.dots(vals.map((y,i)=>[i+1,y]),{color:B,r:6});c.hline(avg,{color:O,dash:'7 5'});c.hline(z.F,{color:G,dash:'2 5'});
 read('c11-response-readout',`t=${t}：响应 [${vals.map(v=>f(v,2)).join(', ')}]，平均=${f(avg,6)}，AJ=${f(z.F,6)}。<br>3时删失后的事件前G为.8，因此4/5时观察到的目标事件各贡献1.25。${t<4?'当前尚未观察目标事件，平均为0。':'0行仍留在均值方程；删失者的真实状态并未被填成已知0。'}`);
});
function censorBias(g1){const Gbar=(.9+g1)/2;return{Gbar,F0:.2*.9/Gbar,F1:.4*g1/Gbar,RR:2*g1/.9};}
register('c11-censoring','c11-g1',g1=>{
 out('c11-g1-out',f(g1,2));const z=censorBias(g1),c=plot('c11-censoring-plot',[-.3,1.3],[0,.65],'X层','风险 / 响应期望',{xTickValues:[0,1],xFormat:x=>'X='+x});c.line([[0,.2],[1,.4]],{color:B,width:5,opacity:.35});c.dots([[-.07,.2],[.93,.4]],{color:B,r:6});c.line([[0,z.F0],[1,z.F1]],{color:O,dash:'6 4'});c.dots([[0,z.F0],[1,z.F1]],{color:O,r:6});c.dots([[.07,.2],[1.07,.4]],{color:G,r:6});
 read('c11-censoring-readout',`误用共同 G=${f(z.Gbar)}：两层均值 ${f(z.F0)}、${f(z.F1)}，风险比=${f(z.RR)}；真概率比=2。<br>正确条件权重始终恢复.20/.40。蓝/绿点为便于分辨横向错开，仍对应同一X层；此处展示精确期望，不含抽样误差。`);
});
function Hcase(t,a,late=1){return .02*(Math.min(t,12)*(a?2.75:1)+Math.max(0,t-12)*(a?late:1));}
function Scase(t,a,late=1,C=0){return Math.exp(-Hcase(t,a,late)*2.31**C);}
register('c12-late','c12-latehr',r=>{
 out('c12-latehr-out',f(r,2));const x=seq(0,96),c=plot('c12-late-plot',[0,96],[0,1],'移植后月数','生存概率',{xTickValues:[0,12,24,48,72,96],xFormat:x=>String(x)});c.line(x.map(t=>[t,Scase(t,0,r)]),{color:B,width:2.5});c.line(x.map(t=>[t,Scase(t,1,r)]),{color:O,width:2.5});c.vline(12,{color:gray,dash:'4 4'});
 read('c12-late-readout',`24月 S参照=${f(Scase(24,0,r))}、S比较=${f(Scase(24,1,r))}，差=${f(Scase(24,0,r)-Scase(24,1,r))}。<br>48月生存比=${f(Scase(48,1,r)/Scase(48,0,r))}；12月比=${f(Scase(12,1,r)/Scase(12,0,r))}。${Math.abs(r-1)<1e-8?'当前晚期HR恰为1，生存比保留早期差距。':'改变晚期HR会改变之后累积风险，不能只靠一个晚期参数还原完整生存经验。'}`);
});
function avgS(t,a,mode){const p=.9*.15+.1*.42,q=mode===0?(a?.42:.15):p;if(mode===2)return Scase(t,a,.93,q);return(1-q)*Scase(t,a,.93,0)+q*Scase(t,a,.93,1);}
register('c12-standard','c12-average',mode=>{
 const c=plot('c12-standard-plot',[0,96],[0,1],'移植后月数','汇总生存概率',{xTickValues:[0,12,24,48,72,96],xFormat:x=>String(x)}),x=seq(0,96);[B,O].forEach((color,a)=>c.line(x.map(t=>[t,avgS(t,a,mode)]),{color,width:2.5}));const s0=avgS(24,0,mode),s1=avgS(24,1,mode),p=.177;
 read('c12-standard-readout',`24月参照=${f(s0)}、比较=${f(s1)}，参照−比较=${f(s0-s1)}。<br>${['两组分别按耐药比例.15/.42汇总，混合了治疗类别与病例构成。','两组均按合并人群耐药比例.177逐人预测后平均，目标分布相同。','使用共同耐药均值.177作为单个画像；它不等于对二元患者预测的平均。'][mode]} 同一分布下平均预测的24月差=${f(avgS(24,0,1)-avgS(24,1,1))}。`);
});
// Original Table12.9: each row [month, auto, autoLo, autoHi, allo, alloLo, alloHi, reportedGap].
const cifOriginal=[
 [[24,.14,.12,.16,.42,.31,.52,.28],[48,.17,.14,.19,.43,.32,.54,.27],[72,.19,.16,.22,.45,.34,.56,.27],[96,.21,.18,.25,.45,.34,.56,.24]],
 [[24,.14,.12,.17,.40,.29,.51,.26],[48,.17,.14,.19,.45,.33,.57,.29],[72,.18,.16,.21,.49,.36,.60,.30],[96,.21,.18,.25,.54,.40,.66,.33]],
 [[24,.14,.12,.16,.42,.31,.53,.28],[48,.17,.14,.19,.44,.32,.54,.27],[72,.18,.16,.21,.46,.34,.57,.27],[96,.21,.18,.24,.46,.34,.57,.25]]
];
register('c12-original-cif','c12-cif-model',i=>{
 const rows=cifOriginal[i],c=plot('c12-original-cif-plot',[20,100],[0,.7],'移植后月数','TRM CIF / 逐点95%CI',{xTickValues:[24,48,72,96],xFormat:x=>String(x)});
 [[1,2,3,B],[4,5,6,O]].forEach(([mid,lo,hi,color],group)=>{c.line(rows.map(r=>[r[0],r[mid]]),{color,width:2});rows.forEach(r=>{const x=r[0]+(group?1:-1);c.line([[x,r[lo]],[x,r[hi]]],{color,width:1.5});c.line([[x-1,r[lo]],[x+1,r[lo]]],{color,width:1.5});c.line([[x-1,r[hi]],[x+1,r[hi]]],{color,width:1.5});c.dots([[r[0],r[mid]]],{color,r:4});});});
 const z=rows.at(-1);read('c12-original-cif-readout',`${['未调整AJ','共同治疗效应FG','按治疗分层FG'][i]}：96月自体=${f(z[1],2)}（${f(z[2],2)}–${f(z[3],2)}），异基因=${f(z[4],2)}（${f(z[5],2)}–${f(z[6],2)}）。<br>原表报告组差=${f(100*z[7],0)}个百分点；异基因96月仅4人在险。误差线为各组逐点区间，不能端点相减当作差的区间，也不是整段置信带。`);
});
g.HSA1012={toy,aj,pseudo,occupancy,qas,profile,linkCompare,Gleft,response,censorBias,Hcase,Scase,avgS,cifOriginal};
})(typeof window!=='undefined'?window:globalThis);
