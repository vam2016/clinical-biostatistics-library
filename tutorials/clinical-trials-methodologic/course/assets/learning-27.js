'use strict';
(()=>{
const $=(s,r=document)=>r.querySelector(s), $$=(s,r=document)=>[...r.querySelectorAll(s)];
const V=(r,k)=>Number($(`[name="${k}"]`,r).value),C=(r,k)=>$(`[name="${k}"]`,r).value;
const F=(x,d=2)=>Number(x).toFixed(d),P=(x,d=1)=>F(100*x,d)+'%';
const show=(r,k,x)=>{const e=$(`[data-value="${k}"]`,r);if(e)e.textContent=x;};
const esc=s=>String(s).replace(/[&<>"']/g,c=>({'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;',"'":'&#39;'}[c]));
const color=['#087e83','#305da4','#a65710'];
function mount(id,fn){const r=$('#'+id);if(!r)return;const update=()=>{try{fn(r)}catch(e){$('.live',r).textContent='计算未完成，请重新载入。正文推理仍可阅读。';console.error(id,e)}};r.addEventListener('input',update);r.addEventListener('change',update);r.querySelector('[data-reset]').addEventListener('click',()=>{$$('input,select',r).forEach(e=>{if(e.type==='checkbox')e.checked=e.defaultChecked;else if(e.tagName==='SELECT')e.selectedIndex=0;else e.value=e.defaultValue});update()});window.addEventListener('resize',update);update();}
function plot(r,{title,xmin=0,xmax=1,ymin=0,ymax=1,xlabel='',ylabel='',xticks,draw}){const el=$('.chart',r),w=Math.max(260,el.clientWidth||560),h=295,L=49,R=18,T=35,B=52,x=v=>L+(v-xmin)/(xmax-xmin)*(w-L-R),y=v=>h-B-(v-ymin)/(ymax-ymin)*(h-T-B);let s=`<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 ${w} ${h}" role="img" aria-label="${esc(title)}"><title>${esc(title)}</title><text x="${L}" y="18">${esc(ylabel)}</text>`;for(let i=0;i<5;i++){let v=ymin+(ymax-ymin)*i/4;s+=`<line class="grid" x1="${L}" x2="${w-R}" y1="${y(v)}" y2="${y(v)}"/><text x="${L-6}" y="${y(v)+4}" text-anchor="end">${F(v,Math.abs(ymax-ymin)<=.1?3:Math.abs(ymax-ymin)<=2?2:Math.abs(ymax-ymin)<20?1:0)}</text>`;}for(const t of (xticks||Array.from({length:4},(_,i)=>[xmin+(xmax-xmin)*i/3,null]))){let[v,label]=Array.isArray(t)?t:[t,null];s+=`<text x="${x(v)}" y="${h-B+20}" text-anchor="middle">${esc(label??F(v,Number.isInteger(v)?0:1))}</text>`;}s+=`<line class="axis" x1="${L}" x2="${w-R}" y1="${y(0<ymin?ymin:0>ymax?ymax:0)}" y2="${y(0<ymin?ymin:0>ymax?ymax:0)}"/><text x="${(L+w-R)/2}" y="${h-7}" text-anchor="middle">${esc(xlabel)}</text>`;s+=draw({x,y,w,h,L,R,T,B});el.innerHTML=s+'</svg>';}
const line=(a,x,y,c=0,dash='')=>`<path d="${a.map(([u,v],i)=>(i?'L':'M')+F(x(u))+','+F(y(v))).join(' ')}" fill="none" stroke="${color[c]}" stroke-width="2.5" ${dash?`stroke-dasharray="${dash}"`:''}/>`;
const bars=(vs,x,y)=>vs.map((v,i)=>`<rect x="${x(i+1)-15}" y="${Math.min(y(v),y(0))}" width="30" height="${Math.abs(y(v)-y(0))}" fill="${color[i%3]}"/>`).join('');
// Adaptive Simpson integration gives stable normal probabilities for the teaching range.
const zero=window.CourseMath.zero;
function normal(z){if(z===0)return .5;if(z>=8)return 1;if(z<=-8)return 0;const b=Math.abs(z),f=x=>Math.exp(-x*x/2),fa=1,fb=f(b),fm=f(b/2),whole=b*(fa+4*fm+fb)/6;function rec(a,b,fa,fm,fb,S,eps,depth){const m=(a+b)/2,l=(a+m)/2,r=(m+b)/2,fl=f(l),fr=f(r),left=(m-a)*(fa+4*fl+fm)/6,right=(b-m)*(fm+4*fr+fb)/6,sum=left+right;if(depth<=0||Math.abs(sum-S)<=15*eps)return sum+(sum-S)/15;return rec(a,m,fa,fl,fm,left,eps/2,depth-1)+rec(m,b,fm,fr,fb,right,eps/2,depth-1);}const area=rec(0,b,fa,fm,fb,whole,1e-12,16)/Math.sqrt(2*Math.PI);return Math.max(0,Math.min(1,.5+(z<0?-area:area)));}
const normCache=new Map();function quantNormal(p){if(normCache.has(p))return normCache.get(p);let lo=-8,hi=8;for(let i=0;i<55;i++){const m=(lo+hi)/2;if(normal(m)<p)lo=m;else hi=m;}const q=(lo+hi)/2;normCache.set(p,q);return q;}
const phi=z=>Math.exp(-z*z/2)/Math.sqrt(2*Math.PI),logistic=x=>1/(1+Math.exp(-x)),logit=p=>Math.log(p/(1-p));
const seq=(a,b,n=121)=>Array.from({length:n},(_,i)=>a+(b-a)*i/(n-1));
function binom(n,p){let f=[0];for(let i=1;i<=n;i++)f[i]=f[i-1]+Math.log(i);return Array.from({length:n+1},(_,k)=>p===0?Number(k===0):p===1?Number(k===n):Math.exp(f[n]-f[k]-f[n-k]+k*Math.log(p)+(n-k)*Math.log1p(-p)));}
function entropy(ps){return -ps.reduce((a,p)=>a+(p>0?p*Math.log(p):0),0);}
function entropyStats(n,p){const probs=binom(n,p),vals=probs.map((_,k)=>entropy([k/n,1-k/n])),mean=probs.reduce((a,v,k)=>a+v*vals[k],0),variance=Math.max(0,probs.reduce((a,v,k)=>a+v*vals[k]**2,0)-mean**2),h=entropy([p,1-p]),bias=mean-h;return{h,mean,variance,bias,mse:variance+bias*bias};}
function pipeline(f,a,s,m){const rows=Array.from({length:m+1},(_,i)=>({i,tp:1000*f*s**i,fp:1000*(1-f)*a**i}));const end=rows[m];return{rows,purity:end.tp/(end.tp+end.fp),retention:s**m,finalFalse:a**m,anyFalse:1-(1-a)**m};}
function threshold(c,m){const l=Math.log(2)/m;return Math.max(0,Math.min(1,1-normal(c)+Math.exp(-l*c+l*l/2)*normal(c-l)));}
function integrate(f,a,b,n=800){let s=f(a)+f(b);for(let i=1;i<n;i++)s+=(i%2?4:2)*f(a+(b-a)*i/n);return s*(b-a)/(3*n);}
function looks(rule){if(rule==='final')return .025;const a=rule==='bonf'?.0125:.025,c=quantNormal(1-a),rho=1/Math.sqrt(2);return 1-integrate(z=>phi(z)*normal((c-rho*z)/Math.sqrt(1-rho*rho)),-9,c,1000);}
function pava(v,w){let bs=[];for(let i=0;i<v.length;i++){bs.push({lo:i,hi:i,sum:v[i]*w[i],w:w[i]});while(bs.length>1){let a=bs[bs.length-2],b=bs[bs.length-1];if(a.sum/a.w<=b.sum/b.w)break;bs.splice(-2,2,{lo:a.lo,hi:b.hi,sum:a.sum+b.sum,w:a.w+b.w});}}let ans=Array(v.length);for(const b of bs)for(let i=b.lo;i<=b.hi;i++)ans[i]=b.sum/b.w;return ans;}
function points(r,vs,labels,ylabel,ymax=1){plot(r,{title:ylabel,xmax:vs.length+1,ymax,xticks:labels.map((s,i)=>[i+1,s]),xlabel:'',ylabel,draw:({x,y})=>bars(vs,x,y)});}
const live=(r,a)=>$('.live',r).textContent=a.join('');
function curves(r,xmin,xmax,ymax,xlabel,ylabel,arrays,ymin=0){plot(r,{title:ylabel,xmin,xmax,ymin,ymax,xlabel,ylabel,draw:({x,y})=>arrays.map((a,i)=>line(a,x,y,i)).join('')});}
const ZA=quantNormal(.975),zp=z=>normal(z-ZA)+normal(-z-ZA);
function outputs(r){$$('input[type=range]',r).forEach(e=>show(r,e.name,e.value));}
function transport(w,rr){const pc=.1*(1-w)+.4*w;return{pc,pt:pc*rr,rd:pc*(1-rr)};}
function omission(rho,bz){return 1+rho*bz;}
function coding(age,unit){return{eta:-1+.04*(age-50),b:.04*unit,or:Math.exp(.04*unit),p:1/(1+Math.exp(1-.04*(age-50)))};}
function fact(ab,w){return{simple0:4,simple1:ab-13,I:ab-17,average:(1-w)*4+w*(ab-13)};}
function carry(period,ca,cb){return{ab:4-period-ca,ba:4+period+cb,est:4+(cb-ca)/2};}
function events(a,A,F,l){return a*(A-Math.exp(-l*F)*(-Math.expm1(-l*A))/l);}
function interval(d,se,m){let lo=d-1.96*se,hi=d+1.96*se;let message=lo>m?'区间全在MCID以上：在本模型条件下支持超过此获益阈值。':lo>0&&hi<m?'区间支持正向效果，但整体低于所设MCID。':hi<0?'区间位于风险增加一侧，不能称为有益。':lo>0?'区间支持正向效果，但是否达到所设MCID仍需区分。':hi<m?'区间跨无效或位于不利方向；本近似下上限低于MCID，仍不等于已证明完全相同。':'区间包含无效，并容许所设重要获益；不能把结果写成等效或已证实有益。';return{lo,hi,message};}
mount('interval27',r=>{outputs(r);const d=V(r,'d'),s=V(r,'se'),m=V(r,'m'),a=interval(d,s,m),min=Math.min(-10,a.lo-2),max=Math.max(12,a.hi+2);live(r,['估计=',F(d,2),'个百分点；95%区间[',F(a.lo,4),', ',F(a.hi,4),']；MCID=',F(m,2),'。',a.message]);plot(r,{title:'效应、区间与临床阈值',xmin:min,xmax:max,ymin:0,ymax:1,xlabel:'绝对获益（百分点）',ylabel:'95%区间与两条参照线',draw:({x,y})=>'<rect x="'+x(m)+'" y="'+y(.9)+'" width="'+(x(max)-x(m))+'" height="'+(y(.1)-y(.9))+'" fill="#e7f2f2"/><line x1="'+x(0)+'" x2="'+x(0)+'" y1="'+y(.1)+'" y2="'+y(.9)+'" stroke="'+color[1]+'" stroke-dasharray="4 3"/><line x1="'+x(m)+'" x2="'+x(m)+'" y1="'+y(.1)+'" y2="'+y(.9)+'" stroke="'+color[2]+'" stroke-dasharray="4 3"/><line x1="'+x(a.lo)+'" x2="'+x(a.hi)+'" y1="'+y(.5)+'" y2="'+y(.5)+'" stroke="'+color[0]+'" stroke-width="3"/><circle cx="'+x(d)+'" cy="'+y(.5)+'" r="5" fill="'+color[0]+'"/><text x="'+x(0)+'" y="'+y(.95)+'" text-anchor="middle">无效</text><text x="'+x(m)+'" y="'+y(.05)+'" text-anchor="middle">MCID</text>'});$$('svg text[text-anchor="end"],svg .grid',r).forEach(e=>e.remove());});
const cases27={
stat:{flags:[1,1,1,1],texts:['参与设计与实质分析','进行了重要学术修订','批准拟发表版本','明确同意参与诚信疑问核查'],answer:'按所给事实四项均具备，可进入共同确认作者名单与排序的流程；这不是由职位自动获得资格。'},
recruit:{flags:[1,0,0,0],texts:['完成具有实质意义的数据获取','还未获参与修订的机会','尚未审阅并批准版本','尚未就问责完成确认'],answer:'应先提供参与重要修订、批准及问责确认的机会，再按实际事实判断。不能先不让参与，再把目前缺项当作永久排除理由。'},
fund:{flags:[0,0,0,0],texts:['仅经费与一般行政支持，未有其他所述实质学术贡献','未参与重要学术起草或修订','未批准具体稿件','未作作者问责承诺'],answer:'资助和职位本身不足以自动署名；应如实记录支持和相关披露。若以后有新的实质贡献，再据事实重新判断。'},
paid:{flags:[1,1,1,1],texts:['完成实质分析与解释','关键审阅科学内容','批准拟发表版本','愿意参与准确性与诚信疑问处理'],answer:'受薪身份不取消资格。按案例事实可满足四项，仍要共同确认贡献、批准和责任，不能仅因付费便只准致谢。'}
};
mount('authorship27',r=>{const a=cases27[C(r,'case')],heads=['实质贡献','重要学术起草／修订','最终批准','问责承诺'];$('.chart',r).innerHTML='<div class="table-wrap"><table><thead><tr><th>条件</th><th>案例事实</th></tr></thead><tbody>'+heads.map((h,i)=>'<tr><td>'+h+'</td><td>'+(a.flags[i]?'已说明：':'待补／未具备：')+a.texts[i]+'</td></tr>').join('')+'</tbody></table></div>';live(r,[a.answer]);});
window.Course27={interval,cases:cases27};
})();
