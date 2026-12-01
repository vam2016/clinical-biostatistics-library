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
function outputs(r){$$('input[type=range]',r).forEach(e=>show(r,e.name,e.value+(['p','se','sp','cut','risk','ve','wa','wb'].includes(e.name)?'%':'')));}
function transport(w,rr){const pc=.1*(1-w)+.4*w;return{pc,pt:pc*rr,rd:pc*(1-rr)};}
function omission(rho,bz){return 1+rho*bz;}
function coding(age,unit){return{eta:-1+.04*(age-50),b:.04*unit,or:Math.exp(.04*unit),p:1/(1+Math.exp(1-.04*(age-50)))};}
function fact(ab,w){return{simple0:4,simple1:ab-13,I:ab-17,average:(1-w)*4+w*(ab-13)};}
function carry(period,ca,cb){return{ab:4-period-ca,ba:4+period+cb,est:4+(cb-ca)/2};}
function events(a,A,F,l){return a*(A-Math.exp(-l*F)*(-Math.expm1(-l*A))/l);}
const cases28={
typo:['核对原始来源与录入轨迹','保留原记录和更正理由，确认是否为单次错误及影响范围。','一次不一致不能证明故意，也不宜为避免留错而删除痕迹。'],
pattern:['扩大有权限的独立核查','保存资格证据、日期修改和访问日志；按机构程序评估正式调查与必要保护。','重复模式值得调查，但仍需听取解释并按证据认定。'],
risk:['先保障参与者并迅速升级','记录并核实实际给药、安全性与访视，立即联系负责的安全与机构渠道，必要时暂停相关活动。','风险处置可先于最终认定；不要公开患者身份或抢先宣布刑事结论。'],
cleared:['如实结束并修复记录','依程序告知相关人员，纠正不恰当标签，保护声誉；对发现的真实流程缺陷仍可改进。','未支持指控不等于举报必属恶意，也不等于不需改进研究流程。']
};
function htmltable(head,rows){return '<div class="table-wrap"><table><thead><tr>'+head.map(x=>'<th scope="col">'+esc(x)+'</th>').join('')+'</tr></thead><tbody>'+rows.map(row=>'<tr>'+row.map(x=>'<td>'+esc(x)+'</td>').join('')+'</tr>').join('')+'</tbody></table></div>';}
mount('integrity-process',r=>{let a=cases28[C(r,'case')];$('.chart',r).innerHTML=htmltable(['层次','情境提示'],[['首先',a[0]],['如何继续',a[1]],['不能越过',a[2]]]);live(r,[a.join('；')]);});
function deriv(y,b){const[s,i]=y,inc=b*s*i/10000;return[-inc,inc-.1*i,.095*i,.005*i];}
function sird(beta,day,cut,dt=.1){let y=[9990,10,0,0],rows=[[0,...y]],peak=10,peakDay=0;
 for(let k=0;k<Math.round(240/dt);k++){let t=k*dt,b=t+dt/2>=day?beta*(1-cut):beta;let a=deriv(y,b),bb=deriv(y.map((v,j)=>v+dt*a[j]/2),b),c=deriv(y.map((v,j)=>v+dt*bb[j]/2),b),d=deriv(y.map((v,j)=>v+dt*c[j]),b);y=y.map((v,j)=>v+dt*(a[j]+2*bb[j]+2*c[j]+d[j])/6);if(y[1]>peak){peak=y[1];peakDay=t+dt;}if((k+1)%Math.round(1/dt)===0)rows.push([t+dt,...y]);}
 return{rows,final:y,peak,peakDay,R0:beta/.1};
}
mount('sird',r=>{outputs(r);let b=V(r,'beta'),day=V(r,'day'),cut=V(r,'cut')/100,z=sird(b,day,cut);plot(r,{title:'虚构SIRD的感染与累积死亡',xmin:0,xmax:240,ymax:10000,xlabel:'天',ylabel:'人数（1万人封闭群体）',xticks:[[0,'0'],[60,'60'],[120,'120'],[180,'180'],[240,'240']],draw:({x,y})=>line(z.rows.map(a=>[a[0],a[2]]),x,y,0)+line(z.rows.map(a=>[a[0],a[4]]),x,y,1)});
live(r,['初始R₀=',F(z.R0,2),'；第',day,'天起β=',F(b*(1-cut),3),'。青色感染I，蓝色累积死亡D。240天内感染峰值=',F(z.peak,2),'，在第',F(z.peakDay,1),'天；至240天累计死亡=',F(z.final[3],4),'，尚感染=',F(z.final[1],4),'。总量守恒误差=',F(Math.abs(z.final.reduce((a,b)=>a+b)-10000),8),'。']);});
function diagnostic(p,se,sp,rule='single'){if(rule==='and'){se=se*se;sp=1-(1-sp)**2;}if(rule==='or'){se=1-(1-se)**2;sp=sp*sp;}let tp=10000*p*se,fn=10000*p*(1-se),fp=10000*(1-p)*(1-sp),tn=10000*(1-p)*sp;return{tp,fn,fp,tn,se,sp,ppv:tp/(tp+fp)};}
mount('diagnostic',r=>{outputs(r);let z=diagnostic(V(r,'p')/100,V(r,'se')/100,V(r,'sp')/100,C(r,'rule'));points(r,[z.tp,z.fn,z.fp,z.tn],['真阳','漏检','假阳','真阴'],'期望人数',10000);live(r,['整策略灵敏度=',P(z.se,4),'，特异度=',P(z.sp,4),'；真阳=',F(z.tp,3),'、漏检=',F(z.fn,3),'、假阳=',F(z.fp,3),'、真阴=',F(z.tn,3),'；阳性预测值=',P(z.ppv,6),'。复测计算假设疾病状态固定及条件独立。']);});
function vaccine(risk,ve,n,rare){const rv=risk*(1-ve),arr=risk-rv;return{rv,arr,nnt:arr>0?1/arr:null,detect:-Math.expm1(n*Math.log1p(-rare/100000))};}
mount('vaccine-risk',r=>{outputs(r);let risk=V(r,'risk')/100,ve=V(r,'ve')/100,n=V(r,'n'),q=V(r,'rare'),z=vaccine(risk,ve,n,q);points(r,[10000*risk,10000*z.rv],['对照','疫苗'],'每万人结局期望数',1100);live(r,['同一时间窗ARR=',F(z.arr*100,6),'个百分点；每万人避免=',F(z.arr*10000,4),'例；NNT=',z.nnt===null?'效力为零，无有限值':F(z.nnt,4),'。独立假定下，',n,'名暴露者中至少观察到一次每10万人',q,'例事件的概率=',P(z.detect,6),'。两项结局不可直接相减。']);});
function confound(wa,wb,n){let a=.1+.3*wa,b=.1+.3*wb,rd=a-b,se=Math.sqrt((a*(1-a)+b*(1-b))/(n/2));return{a,b,rd,se,lo:rd-1.96*se,hi:rd+1.96*se};}
mount('ehr-confounding',r=>{outputs(r);let z=confound(V(r,'wa')/100,V(r,'wb')/100,V(r,'total'));points(r,[z.a,z.b,.25,.25],['粗A','粗B','标化A','标化B'],'事件风险',.5);live(r,['粗A=',P(z.a,3),'，粗B=',P(z.b,3),'；粗差=',F(100*z.rd,4),'个百分点，二项近似95%区间[',F(z.lo*100,4),', ',F(z.hi*100,4),']；共同50%权重下两组均25%，差0。样本数改变随机误差，不能改变这一个混杂偏移。']);});
const maps30={
naive:[['A：当前不吸烟，既往20年','0','既往史被抹掉'],['B：从不吸烟','0','与A被误当同一状态'],['C：字段空白','0','未知被编成否定']],
defined:[['A：当前不吸烟，既往20年','既往吸烟','没有强行推算包年'],['B：从不吸烟','从不吸烟','以该系统定义为前提'],['C：字段空白','未知','未问、缺失或系统外待区分']],
trace:[['A：当前不吸烟，既往20年','既往；评估日2026-01-05','来源：门诊笔记；包年未知'],['B：从不吸烟','从不；评估日2026-01-06','来源：结构字段；定义版本1'],['C：字段空白','未知；评估日期缺失','来源：导出字段；需回查缺失原因']]
};
mount('ehr-mapping',r=>{let a=maps30[C(r,'mapping')];$('.chart',r).innerHTML=htmltable(['源记录','映射结果','语义与来源'],a);live(r,[C(r,'mapping')==='naive'?'同一数字掩盖了既往与未知，不能据此比较吸烟者风险。':C(r,'mapping')==='defined'?'保留了不同状态；仍需要补充时间、来源与版本。':'共同定义、时间、来源和不确定性共同构成可解释变量，后续仍须验证。']);});
window.Course2830={sird,diagnostic,vaccine,confound,cases28,maps30};
})();
