/* Chapter 1 only. Individual-level data below are teaching constructions.
   The NKI time-effect curves use published, rounded coefficient formulas only. */
(function(global){
  "use strict";
  const H=global.Handbook;
  if(!H)return;
  const tiny=[
    {id:"A",time:2,event:1,x:1},{id:"B",time:3,event:0,x:0},
    {id:"C",time:4,event:1,x:0},{id:"D",time:5,event:1,x:1},
    {id:"E",time:6,event:0,x:1},{id:"F",time:7,event:1,x:0},
    {id:"G",time:8,event:1,x:1},{id:"H",time:10,event:0,x:0}
  ];
  const f=(x,n=3)=>Number(x).toFixed(n);
  function km(rows){
    const times=[...new Set(rows.map(r=>r.time))].sort((a,b)=>a-b);
    let s=1,na=0,v=0;
    const out=[];
    times.forEach(t=>{
      const risk=rows.filter(r=>r.time>=t).length;
      const d=rows.filter(r=>r.time===t&&r.event===1).length;
      const c=rows.filter(r=>r.time===t&&r.event===0).length;
      if(d){na+=d/risk;s*=1-d/risk;v=d<risk?v+d/(risk*(risk-d)):Infinity;}
      out.push({t,risk,d,c,s,na,se:s>0? s*Math.sqrt(v):null});
    });
    return out;
  }
  function likelihood(rows,beta){
    let ll=0,score=0,info=0;
    rows.filter(r=>r.event===1).forEach(ev=>{
      const rs=rows.filter(r=>r.time>=ev.time);
      let s0=0,s1=0,s2=0;
      rs.forEach(r=>{const w=Math.exp(beta*r.x);s0+=w;s1+=w*r.x;s2+=w*r.x*r.x;});
      ll+=ev.x*beta-Math.log(s0);score+=ev.x-s1/s0;info+=s2/s0-(s1/s0)**2;
    });
    return {ll,score,info};
  }
  function fit1d(rows){
    let lo=-30,hi=30;
    if(likelihood(rows,lo).score<=0||likelihood(rows,hi).score>=0)
      throw new Error("No finite teaching-data estimate within bracket");
    for(let k=0;k<100;k++){
      const mid=(lo+hi)/2;if(likelihood(rows,mid).score>0)lo=mid;else hi=mid;
    }
    const beta=(lo+hi)/2;return {beta,se:1/Math.sqrt(likelihood(rows,beta).info),...likelihood(rows,beta)};
  }
  function breslow(rows,beta){
    const times=[...new Set(rows.filter(r=>r.event===1).map(r=>r.time))].sort((a,b)=>a-b);
    let h=0;
    return times.map(t=>{
      const risk=rows.filter(r=>r.time>=t);
      const den=risk.reduce((s,r)=>s+Math.exp(beta*r.x),0);
      const d=rows.filter(r=>r.time===t&&r.event===1).length;
      h+=d/den;return {t,den,dh:d/den,h};
    });
  }
  const est=fit1d(tiny);
  const nkiBeta=(t)=>-2.28+0.95*Math.log1p(t);
  const nkiQuadratic=(t)=>-2.36+0.58*t-0.036*t*t;
  H.chapter01={tiny,km,likelihood,fit1d,breslow,nkiBeta,nkiQuadratic};
  if(!global.document)return;
  const $=id=>document.getElementById(id);
  function chart(id,opts,x,y,title){
    const c=new H.Chart($(id),opts).setScales(x,y).axes();
    c.svg.setAttribute("role","img");c.svg.setAttribute("aria-label",title);
    return c;
  }
  function register(id,controls,draw){
    (global.__viz=global.__viz||[]).push(()=>{
      const host=$(id);if(!host)return;
      controls.forEach(key=>{
        $(key).addEventListener("input",draw);
        $(key).addEventListener("change",draw);
      });
      host.__redraw=draw;draw();
    });
  }
  register("km-viz",["km-time","km-b"],()=>{
    const t=+$('km-time').value;
    const rows=tiny.map(r=>({...r,event:r.id==="B"?+$('km-b').value:r.event}));
    const ks=km(rows),s=[[0,1]],na=[[0,1]],cens=[];
    ks.forEach(r=>{s.push([r.t,r.s]);na.push([r.t,Math.exp(-r.na)]);if(r.c)cens.push([r.t,r.s]);});
    const c=chart("km-plot",{xDomain:[0,10],yDomain:[0,1],xLabel:"时间（年）",yLabel:"生存估计",height:310},[0,10],[0,1],"KM与累积风险指数生存曲线");
    c.step(s).step(na,{color:"var(--series-2)",dash:"6 4"}).censor(cens).vline(t);
    const current=ks.filter(r=>r.t<=t).at(-1)||{s:1,na:0,se:0};
    const rs=rows.filter(r=>r.time>=t);
    $('km-time-out').textContent=f(t,1)+" 年";
    $('km-readout').innerHTML=`<strong>时刻前的风险集：</strong>${rs.map(r=>r.id).join("、")||"无"}（${rs.length}人）。<br>截至该时刻 KM=${f(current.s,6)}，NA=${f(current.na,6)}，exp(−NA)=${f(Math.exp(-current.na),6)}。<br>事件在曲线上先落下，删失只影响随后风险集。t恰为退出时刻的人仍在该次风险分母中。`;
    c.hover(s,p=>`t=${f(p[0],1)}，KM=${f(p[1])}`);
  });
  register("ph-viz",["ph-s","ph-hr"],()=>{
    const s5=+$('ph-s').value,hr=+$('ph-hr').value;
    const a=[],b=[];
    for(let k=0;k<=200;k++){const t=k/20,base=Math.pow(s5,t/5);a.push([t,base]);b.push([t,Math.pow(base,hr)]);}
    const c=chart("ph-plot",{xDomain:[0,10],yDomain:[0,1],xLabel:"时间（年）",yLabel:"模型生存概率",height:310},[0,10],[0,1],"相同HR下两组生存曲线随基线变化");
    c.line(a).line(b,{color:"var(--series-2)",dash:"7 4"}).vline(5).dots([[5,s5],[5,s5**hr]],{color:"var(--series-3)"});
    $('ph-s-out').textContent=f(s5,2);$('ph-hr-out').textContent=f(hr,2);
    const scomp=s5**hr;
    $('ph-readout').innerHTML=`第5年：参照生存 <strong>${f(s5,4)}</strong>，比较组生存 <strong>${f(scomp,4)}</strong>；比较组减参照的生存差 <strong>${f(scomp-s5,4)}</strong>。<br>累计事件概率之比=${f((1-scomp)/(1-s5),4)}，瞬时HR=${f(hr,2)}。这些曲线的基线形状是教学设定。`;
  });
  register("lik-viz",["lik-beta"],()=>{
    const beta=+$('lik-beta').value,cur=likelihood(tiny,beta);
    const points=[];for(let k=0;k<=200;k++){const b=-2+k/40;points.push([b,likelihood(tiny,b).ll-est.ll]);}
    const c=chart("lik-plot",{xDomain:[-2,3],yDomain:[-4,0.12],xLabel:"候选 β（log HR）",yLabel:"pl(β) − pl(β̂)",height:300},[-2,3],[-4,0],"部分对数似然曲线及当前参数点");
    c.line(points).vline(est.beta,{color:"var(--series-3)",label:"β̂="+f(est.beta)}).dots([[beta,cur.ll-est.ll]],{color:"var(--series-2)",r:5});
    $('lik-beta-out').textContent=f(beta,2);
    const ev=tiny.filter(r=>r.event).map(r=>{
      const rs=tiny.filter(a=>a.time>=r.time),den=rs.reduce((s,a)=>s+Math.exp(beta*a.x),0);
      return `<tr><td>${r.time}</td><td>${r.id}（x=${r.x}）</td><td>${rs.map(a=>a.id).join(", ")}</td><td>${f(Math.exp(beta*r.x)/den,5)}</td></tr>`;
    }).join("");
    $('lik-readout').innerHTML=`最大值 β̂=<strong>${f(est.beta,6)}</strong>，SE=${f(est.se,6)}；当前HR=${f(Math.exp(beta),4)}，得分=${f(cur.score,6)}。<br>得分为正应向右寻找，负应向左；峰顶的得分约为0。<div class="table-wrap"><table><thead><tr><th>时刻</th><th>事件者</th><th>风险集</th><th>事件者条件概率</th></tr></thead><tbody>${ev}</tbody></table></div>`;
  });
  register("entry-viz",["entry-time","entry-mode"],()=>{
    const t=+$('entry-time').value,wrong=$('entry-mode').value==="wrong";
    const rows=[{id:"I",start:0,end:4,y:3,event:1},{id:"J",start:3,end:6,y:2,event:0},{id:"K",start:5,end:8,y:1,event:1}];
    const included=rows.filter(r=>(wrong||r.start<t)&&t<=r.end);
    const c=chart("entry-plot",{xDomain:[0,8.4],yDomain:[0.5,3.6],yTickValues:[1,2,3],yFormat:v=>({1:"K",2:"J",3:"I"}[v]),xLabel:"时间（年）",height:275},[0,8],[1,3],"延迟进入的观察区间与当前风险集");
    rows.forEach(r=>{
      if(wrong&&r.start>0)c.line([[0,r.y],[r.start,r.y]],{color:"var(--series-2)",dash:"3 4",opacity:.65});
      c.line([[r.start,r.y],[r.end,r.y]],{color:"var(--series-1)",width:4});
      c.dots([[r.end,r.y]],{color:r.event?"var(--series-2)":"var(--series-1)",r:5});
      if(included.includes(r))c.dots([[t,r.y]],{color:"var(--series-3)",r:7});
    });c.vline(t);
    $('entry-time-out').textContent=f(t,1)+" 年";
    const trueSet=rows.filter(r=>r.start<t&&t<=r.end).map(r=>r.id);
    $('entry-readout').innerHTML=`${wrong?"<strong>当前显示错误示范</strong>":"正确风险集"}：${included.map(r=>r.id).join("、")||"无"}，共${included.length}人。<br>按真实进入条件应为：${trueSet.join("、")||"无"}。第4年的事件风险跳跃应为1/2；忽略K的进入时间会误算为1/3。绿色点表示当前被纳入的人；橙色终点为事件，蓝色终点为删失。`;
  });
  register("tv-viz",["tv-time","tv-scale"],()=>{
    const t=+$('tv-time').value,hr=$('tv-scale').value==="hr";
    const a=[],b=[];
    for(let k=0;k<=300;k++){const x=k/20;a.push([x,hr?Math.exp(nkiBeta(x)):nkiBeta(x)]);b.push([x,hr?Math.exp(nkiQuadratic(x)):nkiQuadratic(x)]);}
    const c=chart("tv-plot",{xDomain:[0,15],yDomain:hr?[0,1.5]:[-2.6,0.65],xLabel:"诊断后时间（年）",yLabel:hr?"HR(t)":"β(t) = log HR(t)",height:315},[0,15],hr?[0,1.5]:[-2.6,.65],"原书雌激素效应的两种时变函数");
    c.line(a).line(b,{color:"var(--series-2)",dash:"6 4"}).hline(hr?1:0).vline(t);
    c.dots([[t,hr?Math.exp(nkiBeta(t)):nkiBeta(t)]],{color:"var(--series-3)"});
    $('tv-time-out').textContent=f(t,1)+" 年";
    $('tv-readout').innerHTML=`t=${f(t,1)}：log(1+t)模型 β(t)=<strong>${f(nkiBeta(t),4)}</strong>、HR(t)=<strong>${f(Math.exp(nkiBeta(t)),4)}</strong>；二次模型 β(t)=${f(nkiQuadratic(t),4)}、HR(t)=${f(Math.exp(nkiQuadratic(t)),4)}。<br>log(1+t)模型约在10.02年穿过HR=1；该时刻不是累计生存差归零的时刻。曲线来自发表系数，不含患者数据、基线风险或置信区间。`;
  });
})(typeof window!=="undefined"?window:globalThis);
