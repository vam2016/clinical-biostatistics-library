(function(global){"use strict";
function fmt(x,n=2){return Number(x).toFixed(n);}
  const NS = "http://www.w3.org/2000/svg";

  function el(tag, attrs = {}, parent) {
    const e = document.createElementNS(NS, tag);
    for (const k in attrs) {
      if (k === "text") e.textContent = attrs[k];
      else e.setAttribute(k, attrs[k]);
    }
    if (parent) parent.appendChild(e);
    return e;
  }

  class Chart {
    constructor(host, opts = {}) {
      this.host = host;
      this.opts = Object.assign({
        height: 300, margin: { top: 16, right: 20, bottom: 44, left: 56 },
        xLabel: "", yLabel: "", xType: "linear",
        yDomain: null, xDomain: null, yTicks: 5, xTicks: 6,
        yFormat: (v) => fmt(v, v >= 10 ? 0 : 2),
        xFormat: (v) => fmt(v, v >= 10 ? 0 : 1),
      }, opts);
      host.innerHTML = "";
      this.wrap = document.createElement("div");
      this.wrap.className = "chart";
      host.appendChild(this.wrap);
      this.svg = el("svg", { viewBox: "0 0 800 " + this.opts.height, preserveAspectRatio: "xMidYMid meet" }, this.wrap);
      this.W = 800;
      this.H = this.opts.height;
      this.m = this.opts.margin;
      this.tip = document.createElement("div");
      this.tip.className = "tooltip";
      this.wrap.appendChild(this.tip);
    }

    setScales(dataX, dataY) {
      const o = this.opts;
      let x0 = o.xDomain ? o.xDomain[0] : Math.min(...dataX);
      let x1 = o.xDomain ? o.xDomain[1] : Math.max(...dataX);
      if (!o.xDomain) { x0 = Math.min(0, x0); }
      if (x0 === x1) x1 = x0 + 1;
      let y0 = o.yDomain ? o.yDomain[0] : Math.min(...dataY);
      let y1 = o.yDomain ? o.yDomain[1] : Math.max(...dataY);
      if (!o.yDomain) { y1 = y1 + (y1 - y0) * 0.06; }
      if (y0 === y1) y1 = y0 + 1;
      this.x0 = x0; this.x1 = x1; this.y0 = y0; this.y1 = y1;
      this.x = (v) => this.m.left + ((v - x0) / (x1 - x0)) * (this.W - this.m.left - this.m.right);
      this.y = (v) => this.H - this.m.bottom - ((v - y0) / (y1 - y0)) * (this.H - this.m.top - this.m.bottom);
      this.xInv = (px) => x0 + ((px - this.m.left) / (this.W - this.m.left - this.m.right)) * (x1 - x0);
      return this;
    }

    axes() {
      const o = this.opts;
      const g = el("g", {}, this.svg);
      // y grid + ticks
      const yTicks = o.yTickValues || niceTicks(this.y0, this.y1, o.yTicks);
      for (const v of yTicks) {
        el("line", { class: "grid-line", x1: this.m.left, x2: this.W - this.m.right, y1: this.y(v), y2: this.y(v) }, g);
        el("text", { x: this.m.left - 9, y: this.y(v) + 4, "text-anchor": "end", text: o.yFormat(v) }, g);
      }
      const xTicks = o.xTickValues || niceTicks(this.x0, this.x1, o.xTicks);
      for (const v of xTicks) {
        el("text", { x: this.x(v), y: this.H - this.m.bottom + 19, "text-anchor": "middle", text: o.xFormat(v) }, g);
      }
      el("line", { class: "axis-line", x1: this.m.left, x2: this.W - this.m.right, y1: this.H - this.m.bottom, y2: this.H - this.m.bottom }, g);
      el("line", { class: "axis-line", x1: this.m.left, x2: this.m.left, y1: this.m.top, y2: this.H - this.m.bottom }, g);
      if (o.xLabel) el("text", { class: "axis-title", x: (this.m.left + this.W - this.m.right) / 2, y: this.H - 8, "text-anchor": "middle", text: o.xLabel }, g);
      if (o.yLabel) {
        const t = el("text", { class: "axis-title", x: 0, y: 0, "text-anchor": "middle", text: o.yLabel }, g);
        t.setAttribute("transform", `translate(15,${(this.m.top + this.H - this.m.bottom) / 2}) rotate(-90)`);
      }
      this.plotG = el("g", {}, this.svg);
      return this;
    }

    /** 阶梯函数 */
    step(points, { color = "var(--series-1)", width = 2, dash = null, opacity = 1 } = {}) {
      if (!points.length) return this;
      let d = `M ${this.x(points[0][0])} ${this.y(points[0][1])}`;
      for (let i = 1; i < points.length; i++) {
        const [px, py] = points[i];
        d += ` H ${this.x(px)} V ${this.y(py)}`;
      }
      el("path", {
        d, fill: "none", stroke: color, "stroke-width": width,
        "stroke-linejoin": "round", "stroke-linecap": "round",
        "stroke-dasharray": dash || "none", opacity,
      }, this.plotG);
      return this;
    }

    /** 折线 */
    line(points, { color = "var(--series-1)", width = 2, dash = null, opacity = 1 } = {}) {
      if (!points.length) return this;
      const d = points.map((p, i) => `${i ? "L" : "M"} ${this.x(p[0])} ${this.y(p[1])}`).join(" ");
      el("path", {
        d, fill: "none", stroke: color, "stroke-width": width,
        "stroke-linejoin": "round", "stroke-linecap": "round",
        "stroke-dasharray": dash || "none", opacity,
      }, this.plotG);
      return this;
    }

    area(points, { color = "var(--series-1)", opacity = 0.1, baseline = null } = {}) {
      if (!points.length) return this;
      const b = baseline === null ? this.y0 : baseline;
      let d = `M ${this.x(points[0][0])} ${this.y(b)}`;
      for (const p of points) d += ` L ${this.x(p[0])} ${this.y(p[1])}`;
      d += ` L ${this.x(points[points.length - 1][0])} ${this.y(b)} Z`;
      el("path", { d, fill: color, opacity, stroke: "none" }, this.plotG);
      return this;
    }

    /** 带状区域（置信区间） */
    band(upper, lower, { color = "var(--series-1)", opacity = 0.14 } = {}) {
      if (!upper.length) return this;
      let d = `M ${this.x(upper[0][0])} ${this.y(upper[0][1])}`;
      for (const p of upper) d += ` L ${this.x(p[0])} ${this.y(p[1])}`;
      for (let i = lower.length - 1; i >= 0; i--) d += ` L ${this.x(lower[i][0])} ${this.y(lower[i][1])}`;
      d += " Z";
      el("path", { d, fill: color, opacity, stroke: "none" }, this.plotG);
      return this;
    }

    dots(points, { color = "var(--series-1)", r = 4.5, ring = true } = {}) {
      for (const p of points) {
        if (ring) el("circle", { cx: this.x(p[0]), cy: this.y(p[1]), r: r + 2, fill: "var(--surface-1)" }, this.plotG);
        el("circle", { cx: this.x(p[0]), cy: this.y(p[1]), r, fill: color }, this.plotG);
      }
      return this;
    }

    /** 删失标记：竖线 */
    censor(points, { color = "var(--series-1)", h = 6 } = {}) {
      for (const p of points) {
        const px = this.x(p[0]), py = this.y(p[1]);
        el("line", { x1: px, x2: px, y1: py - h, y2: py + h, stroke: color, "stroke-width": 1.6 }, this.plotG);
      }
      return this;
    }

    label(x, y, text, { color = "var(--ink-2)", anchor = "start", dx = 0, dy = 0 } = {}) {
      el("text", { class: "data-label", x: this.x(x) + dx, y: this.y(y) + dy, "text-anchor": anchor, text, fill: color }, this.plotG);
      return this;
    }

    /** 横向参考线 */
    hline(y, { color = "var(--line-strong)", dash = "4 4", label = null } = {}) {
      el("line", { x1: this.m.left, x2: this.W - this.m.right, y1: this.y(y), y2: this.y(y), stroke: color, "stroke-width": 1, "stroke-dasharray": dash }, this.plotG);
      if (label) el("text", { x: this.W - this.m.right - 4, y: this.y(y) - 6, "text-anchor": "end", text: label, class: "data-label" }, this.plotG);
      return this;
    }

    vline(x, { color = "var(--line-strong)", dash = "4 4", label = null } = {}) {
      el("line", { x1: this.x(x), x2: this.x(x), y1: this.m.top, y2: this.H - this.m.bottom, stroke: color, "stroke-width": 1, "stroke-dasharray": dash }, this.plotG);
      if (label) el("text", { x: this.x(x) + 5, y: this.m.top + 12, text: label, class: "data-label" }, this.plotG);
      return this;
    }

    /** 矩形（柱状图、热图单元格） */
    rect(x, y, w, h, { color = "var(--series-1)", opacity = 1, radius = 0 } = {}) {
      const x0 = this.x(x), y0 = this.y(y + h);
      const ww = Math.max(0, this.x(x + w) - x0), hh = Math.max(0, this.y(y) - y0);
      el("rect", {
        x: x0, y: y0, width: ww, height: hh, rx: radius,
        fill: color, opacity, stroke: "none",
      }, this.plotG);
      return this;
    }

    /** 横向误差线：在 y 处画 lo–hi 区间，并在 est 处画方块 */
    errorBar(est, lo, hi, y, { color = "var(--series-1)", width = 2, cap = 5, size = 5 } = {}) {
      el("line", {
        x1: this.x(lo), x2: this.x(hi), y1: this.y(y), y2: this.y(y),
        stroke: color, "stroke-width": width,
      }, this.plotG);
      el("line", { x1: this.x(lo), x2: this.x(lo), y1: this.y(y) - cap, y2: this.y(y) + cap, stroke: color, "stroke-width": width }, this.plotG);
      el("line", { x1: this.x(hi), x2: this.x(hi), y1: this.y(y) - cap, y2: this.y(y) + cap, stroke: color, "stroke-width": width }, this.plotG);
      el("rect", {
        x: this.x(est) - size, y: this.y(y) - size, width: size * 2, height: size * 2,
        fill: color, rx: 1.5,
      }, this.plotG);
      return this;
    }

    /** 悬停层：callback 返回 HTML */
    hover(points, cb, { snap = true } = {}) {
      const rect = el("rect", {
        x: this.m.left, y: this.m.top,
        width: this.W - this.m.left - this.m.right,
        height: this.H - this.m.top - this.m.bottom,
        fill: "transparent", style: "cursor:crosshair",
      }, this.svg);
      const marker = el("line", {
        x1: 0, x2: 0, y1: this.m.top, y2: this.H - this.m.bottom,
        stroke: "var(--line-strong)", "stroke-width": 1, "stroke-dasharray": "3 3", opacity: 0,
      }, this.svg);
      rect.addEventListener("mousemove", (ev) => {
        const bb = this.svg.getBoundingClientRect();
        const px = ((ev.clientX - bb.left) / bb.width) * this.W;
        const xv = this.xInv(px);
        let best = points[0], bd = Infinity;
        for (const p of points) {
          const d = Math.abs(p[0] - xv);
          if (d < bd) { bd = d; best = p; }
        }
        const html = cb(best, xv);
        if (html === null) { this.tip.classList.remove("show"); marker.setAttribute("opacity", 0); return; }
        this.tip.innerHTML = html;
        this.tip.classList.add("show");
        const wrapBB = this.wrap.getBoundingClientRect();
        let left = (this.x(best[0]) / this.W) * wrapBB.width + 12;
        const top = (this.y(best[1]) / this.H) * wrapBB.height - 10;
        if (left + this.tip.offsetWidth > wrapBB.width) left = left - this.tip.offsetWidth - 24;
        this.tip.style.left = Math.max(0, left) + "px";
        this.tip.style.top = Math.max(0, top) + "px";
        marker.setAttribute("x1", this.x(best[0]));
        marker.setAttribute("x2", this.x(best[0]));
        marker.setAttribute("opacity", 0.9);
      });
      rect.addEventListener("mouseleave", () => {
        this.tip.classList.remove("show");
        marker.setAttribute("opacity", 0);
      });
      return this;
    }
  }

  function niceTicks(min, max, count) {
    if (!isFinite(min) || !isFinite(max) || min === max) return [min];
    const span = max - min;
    const raw = span / Math.max(1, count);
    const mag = Math.pow(10, Math.floor(Math.log10(raw)));
    const norm = raw / mag;
    let step;
    if (norm <= 1) step = 1; else if (norm <= 2) step = 2;
    else if (norm <= 2.5) step = 2.5; else if (norm <= 5) step = 5; else step = 10;
    step *= mag;
    const out = [];
    const start = Math.ceil(min / step) * step;
    for (let v = start; v <= max + step * 1e-9; v += step) out.push(Math.round(v / step) * step);
    return out;
  }


global.Long = {Chart,fmt};
})(typeof window!=="undefined"?window:globalThis);
(function(){'use strict';
const L=window.Long;
L.precision=function(rho,n=25,sigma=5){return {meanSE:sigma*Math.sqrt((1+rho)/(2*n)),changeSE:sigma*Math.sqrt(2*(1-rho)/n),de:1+rho,neff:2*n/(1+rho)};};
L.cohort=function(offset){return {within:5,cross:5+offset};};
L.interaction=function(t,b3,b2=.2){return {p:26-.4*t,s:26-.4*t+b2+b3*t,gap:b2+b3*t,changeGap:b3*t};};
L.tlcContrast=function(k){const d=window.ALAData;return {gap:d.tlcMeans.S[k]-d.tlcMeans.P[k],changeGap:(d.tlcMeans.S[k]-d.tlcMeans.S[0])-(d.tlcMeans.P[k]-d.tlcMeans.P[0])};};
function reg(id,fn){(window.__viz=window.__viz||[]).push(()=>{const host=document.getElementById(id);if(!host)return;const redraw=()=>fn(host);host.__redraw=redraw;host.querySelectorAll('input,select').forEach(c=>{c.addEventListener('input',redraw);c.addEventListener('change',redraw);});redraw();});}
function chart(host,xDomain,yDomain,xLabel,yLabel,xTicks){return new L.Chart(host,{height:320,xDomain,yDomain,xLabel,yLabel,xTickValues:xTicks,xFormat:v=>String(v),yFormat:v=>L.fmt(v,1)}).setScales(xDomain,yDomain).axes();}
reg('viz-cohort',host=>{const off=+host.querySelector('input').value;host.querySelector('output').textContent=off.toFixed(0);const c=chart(host.querySelector('.plot'),[9.5,15.6],[0,40],'年龄（岁）','体脂百分比（教学构造）',[10,15]);
[16,18,20,22,24].forEach(y=>{c.line([[10,y],[15,y+5]],{color:'var(--series-1)',opacity:.4});c.dots([[10,y],[15,y+5]],{color:'var(--series-1)',r:3});c.dots([[15,y+5+off]],{color:'var(--series-2)',r:4});});c.line([[10,20],[15,25]],{width:4,color:'var(--series-1)'});c.line([[10,20],[15,25+off]],{width:3,color:'var(--series-2)',dash:'6 5'});const v=L.cohort(off);host.querySelector('.viz-readout').textContent=`同一队列5年内平均变化：+${v.within.toFixed(1)}个百分点；横断面15岁减10岁：${v.cross.toFixed(1)}个百分点。队列偏移改变横断面差异，蓝色个体内轨迹始终不变。`;});
reg('viz-correlation',host=>{const rho=+host.querySelector('input').value;host.querySelector('output').textContent=rho.toFixed(2);const c=chart(host.querySelector('.plot'),[0,.95],[0,1.6],'两个时点的相关系数 ρ','标准误（结局原单位）',[0,.2,.4,.6,.8,.95]);const xs=Array.from({length:96},(_,i)=>i/100);c.line(xs.map(r=>[r,L.precision(r).meanSE]),{color:'var(--series-1)',width:3});c.line(xs.map(r=>[r,L.precision(r).changeSE]),{color:'var(--series-2)',width:3,dash:'7 4'});const q=L.precision(rho);c.vline(rho);c.dots([[rho,q.meanSE]],{color:'var(--series-1)'});c.dots([[rho,q.changeSE]],{color:'var(--series-2)'});host.querySelector('.viz-readout').textContent=`25个独立个体，每人2次，边际SD=5。总体均值SE=${q.meanSE.toFixed(3)}；平均变化SE=${q.changeSE.toFixed(3)}。总体均值的设计效应=${q.de.toFixed(2)}，对应独立观测有效数=${q.neff.toFixed(2)}。两条曲线针对不同目标量。`;});
reg('viz-tlc',host=>{const mode=host.querySelector('select').value;const k=+host.querySelector('input').value;const d=window.ALAData;host.querySelector('output').textContent=d.times[k];const individual=mode==='individual';const diff=mode==='gap'||mode==='changegap';const yDomain=individual?[0,36]:diff?[-15,5]:mode==='change'?[-15,2]:[0,32];const c=chart(host.querySelector('.plot'),[0,6],yDomain,'随机化后时间（周）',mode==='change'||mode==='changegap'?'相对基线的变化（μg/dL）':'血铅 / 组间差（μg/dL）',d.times);c.vline(d.times[k]);
if(individual){d.tlcSubjects.forEach(row=>{const points=d.times.map((t,j)=>[t,row.y[j]]);c.line(points,{color:row.group==='S'?'var(--series-1)':'var(--series-2)',opacity:.6});c.dots(points,{color:row.group==='S'?'var(--series-1)':'var(--series-2)',r:2.7});});host.querySelector('.viz-readout').textContent='原书表1.1：10名示例儿童（S组4名，P组6名）。线连接同一儿童的观测；这些线不能用于重建表1.2中100人子样本的均值。';}
else if(diff){const pts=d.times.map((t,j)=>[t,mode==='gap'?L.tlcContrast(j).gap:L.tlcContrast(j).changeGap]);c.hline(0);c.line(pts,{color:'var(--series-1)',width:3});c.dots(pts);host.querySelector('.viz-readout').textContent=`第${d.times[k]}周：${mode==='gap'?'S−P组间均值差':'(S本周−S基线)−(P本周−P基线)'} = ${pts[k][1].toFixed(1)} μg/dL。仅作描述，未计算置信区间或P值。`;}
else{['S','P'].forEach(g=>{const points=d.times.map((t,j)=>[t,d.tlcMeans[g][j]-(mode==='change'?d.tlcMeans[g][0]:0)]);c.line(points,{color:g==='S'?'var(--series-1)':'var(--series-2)',width:3,dash:g==='P'?'7 4':null});c.dots(points,{color:g==='S'?'var(--series-1)':'var(--series-2)'});});const q=L.tlcContrast(k);host.querySelector('.viz-readout').textContent=`表1.2的100人子样本：第${d.times[k]}周S组均值${d.tlcMeans.S[k].toFixed(1)}，P组${d.tlcMeans.P[k].toFixed(1)}；组间差${q.gap.toFixed(1)}；变化之差${q.changeGap.toFixed(1)} μg/dL。连接线用于引导阅读，不代表时点间已实测。`;}
});
reg('viz-interaction',host=>{const b3=+host.querySelector('input').value;const b2=+host.querySelector('select').value;host.querySelector('output').textContent=b3.toFixed(1);const c=chart(host.querySelector('.plot'),[0,6],[4,34],'时间（周）','期望结局（教学构造）',[0,1,2,3,4,5,6]);const xs=Array.from({length:25},(_,i)=>i/4);c.line(xs.map(t=>[t,L.interaction(t,b3,b2).p]),{color:'var(--series-2)',width:3,dash:'7 4'});c.line(xs.map(t=>[t,L.interaction(t,b3,b2).s]),{color:'var(--series-1)',width:3});const q=L.interaction(6,b3,b2);host.querySelector('.viz-readout').textContent=`P组斜率 −0.4；S组斜率 ${(-.4+b3).toFixed(1)}；基线差 ${b2.toFixed(1)}；第6周差 ${q.gap.toFixed(1)}；0→6周变化之差 ${q.changeGap.toFixed(1)}。所有参数为教学构造，未拟合原书血铅数据。`;});
})();
