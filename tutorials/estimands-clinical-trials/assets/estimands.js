/* ============================================================
   estimands.js — 估计目标教学计算库 + 轻量 SVG 绘图
   纯浏览器端，无依赖。所有计算均在页面内实时完成。

   本文件由《Estimands in Clinical Trials: A Practical Guide》
   （J. Wei et al. eds., Springer 2025）的正文驱动重写。

   构成：
     1. 基础分布函数（pnorm/qnorm/pchisq）—— 通用工具
     2. 可复现随机数 mulberry32 —— 通用工具
     3. 线性代数 solve/invert/ols —— 通用工具
     4. Chart 类 —— 通用 SVG 绘图
     5. 本书专属：图 2.1 的 4 例说明性数据、五种策略的
        变量定义与估计量、二元终点汇总度量、简单生存工具
   ============================================================ */
(function (global) {
  "use strict";


  /* ============================================================
     1. 基础分布函数
     ============================================================ */

  // erf 近似 (Abramowitz & Stegun 7.1.26)
  function erf(x) {
    const s = Math.sign(x);
    x = Math.abs(x);
    const t = 1 / (1 + 0.3275911 * x);
    const y =
      1 -
      ((((1.061405429 * t - 1.453152027) * t + 1.421413741) * t -
        0.284496736) *
        t +
        0.254829592) *
        t *
        Math.exp(-x * x);
    return s * y;
  }

  const pnorm = (z) => 0.5 * (1 + erf(z / Math.SQRT2));

  // 标准正态分位数 (Acklam 近似 + 一步 Halley 修正)
  function qnorm(p) {
    if (p <= 0 || p >= 1) return p <= 0 ? -Infinity : Infinity;
    const a = [-3.969683028665376e1, 2.209460984245205e2, -2.759285104469687e2,
      1.38357751867269e2, -3.066479806614716e1, 2.506628277459239];
    const b = [-5.447609879822406e1, 1.615858368580409e2, -1.556989798598866e2,
      6.680131188771972e1, -1.328068155288572e1];
    const c = [-7.784894002430293e-3, -3.223964580411365e-1, -2.400758277161838,
      -2.549732539343734, 4.374664141464968, 2.938163982698783];
    const d = [7.784695709041462e-3, 3.224671290700398e-1, 2.445134137142996,
      3.754408661907416];
    const pl = 0.02425;
    let q, r;
    if (p < pl) {
      q = Math.sqrt(-2 * Math.log(p));
      return (((((c[0] * q + c[1]) * q + c[2]) * q + c[3]) * q + c[4]) * q + c[5]) /
        ((((d[0] * q + d[1]) * q + d[2]) * q + d[3]) * q + 1);
    }
    if (p <= 1 - pl) {
      q = p - 0.5; r = q * q;
      return (((((a[0] * r + a[1]) * r + a[2]) * r + a[3]) * r + a[4]) * r + a[5]) * q /
        (((((b[0] * r + b[1]) * r + b[2]) * r + b[3]) * r + b[4]) * r + 1);
    }
    q = Math.sqrt(-2 * Math.log(1 - p));
    return -(((((c[0] * q + c[1]) * q + c[2]) * q + c[3]) * q + c[4]) * q + c[5]) /
      ((((d[0] * q + d[1]) * q + d[2]) * q + d[3]) * q + 1);
  }

  // log Γ (Lanczos)
  function lgamma(x) {
    const g = [76.18009172947146, -86.50532032941677, 24.01409824083091,
      -1.231739572450155, 0.1208650973866179e-2, -0.5395239384953e-5];
    let y = x, tmp = x + 5.5;
    tmp -= (x + 0.5) * Math.log(tmp);
    let ser = 1.000000000190015;
    for (let j = 0; j < 6; j++) ser += g[j] / ++y;
    return -tmp + Math.log((2.5066282746310005 * ser) / x);
  }

  // 正则化下不完全 gamma P(a,x)
  function lowerGamma(a, x) {
    if (x <= 0) return 0;
    if (x < a + 1) {
      let ap = a, sum = 1 / a, del = sum;
      for (let n = 0; n < 300; n++) {
        ap++; del *= x / ap; sum += del;
        if (Math.abs(del) < Math.abs(sum) * 1e-14) break;
      }
      return sum * Math.exp(-x + a * Math.log(x) - lgamma(a));
    }
    let b = x + 1 - a, c = 1 / 1e-300, d = 1 / b, h = d;
    for (let i = 1; i < 300; i++) {
      const an = -i * (i - a);
      b += 2;
      d = an * d + b; if (Math.abs(d) < 1e-300) d = 1e-300;
      c = b + an / c; if (Math.abs(c) < 1e-300) c = 1e-300;
      d = 1 / d;
      const del = d * c; h *= del;
      if (Math.abs(del - 1) < 1e-14) break;
    }
    return 1 - Math.exp(-x + a * Math.log(x) - lgamma(a)) * h;
  }

  const pchisq = (x, df) => (x <= 0 ? 0 : lowerGamma(df / 2, x / 2));
  const pchisqUpper = (x, df) => 1 - pchisq(x, df);

  const fmt = (v, d = 3) =>
    v === null || v === undefined || Number.isNaN(v) ? "—" :
      Math.abs(v) >= 1000 ? v.toFixed(0) : v.toFixed(d);

  /* ============================================================
     2. 随机数（可复现）
     ============================================================ */

  function mulberry32(a) {
    return function () {
      a |= 0; a = (a + 0x6D2B79F5) | 0;
      let t = Math.imul(a ^ (a >>> 15), 1 | a);
      t = (t + Math.imul(t ^ (t >>> 7), 61 | t)) ^ t;
      return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
    };
  }

  function rnorm(rng) {
    let u1 = 0, u2 = 0;
    while (u1 === 0) u1 = rng();
    u2 = rng();
    return Math.sqrt(-2 * Math.log(u1)) * Math.cos(2 * Math.PI * u2);
  }

  function rexp(rng, rate) { return -Math.log(1 - rng()) / rate; }

  /* ============================================================
     3. 线性代数（小矩阵）
     ============================================================ */

  function solve(A, b) {
    const n = A.length;
    const M = A.map((row, i) => row.slice().concat([b[i]]));
    for (let i = 0; i < n; i++) {
      let p = i;
      for (let r = i + 1; r < n; r++) if (Math.abs(M[r][i]) > Math.abs(M[p][i])) p = r;
      if (Math.abs(M[p][i]) < 1e-12) return null;
      [M[i], M[p]] = [M[p], M[i]];
      for (let r = i + 1; r < n; r++) {
        const f = M[r][i] / M[i][i];
        for (let c = i; c <= n; c++) M[r][c] -= f * M[i][c];
      }
    }
    const x = new Array(n).fill(0);
    for (let i = n - 1; i >= 0; i--) {
      let s = M[i][n];
      for (let c = i + 1; c < n; c++) s -= M[i][c] * x[c];
      x[i] = s / M[i][i];
    }
    return x;
  }

  function invert(A) {
    const n = A.length;
    const out = Array.from({ length: n }, () => new Array(n).fill(0));
    for (let j = 0; j < n; j++) {
      const e = new Array(n).fill(0); e[j] = 1;
      const col = solve(A, e);
      if (!col) return null;
      for (let i = 0; i < n; i++) out[i][j] = col[i];
    }
    return out;
  }

  /** OLS：返回 {beta, se, sigma2, XtXinv, n, p} */
  function ols(y, X) {
    const n = y.length, p = X[0].length;
    const XtX = Array.from({ length: p }, () => new Array(p).fill(0));
    const Xty = new Array(p).fill(0);
    for (let i = 0; i < n; i++) {
      for (let a = 0; a < p; a++) {
        Xty[a] += X[i][a] * y[i];
        for (let b = 0; b < p; b++) XtX[a][b] += X[i][a] * X[i][b];
      }
    }
    const XtXinv = invert(XtX);
    if (!XtXinv) return null;
    const beta = XtXinv.map((row) => row.reduce((s, v, j) => s + v * Xty[j], 0));
    let rss = 0;
    for (let i = 0; i < n; i++) {
      let fit = 0;
      for (let a = 0; a < p; a++) fit += X[i][a] * beta[a];
      rss += (y[i] - fit) ** 2;
    }
    const sigma2 = rss / Math.max(1, n - p);
    const se = XtXinv.map((row, a) => Math.sqrt(Math.max(0, sigma2 * row[a])));
    return { beta, se, sigma2, XtXinv, n, p };
  }

  

  /* ============================================================
     4. 轻量 SVG 图表
     ============================================================ */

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
      this.yInv = (py) => y0 + ((this.H - this.m.bottom - py) / (this.H - this.m.top - this.m.bottom)) * (y1 - y0);
      return this;
    }

    axes() {
      const o = this.opts;
      const g = el("g", {}, this.svg);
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

    /** 阶梯函数（KM 风格：先水平后垂直） */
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

    /** 任意 SVG 路径 */
    path(d, { color = "var(--series-1)", width = 2, dash = null, opacity = 1, fill = "none" } = {}) {
      el("path", {
        d, fill, stroke: color, "stroke-width": width,
        "stroke-linejoin": "round", "stroke-linecap": "round",
        "stroke-dasharray": dash || "none", opacity,
      }, this.plotG);
      return this;
    }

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
    for (let v = start; v <= max + 1e-9; v += step) out.push(Math.abs(v) < 1e-12 ? 0 : v);
    return out;
  }

  /* ============================================================
     5. 本书专属：第 2 章图 2.1 的说明性示例
     ------------------------------------------------------------
     数值逐格取自原书图 2.1（印刷页 20）：
       受试者  A1   A2   B1   B2
       第 8 周  -8   -9   -3   -5
       第16周  -16  -15  -11   -7
       第24周  -23  -19  -16  -14
     B1 在第 8 周之后、B2 在第 16 周之后使用补救用药（图中黄色十字），
     其后线段改为虚线。正文（印刷页 19）另称 A1、A2 第 24 周为
     -21 与 -19，与图 2.1 的 -23 不一致；本教程以图为准并保留该差异。
     ============================================================ */

  const FIG21 = {
    source: "原书图 2.1（印刷页 20），逐格转录",
    weeks: [0, 8, 16, 24],
    subjects: [
      { id: "A1", arm: "A", change: [0, -8, -16, -23], rescueAfter: null },
      { id: "A2", arm: "A", change: [0, -9, -15, -19], rescueAfter: null },
      { id: "B1", arm: "B", change: [0, -3, -11, -16], rescueAfter: 8 },
      { id: "B2", arm: "B", change: [0, -5, -7, -14], rescueAfter: 16 },
    ],
    note:
      "图 2.1 的 y 轴是「相对基线的变化」，基线处恒为 0；" +
      "补救用药时点取自图中黄色十字的位置（B1 在 8 与 16 周之间，B2 在 16 与 24 周之间）。",
  };

  /* 图 2.1 在五种策略下，每位受试者贡献的「变量值」。
     这里只做变量定义层面的换算，不做统计估计——
     第 2 章的原意就是：策略改变的是估计目标的变量（或人群/治疗）要素。 */

  /** 治疗策略：使用第 24 周观测值，无论是否用过补救用药。 */
  function fig21TreatmentPolicy() {
    return FIG21.subjects.map((s) => ({ id: s.id, arm: s.arm, value: s.change[3] }));
  }

  /** 假设策略（「24 周内无法获得补救用药」）：用未发生事件者的轨迹外推。
      图 2.1 没有给出反事实值，所以这里只标出哪些值在假设情形下不可观测。 */
  function fig21Hypothetical() {
    return FIG21.subjects.map((s) => ({
      id: s.id, arm: s.arm,
      value: s.rescueAfter === null ? s.change[3] : null,
      observed: s.rescueAfter === null,
    }));
  }

  /** 复合变量策略：发生补救用药者记为预先规定的不利值（默认 0，即「无改善」）。
      原书用第 24 周 HbA1c *水平值* 86 mmol/mol 作为不利结局，但图 2.1 只给
      变化值、没有基线值，因此无法在变化值尺度上复现 86；这里用参数 c 演示机制。 */
  function fig21Composite(badChange = 0) {
    return FIG21.subjects.map((s) => ({
      id: s.id, arm: s.arm,
      value: s.rescueAfter === null ? s.change[3] : badChange,
    }));
  }

  /** 治疗期间策略：只用伴发事件之前的测量，取这些访视上变化值的平均。
      约定：不含基线 0，只平均基线后的访视；这一约定本身属于变量定义，
      换一种约定（把基线 0 也算进去）会得到不同的数。 */
  function fig21WhileOnTreatment() {
    return FIG21.subjects.map((s) => {
      const stopIdx = s.rescueAfter === null
        ? 3
        : FIG21.weeks.indexOf(s.rescueAfter);
      const vals = s.change.slice(1, stopIdx + 1); // 不含基线 0
      return {
        id: s.id, arm: s.arm,
        value: vals.length ? vals.reduce((a, b) => a + b, 0) / vals.length : null,
        used: vals.length,
      };
    });
  }

  /** 主要层策略：图 2.1 只有 4 人、每人只给一条轨迹，无法识别
      「无论分配到哪一组都不会用补救用药」的层。这里只返回可观测的亚组，
      并明确说明它不是主要层。 */
  function fig21PrincipalStratum() {
    return {
      observedNeverRescue: FIG21.subjects.filter((s) => s.rescueAfter === null).map((s) => s.id),
      caveat: "观察到的「未用补救用药」是亚组，不是主要层；后者需要两个潜在状态，图 2.1 未给出。",
    };
  }

  /** 把图 2.1 换算成某一策略下的变量值，并标出每位受试者用到了哪些访视。
      返回 null 值表示该策略下这个人的变量不可观测或不可定义。 */
  function fig21Strategy(strategy, opts = {}) {
    const bad = opts.badChange == null ? 0 : opts.badChange;
    const rows = FIG21.subjects.map((s) => {
      const used = [];
      let value = null;
      let observed = true;
      let note = "";
      if (strategy === "treatmentPolicy") {
        value = s.change[3];
        used.push(3);
      } else if (strategy === "hypothetical") {
        if (s.rescueAfter === null) { value = s.change[3]; used.push(3); }
        else { observed = false; note = "反事实未观测"; }
      } else if (strategy === "composite") {
        if (s.rescueAfter === null) { value = s.change[3]; used.push(3); }
        else { value = bad; note = "记为预设不利值"; }
      } else if (strategy === "whileOnTreatment") {
        const stop = s.rescueAfter === null ? 3 : FIG21.weeks.indexOf(s.rescueAfter);
        for (let i = 1; i <= stop; i++) used.push(i);
        value = used.reduce((a, i) => a + s.change[i], 0) / used.length;
      } else if (strategy === "principalStratum") {
        observed = false;
        note = "需两个潜在状态";
      }
      return { id: s.id, arm: s.arm, value, observed, used, note };
    });
    const meanOf = (arm) => {
      const v = rows.filter((r) => r.arm === arm && r.value !== null).map((r) => r.value);
      return v.length ? v.reduce((a, b) => a + b, 0) / v.length : null;
    };
    const meanA = meanOf("A"), meanB = meanOf("B");
    return {
      strategy, rows, meanA, meanB,
      diff: meanA !== null && meanB !== null ? meanA - meanB : null,
      identifiable: meanA !== null && meanB !== null,
    };
  }

  /** 简单均值差 + 标准误（教学用，不校正任何协变量）。 */
  function diffOfMeans(rows) {
    const a = rows.filter((r) => r.arm === "A" && r.value !== null).map((r) => r.value);
    const b = rows.filter((r) => r.arm === "B" && r.value !== null).map((r) => r.value);
    const mean = (v) => v.reduce((s, x) => s + x, 0) / v.length;
    const vari = (v) => {
      const m = mean(v);
      return v.reduce((s, x) => s + (x - m) ** 2, 0) / Math.max(1, v.length - 1);
    };
    const est = mean(a) - mean(b);
    const se = Math.sqrt(vari(a) / a.length + vari(b) / b.length);
    return {
      est, se, nA: a.length, nB: b.length,
      meanA: mean(a), meanB: mean(b),
      lo: est - 1.96 * se, hi: est + 1.96 * se,
    };
  }

  /* ============================================================
     6. 二元终点：三种人群层面汇总（第 16 章 16.3 节）
     ------------------------------------------------------------
     同一组 2×2 计数，风险差、相对危险度、比值比给出不同的数，
     且只有风险差在 0/1 边界上不会发散。
     ============================================================ */

  function binarySummaries(aEvents, aN, bEvents, bN) {
    const pA = aEvents / aN, pB = bEvents / bN;
    const rd = pA - pB;
    const seRD = Math.sqrt(pA * (1 - pA) / aN + pB * (1 - pB) / bN);
    const logRR = Math.log(pA / pB);
    const seLogRR = Math.sqrt(1 / aEvents - 1 / aN + 1 / bEvents - 1 / bN);
    const logOR = Math.log((aEvents * (bN - bEvents)) / ((aN - aEvents) * bEvents));
    const seLogOR = Math.sqrt(1 / aEvents + 1 / (aN - aEvents) + 1 / bEvents + 1 / (bN - bEvents));
    return {
      pA, pB, rd, seRD,
      rr: Math.exp(logRR), rrLo: Math.exp(logRR - 1.96 * seLogRR), rrHi: Math.exp(logRR + 1.96 * seLogRR),
      or: Math.exp(logOR), orLo: Math.exp(logOR - 1.96 * seLogOR), orHi: Math.exp(logOR + 1.96 * seLogOR),
      rdLo: rd - 1.96 * seRD, rdHi: rd + 1.96 * seRD,
    };
  }

  /* ============================================================
     7. 事件发生时间：删失与伴发事件不是一回事（第 18 章）
     ------------------------------------------------------------
     两个臂、指数生存、独立行政删失。演示：
       - 把「因伴发事件停止评估」当作删失，与
       - 把伴发事件作为复合终点的一部分，
     对 KM 曲线与风险比的影响。数据是教学构造。
     ============================================================ */

  function simulateTTE(opts = {}) {
    const o = Object.assign({
      n: 200, hr: 0.7, rate0: 0.08, admin: 24,
      iceRate: 0.05,      // 每单位时间发生伴发事件的风险（仅试验组? 下面用 iceDiff 调）
      iceDiff: 0.0,       // 试验组额外伴发事件风险
      seed: 20261019,
    }, opts);
    const rng = mulberry32(o.seed);
    const rows = [];
    for (let arm = 0; arm < 2; arm++) {
      for (let i = 0; i < o.n; i++) {
        const rate = o.rate0 * (arm === 1 ? o.hr : 1);
        const tEvent = rexp(rng, rate);
        const tAdmin = o.admin;
        const iceRate = o.iceRate + (arm === 1 ? o.iceDiff : 0);
        const tIce = iceRate > 0 ? rexp(rng, iceRate) : Infinity;
        rows.push({ arm, tEvent, tAdmin, tIce });
      }
    }
    // 三种口径
    return rows.map((r) => {
      // (1) 伴发事件当作删失：观测到 min(事件, 伴发事件, 行政删失)
      const tCens = Math.min(r.tEvent, r.tIce, r.tAdmin);
      const dCens = r.tEvent <= Math.min(r.tIce, r.tAdmin) ? 1 : 0;
      // (2) 复合：伴发事件本身算作事件
      const tComp = Math.min(r.tEvent, r.tIce, r.tAdmin);
      const dComp = Math.min(r.tEvent, r.tIce) <= r.tAdmin ? 1 : 0;
      // (3) 忽略伴发事件（只看事件与行政删失）
      const tIg = Math.min(r.tEvent, r.tAdmin);
      const dIg = r.tEvent <= r.tAdmin ? 1 : 0;
      return { ...r, tCens, dCens, tComp, dComp, tIg, dIg };
    });
  }

  /** Kaplan–Meier（与上一本教程的实现一致：遍历所有观测时刻）。 */
  function km(times, status) {
    const n0 = times.length;
    const uniq = [...new Set(times)].sort((a, b) => a - b);
    let atRisk = n0, S = 1, cumVar = 0;
    const steps = [{ t: 0, S: 1, se: 0, lo: 1, hi: 1, n: n0, d: 0 }];
    for (const t of uniq) {
      let d = 0, c = 0;
      for (let i = 0; i < times.length; i++) {
        if (times[i] === t) { if (status[i] === 1) d++; else c++; }
      }
      if (d > 0 && atRisk > 0) {
        S *= 1 - d / atRisk;
        cumVar += d / (atRisk * (atRisk - d));
        const se = S * Math.sqrt(cumVar);
        steps.push({
          t, S, se,
          lo: Math.exp(Math.log(S) - 1.96 * Math.sqrt(cumVar)),
          hi: Math.min(1, Math.exp(Math.log(S) + 1.96 * Math.sqrt(cumVar))),
          n: atRisk, d,
        });
      }
      atRisk -= (d + c);
    }
    return steps;
  }

  /** 两臂 Cox（Breslow ties），单协变量。 */
  function cox2(times, status, x) {
    const uniq = [...new Set(times.filter((t, i) => status[i] === 1))].sort((a, b) => a - b);
    let beta = 0;
    const scoreInfo = (b) => {
      let U = 0, I = 0;
      for (const t of uniq) {
        let s0 = 0, s1 = 0, s2 = 0, d = 0, sx = 0;
        for (let i = 0; i < times.length; i++) {
          if (times[i] >= t) {
            const w = Math.exp(b * x[i]);
            s0 += w; s1 += w * x[i]; s2 += w * x[i] * x[i];
            if (times[i] === t && status[i] === 1) { d++; sx += x[i]; }
          }
        }
        if (!d) continue;
        U += sx - d * s1 / s0;
        I += d * (s2 / s0 - (s1 / s0) ** 2);
      }
      return { U, I };
    };
    for (let it = 0; it < 50; it++) {
      const { U, I } = scoreInfo(beta);
      if (!(I > 0)) break;
      const step = U / I;
      beta += step;
      if (Math.abs(step) < 1e-10) break;
    }
    const { I } = scoreInfo(beta);
    const se = Math.sqrt(1 / I);
    return { beta, se, hr: Math.exp(beta), lo: Math.exp(beta - 1.96 * se), hi: Math.exp(beta + 1.96 * se) };
  }

  global.Est = {
    // 通用
    erf, pnorm, qnorm, lgamma, pchisq, pchisqUpper, fmt,
    mulberry32, rnorm, rexp, solve, invert, ols,
    Chart, niceTicks,
    // 第 2 章
    FIG21,
    fig21TreatmentPolicy, fig21Hypothetical, fig21Composite,
    fig21WhileOnTreatment, fig21PrincipalStratum, fig21Strategy, diffOfMeans,
    // 第 16 章
    binarySummaries,
    // 第 18 章
    simulateTTE, km, cox2,
  };
})(typeof window !== "undefined" ? window : globalThis);
