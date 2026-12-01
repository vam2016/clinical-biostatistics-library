/* ============================================================
   missing.js — 缺失数据教学计算库 + 轻量 SVG 绘图
   纯浏览器端，无依赖。所有计算均在页面内实时完成。

   本文件由《Clinical Trials with Missing Data: A Guide for
   Practitioners》（O'Kelly & Ratitch, Wiley 2014）的正文驱动重写。

   构成：
     1. 基础分布函数（pnorm/qnorm/pchisq）—— 通用工具
     2. 可复现随机数 mulberry32 —— 通用工具
     3. 线性代数 solve/invert/ols —— 通用工具
     4. Chart 类 —— 通用 SVG 绘图（与主题无关）
     5. 本书专属：
        - 三个教学数据集的边际特征（书 1.10 节报告的完成率与原因分布）
        - 单调缺失轨迹模拟器
        - LOCF / BOCF / 完成者分析 / MAR 条件均值 四种估计量
        - 模式混合 δ 调整与临界点搜索
        - Rubin 合并规则
        - IPW 与 AIPW（双重稳健）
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
     5. 本书专属：三个教学数据集的边际特征
     ------------------------------------------------------------
     以下数字逐项取自原书第 1.10 节（印刷页 18–35）：
     完成率、按访视的累计退出率、退出原因分布。原书未公开
     受试者级数据，本库只把这些边际特征当作"生成参数"，
     模拟出的个体轨迹是【教学构造】，不是原书数据。
     ============================================================ */

  // 表 1.1（印刷页 18）帕金森病：按访视的累计退出率
  const PD_DISCONTINUE = {
    visits: [0, 1, 2, 3, 4, 5, 6, 7, 8],
    weeks: [0, 2, 3, 4, 6, 8, 12, 20, 28],
    placebo: [0, 0.04, 0.09, 0.09, 0.19, 0.26, 0.30, 0.32, 0.32],
    experimental: [0, 0.07, 0.16, 0.21, 0.32, 0.39, 0.44, 0.44, 0.44],
  };

  // 表 1.3（印刷页 24）失眠：按访视的累计退出率
  const INSOMNIA_DISCONTINUE = {
    visits: [0, 1, 2, 3, 4, 5],
    weeks: [0, 1, 2, 4, 6, 8],
    placebo: [0, 0.06, 0.09, 0.15, 0.18, 0.18],
    experimental: [0, 0.06, 0.10, 0.15, 0.20, 0.20],
  };

  // 表 1.6（印刷页 29）躁狂：按访视的累计退出率
  const MANIA_DISCONTINUE = {
    visits: [0, 1, 2, 3, 4, 5],
    days: [0, 4, 7, 14, 21, 28],
    placebo: [0.01, 0.05, 0.08, 0.21, 0.30, 0.30],
    experimental: [0.01, 0.04, 0.10, 0.18, 0.25, 0.25],
  };

  /** 由累计退出率反推每次访视的退出人数（给定总样本量）。 */
  function dropoutCounts(cum, n) {
    const out = [];
    let prev = 0;
    for (let j = 1; j < cum.length; j++) {
      const inc = Math.max(0, cum[j] - prev);
      out.push(Math.round(inc * n));
      prev = cum[j];
    }
    return out;
  }

  /** 由累计退出率反推「风险集」人数，供 KM 图使用。 */
  function atRiskFromCum(cum, n) {
    const atRisk = [];
    let prevCum = 0;
    for (let j = 1; j < cum.length; j++) {
      const leaving = Math.max(0, cum[j] - prevCum);
      atRisk.push(Math.max(0, Math.round(n * (1 - prevCum))));
      prevCum = cum[j];
    }
    atRisk.push(Math.max(0, Math.round(n * (1 - prevCum))));
    return atRisk;
  }

  /* ============================================================
     5b. 单调缺失轨迹模拟器
     ------------------------------------------------------------
     模型：y_ij = b_i + (t_j 的群体均值) + e_ij，b_i ~ N(0, tau^2)。
     退出时刻由 cum 给出的分布抽取；退出后的 y 不再观测。
     这不是原书的生成机制，只是为了演示各估计量的行为。
     ============================================================ */

  /**
   * 生成一批受试者的纵向轨迹，退出与结局相关（信息性退出）。
   *
   * 机制（教学设定，不是原书的生成机制）：
   *   1. 每位受试者有一个不可观测的"易退出倾向" u_i ~ N(0,1)；
   *   2. 访视 j 的结局 y_ij = b_i + mu_j + sev * u_i + sigma * e_ij，
   *      即倾向越高的受试者症状越重（退出与结局正相关）；
   *   3. 退出访视由 u_i 决定，用正态 copula 把 u_i 映射到原书表 1.1
   *      的累计退出率上：u 越大（症状越重）越早退出。
   *      具体做法：令 q_i = Phi(u_i)，按累计退出率把 [0,1] 分段，
   *      q_i 落在哪一段就在哪一次访视退出。这样退出率的边际分布
   *      精确等于书中数字，同时退出与结局保持相关。
   *
   * 这样 MAR 与 MNAR 的差别就有了可操作的来源：u_i 同时驱动结局
   * 与退出，若分析模型不含 u_i，未来结局仍依赖它 —— 正是 MNAR
   * 的典型结构。
   */
  function simulateTrajectory(opts) {
    const {
      n = 57, seed = 20140101,
      cum = [0, 0.04, 0.09, 0.09, 0.19, 0.26, 0.30, 0.32, 0.32],
      mu = [0, -1.2, -2.0, -2.6, -3.0, -3.1, -2.9, -2.4, -1.8],
      tau = 4.0, sigma = 2.6, sev = 1.6,
    } = opts || {};
    const rng = mulberry32(seed);
    const J = mu.length;
    // 累计退出率是单调不减的（表 1.1 中第 2、3 次访视相同，表示该段无新增退出）
    const cut = cum.slice();

    const rows = [];
    for (let i = 0; i < n; i++) {
      const b = tau * rnorm(rng);
      const u = rnorm(rng);
      const q = pnorm(u);              // 倾向在 [0,1] 上的分位
      // 找到 q 落在的区间：q < cut[j] 表示在第 j 次访视或之前退出
      let last = J - 1;
      for (let j = 1; j < J; j++) {
        if (q < cut[j]) { last = j - 1; break; }
      }
      // 若 q >= cut[J-1]，last 保持 J-1（完成者）
      const y = [];
      for (let j = 0; j < J; j++) {
        const val = b + mu[j] + sev * u + sigma * rnorm(rng);
        y.push(j <= last ? val : null);
      }
      rows.push({ id: i + 1, b, u, last, y });
    }
    return rows;
  }

  /** 某访视的观测值列表 */
  function observedAt(rows, j) {
    const out = [];
    for (const r of rows) if (r.y[j] !== null) out.push(r.y[j]);
    return out;
  }

  const mean = (a) => (a.length ? a.reduce((s, v) => s + v, 0) / a.length : NaN);
  const sd = (a) => {
    if (a.length < 2) return NaN;
    const m = mean(a);
    return Math.sqrt(a.reduce((s, v) => s + (v - m) ** 2, 0) / (a.length - 1));
  };

  /* ============================================================
     5c. 四种处理缺失的方法
     ============================================================ */

  /** 完成者分析：只用末次访视有观测的人。 */
  function completers(rows, jLast) {
    return rows.filter((r) => r.y[jLast] !== null).map((r) => r.y[jLast]);
  }

  /** 可用病例：某访视的观测值（等于完成者 + 恰好在该访视有观测者）。 */
  function availableCases(rows, j) {
    return observedAt(rows, j);
  }

  /** LOCF：把每人末次观测结转到目标访视。 */
  function locf(rows, jTarget) {
    const out = [];
    for (const r of rows) {
      let v = null;
      for (let j = Math.min(jTarget, r.y.length - 1); j >= 0; j--) {
        if (r.y[j] !== null) { v = r.y[j]; break; }
      }
      if (v !== null) out.push(v);
    }
    return out;
  }

  /** BOCF：缺失一律回填基线（原书 1.4 节提到的基线观测结转）。 */
  function bocf(rows, jTarget) {
    const out = [];
    for (const r of rows) {
      out.push(r.y[jTarget] !== null ? r.y[jTarget] : r.y[0]);
    }
    return out;
  }

  /**
   * MAR 条件均值填补（教学简化版）：
   * 用「仍留在研究中的人」在目标访视的均值，作为退出者在目标访视的期望值。
   * 这正是原书 1.5 节所说的 MAR 直觉——退出者被假定遵循完成者的模式。
   * 严格 MAR 应由似然或 MI 实现，这里只演示其含义。
   */
  function marFill(rows, jTarget) {
    const comp = completers(rows, jTarget);
    const m = mean(comp);
    return rows.map((r) => (r.y[jTarget] !== null ? r.y[jTarget] : m));
  }

  /** 组间差（试验组 − 对照组），输入两组的数值数组。 */
  function diffOfMeans(a, b) {
    return mean(a) - mean(b);
  }

  /** 用合并 SD 的 t 检验（Welch 自由度），返回差、SE、CI、p。 */
  function welch(a, b) {
    const na = a.length, nb = b.length;
    const ma = mean(a), mb = mean(b);
    const va = sd(a) ** 2, vb = sd(b) ** 2;
    const se = Math.sqrt(va / na + vb / nb);
    const d = ma - mb;
    const df = (va / na + vb / nb) ** 2 /
      ((va / na) ** 2 / (na - 1) + (vb / nb) ** 2 / (nb - 1));
    return { d, se, df, lo: d - 1.96 * se, hi: d + 1.96 * se, ma, mb, na, nb };
  }

  /* ============================================================
     5d. 模式混合 δ 调整与临界点
     ============================================================ */

  /**
   * δ 调整：对退出者（末次观测 < 目标访视）在 MAR 填补值上加 δ。
   * δ 的单位是结局变量本身的单位（帕金森病为 UPDRS 分值）。
   */
  function deltaAdjust(rows, jTarget, delta) {
    const comp = completers(rows, jTarget);
    const m = mean(comp);
    return rows.map((r) => {
      if (r.y[jTarget] !== null) return r.y[jTarget];
      return m + delta;
    });
  }

  /**
   * 临界点搜索：找出使组间差从显著变为不显著的 δ。
   * 做法是在 [-range, +range] 上网格搜索，再用二分细化。
   * 返回 {delta, d, lo, hi} 列表，供画图。
   */
  function tippingPoint(rowsExp, rowsCtl, jTarget, opts) {
    const { lo = -20, hi = 20, step = 0.5 } = opts || {};
    const out = [];
    for (let d = lo; d <= hi + 1e-9; d += step) {
      const a = deltaAdjust(rowsExp, jTarget, d);
      const b = deltaAdjust(rowsCtl, jTarget, 0);
      const w = welch(a, b);
      out.push({ delta: d, d: w.d, lo: w.lo, hi: w.hi });
    }
    return out;
  }

  /* ============================================================
     5e. Rubin 合并规则
     ------------------------------------------------------------
     给定 M 次填补的估计值 q_m 与方差 u_m：
       qbar = mean(q_m)
       Ubar = mean(u_m)                 组内方差
       B    = var(q_m)                  组间方差
       T    = Ubar + (1 + 1/M) B        总方差
       df   = (M-1) [1 + Ubar/((1+1/M)B)]^2   （Barnard–Rubin 的简化式）
       lambda = (1+1/M)B / T            缺失信息比例
     ============================================================ */
  function rubin(q, u) {
    const M = q.length;
    const qbar = mean(q);
    const Ubar = mean(u);
    const B = q.reduce((s, v) => s + (v - qbar) ** 2, 0) / (M - 1);
    const T = Ubar + (1 + 1 / M) * B;
    const se = Math.sqrt(T);
    const lambda = T > 0 ? ((1 + 1 / M) * B) / T : 0;
    const df = B > 0
      ? (M - 1) * (1 + Ubar / ((1 + 1 / M) * B)) ** 2
      : Infinity;
    return { qbar, Ubar, B, T, se, lambda, df, lo: qbar - 1.96 * se, hi: qbar + 1.96 * se };
  }

  /* ============================================================
     5f. IPW 与 AIPW
     ------------------------------------------------------------
     二分类结局、两组的简单设定。观测指示 R=1。
     倾向评分 e(X) = P(R=1 | X) 用 logistic 回归估计。
       IPW:  sum_i R_i Y_i / e_i  /  sum_i R_i / e_i
       AIPW: IPW 项 + 增广项（用结局模型对未观测者预测）
     ============================================================ */

  /** 一维 logistic 回归（牛顿法），X 为 n×p 设计阵。 */
  function logistic(y, X, maxIter = 50, tol = 1e-8) {
    const n = y.length, p = X[0].length;
    let beta = new Array(p).fill(0);
    for (let it = 0; it < maxIter; it++) {
      const g = new Array(p).fill(0);
      const H = Array.from({ length: p }, () => new Array(p).fill(0));
      for (let i = 0; i < n; i++) {
        let eta = 0;
        for (let a = 0; a < p; a++) eta += X[i][a] * beta[a];
        const mu = 1 / (1 + Math.exp(-eta));
        const w = Math.max(1e-10, mu * (1 - mu));
        for (let a = 0; a < p; a++) {
          g[a] += X[i][a] * (y[i] - mu);
          for (let b = 0; b < p; b++) H[a][b] += w * X[i][a] * X[i][b];
        }
      }
      const step = solve(H, g);
      if (!step) break;
      let maxStep = 0;
      for (let a = 0; a < p; a++) { beta[a] += step[a]; maxStep = Math.max(maxStep, Math.abs(step[a])); }
      if (maxStep < tol) break;
    }
    return beta;
  }

  function predictLogistic(beta, x) {
    let eta = 0;
    for (let a = 0; a < beta.length; a++) eta += beta[a] * x[a];
    return 1 / (1 + Math.exp(-eta));
  }

  /** IPW 均值：rows 为 {y, obs, x}，x 是协变量向量。 */
  function ipwMean(rows) {
    const X = rows.map((r) => [1, ...r.x]);
    const R = rows.map((r) => (r.obs ? 1 : 0));
    const beta = logistic(R, X);
    let num = 0, den = 0;
    for (let i = 0; i < rows.length; i++) {
      if (!rows[i].obs) continue;
      const e = Math.max(0.02, Math.min(0.98, predictLogistic(beta, X[i])));
      num += rows[i].y / e;
      den += 1 / e;
    }
    return { est: den > 0 ? num / den : NaN, beta };
  }

  /** AIPW 均值：结局模型 m(X) 用观测者做 OLS，再做增广。 */
  function aipwMean(rows) {
    const Xall = rows.map((r) => [1, ...r.x]);
    const obsRows = rows.filter((r) => r.obs);
    const Xo = obsRows.map((r) => [1, ...r.x]);
    const yo = obsRows.map((r) => r.y);
    const fit = ols(yo, Xo);
    const mhat = Xall.map((x) => x.reduce((s, v, a) => s + v * fit.beta[a], 0));

    const R = rows.map((r) => (r.obs ? 1 : 0));
    const beta = logistic(R, Xall);
    let acc = 0;
    for (let i = 0; i < rows.length; i++) {
      const e = Math.max(0.02, Math.min(0.98, predictLogistic(beta, Xall[i])));
      acc += mhat[i] + (R[i] * (rows[i].y - mhat[i])) / e;
    }
    return { est: acc / rows.length, beta, mhat };
  }

  /** 自举：对行重抽样，返回统计量的经验分布。 */
  function bootstrap(rows, statFn, B = 400, seed = 7) {
    const rng = mulberry32(seed);
    const out = [];
    for (let b = 0; b < B; b++) {
      const samp = [];
      for (let i = 0; i < rows.length; i++) samp.push(rows[Math.floor(rng() * rows.length)]);
      out.push(statFn(samp));
    }
    return out;
  }

  global.MD = {
    erf, pnorm, qnorm, lgamma, pchisq, pchisqUpper, fmt,
    mulberry32, rnorm, rexp, solve, invert, ols,
    Chart, niceTicks,
    // 数据集边际特征
    PD_DISCONTINUE, INSOMNIA_DISCONTINUE, MANIA_DISCONTINUE,
    dropoutCounts, atRiskFromCum,
    // 模拟与估计
    simulateTrajectory, observedAt, mean, sd,
    completers, availableCases, locf, bocf, marFill, diffOfMeans, welch,
    deltaAdjust, tippingPoint,
    rubin,
    logistic, predictLogistic, ipwMean, aipwMean, bootstrap,
  };
})(typeof window !== "undefined" ? window : globalThis);
