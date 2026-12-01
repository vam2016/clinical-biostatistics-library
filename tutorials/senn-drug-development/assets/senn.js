/* ============================================================
   senn.js — 药物开发统计学教学计算库 + 轻量 SVG 绘图
   纯浏览器端，无依赖。所有计算均在页面内实时完成。

   本文件由《Statistical Issues in Drug Development》
   （Stephen Senn, 3rd ed., Wiley 2021）的正文驱动重写。

   构成：
     1. 基础分布函数（pnorm/qnorm/pchisq）—— 通用工具
     2. 可复现随机数 mulberry32 —— 通用工具
     3. 线性代数 solve/invert/ols —— 通用工具
     4. Chart 类 —— 通用 SVG 绘图（与主题无关）
     5. 本书专属（随各讲追加）：
        - 第 1 讲：开发阶段的时间与成功概率模型、证据的累积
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

  // pnorm：用不完全 Gamma 函数算，精度约 1e-15（erf 近似只有约 1e-7）
  const pnorm = (z) => {
    const p = gammaP(0.5, z * z / 2);
    return z >= 0 ? 0.5 * (1 + p) : 0.5 * (1 - p);
  };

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
     5. 第 1 章：开发漏斗与时间轴
     ------------------------------------------------------------
     原书第 1 章没有任何数字（1.3 节明说不提供可计算的数据）。
     下面的阶段通过概率与时长都是【教学构造】，只用于演示
     「乘法会把每步的高概率压成整体低概率」这一算术事实。
     ============================================================ */

  const STAGES = [
    "先导化合物 → 候选", "临床前", "I 期", "II 期", "III 期", "注册审评",
  ];
  // 教学构造：默认通过概率与中位时长（年）
  const DEFAULT_P = [0.50, 0.70, 0.60, 0.35, 0.60, 0.85];
  const DEFAULT_DUR = [2.0, 1.5, 1.0, 2.0, 3.0, 1.5];

  /** 累积通过率序列（不含起点 1）。 */
  function cumulativePass(p) {
    const out = [];
    let acc = 1;
    for (const v of p) { acc *= v; out.push(acc); }
    return out;
  }

  /** 几何分布：首次成功的期望与中位数。 */
  function geometric(P) {
    if (P <= 0) return { mean: Infinity, median: Infinity };
    return {
      mean: 1 / P,
      median: Math.ceil(Math.log(0.5) / Math.log(1 - P)),
    };
  }

  /** 在给定失败阶段时已沉没的时间（年）。sunk[i] = 到达第 i 阶段前累计的时长。 */
  function sunkTime(dur) {
    const out = [0];
    for (let i = 1; i < dur.length; i++) out.push(out[i - 1] + dur[i - 1]);
    return out;
  }

  /* ============================================================
     6. 第 2 章：阿巴思诺特检验与贝叶斯示例
     ============================================================ */

  /** 二项系数 C(n,k)。 */
  function binom(n, k) {
    if (k < 0 || k > n) return 0;
    k = Math.min(k, n - k);
    let r = 1;
    for (let i = 0; i < k; i++) r = (r * (n - i)) / (i + 1);
    return r;
  }

  /**
   * 阿巴思诺特式论证：n 年全部男性多于女性的概率。
   * 假定每年独立、p = 0.5。返回 (1/2)^n 与对数（避免下溢）。
   */
  function arbuthnott(n) {
    return { p: Math.pow(0.5, n), log10p: -n * Math.log10(2) };
  }

  /**
   * 符号检验的单侧 p 值：n 年中 k 年（或更多）男性多于女性。
   * 与阿巴思诺特的论证对应：k = n 时 p = (1/2)^n。
   */
  function signTestP(n, k) {
    if (k > n) k = n;
    let tail = 0;
    for (let j = k; j <= n; j++) tail += binom(n, j);
    return tail / Math.pow(2, n);
  }

  /**
   * 贝叶斯定理的 2×2 表：先验 × 似然 → 后验。
   * prior / like 是两个假设各自的先验与在观测证据下的似然。
   */
  function bayes2(prior, like) {
    const joint = [prior[0] * like[0], prior[1] * like[1]];
    const marg = joint[0] + joint[1];
    return {
      joint, marginal: marg,
      posterior: [joint[0] / marg, joint[1] / marg],
    };
  }

  /* ============================================================
     7. 第 3 章：均值回归的模拟与事后分层
     ============================================================ */

  /**
   * 均值回归：从一个二元正态总体抽样，按基线阈值筛选，
   * 比较「全部」与「被选中」两个子集的基线均值与结局均值。
   * rho 是基线与结局的相关系数。
   */
  function regressionToMean(opts) {
    const o = Object.assign({
      n: 20000, muBase: 80, muOut: 80, sdBase: 10, sdOut: 10,
      rho: 0.7, cut: 90, seed: 20261021,
    }, opts);
    const rng = mulberry32(o.seed);
    const rows = [];
    for (let i = 0; i < o.n; i++) {
      const z1 = rnorm(rng);
      const z2 = o.rho * z1 + Math.sqrt(1 - o.rho * o.rho) * rnorm(rng);
      const base = o.muBase + o.sdBase * z1;
      const out = o.muOut + o.sdOut * z2;
      rows.push({ base, out, selected: base >= o.cut });
    }
    const sel = rows.filter((r) => r.selected);
    const mean = (a, k) => a.reduce((s, r) => s + r[k], 0) / a.length;
    return {
      nAll: rows.length, nSel: sel.length,
      allBase: mean(rows, "base"), allOut: mean(rows, "out"),
      selBase: mean(sel, "base"), selOut: mean(sel, "out"),
      rows,
    };
  }

  /** 事后分层：按二值协变量分层后合并治疗效应。 */
  function postStratify(strata) {
    // strata: [{n1, n0, m1, m0, s1, s0}]，m 为组均值，s 为组内 SD
    let num = 0, den = 0, rawNum = 0, rawDen = 0;
    for (const s of strata) {
      const d = s.m1 - s.m0;
      const w = (s.n1 * s.n0) / (s.n1 + s.n0);   // 最优权重（逆方差，等方差时）
      num += w * d; den += w;
      rawNum += (s.n1 + s.n0) * d; rawDen += s.n1 + s.n0;
    }
    return { stratified: num / den, crude: rawNum / rawDen };
  }

  /* ============================================================
     8. 第 4 章：Beta 分布与区间覆盖
     ============================================================ */

  /** 正则化不完全 Beta 函数的连分式（Lentz 算法）。 */
  function betacf(a, b, x) {
    const MAXIT = 200, EPS = 3e-14, FPMIN = 1e-300;
    const qab = a + b, qap = a + 1, qam = a - 1;
    let c = 1;
    let d = 1 - (qab * x) / qap;
    if (Math.abs(d) < FPMIN) d = FPMIN;
    d = 1 / d;
    let h = d;
    for (let m = 1; m <= MAXIT; m++) {
      const m2 = 2 * m;
      let aa = (m * (b - m) * x) / ((qam + m2) * (a + m2));
      d = 1 + aa * d;
      if (Math.abs(d) < FPMIN) d = FPMIN;
      c = 1 + aa / c;
      if (Math.abs(c) < FPMIN) c = FPMIN;
      d = 1 / d;
      h *= d * c;
      aa = (-(a + m) * (qab + m) * x) / ((a + m2) * (qap + m2));
      d = 1 + aa * d;
      if (Math.abs(d) < FPMIN) d = FPMIN;
      c = 1 + aa / c;
      if (Math.abs(c) < FPMIN) c = FPMIN;
      d = 1 / d;
      const del = d * c;
      h *= del;
      if (Math.abs(del - 1) < EPS) break;
    }
    return h;
  }

  /** 正则化不完全 Beta 函数 I_x(a, b)。 */
  function ibeta(a, b, x) {
    if (x <= 0) return 0;
    if (x >= 1) return 1;
    const bt = Math.exp(
      lgamma(a + b) - lgamma(a) - lgamma(b) + a * Math.log(x) + b * Math.log(1 - x)
    );
    if (x < (a + 1) / (a + b + 2)) return (bt * betacf(a, b, x)) / a;
    return 1 - (bt * betacf(b, a, 1 - x)) / b;
  }

  /** Beta(a, b) 的分位数，二分法。 */
  function qbeta(p, a, b) {
    let lo = 0, hi = 1;
    for (let i = 0; i < 120; i++) {
      const mid = (lo + hi) / 2;
      if (ibeta(a, b, mid) < p) lo = mid; else hi = mid;
    }
    return (lo + hi) / 2;
  }

  /**
   * Beta-二项共轭更新：先验 Beta(a, b)，观察到 n 次中 k 次成功。
   * 返回后验参数、后验均值与 95% 可信区间。
   */
  function betaBinom(a, b, k, n) {
    const A = a + k, B = b + (n - k);
    return {
      a: A, b: B,
      mean: A / (A + B),
      lo: qbeta(0.025, A, B),
      hi: qbeta(0.975, A, B),
      priorMean: a / (a + b),
      priorLo: qbeta(0.025, a, b),
      priorHi: qbeta(0.975, a, b),
    };
  }

  /** t 分布的 CDF：P(T <= t)，df 自由度。 */
  function pt(t, df) {
    const x = df / (df + t * t);
    const tail = 0.5 * ibeta(df / 2, 0.5, x);
    return t > 0 ? 1 - tail : tail;
  }

  /** t 分布的分位数，二分法。 */
  function qt(p, df) {
    if (p === 0.5) return 0;
    const upper = p > 0.5;
    const target = upper ? p : 1 - p;
    let lo = 0, hi = 60;
    for (let i = 0; i < 120; i++) {
      const mid = (lo + hi) / 2;
      if (pt(mid, df) < target) lo = mid; else hi = mid;
    }
    const q = (lo + hi) / 2;
    return upper ? q : -q;
  }

  /**
   * 置信区间的覆盖模拟：从 N(mu, sigma^2) 重复抽样，每次用样本 SD
   * 与 t 临界值算 95% CI，统计覆盖 mu 的比例。
   * 用 t 而非 z，是为了让区间的宽度随样本变化——这正是「每次抽样
   * 得到一个区间」的真实样子。
   */
  function ciCoverage(opts) {
    const o = Object.assign({
      mu: 0, sigma: 1, n: 25, level: 0.95, reps: 2000, seed: 424242,
    }, opts);
    const rng = mulberry32(o.seed);
    const df = o.n - 1;
    const crit = qt(1 - (1 - o.level) / 2, df);
    let covered = 0;
    const sample = [];
    for (let r = 0; r < o.reps; r++) {
      const xs = [];
      let s = 0;
      for (let i = 0; i < o.n; i++) {
        const v = o.mu + o.sigma * rnorm(rng);
        xs.push(v); s += v;
      }
      const xbar = s / o.n;
      let ss = 0;
      for (let i = 0; i < o.n; i++) ss += (xs[i] - xbar) * (xs[i] - xbar);
      const sd = Math.sqrt(ss / df);
      const se = sd / Math.sqrt(o.n);
      const lo = xbar - crit * se, hi = xbar + crit * se;
      const ok = lo <= o.mu && o.mu <= hi;
      if (ok) covered++;
      if (r < 100) sample.push({ xbar, lo, hi, ok });
    }
    return { covered, reps: o.reps, rate: covered / o.reps, sample, crit, df };
  }

  /* ============================================================
     9. 第 5 章：样本量、检验效能与试验时间线
     ============================================================ */

  /**
   * 两组平行、等方差、双侧检验的检验效能（正态近似）。
   * n 为每组人数，delta 为组间差，sigma 为组内 SD。
   */
  function powerTwoSample(n, delta, sigma, alpha) {
    const za = qnorm(1 - alpha / 2);
    const ncp = (Math.abs(delta) / (sigma * Math.sqrt(2 / n)));
    return pnorm(ncp - za) + pnorm(-ncp - za);
  }

  /** 达到指定效能所需的每组样本量（正态近似，迭代）。 */
  function sampleSizeTwoSample(delta, sigma, alpha, power) {
    const za = qnorm(1 - alpha / 2);
    const zb = qnorm(power);
    return Math.ceil((2 * Math.pow((za + zb) * sigma / Math.abs(delta), 2)));
  }

  /**
   * 试验时间线模型（第 5 章示例 5.2 的教学版本）。
   *
   * 假设：
   *   - 临床相关差异与治疗时长成正比（时长减半 → 差异减半）；
   *   - 样本量与差异的平方成反比（n ∝ 1/delta^2）；
   *   - 入组速率 = 中心数 × 每中心每月入组人数；
   *   - 总时长 = 入组时长 + 治疗时长 + 收尾（分析）时间。
   *
   * 返回各阶段月数与总月数。
   */
  function trialTimeline(opts) {
    const o = Object.assign({
      refDuration: 2.0,     // 参考治疗时长（年）
      refN: 400,            // 参考时长下的总样本量（两组之和）
      duration: 2.0,        // 当前治疗时长（年）
      centres: 20,          // 中心数
      perCentrePerMonth: 0.4, // 每中心每月入组人数
      wrapUp: 3,            // 收尾月数
    }, opts);
    const n = Math.round(o.refN * Math.pow(o.refDuration / o.duration, 2));
    const rate = o.centres * o.perCentrePerMonth;   // 人/月
    const recruit = n / rate;
    const treat = o.duration * 12;
    return {
      n, rate, recruitMonths: recruit, treatMonths: treat, wrapUp: o.wrapUp,
      totalMonths: recruit + treat + o.wrapUp,
      totalYears: (recruit + treat + o.wrapUp) / 12,
      deltaRatio: o.duration / o.refDuration,
    };
  }

  /* ============================================================
     10. 第 6 章：治疗分配
     ============================================================ */

  /** 二项系数（整数值，n 较大时可能超出安全整数，仅用于小 n） */
  function binomCoeff(n, k) {
    if (k < 0 || k > n) return 0;
    k = Math.min(k, n - k);
    let r = 1;
    for (let i = 0; i < k; i++) r = (r * (n - i)) / (i + 1);
    return r;
  }

  /**
   * 表 6.2：完全随机化、n 例、两组的分配表。
   * 每组至少 1 人；个体方差取 1，故方差 = 1/k + 1/(n-k)。
   */
  function splitTable(n) {
    const total = Math.pow(2, n) - 2;
    const rows = [];
    let expected = 0;
    for (let k = 1; k < n; k++) {
      const p = binomCoeff(n, k) / total;
      const v = 1 / k + 1 / (n - k);
      rows.push({ k, split: k + ":" + (n - k), prob: p, variance: v, product: p * v });
      expected += p * v;
    }
    return { n, total, rows, expectedVariance: expected, minVariance: 4 / n };
  }

  /**
   * 图 6.1：完全平衡试验方差为 1 时，随机化试验的期望方差。
   * E[A2] = 1 + 1/(2n-4)，n 为每组人数。
   */
  function expectedEfficiencyLoss(n) {
    return 1 + 1 / (2 * n - 4);
  }

  /** 图 6.2：三种平衡方案的可能分配数 */
  function allocationCounts(n) {
    return {
      n,
      randomised: binomCoeff(2 * n, n),   // 全部等人数方案
      blockTwo: Math.pow(2, n),           // 区组大小为 2
      purposive: 2,                       // ABAB… 或 BABA…
    };
  }

  /**
   * 图 6.4：对称截断设计的方差（附录 6.A.2，大样本近似）。
   * r 为中间可随机化患者的比例；a = Phi^{-1}((1+r)/2)。
   * E[A2] = 1/(1 - 4*phi(a)^2)，a -> 0 时等于 pi/(pi-2) ≈ 2.7519。
   */
  function cutOffVariance(r) {
    if (r >= 1) return 1;
    if (r <= 0) return Math.PI / (Math.PI - 2);
    const a = qnorm((1 + r) / 2);
    const phi = Math.exp(-0.5 * a * a) / Math.sqrt(2 * Math.PI);
    return 1 / (1 - 4 * phi * phi);
  }

  /** 表 6.5：被分到劣效治疗的患者数（以 n 为单位） */
  function inferiorAllocations() {
    return {
      R1: { Ssuperior: 1, Esuperior: 1 },
      R2: { Ssuperior: 1, Esuperior: 3 },
      D:  { Ssuperior: 2.75, Esuperior: 2.75 },
    };
  }

  /** 「追随胜者」：长期被分到 A 的比例（式 6.A.13） */
  function playTheWinnerProportion(thetaA, thetaB) {
    return (1 - thetaB) / (2 - thetaA - thetaB);
  }

  /**
   * 「追随胜者」模拟。首例随机，此后成功继续、失败换药。
   * 返回每例的治疗与结局，以及分段统计。
   */
  function playTheWinner(opts) {
    const o = Object.assign({ thetaA: 0.8, thetaB: 0.4, n: 4000, seed: 20211006 }, opts);
    const rng = mulberry32(o.seed);
    let cur = rng() < 0.5 ? "A" : "B";
    const trt = [], succ = [];
    let switches = 0;
    for (let i = 0; i < o.n; i++) {
      trt.push(cur);
      const p = cur === "A" ? o.thetaA : o.thetaB;
      const ok = rng() < p;
      succ.push(ok);
      if (!ok) { cur = cur === "A" ? "B" : "A"; switches++; }
    }
    let nA = 0, nSucc = 0;
    for (let i = 0; i < o.n; i++) { if (trt[i] === "A") nA++; if (succ[i]) nSucc++; }
    const tail = Math.max(1, Math.floor(o.n / 10));
    let nAtail = 0;
    for (let i = o.n - tail; i < o.n; i++) if (trt[i] === "A") nAtail++;

    // 累积「分到 A 的比例」轨迹：用来显示它很快就收敛到长期值
    const running = [];
    let cumA = 0;
    const step = Math.max(1, Math.floor(o.n / 200));
    for (let i = 0; i < o.n; i++) {
      if (trt[i] === "A") cumA++;
      if ((i + 1) % step === 0) running.push([i + 1, cumA / (i + 1)]);
    }
    // 同时给出「累积成功率」轨迹，与等人数随机化的期望值对照
    const runningSucc = [];
    let cumS = 0;
    for (let i = 0; i < o.n; i++) {
      if (succ[i]) cumS++;
      if ((i + 1) % step === 0) runningSucc.push([i + 1, cumS / (i + 1)]);
    }

    return {
      n: o.n, trt, succ, switches,
      propA: nA / o.n,
      successRate: nSucc / o.n,
      tailPropA: nAtail / tail,
      running, runningSucc,
      theoryPropA: playTheWinnerProportion(o.thetaA, o.thetaB),
      theorySuccess: (o.thetaA + o.thetaB) / 2 +
        Math.pow(o.thetaA - o.thetaB, 2) / (2 * (2 - o.thetaA - o.thetaB)),
    };
  }

  /** 最小化法打分：给定 2x2 边际表，返回四类患者的得分 */
  function minimizationScores(cells) {
    // cells: { MS, MN, FS, FN } 为 { beta, plac } 计数
    const out = [];
    for (const tp of ["MS", "MN", "FS", "FN"]) {
      const c = cells[tp];
      const d = c.beta - c.plac;
      out.push({ type: tp, beta: c.beta, plac: c.plac, diff: d,
                 assign: d > 0 ? "placebo" : d < 0 ? "verum" : "tie" });
    }
    return out;
  }

  /** 整群随机：式 (6.1) 与 (6.3) 的方差，及设计效应 */
  function clusterVariance(opts) {
    const o = Object.assign({ n: 10, k: 12, sigma2: 1, gamma2: 0.05 }, opts);
    const parallel = o.sigma2 / (o.n * o.k);
    const cluster = 2 * o.gamma2 / o.k + o.sigma2 / (o.n * o.k);
    return {
      parallel, cluster, ratio: cluster / parallel,
      designEffect: 1 + 2 * o.n * o.gamma2 / o.sigma2,
      n: o.n, k: o.k,
    };
  }

  /* ============================================================
     11. 第 7 章：基线与协变量信息
     ============================================================ */

  /** 表 7.1 的 2x2 交叉分类：a 为高 PEF 层的安慰剂人数，共 160 人 */
  function baselineTable(a) {
    const aa = Math.max(0, Math.min(80, a));
    return {
      a: aa,
      cells: [
        { stratum: "high", placebo: aa, verum: 80 - aa },
        { stratum: "low", placebo: 80 - aa, verum: aa },
      ],
      total: 160,
    };
  }

  /** 7.1 节：二分类协变量的 ANCOVA 与分层，自由度 4n-3 与 4n-4 */
  function binaryCovariateDf(n) {
    return { n, total: 4 * n, ancovaDf: 4 * n - 3, stratDf: 4 * n - 4 };
  }

  /**
   * 图 7.4：三种估计量的方差（sigma_X = sigma_Y = 1 时的倍数）
   * var(raw)    = q
   * var(change) = q (2 - 2 rho)
   * var(ancova) = q (1 - rho^2)
   */
  function estimatorVariance(rho) {
    return { raw: 1, change: 2 - 2 * rho, ancova: 1 - rho * rho, rho };
  }

  /**
   * 7.2.1 节：基线均衡检验刚不显著时，无效治疗被判显著的条件概率
   * d 取在基线检验的临界值 1.96 se_X 上。
   * 结局差 ~ N(rho d, se_Y sqrt(1-rho^2))，检验用无条件 se_Y（= se_X 当同方差）。
   */
  function conditionalTypeI(rho, alpha = 0.05) {
    const zc = qnorm(1 - alpha / 2);
    const mu = zc * rho;
    const sd = Math.sqrt(Math.max(1e-12, 1 - rho * rho));
    return {
      rho, alpha,
      d: zc,                       // 以 se_X 为单位
      prob: pnorm((mu - zc) / sd) + 1 - pnorm((mu + zc) / sd),
    };
  }

  /**
   * 7.2.12 节：式 (7.A.1) 的估计量 tau(b) = (Ybar_v - Ybar_p) - b (Xbar_v - Xbar_p)
   * 返回式 (7.A.2) 的协方差与式 (7.A.3) 的方差（以 q = 1/nv + 1/np 为因子）
   */
  function tauVariance(opts) {
    const o = Object.assign({ b: 0, sdX: 1, sdY: 1, rho: 0.7, nv: 40, np: 40 }, opts);
    const q = 1 / o.nv + 1 / o.np;
    const sxy = o.rho * o.sdX * o.sdY;
    const beta = sxy / (o.sdX * o.sdX);
    return {
      q, beta, b: o.b,
      cov: q * (sxy - o.b * o.sdX * o.sdX),
      variance: q * (o.sdY * o.sdY + o.b * o.b * o.sdX * o.sdX - 2 * o.b * sxy),
    };
  }

  /**
   * 式 (7.A.7) 的惩罚因子 F = 总平方和 / 组内平方和
   * 给两组基线，返回 F；完全平衡时 F = 1。
   */
  function ancovaPenalty(xv, xp) {
    const all = xv.concat(xp);
    const n = all.length;
    const gm = all.reduce((s, v) => s + v, 0) / n;
    let tot = 0;
    for (const v of all) tot += (v - gm) * (v - gm);
    let within = 0;
    for (const arr of [xv, xp]) {
      const m = arr.reduce((s, v) => s + v, 0) / arr.length;
      for (const v of arr) within += (v - m) * (v - m);
    }
    return { F: within > 0 ? tot / within : 1, total: tot, within };
  }

  /**
   * 图 7.2 / 7.3 的模拟：reps 次试验的未调整与 ANCOVA 置信区间。
   * 返回 [{ bd, rawLo, rawHi, ancLo, ancHi }]，bd 为基线差（标准化单位）。
   */
  function ciSimulation(opts) {
    const o = Object.assign({
      reps: 200, nArm: 80, tau: 300, sd: 500, rho: 0.6, seed: 20210708,
    }, opts);
    const rng = mulberry32(o.seed);
    const out = [];
    for (let i = 0; i < o.reps; i++) {
      const xv = [], xp = [], yv = [], yp = [];
      for (let j = 0; j < o.nArm; j++) {
        const a = rnorm(rng), b = rnorm(rng);
        xv.push(a); xp.push(b);
        yv.push(o.tau + o.sd * (o.rho * a + Math.sqrt(1 - o.rho * o.rho) * rnorm(rng)));
        yp.push(o.sd * (o.rho * b + Math.sqrt(1 - o.rho * o.rho) * rnorm(rng)));
      }
      const mean = (v) => v.reduce((s, q) => s + q, 0) / v.length;
      const varr = (v) => { const m = mean(v); return v.reduce((s, q) => s + (q - m) * (q - m), 0) / (v.length - 1); };
      const d = mean(yv) - mean(yp);
      const se = Math.sqrt(varr(yv) / o.nArm + varr(yp) / o.nArm);
      // ANCOVA：把基线放进回归（用 ols 拟合 y ~ 1 + g + x）
      const y = yv.concat(yp), x = xv.concat(xp), g = [];
      for (let j = 0; j < o.nArm; j++) g.push(1);
      for (let j = 0; j < o.nArm; j++) g.push(0);
      const X = y.map((_, j) => [1, g[j], x[j]]);
      const fit = ols(y, X);
      const seAnc = fit ? fit.se[1] : NaN;
      const estAnc = fit ? fit.beta[1] : NaN;
      out.push({
        bd: mean(xv) - mean(xp),
        rawEst: d, rawLo: d - 1.96 * se, rawHi: d + 1.96 * se,
        ancEst: estAnc, ancLo: estAnc - 1.96 * seAnc, ancHi: estAnc + 1.96 * seAnc,
      });
    }
    return out;
  }

  /**
   * 6a 的 Lord 悖论构造：两组真基线差 gap，结局 = 真基线 + 噪声。
   * 返回变化分值与 ANCOVA 的估计。
   */
  function lordParadox(opts) {
    const o = Object.assign({
      n: 200, baseA: 105, baseP: 95, sdT: 8, sdU: 4, sdE: 4, seed: 20210710,
    }, opts);
    const rng = mulberry32(o.seed);
    const TA = [], TP = [], XA = [], XP = [], YA = [], YP = [];
    for (let i = 0; i < o.n; i++) {
      const ta = o.baseA + o.sdT * rnorm(rng);
      const tp = o.baseP + o.sdT * rnorm(rng);
      TA.push(ta); TP.push(tp);
      XA.push(ta + o.sdU * rnorm(rng));
      XP.push(tp + o.sdU * rnorm(rng));
      YA.push(ta + o.sdE * rnorm(rng));
      YP.push(tp + o.sdE * rnorm(rng));
    }
    const mean = (v) => v.reduce((s, q) => s + q, 0) / v.length;
    const chgA = YA.map((v, i) => v - XA[i]);
    const chgP = YP.map((v, i) => v - XP[i]);
    const y = YA.concat(YP), x = XA.concat(XP), g = [];
    for (let i = 0; i < o.n; i++) g.push(1);
    for (let i = 0; i < o.n; i++) g.push(0);
    const fit = ols(y, y.map((_, i) => [1, g[i], x[i]]));
    return {
      changeDiff: mean(chgA) - mean(chgP),
      ancovaDiff: fit ? fit.beta[1] : NaN,
      ancovaSlope: fit ? fit.beta[2] : NaN,
      baselineDiff: mean(XA) - mean(XP),
      outcomeDiff: mean(YA) - mean(YP),
    };
  }

  /**
   * 6b 的 3:1 / 1:3 分层设计：分层估计 vs 粗变化分值。
   * 层 1：DBP 95，300 安慰剂 + 100 活性；层 2：DBP 100，100 安慰剂 + 300 活性。
   * 两层的自然变化由 chg1 / chg2 给出（教学构造）。
   */
  function lordStratified(opts) {
    const o = Object.assign({ chg1: 2, chg2: -2 }, opts);
    const s1p = 95 + o.chg1, s1v = 95 + o.chg1;
    const s2p = 100 + o.chg2, s2v = 100 + o.chg2;
    const strat = ((s1v - s1p) + (s2v - s2p)) / 2;
    // 粗变化分值：把全部 400 对 400 混在一起
    const crudeVerum = (100 * (s1v - 95) + 300 * (s2v - 100)) / 400;
    const crudePlacebo = (300 * (s1p - 95) + 100 * (s2p - 100)) / 400;
    return { strat, crude: crudeVerum - crudePlacebo };
  }

  /** 图 7.4：三种估计量的方差曲线，横轴 rho 从 0 到 1 */
  function varianceCurves(steps = 41) {
    const out = [];
    for (let i = 0; i < steps; i++) {
      const r = i / (steps - 1);
      out.push({ rho: r, raw: 1, change: 2 - 2 * r, ancova: 1 - r * r });
    }
    return out;
  }

  /**
   * 图 7.1 的数字化散点（从原书图上量得，±20 ml）。
   * 用于演示「同一批数据的三个答案」。
   */
  const FIG71 = {
    placebo: [
      [2137, 2208], [2250, 2451], [2301, 2230], [2310, 2295], [2343, 2336],
      [2345, 2417], [2368, 2500], [2393, 2244], [2620, 2331], [2667, 2688],
      [2685, 2798], [2773, 2688], [2890, 2554], [2912, 2957],
    ],
    verum: [
      [1597, 2262], [1619, 2100], [1691, 2076], [1730, 2220], [1810, 2365],
      [1895, 2518], [1902, 2178], [1925, 2449], [1943, 2289], [1944, 2220],
      [1981, 2336], [2019, 2711], [2030, 2552], [2080, 2641], [2122, 2409],
    ],
  };

  /**
   * 沿回归线滑动治疗组：基线加 delta，结局加 beta0 * delta。
   * 这样数据仍落在同一条线上，ANCOVA 估计不变，原始结局与变化分值朝相反方向走。
   */
  function fig71Slide(delta) {
    const P = FIG71.placebo, V0 = FIG71.verum;
    const y0 = [], x0 = [], g0 = [];
    for (const p of P) { y0.push(p[1]); x0.push(p[0]); g0.push(0); }
    for (const p of V0) { y0.push(p[1]); x0.push(p[0]); g0.push(1); }
    const fit0 = ols(y0, y0.map((_, i) => [1, g0[i], x0[i]]));
    const beta0 = fit0 ? fit0.beta[2] : 0;
    const V = V0.map((p) => [p[0] + delta, p[1] + beta0 * delta]);
    const mean = (a, k) => a.reduce((s, p) => s + p[k], 0) / a.length;
    const y = [], x = [], g = [];
    for (const p of P) { y.push(p[1]); x.push(p[0]); g.push(0); }
    for (const p of V) { y.push(p[1]); x.push(p[0]); g.push(1); }
    const fit = ols(y, y.map((_, i) => [1, g[i], x[i]]));
    const raw = mean(V, 1) - mean(P, 1);
    const change = (mean(V, 1) - mean(V, 0)) - (mean(P, 1) - mean(P, 0));
    const anc = fit ? fit.beta[1] : NaN;
    const slope = fit ? fit.beta[2] : NaN;
    const bd = mean(V, 0) - mean(P, 0);
    const gm = (mean(P, 0) * P.length + mean(V, 0) * V.length) / (P.length + V.length);
    return {
      delta, beta0, raw, change, ancova: anc, slope, baselineDiff: bd,
      grandMean: gm,
      placeboLine: [[1400, fit.beta[0] + slope * 1400], [3100, fit.beta[0] + slope * 3100]],
      verumLine: [[1400, fit.beta[0] + anc + slope * 1400], [3100, fit.beta[0] + anc + slope * 3100]],
      points: { placebo: P, verum: V },
      atMean: { placebo: fit.beta[0] + slope * gm, verum: fit.beta[0] + anc + slope * gm },
    };
  }

  /**
   * 图 7.1 的三种估计：原始结局、变化分值、ANCOVA。
   * shift 用于演示「把治疗组的基线整体平移」时三个答案怎么变。
   */
  function fig71Estimates(shift = 0) {
    const P = FIG71.placebo, V = FIG71.verum.map((p) => [p[0] + shift, p[1]]);
    const mean = (a, k) => a.reduce((s, p) => s + p[k], 0) / a.length;
    const y = [], x = [], g = [];
    for (const p of P) { y.push(p[1]); x.push(p[0]); g.push(0); }
    for (const p of V) { y.push(p[1]); x.push(p[0]); g.push(1); }
    const fit = ols(y, y.map((_, i) => [1, g[i], x[i]]));
    const raw = mean(V, 1) - mean(P, 1);
    const change = (mean(V, 1) - mean(V, 0)) - (mean(P, 1) - mean(P, 0));
    const anc = fit ? fit.beta[1] : NaN;
    const slope = fit ? fit.beta[2] : NaN;
    const baselineDiff = mean(V, 0) - mean(P, 0);
    return {
      shift, raw, change, ancova: anc, slope, baselineDiff,
      // 偏差分解：raw = anc + slope * dX；change = anc + (slope-1) * dX
      rawBias: slope * baselineDiff,
      changeBias: (slope - 1) * baselineDiff,
      points: { placebo: P, verum: V },
      grandMean: (mean(P, 0) * P.length + mean(V, 0) * V.length) / (P.length + V.length),
    };
  }
  function lateBaseline(opts) {
    const o = Object.assign({ base: 2.0, effect: 0.4, decay: 6, t: 3, drop: 0.3 }, opts);
    const eff = o.effect * Math.exp(-o.t / o.decay);
    const baseP = o.base, baseV = o.base + eff;
    return {
      baseP, baseV,
      afterP: baseP * (1 - o.drop), afterV: baseV * (1 - o.drop),
      dropP: baseP * o.drop, dropV: baseV * o.drop,
      pctP: o.drop, pctV: o.drop,
    };
  }

  /* ============================================================
     12. 第 8 章：治疗效应的度量
     ------------------------------------------------------------
     原书除表 8.1 外没有给数据；本章所有曲线都按书中公式重算，
     模拟部分一律标「教学构造」。
     ============================================================ */

  const dnorm = (z) => Math.exp(-z * z / 2) / Math.sqrt(2 * Math.PI);

  /** 表 8.1：同一治疗在原始尺度与对数尺度上的差 */
  function additivityTable(base = [1000, 1500, 2000], pct = 0.15) {
    return base.map((b) => {
      const a = b * (1 + pct);
      return {
        counterfactual: b, actual: a, diff: a - b,
        logC: Math.log(b), logA: Math.log(a), logDiff: Math.log(a) - Math.log(b),
        log10Diff: Math.log(a) / Math.LN10 - Math.log(b) / Math.LN10,
      };
    });
  }

  /** 图 8.1：logit 尺度上效应为 tau 时的概率差与比例差 */
  function logitCurve(tau = 1, steps = 401) {
    const out = [];
    for (let i = 0; i < steps; i++) {
      const p0 = 0.0005 + (0.999 - 0.0005) * i / (steps - 1);
      const p1 = 1 / (1 + Math.exp(-(Math.log(p0 / (1 - p0)) + tau)));
      out.push({ p0, p1, diff: p1 - p0, rel: (p1 - p0) / p0 });
    }
    return out;
  }

  function logitMax(tau = 1) {
    let best = null;
    for (const r of logitCurve(tau, 4001)) if (!best || r.diff > best.diff) best = r;
    return best;
  }

  function logitAt(tau, p0) {
    const p1 = 1 / (1 + Math.exp(-(Math.log(p0 / (1 - p0)) + tau)));
    return { p0, p1, diff: p1 - p0, rel: (p1 - p0) / p0 };
  }

  /** 图 8.2：n 次测定下「表观」达到 15% 支气管扩张的患者比例 */
  function bronchProportion(n, mu, st, sw) {
    const m = mu === undefined ? Math.log(1.18) : mu;
    const s = st === undefined ? 0.05 : st;
    const w = sw === undefined ? 0.18 : sw;
    return 1 - pnorm((Math.log(1.15) - m) / Math.sqrt(s * s + w * w / n));
  }

  function bronchCurve(nMax = 20, mu, st, sw) {
    const out = [];
    for (let n = 1; n <= nMax; n++) out.push({ n, p: bronchProportion(n, mu, st, sw) });
    return out;
  }

  /** 图 8.3：以 c 为切点的二分类相对原度量的 Pitman 效率 */
  function pitmanAre(c) {
    const pc = pnorm(c);
    return dnorm(c) * dnorm(c) / (pc * (1 - pc));
  }

  function pitmanCurve(cMax = 3.2, steps = 161) {
    const out = [];
    for (let i = 0; i < steps; i++) {
      const c = -cMax + 2 * cMax * i / (steps - 1);
      out.push({ c, are: pitmanAre(c), mult: 1 / pitmanAre(c) });
    }
    return out;
  }

  /** 图 8.4 / 8.5：高血压的应答定义（降 10% 或 从 ≥95 降到 ≤90） */
  function bpEdge(base) { return base >= 95 ? Math.max(0.9 * base, 90) : 0.9 * base; }
  function bpResponds(base, out) { return out <= bpEdge(base); }

  function bpResponseProb(x, muY, sdY, rho, muX) {
    const mY = muY === undefined ? 85 : muY;
    const sY = sdY === undefined ? 10 : sdY;
    const r = rho === undefined ? 0.7 : rho;
    const mX = muX === undefined ? 100 : muX;
    const m = mY + r * (x - mX);
    return pnorm((bpEdge(x) - m) / (sY * Math.sqrt(1 - r * r)));
  }

  /** 8.2.5：四种汇总测量在 Y0..Y4 上的权重 */
  const SUMMARY_WEIGHTS = {
    b1: [-0.2, -0.1, 0, 0.1, 0.2],     // 含基线的斜率，与 OLS 斜率相同
    b2: [0, -0.1, 0, 0.1, 0.2],        // 不含基线
    b3: [0, -0.4, 0, 0.4, 0.8],        // 年化速率
    b4: [0, 0.25, 0.25, 0.25, 0.25],   // 全程均值
  };

  /** 8.2.6：三次等间距测量的最优线性组合 */
  function optimalCombo(r1 = 0.8, r2 = 0.4) {
    const S = [[1, r1, r2], [r1, 1, r1], [r2, r1, 1]];
    const w = solve(S, [1, 1, 1]);
    const sum = w[0] + w[1] + w[2];
    const wn = w.map((v) => v / sum);
    const quad = (v) => v[0] * (v[0] + r1 * v[1] + r2 * v[2]) +
      v[1] * (r1 * v[0] + v[1] + r1 * v[2]) +
      v[2] * (r2 * v[0] + r1 * v[1] + v[2]);
    const vn = quad([1 / 3, 1 / 3, 1 / 3]);
    const vo = quad(wn);
    return { weights: wn, naive: vn, optimal: vo, ratio: vn / vo };
  }

  /** 8.2.9：给定基线风险与比值比，算风险差与 NNT */
  function nntRisk(p0, oddsRatio) {
    const p1 = oddsRatio * p0 / (1 - p0 + oddsRatio * p0);
    return { p0, p1, rd: p1 - p0, nnt: 1 / (p1 - p0) };
  }

  /** 8.2.10：两个等方差正态分布的重叠概率 */
  function overlapProb(delta, sigma) { return pnorm(delta / (sigma * Math.SQRT2)); }

  /** 图 8.9：反事实试验与平行组试验 */
  function counterfactualTrial(opts = {}) {
    const o = Object.assign(
      { n: 24, delta: 0.20, sd: 0.28, mean: 2.30, seed: 20210806 }, opts);
    const rng = mulberry32(o.seed);
    const pts = [];
    for (let i = 0; i < o.n; i++) {
      const plac = o.mean + o.sd * rnorm(rng);
      pts.push({ i: i + 1, plac, act: plac + o.delta });
    }
    const arm = pts.map(() => (rng() < 0.5 ? 0 : 1));
    if (!arm.includes(1)) arm[0] = 1;
    if (!arm.includes(0)) arm[1] = 0;
    pts.forEach((p, i) => { p.arm = arm[i]; p.obs = arm[i] ? p.act : p.plac; });
    return {
      pts, delta: o.delta, sd: o.sd,
      overlap: pnorm(-o.delta / (o.sd * Math.SQRT2)),
      nActive: arm.filter((a) => a === 1).length,
      nPlacebo: arm.filter((a) => a === 0).length,
    };
  }

  /** 按阈值把平行组试验里的人分成「应答」与「非应答」 */
  function responderSplit(pts, thr) {
    const p = pts.filter((q) => q.arm === 0), a = pts.filter((q) => q.arm === 1);
    const rp = p.filter((q) => q.obs > thr).length / Math.max(1, p.length);
    const ra = a.filter((q) => q.obs > thr).length / Math.max(1, a.length);
    return {
      placebo: rp, active: ra, diff: ra - rp,
      nnt: ra > rp ? 1 / (ra - rp) : Infinity,
    };
  }

  /* ============================================================
     13. 第 9 章：人口学亚组
     ------------------------------------------------------------
     原书表 9.1、9.2 是唯一的真实数据；其余曲线按附录公式重算。
     ============================================================ */

  /* 表 9.1：按治疗与疾病严重程度给出的存活与死亡人数 */
  const TABLE91 = {
    strata: ["中度", "重度"],
    A: { surv: [30, 180], tot: [60, 600] },
    B: { surv: [240, 12], tot: [600, 60] },
  };

  /** 表 9.1 各层与合计的存活率 */
  function table91Rates() {
    const t = TABLE91;
    const out = {};
    for (const tr of ["A", "B"]) {
      out[tr] = {
        moderate: t[tr].surv[0] / t[tr].tot[0],
        severe: t[tr].surv[1] / t[tr].tot[1],
        both: (t[tr].surv[0] + t[tr].surv[1]) / (t[tr].tot[0] + t[tr].tot[1]),
      };
    }
    return out;
  }

  /** 把层间分配当作旋钮：A 落在中度层的比例 = 0.5 - c/2，B = 0.5 + c/2 */
  function simpsonSweep(cMax = 1, steps = 101) {
    const r = table91Rates();
    const pts = [];
    for (let i = 0; i <= steps; i++) {
      const c = (cMax * i) / steps;
      const pA = 0.5 - c / 2, pB = 0.5 + c / 2;
      const sA = pA * r.A.moderate + (1 - pA) * r.A.severe;
      const sB = pB * r.B.moderate + (1 - pB) * r.B.severe;
      pts.push({ c, sA, sB, diff: sA - sB });
    }
    return pts;
  }

  /** 9.A.1：a(f) = max(1/f, 1/(1-f))，返回相对招募时间 */
  function recruitFactor(f) { return Math.max(1 / f, 1 / (1 - f)); }
  function recruitCurve(steps = 199) {
    const pts = [];
    for (let i = 1; i < steps; i++) {
      const f = i / steps;
      const a = recruitFactor(f);
      pts.push({ f, type2: a / 2, type3: a });
    }
    return pts;
  }

  /** 9.A.3：MSE 随人口学比例（默认 tau_f = 1，delta = tau_f/2，80% 效能） */
  function mseCurve(delta = 0.5, steps = 199) {
    const zsum = qnorm(0.975) + qnorm(0.8);
    const gamma = 1 / zsum;
    const pts = [];
    for (let i = 2; i < steps; i++) {
      const f = i / steps;
      pts.push({
        f,
        pooled: (1 - f) * (1 - f) * delta * delta + gamma * gamma,
        separate: (gamma * gamma) / f,
      });
    }
    return pts;
  }

  /** 9.A.4：给定 n（每治疗组中任一性别的患者数），最优权重与三个 MSE */
  function optimalWeight(n, f = 0.3, theta = 0.5) {
    const k = 2 / n;
    const del2 = theta * theta;
    const w = (f * k + f * del2 * (1 - f)) / (k + f * del2 * (1 - f));
    const mseP = (1 - f) * (1 - f) * del2 + k;
    const mseF = k / f;
    const mseW = (1 - w) * (1 - w) * del2 + k * (w * w / f + (1 - w) * (1 - w) / (1 - f));
    return { w, mseP, mseF, mseW };
  }
  function optimalCurve(nMax = 200, f = 0.3, theta = 0.5, steps = 100) {
    const pts = [];
    for (let i = 1; i <= steps; i++) {
      const n = Math.round((nMax * i) / steps);
      const o = optimalWeight(n, f, theta);
      pts.push({ n, ...o });
    }
    return pts;
  }

  /** 9.A.5：总体 P 给定后，两个亚组的 P 值随亚组 1 比例的变化 */
  function subgroupP(f, pTotal) {
    const zt = qnorm(1 - pTotal / 2);
    const p1 = 2 * (1 - pnorm(Math.sqrt(f) * zt));
    const p2 = 2 * (1 - pnorm(Math.sqrt(1 - f) * zt));
    return { p1, p2, max: Math.max(p1, p2) };
  }
  function subgroupPCurve(pTotal = 0.01, steps = 199) {
    const pts = [];
    for (let i = 1; i < steps; i++) {
      const f = i / steps;
      const s = subgroupP(f, pTotal);
      pts.push({ f, p1: s.p1, p2: s.p2, max: s.max });
    }
    return pts;
  }
  /** 两个亚组同时达到 0.05 所需的总体 P */
  function subgroupThreshold(f) {
    const zt = qnorm(0.975) / Math.sqrt(f);
    return 2 * (1 - pnorm(zt));
  }

  /** 9.A.2：没有定性交互作用时，delta <= max(tau_f, tau_m) */
  function qualitativeBound(tf, tm) {
    return { delta: Math.abs(tf - tm), bound: Math.max(tf, tm), qualitative: (tf > 0) !== (tm > 0) };
  }

  /** 四种「充分代表」在给定 f 下所需的总样本量（相对常规试验）
   *  IV 型的交互对比方差是主效应的 1/[f(1-f)] 倍，故总人数乘 1/[d^2 f(1-f)]。 */
  function representationTypes(f, d = 0.5) {
    return {
      I: 1,
      II: 1,
      III: 2,
      IV: 1 / (d * d * f * (1 - f)),
    };
  }

  /* ============================================================
     14. 第 10 章：多重性
     ------------------------------------------------------------
     表 10.2 / 10.3 与图 10.1-10.5 的公式全部按附录重算。
     ============================================================ */

  /** 超几何：总池 good 个好、bad 个差，抽 n 个，得到 x 个好的概率 */
  function dhyper(x, good, bad, n) {
    const N = good + bad;
    if (x < Math.max(0, n - bad) || x > Math.min(good, n)) return 0;
    return Math.exp(lgamma(good + 1) - lgamma(x + 1) - lgamma(good - x + 1) +
                    lgamma(bad + 1) - lgamma(n - x + 1) - lgamma(bad - n + x + 1) -
                    lgamma(N + 1) + lgamma(n + 1) + lgamma(N - n + 1));
  }
  /** 单侧 P = P(X >= x)：把所有 >= x 的超几何概率加起来 */
  function phyperUpper(x, good, bad, n) {
    const hi = Math.min(good, n);
    let s = 0;
    for (let k = x; k <= hi; k++) s += dhyper(k, good, bad, n);
    return Math.min(1, s);
  }
  /** 表 10.3：边际 10/10 与 4 好 16 差，五种可能的表 */
  function table103(good = 4, bad = 16, nArm = 10) {
    const pts = [];
    for (let x = 0; x <= Math.min(good, nArm); x++) {
      pts.push({ x, prob: dhyper(x, good, bad, nArm), p: phyperUpper(x, good, bad, nArm) });
    }
    return pts;
  }
  /** 离散检验的最小可达单侧 P：最极端的表 */
  function minAttainableP(good, bad, nArm) {
    return dhyper(Math.min(good, nArm), good, bad, nArm);
  }

  /** 10.A.1：Bonferroni 校正下的个体效能。k = z(1-a/2) + z(1-beta) */
  function bonferroniPower(n, alpha = 0.05, k) {
    const kk = k === undefined ? qnorm(1 - alpha / 2) + qnorm(0.8) : k;
    return pnorm(kk - qnorm(1 - alpha / (2 * n)));
  }
  function bonferroniPowerCurve(nMax = 40, alpha = 0.05) {
    const pts = [];
    for (let n = 1; n <= nMax; n++) pts.push({ n, power: bonferroniPower(n, alpha) });
    return pts;
  }

  /** 10.A.2：析取效能。潜变量 Lambda ~ N(delta, rho)，给定 Lambda 条件独立。
   *  用 Gauss-Hermite 型网格积分（这里用等距梯形，步长足够细）。 */
  function disjunctivePower(n, rho, alpha = 0.025, delta) {
    // 默认效应量使单次单侧检验在水平 alpha 下有 80% 效能
    const dd = delta === undefined ? qnorm(1 - alpha) + qnorm(0.8) : delta;
    const zc = qnorm(1 - alpha / n);
    if (rho <= 1e-9) {
      // 独立：直接用 1 - (1 - power)^n
      const pw = pnorm(dd - zc);
      return 1 - Math.pow(1 - pw, n);
    }
    const lo = dd - 12 * Math.sqrt(rho);
    const hi = dd + 12 * Math.sqrt(rho);
    const steps = 2000;
    const h = (hi - lo) / steps;
    let s = 0;
    for (let i = 0; i <= steps; i++) {
      const L = lo + i * h;
      const w = i === 0 || i === steps ? 0.5 : 1;
      const dens = dnorm((L - dd) / Math.sqrt(rho)) / Math.sqrt(rho);
      const notRej = pnorm((zc - L) / Math.sqrt(1 - rho));
      s += w * dens * (1 - Math.pow(notRej, n));
    }
    return s * h;
  }
  function disjunctiveCurve(n, alpha = 0.025, steps = 49) {
    const pts = [];
    for (let i = 1; i <= steps; i++) {
      const rho = 0.02 + (0.97 - 0.02) * i / steps;
      pts.push({ rho, power: disjunctivePower(n, rho, alpha) });
    }
    return pts;
  }

  /** 10.A.3：条件错误率。
   *  psi(x, zc) = P(某个治疗与安慰剂显著 | 安慰剂均值 = x)
   *  phi(n, zc) = ∫ phi(x) psi(x)^n dx —— 全部 n 个对比都显著的概率
   *  xi(n, zc)  = phi(n) / phi(n-1) —— 条件显著率 */
  function psiConditional(x, zc) {
    return pnorm(x - zc * Math.SQRT2) + 1 - pnorm(x + zc * Math.SQRT2);
  }
  function allSignificant(n, zc, steps = 2000) {
    const lo = -10, hi = 10, h = (hi - lo) / steps;
    let s = 0;
    for (let i = 0; i <= steps; i++) {
      const x = lo + i * h;
      const w = i === 0 || i === steps ? 0.5 : 1;
      s += w * dnorm(x) * Math.pow(psiConditional(x, zc), n);
    }
    return s * h;
  }
  function conditionalErrorRate(n, zc) {
    return allSignificant(n, zc) / allSignificant(n - 1, zc);
  }
  function conditionalErrorCurve(nMax = 5, zc) {
    const z = zc === undefined ? qnorm(0.995) : zc;
    const pts = [];
    for (let n = 1; n <= nMax; n++) pts.push({ n, rate: conditionalErrorRate(n, z) });
    return pts;
  }

  /** 等相关的 n 个标准正态：在双侧临界值 crit 下的精确 FWER */
  function fwerEquicorrelated(crit, n, rho, steps = 1500) {
    if (rho <= 1e-9) return 1 - Math.pow(1 - 2 * (1 - pnorm(crit)), n);
    const lo = -9, hi = 9, h = (hi - lo) / steps;
    const sd = Math.sqrt(1 - rho);
    const sr = Math.sqrt(rho);
    let s = 0;
    for (let i = 0; i <= steps; i++) {
      const x = lo + i * h;
      const w = i === 0 || i === steps ? 0.5 : 1;
      const inside = pnorm((crit - sr * x) / sd) - pnorm((-crit - sr * x) / sd);
      s += w * dnorm(x) * Math.pow(inside, n);
    }
    return 1 - s * h;
  }
  /** Bonferroni / Šidák 在给定 n 与 rho 下的实际 FWER */
  function fwerCompare(n, rho, alpha = 0.05) {
    const cB = qnorm(1 - alpha / (2 * n));
    const cS = qnorm(1 - (1 - Math.pow(1 - alpha, 1 / n)) / 2);
    return {
      bonferroni: fwerEquicorrelated(cB, n, rho),
      sidak: fwerEquicorrelated(cS, n, rho),
      target: alpha,
    };
  }

  /** Holm 逐步下降：返回被拒绝的布尔数组 */
  function holmReject(p, alpha = 0.05) {
    const m = p.length;
    const idx = p.map((v, i) => i).sort((a, b) => p[a] - p[b]);
    const rej = new Array(m).fill(false);
    for (let i = 0; i < m; i++) {
      if (p[idx[i]] <= alpha / (m - i)) rej[idx[i]] = true;
      else break;
    }
    return rej;
  }
  /** Benjamini-Hochberg：返回被拒绝的布尔数组 */
  function bhReject(p, q = 0.05) {
    const m = p.length;
    const idx = p.map((v, i) => i).sort((a, b) => p[b] - p[a]);
    let cutoff = -1;
    for (let i = 0; i < m; i++) {
      if (p[idx[i]] <= q * (m - i) / m) { cutoff = p[idx[i]]; break; }
    }
    if (cutoff < 0) return new Array(m).fill(false);
    return p.map(v => v <= cutoff);
  }

  /** 闭合检验：三个假设，交集用 chi-square（sum z_i^2 ~ chi2(|S|)） */
  function closedTest(z, alpha = 0.05) {
    const m = z.length;
    const subsets = [];
    for (let mask = 1; mask < (1 << m); mask++) {
      const S = [];
      for (let i = 0; i < m; i++) if (mask & (1 << i)) S.push(i);
      const stat = S.reduce((a, i) => a + z[i] * z[i], 0);
      subsets.push({ mask, S, stat, p: pchisqUpper(stat, S.length), rejected: pchisqUpper(stat, S.length) < alpha });
    }
    const elem = [];
    for (let i = 0; i < m; i++) {
      const containing = subsets.filter(s => s.S.indexOf(i) >= 0);
      elem.push(containing.every(s => s.rejected));
    }
    const global = subsets.find(s => s.S.length === m);
    return { subsets, elem, globalRejected: global ? global.rejected : false,
             consonant: !global || !global.rejected || elem.some(Boolean) };
  }

  /** Dawid 选择悖论：正态先验下的后验均值 */
  function posteriorMean(xbar, sigma2n, gamma2, mu0 = 0) {
    return (xbar / sigma2n + mu0 / gamma2) / (1 / sigma2n + 1 / gamma2);
  }
  function posteriorVar(sigma2n, gamma2) {
    return 1 / (1 / sigma2n + 1 / gamma2);
  }

  /** Westfall：连续策略的门槛概率 */
  function westfallThreshold(threshold, se) {
    return 1 - pnorm(threshold / se);
  }

  /* ============================================================
     15. 第 11 章：意向治疗、缺失数据与相关议题
     ------------------------------------------------------------
     表 11.1、式 (11.1)/(11.2)、(11.A.7)、图 11.1/11.2 的公式。
     所有模拟都用 mulberry32，种子固定，结果可复现。
     ============================================================ */

  /** 标准 logistic */
  const plogis = (x) => 1 / (1 + Math.exp(-x));
  const qlogis = (p) => Math.log(p / (1 - p));

  /* ---------- 表 11.1 ---------- */

  /** 表 11.1 的 2x2：行 = MMRM，列 = LOCF，[不显著, 显著] */
  const TABLE111 = [
    [107, 11],
    [25, 59],
  ];

  function table111Totals(tab = TABLE111) {
    const rows = tab.map((r) => r[0] + r[1]);
    const cols = [tab[0][0] + tab[1][0], tab[0][1] + tab[1][1]];
    return { rows, cols, total: rows[0] + rows[1] };
  }

  /** 二元正态分布函数，相关系数 r。Drezner-Wesolowsky 型数值积分。 */
  function pbivnorm(h, k, r) {
    if (Math.abs(r) < 1e-12) return pnorm(h) * pnorm(k);
    const steps = 400;
    const lo = -9;
    const hi = h;
    const d = (hi - lo) / steps;
    let s = 0;
    for (let i = 0; i <= steps; i++) {
      const x = lo + i * d;
      const w = i === 0 || i === steps ? 0.5 : 1;
      s += w * dnorm(x) * pnorm((k - r * x) / Math.sqrt(1 - r * r));
    }
    return s * d;
  }

  /** 四分相关：由 2x2 表反解 r，使 P(X<=t1, Y<=t2) = a/N */
  function tetrachoric(a, b, c, d) {
    const N = a + b + c + d;
    const t1 = qnorm((a + b) / N);
    const t2 = qnorm((a + c) / N);
    const target = a / N;
    let lo = -0.999, hi = 0.999;
    for (let i = 0; i < 80; i++) {
      const mid = (lo + hi) / 2;
      if (pbivnorm(t1, t2, mid) < target) lo = mid; else hi = mid;
    }
    return (lo + hi) / 2;
  }

  /** 2x2 的描述统计量：phi、OR、kappa、McNemar 精确 P、两法显著率 */
  function table111Stats(tab = TABLE111) {
    const [[a, b], [c, d]] = tab;
    const N = a + b + c + d;
    const phi = (a * d - b * c) / Math.sqrt((a + b) * (c + d) * (a + c) * (b + d));
    const or = (a * d) / (b * c);
    const pobs = (a + d) / N;
    const pexp = ((a + b) / N) * ((a + c) / N) + ((c + d) / N) * ((b + d) / N);
    const kappa = (pobs - pexp) / (1 - pexp);
    // McNemar 精确双侧：2 * P(X <= min(b,c) | n = b+c, p = 0.5)
    let tail = 0;
    const m = b + c, kmin = Math.min(b, c);
    for (let k = 0; k <= kmin; k++) tail += binomCoeff(m, k) * Math.pow(0.5, m);
    const mcnemar = Math.min(1, 2 * tail);
    return {
      N, phi, or, kappa, mcnemar,
      locfRate: (b + d) / N,
      mmrmRate: (c + d) / N,
      agree: pobs, expected: pexp,
      tetrachoric: tetrachoric(a, b, c, d),
    };
  }

  /* ---------- ITT 稀释与 PP 偏倚 ---------- */

  /**
   * ITT 与 PP 的估计，同一生成模型。
   * 治疗组：耐受性 U ~ N(0,1) 同时影响依从概率与结局；
   *   P(依从) = plogis(qlogis(pi) + betaU*U)，结局 = tau*依从 + 0.8*U + 误差。
   * 对照组：依从概率 = pi（与 U 无关），结局 = 误差。
   * betaU = 0 时 PP 无偏；betaU > 0 时 PP 高估。
   */
  function ittPp(pi, betaU = 0, n = 300, tau = 1, B = 600, seed = 1101) {
    const rng = mulberry32(seed);
    const base = qlogis(pi);
    let sITT = 0, sPP = 0, sI2 = 0, sP2 = 0, nP = 0;
    for (let b = 0; b < B; b++) {
      let yt = 0, yc = 0, ct = 0, cc = 0, nct = 0, ncc = 0;
      for (let i = 0; i < n; i++) {
        const U = rnorm(rng);
        const compT = rng() < plogis(base + betaU * U) ? 1 : 0;
        const yT = tau * compT + 0.8 * U + rnorm(rng);
        const compC = rng() < pi ? 1 : 0;
        const yC = rnorm(rng);
        yt += yT; yc += yC; nct += compT; ncc += compC;
        if (compT) ct += yT;
        if (compC) cc += yC;
      }
      const itt = yt / n - yc / n;
      sITT += itt; sI2 += itt * itt;
      if (nct > 0 && ncc > 0) { const pp = ct / nct - cc / ncc; sPP += pp; sP2 += pp * pp; nP++; }
    }
    const mI = sITT / B, mP = nP ? sPP / nP : NaN;
    return {
      itt: mI, pp: mP, bias: mP - tau,
      ittSE: Math.sqrt(Math.max(0, sI2 / B - mI * mI)),
      ppSE: nP ? Math.sqrt(Math.max(0, sP2 / nP - mP * mP)) : NaN,
    };
  }

  /** ITT / PP 随依从比例变化的曲线（用于演示 11.1） */
  function ittPpCurve(betaU, piMin = 0.3, piMax = 1, steps = 14, opts = {}) {
    const out = [];
    for (let i = 0; i <= steps; i++) {
      const pi = piMin + ((piMax - piMin) * i) / steps;
      const r = ittPp(pi, betaU, opts.n || 250, opts.tau || 1, opts.B || 250, 1101);
      out.push({ pi, itt: r.itt, pp: r.pp });
    }
    return out;
  }

  /* ---------- 缺失机制 ---------- */

  /**
   * 四种缺失机制下完整病例与 LOCF 的估计。
   * 教学构造：终点 = 1 + tau*trt + 0.6*基线 + 误差。
   */
  function missingMechanism(mech, n = 500, tau = 1, B = 1500, seed = 1103) {
    const rng = mulberry32(seed);
    let sCC = 0, sLOCF = 0;
    for (let b = 0; b < B; b++) {
      let ccT = 0, ccC = 0, nccT = 0, nccC = 0;
      let loT = 0, loC = 0;
      for (let i = 0; i < n; i++) {
        const trt = i < n / 2 ? 0 : 1;
        const y1 = rnorm(rng);
        const mid = 0.5 + 0.5 * trt + 0.6 * y1 + rnorm(rng);
        const y2 = 1 + tau * trt + 0.6 * y1 + rnorm(rng);
        let p;
        if (mech === "MCAR") p = 0.3;
        else if (mech === "MARb") p = plogis(-1.0 + 1.2 * y1);
        else if (mech === "MARi") p = plogis(-1.0 + 1.2 * mid);
        else p = plogis(-1.0 + 1.2 * y2);
        const obs = rng() >= p;
        if (obs) {
          if (trt === 1) { ccT += y2; nccT++; } else { ccC += y2; nccC++; }
        }
        const filled = obs ? y2 : y1;
        if (trt === 1) loT += filled; else loC += filled;
      }
      if (nccT > 0 && nccC > 0) sCC += ccT / nccT - ccC / nccC;
      sLOCF += loT / (n / 2) - loC / (n / 2);
    }
    return { cc: sCC / B, locf: sLOCF / B, bias: sCC / B - tau };
  }

  /**
   * MNAR 依赖强度 gamma 的连续版本：P(缺失) = plogis(-1 + gamma*y2)。
   * gamma = 0 退化为 MCAR（缺失率 26.9%），gamma 越大越依赖未观测的终点。
   */
  function missingMechanismG(gamma, n = 300, tau = 1, B = 500, seed = 1103) {
    const rng = mulberry32(seed);
    let sCC = 0, sLOCF = 0, nCC = 0;
    for (let b = 0; b < B; b++) {
      let ccT = 0, ccC = 0, nT = 0, nC = 0, loT = 0, loC = 0;
      for (let i = 0; i < n; i++) {
        const trt = i < n / 2 ? 0 : 1;
        const y1 = rnorm(rng);
        const y2 = 1 + tau * trt + 0.6 * y1 + rnorm(rng);
        const obs = rng() >= plogis(-1.0 + gamma * y2);
        if (obs) {
          if (trt === 1) { ccT += y2; nT++; } else { ccC += y2; nC++; }
        }
        const filled = obs ? y2 : y1;
        if (trt === 1) loT += filled; else loC += filled;
      }
      if (nT > 0 && nC > 0) { sCC += ccT / nT - ccC / nC; nCC++; }
      sLOCF += loT / (n / 2) - loC / (n / 2);
    }
    return { cc: sCC / Math.max(1, nCC), locf: sLOCF / B };
  }

  /** gamma 从 0 扫到 gammaMax 的曲线 */
  function missingSweep(gammaMax = 2, steps = 12, n = 300, tau = 1, B = 400, seed = 1103) {
    const out = [];
    for (let i = 0; i <= steps; i++) {
      const g = (gammaMax * i) / steps;
      const r = missingMechanismG(g, n, tau, B, seed);
      out.push({ gamma: g, cc: r.cc, locf: r.locf });
    }
    return out;
  }

  /* ---------- 汇总测量：算术 vs 调和均值 ---------- */

  /**
   * 式 (11.1)/(11.2)：等权合并 vs 最优加权。
   * k = 每位患者的测量次数；V_i = sigma2 / k_i。
   */
  function summaryEfficiency(ks) {
    const n = ks.length;
    const V = ks.map((k) => 1 / k);
    const arith = V.reduce((s, v) => s + v, 0) / n;
    const harm = n / ks.reduce((s, k) => s + k, 0);
    return { arith, harm, ratio: harm / arith, inflation: arith / harm };
  }

  /** 给定「只测一次」的比例，构造 k 向量 */
  function summaryCurve(fracSingle, kSingle = 1, kFull = 4, n = 100) {
    const ks = [];
    const n1 = Math.round(n * fracSingle);
    for (let i = 0; i < n1; i++) ks.push(kSingle);
    for (let i = n1; i < n; i++) ks.push(kFull);
    return summaryEfficiency(ks);
  }

  /* ---------- LOCF 的线性偏倚 ---------- */

  /** 真实轨迹斜率 b，退出访视 d，计划终点 T：LOCF 在终点的偏倚 = b*(d - T) */
  function locfLinearBias(b, d, T = 4) { return b * (d - T); }

  /** 退出访视 d ~ round(N(dMean, sd))，截断在 [1, T-1] */
  function locfExpectedBias(b, T = 4, dMean = 2, sdD = 0.8) {
    let s = 0, w = 0;
    for (let d = 1; d <= T - 1; d++) {
      const p = pnorm((d + 0.5 - dMean) / sdD) - pnorm((d - 0.5 - dMean) / sdD);
      s += p * locfLinearBias(b, d, T);
      w += p;
    }
    return s / w;
  }

  /* ---------- 11.A 附录 ---------- */

  /** 式 (11.A.7) 的右边：E[sigma2 hat] */
  function appendixVariance(m1, m2, s1sq, s2sq) {
    const n = m1 + m2;
    return ((m1 - 1) * s1sq + (m2 - 1) * s2sq +
            (m1 * m2 / n) * (s1sq / m1 + s2sq / m2)) / (n - 1);
  }

  /** 混合后的总体方差 sigma2 = theta*s1sq + (1-theta)*s2sq */
  function mixtureVariance(m1, m2, s1sq, s2sq) {
    const n = m1 + m2;
    return (m1 / n) * s1sq + (m2 / n) * s2sq;
  }

  /* ---------- Gould 秩 ---------- */

  /** Gould (1980)：退出者按退出时间定秩，完成者排在其上 */
  function gouldRanks(withdrawTime, finalScore) {
    const nW = withdrawTime.length;
    const rankAvg = (v) => {
      const idx = v.map((x, i) => ({ x, i })).sort((p, q) => p.x - q.x);
      const r = new Array(v.length);
      let i = 0;
      while (i < idx.length) {
        let j = i;
        while (j + 1 < idx.length && idx[j + 1].x === idx[i].x) j++;
        const avg = (i + j) / 2 + 1;
        for (let t = i; t <= j; t++) r[idx[t].i] = avg;
        i = j + 1;
      }
      return r;
    };
    const rW = rankAvg(withdrawTime);
    const rC = rankAvg(finalScore).map((x) => x + nW);
    return { withdraw: rW, complete: rC };
  }

  /* ---------- 发表偏倚：图 11.1 / 11.2 ---------- */

  /**
   * 录用概率对质量的 logistic 曲线；阳性研究的曲线左移 gap。
   * 默认参数按图 11.1/11.2 反推：阳性曲线在质量 50 处过 50%，
   * 阴性曲线在质量 50 处约 27%；两条在 37 / 46 处过 20%。
   */
  function acceptProb(quality, positive, gap = 9, scale = 9.4) {
    return plogis((quality - (positive ? 50 : 50 + gap)) / scale);
  }

  /** 图 11.1：按质量投稿——同一质量，两条曲线的录用率不同 */
  function qualityRule(quality, gap = 9, scale = 9.4) {
    const neg = acceptProb(quality, false, gap, scale);
    const pos = acceptProb(quality, true, gap, scale);
    return { quality, neg, pos, diff: pos - neg };
  }

  /** 图 11.2：按录用概率投稿——同一录用率，两条曲线的质量不同 */
  function probabilityRule(target, gap = 9, scale = 9.4) {
    const qNeg = 50 + gap + scale * qlogis(target);
    const qPos = 50 + scale * qlogis(target);
    return { target, qNeg, qPos, diff: qNeg - qPos };
  }

  /** 两条录用曲线的采样点，供 Chart 画图 */
  function acceptanceCurves(gap = 9, scale = 9.4, steps = 60) {
    const neg = [], pos = [];
    for (let i = 0; i <= steps; i++) {
      const q = (100 * i) / steps;
      neg.push({ x: q, y: acceptProb(q, false, gap, scale) });
      pos.push({ x: q, y: acceptProb(q, true, gap, scale) });
    }
    return { neg, pos };
  }

  /* ============================================================
     16. 第 12 章：单侧与双侧检验，及显著性与 P 值的其他议题
     ------------------------------------------------------------
     表 12.1、图 12.1、两试验规则、复现概率、无效倒置的公式。
     ============================================================ */

  /** 表 12.1：a | 19-a ; 7-a | 14+a，边际 7/33 与 19/21 */
  function table121Prob(a) { return dhyper(a, 7, 33, 19); }

  /** 表 12.1 的八种可能（a = 0..7）及其概率 */
  function table121() {
    const out = [];
    for (let a = 0; a <= 7; a++) out.push({ a, p: table121Prob(a) });
    return out;
  }

  /** 单侧 P = P(a <= aObs) */
  function table121OneSided(aObs) {
    let s = 0;
    for (let a = 0; a <= aObs; a++) s += table121Prob(a);
    return s;
  }

  /** 加倍法双侧 P */
  function table121Doubled(aObs) { return Math.min(1, 2 * table121OneSided(aObs)); }

  /** 按绝对偏差的双侧 P：把 |a - 3.325| >= 观测偏差的格子全加上 */
  function table121AbsDev(aObs) {
    const dev = Math.abs(aObs - 3.325);
    let s = 0;
    for (let a = 0; a <= 7; a++) {
      if (Math.abs(a - 3.325) >= dev - 1e-9) s += table121Prob(a);
    }
    return s;
  }

  /** 双侧 P 值对单侧 P 值的三种定义，扫 aObs = 0..7 */
  function table121Sweep() {
    const out = [];
    for (let a = 0; a <= 7; a++) {
      out.push({
        a,
        one: table121OneSided(a),
        doubled: table121Doubled(a),
        absdev: table121AbsDev(a),
      });
    }
    return out;
  }

  /* ---------- 两试验规则 vs 合并试验规则 ---------- */

  /** 两试验规则：两个 z 都超过 zc */
  function twoTrialsPower(mu, zc = 1.959964) {
    const p = 1 - pnorm(zc - mu);
    return p * p;
  }

  /**
   * 合并试验规则：两个 z 的均值超过 zc*sqrt(2)（=2.77）才显著，
   * 等价于和超过 2*zc*sqrt(2)（=5.54）。
   * 书上用 2.28 的均值临界（对应 1/1600），这里默认按同一 Ⅰ 类错误校准：
   * 均值临界 = qnorm(1 - (1-pnorm(zc))^2) / sqrt(2)。
   */
  function pooledTrialsPower(mu, zc = 1.959964) {
    const c = qnorm(1 - Math.pow(1 - pnorm(zc), 2)) / Math.SQRT2;
    // 均值 ~ N(mu, 1/2)，标准化：(c - mu) * sqrt(2)
    return 1 - pnorm((c - mu) * Math.SQRT2);
  }

  /** 两条规则的效能曲线，mu 从 0 到 4.5 */
  function trialsRuleCurves(muMax = 4.5, steps = 60) {
    const out = [];
    for (let i = 0; i <= steps; i++) {
      const mu = (muMax * i) / steps;
      out.push({ mu, two: twoTrialsPower(mu), pooled: pooledTrialsPower(mu) });
    }
    return out;
  }

  /** 达到给定效能所需的 mu（二分） */
  function muForPower(target, rule = "two") {
    const f = rule === "two" ? twoTrialsPower : pooledTrialsPower;
    let lo = 0, hi = 12;
    for (let i = 0; i < 60; i++) {
      const mid = (lo + hi) / 2;
      if (f(mid) < target) lo = mid; else hi = mid;
    }
    return (lo + hi) / 2;
  }

  /* ---------- 复现概率 ---------- */

  /**
   * Goodman：若真实效应 = 观测效应，第二试验（同精度）的 P 值更低的机会。
   * z1 = qnorm(1 - p1)，z2 ~ N(z1, 1)。返回 P(z2 > z1)。
   */
  function replicationProbSame(p1) {
    return 0.5; // 对称性，精确
  }

  /** 给定真实 z 均值 mu，第二试验 P 值低于 p1 的概率 */
  function replicationBelow(p1, mu) {
    return 1 - pnorm(qnorm(1 - p1) - mu);
  }

  /**
   * 若真实效应为零，观察到 p1 之后第二试验再次显著的（无条件）概率。
   * 独立试验下就是 alpha。
   */
  function replicationIfNull(alpha) { return alpha; }

  /* ---------- 无效倒置 ---------- */

  /** 贝叶斯后验 P(tau <= 0 | 观测 d, SE=1, 先验 N(0, priorSD^2)) */
  function posteriorNullProb(d, priorSD) {
    const postVar = 1 / (1 / (priorSD * priorSD) + 1);
    const postMean = postVar * d;
    return pnorm((0 - postMean) / Math.sqrt(postVar));
  }

  /** P=0.05 双侧对应的 d（SE=1）下，后验随先验 SD 的变化 */
  function posteriorSweep(priorMin = 0.25, priorMax = 6, steps = 40) {
    const d = qnorm(0.975);
    const out = [];
    for (let i = 0; i <= steps; i++) {
      const s = priorMin + ((priorMax - priorMin) * i) / steps;
      out.push({ priorSD: s, post: posteriorNullProb(d, s) });
    }
    return out;
  }

  /* ---------- Fisher / Barnard：TGN1412 ---------- */

  /** TGN1412：6/6 活性组严重反应，0/2 安慰剂；Fisher 单侧 */
  function tgn1412Fisher() { return dhyper(6, 6, 2, 6); }

  /** Barnard：对 pi 取最大 */
  function tgn1412Barnard(steps = 2000) {
    let best = 0, bestPi = 0;
    for (let i = 1; i < steps; i++) {
      const pi = i / steps;
      const p = Math.pow(pi, 6) * Math.pow(1 - pi, 2);
      if (p > best) { best = p; bestPi = pi; }
    }
    return { p: best, pi: bestPi };
  }

  /* ==================== 第 13 章：样本量 ==================== */

  /** 式 (13.1)：n = 2 σ² (z_{α/2} + z_β)² / Δ² */
  function nFormula(delta, sigma, alpha = 0.05, power = 0.8) {
    const za = qnorm(1 - alpha / 2), zb = qnorm(power);
    return 2 * sigma * sigma * Math.pow(za + zb, 2) / (delta * delta);
  }

  /** 决策精密度 F1 = (z_{α/2} + z_β)² */
  function decisionPrecision(alpha = 0.05, power = 0.8) {
    return Math.pow(qnorm(1 - alpha / 2) + qnorm(power), 2);
  }

  /** 应用含糊度 F2 = σ²/Δ² */
  function applicationAmbiguity(sigma, delta) {
    return (sigma * sigma) / (delta * delta);
  }

  /** 两个因子下的样本量：n = 2 F1 F2 */
  function nFromFactors(F1, F2) { return 2 * F1 * F2; }

  /** 图 13.1：效能作为临床相关差值的函数（双侧 α） */
  function powerCurve(sigma, n, alpha = 0.05, dMin = 0, dMax = 500, steps = 100) {
    const za = qnorm(1 - alpha / 2);
    const se = sigma * Math.sqrt(2 / n);
    const out = [];
    for (let i = 0; i <= steps; i++) {
      const d = dMin + ((dMax - dMin) * i) / steps;
      out.push({ delta: d, power: pnorm(d / se - za) });
    }
    return out;
  }

  /** 给定 n 与 Δ 的效能（双侧） */
  function powerAt(delta, sigma, n, alpha = 0.05) {
    const za = qnorm(1 - alpha / 2);
    return pnorm(delta / (sigma * Math.sqrt(2 / n)) - za);
  }

  /** 共同主要终点：k 个独立终点都要显著，每个需要多少效能 */
  function conjunctivePerEndpoint(k, target = 0.8) {
    return Math.pow(target, 1 / k);
  }

  /** 共同主要终点所需的 n（相对于单终点的倍数） */
  function conjunctiveInflation(k, target = 0.8) {
    const p = conjunctivePerEndpoint(k, target);
    return Math.pow((qnorm(0.975) + qnorm(p)) / (qnorm(0.975) + qnorm(0.8)), 2);
  }

  /** 似然（正态，观测差 d，SE 已知） */
  function likelihoodNormal(d, se, mean) {
    const z = (d - mean) / se;
    return Math.exp(-0.5 * z * z);
  }

  /**
   * 图 13.2 / 13.3 的似然比：临界值处的 L1/L0。
   * 返回 { dcrit, se, L0, L1, ratio }
   */
  function criticalLikelihoodRatio(n, sigma, delta, alpha = 0.05) {
    const se = sigma * Math.sqrt(2 / n);
    const dcrit = qnorm(1 - alpha / 2) * se;
    const L0 = likelihoodNormal(dcrit, se, 0);
    const L1 = likelihoodNormal(dcrit, se, delta);
    return { n, se, dcrit, L0, L1, ratio: L1 / L0 };
  }

  /** 图 13.2：给定 n，两条缩放似然曲线（对观测差 d） */
  function likelihoodCurves(n, sigma, delta, alpha = 0.05, steps = 120) {
    const se = sigma * Math.sqrt(2 / n);
    const dcrit = qnorm(1 - alpha / 2) * se;
    const dMax = Math.max(3 * dcrit, delta * 2.5);
    const out = [];
    for (let i = 0; i <= steps; i++) {
      const d = (dMax * i) / steps;
      out.push({
        d,
        L0: likelihoodNormal(d, se, 0),
        L1: likelihoodNormal(d, se, delta),
      });
    }
    return { curve: out, dcrit, se };
  }

  /** 保证度：把效能对先验 N(priorMean, priorSD²) 积分（数值） */
  function assurance(n, sigma, priorMean, priorSD, alpha = 0.05, steps = 400) {
    const se = sigma * Math.sqrt(2 / n);
    const za = qnorm(1 - alpha / 2);
    const lo = priorMean - 6 * priorSD, hi = priorMean + 6 * priorSD;
    let sum = 0;
    for (let i = 0; i <= steps; i++) {
      const tau = lo + ((hi - lo) * i) / steps;
      const w = (i === 0 || i === steps) ? 0.5 : 1;
      const dens = dnorm((tau - priorMean) / priorSD) / priorSD;
      sum += w * pnorm(tau / se - za) * dens;
    }
    return (sum * (hi - lo)) / steps;
  }

  /** 保证度随 n 变化 */
  function assuranceCurve(priorMean, priorSD, sigma, nMin = 10, nMax = 300, steps = 30, alpha = 0.05) {
    const out = [];
    for (let i = 0; i <= steps; i++) {
      const n = nMin + ((nMax - nMin) * i) / steps;
      out.push({ n, assurance: assurance(n, sigma, priorMean, priorSD, alpha) });
    }
    return out;
  }

  /**
   * 严峻性 SEV(τ) = P(D ≤ d_obs | τ)。
   * 含义：若真实效应是 τ，我们有多大机会看不到比观测值 d_obs 更大的差异。
   * τ 越大，这个概率越小——所以「严峻性低」意味着 τ 这个取值与数据不符。
   * df 给出时用 t 分布（书上 13.2.18 用的是 df = 398），否则用正态近似。
   */
  function severity(tau, dObs, se, df = null) {
    const t = (dObs - tau) / se;
    return df ? pt(t, df) : pnorm(t);
  }

  /** 严峻性曲线 */
  function severityCurve(dObs, se, tauMin, tauMax, steps = 100, df = null) {
    const out = [];
    for (let i = 0; i <= steps; i++) {
      const tau = tauMin + ((tauMax - tauMin) * i) / steps;
      out.push({ tau, severity: severity(tau, dObs, se, df) });
    }
    return out;
  }

  /** 由严峻性反解置信界限：SEV(τ) = level 对应的 τ（df 给定时用 t 分位数） */
  function severityLimit(dObs, se, level, df = null) {
    const q = df ? qt(level, df) : qnorm(level);
    return dObs - q * se;
  }

  /** Gelman–Carlin 的 S 错误与夸大比（模拟） */
  function signMagnitude(n, trueEffect, sigma, alpha = 0.05, B = 20000, seed = 1301) {
    const rng = mulberry32(seed);
    const se = sigma * Math.sqrt(2 / n);
    const zc = qnorm(1 - alpha / 2);
    let sig = 0, sErr = 0, sumAbs = 0;
    for (let i = 0; i < B; i++) {
      const d = trueEffect + se * rnorm(rng);
      if (Math.abs(d) > zc * se) {
        sig++;
        if (d < 0) sErr++;
        sumAbs += Math.abs(d);
      }
    }
    if (!sig) return { power: 0, sError: NaN, exaggeration: NaN };
    return {
      power: sig / B,
      sError: sErr / sig,
      exaggeration: sumAbs / sig / trueEffect,
    };
  }

  /* ==================== 第 15 章：阳性对照等效性研究 ==================== */

  /**
   * TOST：两个单侧检验。返回两个检验的 p 值与合取判定。
   * @param {number} est 估计的治疗差异
   * @param {number} se  标准误
   * @param {number} delta 等效界（对称，±delta）
   * @param {number} alpha 每个单侧检验的水平
   */
  function tost(est, se, delta, alpha = 0.05) {
    const zA = (est + delta) / se;   // H0A: tau <= -delta
    const zB = (delta - est) / se;   // H0B: tau >= +delta
    const pA = 1 - pnorm(zA);
    const pB = 1 - pnorm(zB);
    return {
      pA, pB, pMax: Math.max(pA, pB),
      equivalent: pA < alpha && pB < alpha,
      lo: est - qnorm(1 - alpha) * se,
      hi: est + qnorm(1 - alpha) * se,
    };
  }

  /** TOST 的判定边界：|est| < delta - z_{1-alpha} * SE */
  function tostBoundary(delta, se, alpha = 0.05) {
    return delta - qnorm(1 - alpha) * se;
  }

  /** 给定真实差异 gamma，TOST 判定等效的概率（两个单侧检验） */
  function tostPower(gamma, se, delta, alpha = 0.05) {
    const pA = pnorm((gamma + delta) / se - qnorm(1 - alpha));
    const pB = pnorm((delta - gamma) / se - qnorm(1 - alpha));
    return Math.min(pA, pB);
  }

  /** 由对照组率与比值比算风险差 */
  function riskDiffFromOR(p0, or) {
    const p1 = or * p0 / (1 - p0 + or * p0);
    return p0 - p1;
  }

  /** 由对照组率与风险差算比值比 */
  function orFromRiskDiff(p0, rd) {
    const p1 = p0 - rd;
    return (p1 / (1 - p1)) / (p0 / (1 - p0));
  }

  /** 在 p0 ∈ (0,1) 上最大化风险差，返回 {maxRD, atP0} */
  function maxRiskDiff(or, steps = 2000) {
    let best = 0, at = 0;
    for (let i = 1; i < steps; i++) {
      const p0 = i / steps;
      const rd = riskDiffFromOR(p0, or);
      if (rd > best) { best = rd; at = p0; }
    }
    return { maxRD: best, atP0: at };
  }

  /** 解出「风险差不超过 target」的 OR 界值（二分法） */
  function orForMaxRiskDiff(target, lo = 0.3, hi = 1) {
    for (let i = 0; i < 60; i++) {
      const mid = (lo + hi) / 2;
      if (maxRiskDiff(mid, 400).maxRD > target) lo = mid; else hi = mid;
    }
    return (lo + hi) / 2;
  }

  /** 图 15.1 的七种情形（教学构造） */
  const FIG151 = [
    { case: "A", est: -60, lo: -120, hi: 5 },
    { case: "B", est: 45, lo: 5, hi: 90 },
    { case: "C", est: 2, lo: -45, hi: 55 },
    { case: "D", est: 5, lo: -25, hi: 40 },
    { case: "E", est: 0, lo: -30, hi: 30 },
    { case: "F", est: 40, lo: 15, hi: 65 },
    { case: "G", est: 80, lo: 40, hi: 120 },
  ];

  /** 等效性试验的样本量（两个单侧检验，各需 power） */
  function nEquivalence(delta, sigma, alpha = 0.05, power = 0.9, trueDiff = 0) {
    const zs = qnorm(1 - alpha) + qnorm(power);
    return 2 * sigma * sigma * zs * zs / Math.pow(delta - Math.abs(trueDiff), 2);
  }

  /* ==================== 第 14 章：多中心试验 ==================== */

  /** 正则化下不完全 Gamma 函数 P(a, x) = γ(a,x)/Γ(a) */
  function gammaP(a, x) {
    if (x <= 0) return 0;
    const gln = lgamma(a);
    if (x < a + 1) {
      // 级数展开
      let ap = a, sum = 1 / a, del = sum;
      for (let n = 0; n < 500; n++) {
        ap += 1; del *= x / ap; sum += del;
        if (Math.abs(del) < Math.abs(sum) * 1e-14) break;
      }
      return sum * Math.exp(-x + a * Math.log(x) - gln);
    }
    // 连分式
    let b = x + 1 - a, c = 1e300, d = 1 / b, h = d;
    for (let i = 1; i <= 500; i++) {
      const an = -i * (i - a);
      b += 2; d = an * d + b; if (Math.abs(d) < 1e-300) d = 1e-300;
      c = b + an / c; if (Math.abs(c) < 1e-300) c = 1e-300;
      d = 1 / d;
      const del = d * c; h *= del;
      if (Math.abs(del - 1) < 1e-14) break;
    }
    return 1 - Math.exp(-x + a * Math.log(x) - gln) * h;
  }

  /** Gamma(a, rate) 的分布函数 */
  function pgamma(x, shape, rate = 1) { return gammaP(shape, rate * x); }

  /** Gamma(a, rate) 的分位数（二分法） */
  function qgamma(p, shape, rate = 1) {
    let lo = 0, hi = Math.max(1, shape / rate) * 10;
    for (let i = 0; i < 200; i++) {
      const mid = (lo + hi) / 2;
      if (pgamma(mid, shape, rate) < p) lo = mid; else hi = mid;
    }
    return (lo + hi) / 2;
  }

  /** 二项概率 */
  function dbinom(k, n, p) {
    if (k < 0 || k > n) return 0;
    return binomCoeff(n, k) * Math.pow(p, k) * Math.pow(1 - p, n - k);
  }

  /** 招募：k 个中心、每中心 n 例、速率 λ（例/年）下的完成时间分布 */
  function recruitTime(k, n, lambda) {
    return { shape: n, rate: lambda, mean: n / lambda };
  }

  /**
   * 14.A.2 的三种权重。
   * @param {number[]} ns 各中心患者数
   * @param {number} gamma2 中心间治疗效应的方差
   * @param {number} sigma2 中心内方差
   * @returns {{typeIII:number[], typeII:number[], random:number[]}}
   */
  function centreWeights(ns, gamma2 = 0, sigma2 = 1) {
    const k = ns.length;
    const total = ns.reduce((a, b) => a + b, 0);
    const t3 = ns.map(() => 1 / k);
    const t2 = ns.map(n => n / total);
    const vi = ns.map(n => 4 * sigma2 / n);
    const denom = vi.reduce((a, v) => a + 1 / (v + gamma2), 0);
    const tr = vi.map(v => (1 / (v + gamma2)) / denom);
    return { typeIII: t3, typeII: t2, random: tr };
  }

  /** Ⅲ 型方差 / 只用最大中心的方差（两中心） */
  function typeIIIPenalty(n1, n2) {
    return (1 / n1 + 1 / n2) / (4 / n1);
  }

  /** 图 14.1：第二个中心规模变化时的效率比 */
  function typeIIIEfficiencyCurve(n1, ratioMin = 0.05, ratioMax = 2, steps = 100) {
    const out = [];
    for (let i = 0; i <= steps; i++) {
      const r = ratioMin + ((ratioMax - ratioMin) * i) / steps;
      out.push({ ratio: r, penalty: (1 + 1 / r) / 4 });
    }
    return out;
  }

  /** 14.A.3：至少一个中心出现效应反转的概率 */
  function effectReversalProb(k, alpha = 0.05, power = 0.8) {
    const psi = qnorm(1 - alpha / 2) + qnorm(power);
    return 1 - Math.pow(pnorm(psi / Math.sqrt(k)), k);
  }

  /** 14.A.3 的曲线 */
  function effectReversalCurve(kMax = 40, alpha = 0.05, power = 0.8) {
    const out = [];
    for (let k = 1; k <= kMax; k++) out.push({ k, p: effectReversalProb(k, alpha, power) });
    return out;
  }

  /**
   * 14.A.4：治疗-中心交互作用下的效能。
   * 一半中心效应为 tau1、一半为 tau2；设计按 Delta = p*tau1+(1-p)*tau2。
   */
  function multicentrePower(k, tau1, tau2, p, sigma, alpha = 0.05, power = 0.8) {
    const Delta = p * tau1 + (1 - p) * tau2;
    const N = 4 * Math.pow(qnorm(1 - alpha / 2) + qnorm(power), 2) * sigma * sigma / (Delta * Delta);
    const se = 2 * sigma / Math.sqrt(N);
    const zc = qnorm(1 - alpha / 2);
    let pw = 0;
    for (let i = 0; i <= k; i++) {
      const m = (i * tau1 + (k - i) * tau2) / k;
      pw += dbinom(i, k, p) * pnorm(m / se - zc);
    }
    return { k, N, power: pw, Delta };
  }

  /** 图 14.3 的曲线 */
  function multicentrePowerCurve(tau1, tau2, p, sigma, kMax = 40, alpha = 0.05) {
    const out = [];
    for (let k = 1; k <= kMax; k++) {
      out.push(multicentrePower(k, tau1, tau2, p, sigma, alpha));
    }
    return out;
  }

  /** log 比值比与标准误 */
  function logOddsRatio(a, n1, b, n2) {
    return {
      lor: Math.log((a / (n1 - a)) / (b / (n2 - b))),
      se: Math.sqrt(1 / a + 1 / (n1 - a) + 1 / b + 1 / (n2 - b)),
    };
  }

  /** 表 14.1 的三种编码（T2 对 T1，符号取反以便与书上一致） */
  function table141Codings() {
    const f1 = logOddsRatio(5, 100, 18, 100);   // T2 vs T1 in F1
    const f2 = logOddsRatio(4, 50, 5, 50);
    const c = (f1.lor + f2.lor) / 2;
    const seC = Math.sqrt(f1.se * f1.se + f2.se * f2.se) / 2;
    const w1 = 1 / (f1.se * f1.se), w2 = 1 / (f2.se * f2.se);
    const cII = (w1 * f1.lor + w2 * f2.lor) / (w1 + w2);
    const seII = Math.sqrt(1 / (w1 + w2));
    return {
      A: { est: f1.lor, se: f1.se },
      B: { est: f2.lor, se: f2.se },
      C: { est: c, se: seC },
      II: { est: cII, se: seII },
    };
  }

  /* ==================== 第 16 章：荟萃分析 ==================== */

  /** Fisher 合并 P：X = -2 Σ log P，df = 2k */
  function fisherCombine(pvals) {
    const X = -2 * pvals.reduce((a, p) => a + Math.log(p), 0);
    const df = 2 * pvals.length;
    return { X, df, p: pchisqUpper(X, df) };
  }

  /** 两个等方差正态的「观测到优势」概率 = Phi(d / sqrt 2) */
  function probSuperiority(d) { return pnorm(d / Math.SQRT2); }

  /** 荟萃分析（N-2k）与无交互线性模型（N-k-1）的误差自由度 */
  function errorDf(N, k) {
    return { meta: N - 2 * k, linear: N - k - 1, diff: k - 1 };
  }

  /** 逆方差加权的固定效应荟萃分析 */
  function fixedEffect(y, se) {
    const w = se.map(s => 1 / (s * s));
    const sw = w.reduce((a, b) => a + b, 0);
    const est = y.reduce((a, yi, i) => a + w[i] * yi, 0) / sw;
    const Q = y.reduce((a, yi, i) => a + w[i] * Math.pow(yi - est, 2), 0);
    return {
      est, se: Math.sqrt(1 / sw), w: w.map(x => x / sw),
      Q, df: y.length - 1, I2: Math.max(0, 100 * (Q - (y.length - 1)) / Q),
    };
  }

  /** DerSimonian–Laird 矩估计 */
  function derSimonianLaird(y, se) {
    const fe = fixedEffect(y, se);
    const w = se.map(s => 1 / (s * s));
    const sw = w.reduce((a, b) => a + b, 0);
    const sw2 = w.reduce((a, b) => a + b * b, 0);
    const C = sw - sw2 / sw;
    const tau2 = Math.max(0, (fe.Q - fe.df) / C);
    const wr = se.map(s => 1 / (s * s + tau2));
    const swr = wr.reduce((a, b) => a + b, 0);
    const est = y.reduce((a, yi, i) => a + wr[i] * yi, 0) / swr;
    return {
      tau2, Q: fe.Q, df: fe.df, C,
      fixed: { est: fe.est, se: fe.se },
      random: { est, se: Math.sqrt(1 / swr) },
      w: wr.map(x => x / swr),
    };
  }

  /** I² 从给定的效应向量与标准误算起 */
  function iSquared(y, se) {
    const fe = fixedEffect(y, se);
    return { Q: fe.Q, df: fe.df, I2: fe.I2 };
  }

  /**
   * 表 16.1 / 16.2 的四种编码（两项试验：200 例与 100 例，各半）。
   * 返回每种编码下的「治疗效应」估计与 SE，以及试验内的两个差。
   * 符号：T2 相对 T1，与书上一致取负号。
   */
  function table161Codings() {
    const t1 = logOddsRatio(5, 100, 18, 100);   // 试验 1：T2 vs T1
    const t2 = logOddsRatio(4, 50, 5, 50);      // 试验 2
    const e1 = t1.lor, s1 = t1.se;
    const e2 = t2.lor, s2 = t2.se;
    const w1 = 1 / (s1 * s1), w2 = 1 / (s2 * s2);
    return {
      e1, e2, s1, s2,
      A: { est: e1, se: s1 },
      B: { est: e2, se: s2 },
      C: { est: (e1 + e2) / 2, se: Math.sqrt(s1 * s1 + s2 * s2) / 2 },
      E: {
        est: (2 / 3) * e1 + (1 / 3) * e2,
        se: Math.sqrt(Math.pow(2 / 3 * s1, 2) + Math.pow(s2 / 3, 2)),
      },
      II: { est: (w1 * e1 + w2 * e2) / (w1 + w2), se: Math.sqrt(1 / (w1 + w2)) },
      weights: { w1: w1 / (w1 + w2), w2: w2 / (w1 + w2) },
    };
  }

  /** 图 16.4：按试验 1 的权重 w 合并两个试验估计，返回曲线 */
  function codingSweep(e1, s1, e2, s2, steps = 100) {
    const out = [];
    for (let i = 0; i <= steps; i++) {
      const w = i / steps;
      const est = w * e1 + (1 - w) * e2;
      const se = Math.sqrt(w * w * s1 * s1 + (1 - w) * (1 - w) * s2 * s2);
      out.push({ w, est, se, wald: est / se });
    }
    return out;
  }

  /** 两试验规则：两项都显著所需的每项效能 */
  function twoTrialsRule(alphaOneSided = 0.025, target = 0.8) {
    const perTrial = Math.sqrt(target);
    const zStd = qnorm(1 - alphaOneSided) + qnorm(target);
    const zTwo = qnorm(1 - alphaOneSided) + qnorm(perTrial);
    return {
      jointIfNull: alphaOneSided * alphaOneSided,
      jointIfBothPowered: target * target,
      perTrialPowerNeeded: perTrial,
      nRatio: Math.pow(zTwo / zStd, 2),
    };
  }

  /**
   * 16.2.18 基线风险的理论斜率：真实效应恒定、观测对照率当协变量。
   * @param {number} p0 对照真实风险
   * @param {number} sdP 真实风险的试验间标准差
   * @param {number} n 每组样本量
   */
  function baselineSlope(p0, sdP, n) {
    const noise = p0 * (1 - p0) / n;
    return -noise / (sdP * sdP + noise);
  }

  /** 16.2.17 最优权重与 MSE：高质量无偏、低质量有偏倚 beta */
  function qualityWeight(vH, vL, beta) {
    const w = vH / (vH + beta * beta + vL);
    const mse = w * w * (beta * beta + vL) + (1 - w) * (1 - w) * vH;
    return { w, mse, bias2: w * w * beta * beta, variance: mse - w * w * beta * beta };
  }

  /** 16.2.21 网络荟萃分析：k 种治疗的两两对比数 */
  function pairwiseCount(k) { return k * (k - 1) / 2; }

  /* ==================== 第 17 章：交叉试验 ==================== */

  /**
   * 17.2.1 表 17.1-17.4：AB/BA 交叉的期望 FEV1。
   * 顺序 1 = 安慰剂 -> 活性；顺序 2 = 活性 -> 安慰剂。
   * 携带效应只出现在第二周期，且只来自活性药。
   * @param {object} o {base, tau, delta, pi, lambda}
   * @returns {object} 两个顺序的两期均值与「活性 - 安慰剂」个体内差
   */
  function abbaMeans(o) {
    const base = o.base, tau = o.tau, delta = o.delta || 0;
    const pi = o.pi || 0, lambda = o.lambda || 0;
    const p1 = base + delta;
    const b1 = base + delta + tau + pi;
    const b2 = base + tau;
    const p2 = base + pi + lambda;
    return {
      seq1: { p1, p2: b1, diff: b1 - p1 },
      seq2: { p1: b2, p2, diff: b2 - p2 },
      mean: ((b1 - p1) + (b2 - p2)) / 2,
      par: b2 - p1,        // 只用第一周期
      cros: ((b1 - p1) + (b2 - p2)) / 2,
    };
  }

  /** 17.2.4 表 17.5 的 AABB/BBAA 权重（顺序 1；顺序 2 取负） */
  const TABLE175 = [6 / 20, 4 / 20, -7 / 20, -3 / 20];

  /** 17.2.4 表 17.6：四个模型下的最小范数无偏权重与方差膨胀因子 q */
  const TABLE176 = {
    no:      { w: [1 / 4, 1 / 4, -1 / 4, -1 / 4], q: 1 },
    simple:  { w: [6 / 20, 4 / 20, -7 / 20, -3 / 20], q: 1.1 },
    steady:  { w: [1 / 4, 1 / 4, 0, -1 / 2], q: 1.5 },
    general: { w: [1, -1 / 2, 0, -1 / 2], q: 6 },
  };

  /**
   * 17.2.4 权重对四类携带效应的偏倚系数。
   * 单元：AABB = P1 A, P2 A(prev A), P3 B(prev A), P4 B(prev B)
   *       BBAA = P1 B, P2 B(prev B), P3 A(prev B), P4 A(prev A)
   * @param {number[]} w1 顺序 1 的 4 个权重（顺序 2 = -w1）
   * @returns {{lAA:number,lAB:number,lBA:number,lBB:number}}
   */
  function carryBiasCoefs(w1) {
    // 顺序 2 的权重是 -w1，所以 BBAA-P4 贡献 -w1[3]、BBAA-P2 贡献 -w1[1]
    return {
      lAA: w1[1] - w1[3],
      lAB: w1[2],
      lBA: -w1[2],
      lBB: w1[3] - w1[1],
    };
  }

  /** 偏倚 = sum(coef * lambda)，lambda = {lAA,lAB,lBA,lBB} */
  function carryBias(w1, lam) {
    const c = carryBiasCoefs(w1);
    return c.lAA * lam.lAA + c.lAB * lam.lAB + c.lBA * lam.lBA + c.lBB * lam.lBB;
  }

  /** 17.2.4 稳态权重 0, 1/2, 0, -1/2（估计 (A+a) - (B+b)） */
  const STEADY_ALT = [0, 1 / 2, 0, -1 / 2];

  /**
   * 17.2.5 两阶段程序的 Ⅰ 类错误（解析，正态近似）。
   * CARRY 用两周期合计，PAR 用第一周期，二者相关系数
   *   sqrt((2 rho + 1) / (2 (rho + 1)))，rho = 受试者间方差 / 总方差。
   * @param {number} rho 受试者间方差占比
   * @param {object} o {alphaCarry, alphaPar, alphaCros}
   * @returns {{overall:number, conditional:number, corr:number}}
   */
  function twoStageError(rho, o) {
    o = o || {};
    const aC = o.alphaCarry === undefined ? 0.10 : o.alphaCarry;
    const aP = o.alphaPar === undefined ? 0.05 : o.alphaPar;
    const aR = o.alphaCros === undefined ? 0.05 : o.alphaCros;
    // CARRY（两周期合计）与 PAR（第一周期）共用第一周期的误差项，
    // 相关系数 = sqrt((2 rho + 1) / (2 (rho + 1)))，rho = 0 时是 0.7071。
    const corr = o.corr === undefined
      ? Math.sqrt((2 * rho + 1) / (2 * (rho + 1)))
      : o.corr;
    const b = qnorm(1 - aC / 2);
    const a = qnorm(1 - aP / 2);
    const joint = pbivRect(a, b, corr);
    return {
      corr,
      overall: joint + (1 - aC) * aR,
      conditional: joint / aC,
      joint,
    };
  }

  /**
   * P(|X| > a, |Y| > b) 对标准二元正态，相关系数 r。
   * 四个象限逐个用容斥展开，不能直接把四个分布函数相加。
   */
  function pbivRect(a, b, r) {
    const q1 = pbivnorm(-a, -b, r);                       // X<-a, Y<-b
    const q2 = pnorm(-a) - pbivnorm(-a, b, r);            // X<-a, Y> b
    const q3 = pnorm(-b) - pbivnorm(a, -b, r);            // X> a, Y<-b
    const q4 = 1 - pnorm(a) - pnorm(b) + pbivnorm(a, b, r); // X> a, Y> b
    return q1 + q2 + q3 + q4;
  }

  /**
   * 17.2.3 序列合计检验的效能：顺序 1 的第二周期带 lambda。
   * 合计的方差 = 2 (4 rho + 2) / n（sigma = 1）。
   * @param {number} n 每组例数
   * @param {number} lambda 携带效应（以 sigma 为单位）
   * @param {number} rho 受试者间方差占比
   * @param {number} alpha 双侧水平
   */
  function carryPower(n, lambda, rho, alpha) {
    rho = rho === undefined ? 1 : rho;
    alpha = alpha === undefined ? 0.10 : alpha;
    const se = Math.sqrt(2 * (4 * rho + 2) / n);
    return pnorm(lambda / se - qnorm(1 - alpha / 2));
  }

  /** 17.2.3 检出给定 lambda 所需 n（每组），80% 效能 */
  function carryN(lambda, rho, power) {
    rho = rho === undefined ? 1 : rho;
    power = power === undefined ? 0.80 : power;
    const z = qnorm(1 - 0.05) + qnorm(power);
    return 2 * (4 * rho + 2) * z * z / (lambda * lambda);
  }

  /**
   * 17.2.7 交叉设计的自由度记账。
   * @param {number} n 患者数
   * @param {number} p 周期数
   * @param {number} t 治疗数
   */
  function crossoverDf(n, p, t) {
    t = t || 2;
    const obs = n * p;
    const resid = obs - (n + p + t - 2);
    const inter = (n - 1) * (t - 1);
    return { obs, resid, inter, pure: resid - inter, residGtN: resid > n, interEstimable: resid - inter >= 1 };
  }

  /**
   * 17 章演示：AB/BA 的单元均值表（用于「四张表」演示）。
   * 返回两个顺序在两期的期望值，参数含义同 abbaMeans。
   */
  function abbaCells(o) {
    const r = abbaMeans(o);
    return [
      { seq: "P/beta", p1: r.seq1.p1, p2: r.seq1.p2 },
      { seq: "beta/P", p1: r.seq2.p1, p2: r.seq2.p2 },
    ];
  }

  /* ==================== 第 18 章：n-of-1 试验 ==================== */

  /**
   * 18.2.2 图 18.1：单侧 P 值的密度。
   * 检验统计量 Z ~ N(delta, 1)，p = 1 - Phi(Z)，
   * 密度 f(p) = phi(z_p - delta) / phi(z_p)，z_p = Phi^{-1}(1-p)。
   * @param {number} p P 值
   * @param {number} delta 非中心参数
   */
  function pvalDensity(p, delta) {
    if (p <= 0 || p >= 1) return 0;
    const zp = qnorm(1 - p);
    return Math.exp(-0.5 * (zp - delta) * (zp - delta) + 0.5 * zp * zp);
  }

  /** 给定效能求 delta：delta = z_{1-alpha} + z_{power}（单侧 alpha） */
  function powerToDelta(power, alpha) {
    alpha = alpha || 0.025;
    return qnorm(1 - alpha) + qnorm(power);
  }

  /**
   * 18.2.3 固定效应方差：Var = 2 sigma^2 / (n k)
   */
  function nof1VarFixed(n, k, sigma2) {
    return 2 * sigma2 / (n * k);
  }

  /**
   * 18.2.4 随机效应方差：Var = psi^2 / n + 2 sigma^2 / (n k)
   */
  function nof1VarRandom(n, k, sigma2, psi2) {
    return psi2 / n + 2 * sigma2 / (n * k);
  }

  /** 18.2.4 两阶段：每位患者一个对比，其方差 = psi^2 + 2 sigma^2/k */
  function nof1ContrastVar(k, sigma2, psi2) {
    return psi2 + 2 * sigma2 / k;
  }

  /**
   * 18.2.5 收缩权重：个体信息 1/(2 sigma^2/k) 与总体信息 1/psi^2 之比。
   * w = (k/(2 sigma^2)) / (k/(2 sigma^2) + 1/psi^2)
   */
  function shrinkWeight(k, sigma2, psi2) {
    const own = k / (2 * sigma2);
    const tot = 1 / psi2;
    return own / (own + tot);
  }

  /** 表 18.1：23 例阿米替林偏好数据 */
  const TABLE181 = [
    { pattern: "0/3", Y: 0, n: 3, f: 1 },
    { pattern: "1/3", Y: 1, n: 3, f: 6 },
    { pattern: "2/3", Y: 2, n: 3, f: 5 },
    { pattern: "3/3", Y: 3, n: 3, f: 5 },
    { pattern: "3/4", Y: 3, n: 4, f: 3 },
    { pattern: "4/4", Y: 4, n: 4, f: 2 },
    { pattern: "4/6", Y: 4, n: 6, f: 1 },
  ];

  /** 二项系数 */
  function binomCoeff(n, k) {
    if (k < 0 || k > n) return 0;
    let r = 1;
    for (let i = 1; i <= k; i++) r = (r * (n - k + i)) / i;
    return r;
  }

  /** 二项概率质量 */
  function binomPmf(k, n, p) {
    if (k < 0 || k > n) return 0;
    if (p <= 0) return k === 0 ? 1 : 0;
    if (p >= 1) return k === n ? 1 : 0;
    return binomCoeff(n, k) * Math.pow(p, k) * Math.pow(1 - p, n - k);
  }

  /** logit / expit */
  function expit(x) { return 1 / (1 + Math.exp(-x)); }

  // 80 点 Gauss-Hermite（概率论版）：节点与权重，sum(w)=1，sum(w x^2)=1
  const GH18 = (function () {
    const m = 80;
    const J = [];
    for (let i = 0; i < m; i++) {
      J.push(new Array(m).fill(0));
    }
    for (let i = 0; i < m - 1; i++) {
      const b = Math.sqrt(i + 1);
      J[i][i + 1] = b; J[i + 1][i] = b;
    }
    // 对称三对角矩阵的特征分解：用 QL 隐式位移（简化版：Jacobi 旋转）
    // 对 80x80 足够快，一次算完缓存。
    const A = J.map(r => r.slice());
    const V = [];
    for (let i = 0; i < m; i++) {
      const row = new Array(m).fill(0); row[i] = 1; V.push(row);
    }
    for (let sweep = 0; sweep < 100; sweep++) {
      let off = 0;
      for (let i = 0; i < m - 1; i++) off += A[i][i + 1] * A[i][i + 1];
      if (off < 1e-22) break;
      for (let p = 0; p < m - 1; p++) {
        for (let q = p + 1; q < m; q++) {
          const apq = A[p][q];
          if (Math.abs(apq) < 1e-18) continue;
          const app = A[p][p], aqq = A[q][q];
          const theta = (aqq - app) / (2 * apq);
          const t = Math.sign(theta || 1) / (Math.abs(theta) + Math.sqrt(theta * theta + 1));
          const c = 1 / Math.sqrt(t * t + 1), s = t * c;
          for (let i = 0; i < m; i++) {
            const aip = A[i][p], aiq = A[i][q];
            A[i][p] = c * aip - s * aiq;
            A[i][q] = s * aip + c * aiq;
          }
          for (let i = 0; i < m; i++) {
            const api = A[p][i], aqi = A[q][i];
            A[p][i] = c * api - s * aqi;
            A[q][i] = s * api + c * aqi;
          }
          for (let i = 0; i < m; i++) {
            const vip = V[i][p], viq = V[i][q];
            V[i][p] = c * vip - s * viq;
            V[i][q] = s * vip + c * viq;
          }
        }
      }
    }
    const x = [], w = [];
    for (let i = 0; i < m; i++) { x.push(A[i][i]); w.push(V[0][i] * V[0][i]); }
    // 按节点升序
    const idx = x.map((v, i) => i).sort((a, b) => x[a] - x[b]);
    return { x: idx.map(i => x[i]), w: idx.map(i => w[i]) };
  })();

  /**
   * 表 18.1 的 logit-正态边缘似然。
   * Y_i ~ Bin(n_i, P_i)，logit(P_i) = mu + sigma z，z ~ N(0,1)。
   */
  function nof1LogLik(mu, sigma) {
    let ll = 0;
    for (const row of TABLE181) {
      let lik = 0;
      for (let g = 0; g < GH18.x.length; g++) {
        lik += GH18.w[g] * binomPmf(row.Y, row.n, expit(mu + sigma * GH18.x[g]));
      }
      if (lik <= 0) return -Infinity;
      ll += row.f * Math.log(lik);
    }
    return ll;
  }

  /**
   * 拟合 logit-正态随机效应模型（网格 + 局部细化）。
   * 返回 {mu, sigma, logLik, fitted:[{pattern, raw, shrunk}]}
   */
  function nof1Fit() {
    let best = { mu: 0, sigma: 0, ll: -Infinity };
    for (let mu = -0.4; mu <= 1.6; mu += 0.02) {
      for (let s = 0; s <= 1.6; s += 0.02) {
        const ll = nof1LogLik(mu, s);
        if (ll > best.ll) best = { mu, sigma: s, ll };
      }
    }
    // 局部细化
    let step = 0.01;
    for (let it = 0; it < 40; it++) {
      let improved = false;
      for (const dm of [-step, step]) {
        for (const ds of [-step, step]) {
          const mu = best.mu + dm, s = Math.max(0, best.sigma + ds);
          const ll = nof1LogLik(mu, s);
          if (ll > best.ll) { best = { mu, sigma: s, ll }; improved = true; }
        }
      }
      if (!improved) step /= 2;
    }
    const fitted = TABLE181.map(row => {
      let num = 0, den = 0;
      for (let g = 0; g < GH18.x.length; g++) {
        const p = expit(best.mu + best.sigma * GH18.x[g]);
        const wt = GH18.w[g] * binomPmf(row.Y, row.n, p);
        num += wt * p; den += wt;
      }
      return { pattern: row.pattern, f: row.f, raw: row.Y / row.n, shrunk: num / den };
    });
    return { mu: best.mu, sigma: best.sigma, logLik: best.ll, fitted };
  }

  /**
   * 图 18.3：P(max/min 估计方差 >= ratio)，每人 df 个自由度、真实方差相同。
   * 用 F 分布与顺序统计量的精确积分太慢，这里用固定种子的蒙特卡洛。
   */
  function maxMinProb(df, npat, ratio, reps, seed) {
    reps = reps || 20000;
    const rng = mulberry32(seed || 20261021);
    let hits = 0;
    for (let r = 0; r < reps; r++) {
      let mn = Infinity, mx = 0;
      for (let i = 0; i < npat; i++) {
        // chi2_df / df = Gamma(df/2, rate=df/2)
        let v = 0;
        for (let j = 0; j < df; j++) { const z = rnorm(rng); v += z * z; }
        v /= df;
        if (v < mn) mn = v;
        if (v > mx) mx = v;
      }
      if (mx / mn >= ratio) hits++;
    }
    return hits / reps;
  }

  /** 18.2.7：猜中完整顺序的概率 */
  function guessProb(nA, nB) {
    // 每对内部顺序随机：2^(对数)；全部排列但各治疗次数固定：C(n, nA)
    const pairs = Math.min(nA, nB);
    const total = nA + nB;
    return {
      byPairs: Math.pow(2, pairs),
      pByPairs: Math.pow(2, -pairs),
      byPerm: binomCoeff(total, nA),
      pByPerm: 1 / binomCoeff(total, nA),
    };
  }

  /**
   * 18.2.7 的 VAS 例子：给定 6 个读数与假定顺序，算两样本 t。
   */
  function vasExample() {
    const y = [63, 66, 24, 61, 27, 23];
    const trt = ["A", "A", "B", "A", "B", "B"];
    const A = [], B = [];
    for (let i = 0; i < y.length; i++) (trt[i] === "A" ? A : B).push(y[i]);
    const mean = a => a.reduce((s, v) => s + v, 0) / a.length;
    const varOf = a => {
      const m = mean(a);
      return a.reduce((s, v) => s + (v - m) * (v - m), 0) / (a.length - 1);
    };
    const mA = mean(A), mB = mean(B);
    const sp2 = ((A.length - 1) * varOf(A) + (B.length - 1) * varOf(B)) / (A.length + B.length - 2);
    const se = Math.sqrt(sp2 * (1 / A.length + 1 / B.length));
    const t = (mA - mB) / se;
    return { mA, mB, diff: mA - mB, se, t, df: A.length + B.length - 2 };
  }

  /* ==================== 第 19 章：序贯与灵活试验 ==================== */

  /** 二元正态分布函数（Drezner-Wesolowsky，精度约 1e-7）。用于两次查看的穿越概率。 */
  function pbivnorm2(h, k, r) {
    const hk = h * k, hh = h * h, kk = k * k;
    const w = [0.1713244923791705, 0.3607615730481384, 0.4679139345726904,
               0.04717533638651177, 0.1069393259953183, 0.1600783285433464,
               0.2031674267230659, 0.2334925365383547, 0.2491470458134029];
    const x = [-0.9324695142031522, -0.6612093864662647, -0.2386191860831970,
               -0.9815606342467191, -0.9041172563704750, -0.7699026741943050,
               -0.5873179542866171, -0.3678314989981802, -0.1252334085114692];
    const b = [0.0000000000000000, 0.0000000000000000, 0.0000000000000000,
               0.0000000000000000, 0.0000000000000000, 0.0000000000000000,
               0.0000000000000000, 0.0000000000000000, 0.0000000000000000];
    const asr = Math.asin(r);
    let bvn = 0;
    if (Math.abs(r) < 0.925) {
      for (let i = 0; i < 3; i++) {
        const hs = (h * h + k * k) / 2;
        const asr1 = asr / 2;
        for (let j = 0; j < 3; j++) {
          for (let is = -1; is <= 1; is += 2) {
            const sn = Math.sin(asr1 * (is * x[i] + 1) / 2);
            bvn += w[i] * w[j] * Math.exp((sn * hk - hs) / (1 - sn * sn));
          }
        }
      }
      bvn = bvn * asr / (4 * Math.PI) + pnorm(-h) * pnorm(-k);
    } else {
      bvn = (h * k < 0) ? 0.5 * (pnorm(h) + pnorm(k)) - 0.5 : 0;
    }
    return bvn;
  }

  /**
   * 两次查看的组序贯穿越概率（数值积分，精度约 1e-8）。
   * Cov(Z1, Z2) = sqrt(t1/t2)。返回 {p1, p2, total}。
   */
  function gs2(c1, c2, t1, t2) {
    const r = Math.sqrt(t1 / t2);
    const sd = Math.sqrt(1 - r * r);
    const p1 = 2 * pnorm(-c1);
    // 在 |Z1|<c1 的条件下，Z2 | Z1=u ~ N(r u, 1-r^2)。
    // 对 u 做 Simpson 积分求 P(|Z1|<c1 且 |Z2|>=c2)。
    const M = 400;
    const a = -c1, b = c1;
    let sum = 0;
    for (let i = 0; i <= M; i++) {
      const u = a + (b - a) * i / M;
      const wt = (i === 0 || i === M) ? 1 : (i % 2 ? 4 : 2);
      const dens1 = Math.exp(-0.5 * u * u) / Math.sqrt(2 * Math.PI);
      const pOut = 2 * pnorm(-((c2 - r * u) / sd));   // 对称，双侧
      sum += wt * dens1 * pOut;
    }
    // 这一次积分本身就是「第一次没穿越、第二次穿越」的概率，
    // 不需要再拿 2*Phi(-c2) 去减：那会把已经算好的答案当成重叠部分扣掉。
    const p2 = sum * (b - a) / M / 3;
    return { p1, p2, total: p1 + p2 };
  }

  /**
   * 独立增量的 K 次查看穿越概率（蒙特卡洛，用于 K > 2 的演示）。
   * 生成多元正态 Z，协方差 sqrt(t_j/t_k)。
   */
  function gsSim(cvec, tvec, reps, seed) {
    reps = reps || 20000;
    const K = cvec.length;
    const rng = mulberry32(seed || 20261021);
    // 独立增量构造：Z_k = (sum_{j<=k} sqrt(dt_j) e_j) / sqrt(t_k)
    let hits = 0;
    for (let r = 0; r < reps; r++) {
      let s = 0, hit = false;
      for (let k = 0; k < K; k++) {
        const dt = k === 0 ? tvec[0] : tvec[k] - tvec[k - 1];
        s += Math.sqrt(dt) * rnorm(rng);
        const z = s / Math.sqrt(tvec[k]);
        if (Math.abs(z) >= cvec[k]) { hit = true; break; }
      }
      if (hit) hits++;
    }
    return hits / reps;
  }

  /**
   * Armitage-McPherson-Rowe 递推（Simpson 求积），确定性。
   * 与 code/chapter-19.R 的 gs_cross 是同一个算法，数值应一致到 1e-6。
   * 返回 { total, alpha } —— alpha[k] 是第 k 次查看的穿越概率。
   */
  function gsCross(cvec, tvec, n) {
    n = n || 401;
    if (n % 2 === 0) n += 1;
    const K = cvec.length;
    const alpha = new Array(K).fill(0);
    alpha[0] = 2 * pnorm(-cvec[0]);
    if (K === 1) return { total: alpha[0], alpha: alpha };

    let v = new Array(n), f = new Array(n);
    for (let i = 0; i < n; i++) {
      v[i] = -cvec[0] + 2 * cvec[0] * i / (n - 1);
      f[i] = Math.exp(-0.5 * v[i] * v[i]) / Math.sqrt(2 * Math.PI);
    }
    for (let k = 1; k < K; k++) {
      const rho = Math.sqrt(tvec[k - 1] / tvec[k]);
      const s = Math.sqrt(1 - rho * rho);
      const h = v[1] - v[0];
      const w = new Array(n);
      for (let i = 0; i < n; i++) {
        w[i] = ((i === 0 || i === n - 1) ? 1 : (i % 2 ? 4 : 2)) * h / 3;
      }
      let a = 0;
      for (let i = 0; i < n; i++) {
        a += w[i] * f[i] * 2 * pnorm(-(cvec[k] - rho * v[i]) / s);
      }
      alpha[k] = a;
      // 亚密度推进到下一次查看的网格
      const z = new Array(n), fn = new Array(n).fill(0);
      for (let i = 0; i < n; i++) z[i] = -cvec[k] + 2 * cvec[k] * i / (n - 1);
      const c0 = 1 / (s * Math.sqrt(2 * Math.PI));
      for (let i = 0; i < n; i++) {
        let acc = 0;
        for (let j = 0; j < n; j++) {
          const d = (z[i] - rho * v[j]) / s;
          acc += w[j] * f[j] * Math.exp(-0.5 * d * d);
        }
        fn[i] = c0 * acc;
      }
      v = z; f = fn;
    }
    let tot = 0;
    for (let k = 0; k < K; k++) tot += alpha[k];
    return { total: tot, alpha: alpha };
  }

  /** Pocock 常数边界：二分搜索使总 Ⅰ 类错误 = alpha */
  function pocockConstant(K, alpha) {
    alpha = alpha || 0.05;
    const tv = [];
    for (let k = 1; k <= K; k++) tv.push(k / K);
    let lo = 1.5, hi = 4;
    for (let i = 0; i < 50; i++) {
      const mid = (lo + hi) / 2;
      // total 随 c 单调下降：太大说明临界值不够严，往上走；太小说明太严，往下走。
      if (gsCross(new Array(K).fill(mid), tv, 401).total > alpha) lo = mid; else hi = mid;
    }
    return (lo + hi) / 2;
  }

  /** O'Brien-Fleming：c_k = C/sqrt(t_k)，二分搜索 C */
  function obfConstant(K, alpha) {
    alpha = alpha || 0.05;
    const tv = [];
    for (let k = 1; k <= K; k++) tv.push(k / K);
    let lo = 1.5, hi = 3;
    for (let i = 0; i < 50; i++) {
      const mid = (lo + hi) / 2;
      const cv = tv.map(t => mid / Math.sqrt(t));
      if (gsCross(cv, tv, 401).total > alpha) lo = mid; else hi = mid;
    }
    return (lo + hi) / 2;
  }

  /** 图 19.3：Lan-DeMets 的 alpha 消耗函数 */
  function spendPocock(t, alpha) { alpha = alpha || 0.05; return alpha * Math.log(1 + (Math.E - 1) * t); }
  function spendOBF(t, alpha) { alpha = alpha || 0.05; return 2 * (1 - pnorm(qnorm(1 - alpha / 2) / Math.sqrt(t))); }

  /**
   * 19.1 的随机截断例子：p = 0.19，n = 10，X ~ Bin(10, p)。
   */
  function survivalExample() {
    const p = 0.19, n = 10;
    const probs = [];
    for (let k = 0; k <= n; k++) probs.push(binomPmf(k, n, p));
    let tail4 = 0, tail5 = 0;
    for (let k = 4; k <= n; k++) tail4 += probs[k];
    for (let k = 5; k <= n; k++) tail5 += probs[k];
    return { p, n, probs, tail4, tail5 };
  }

  /**
   * 19.2.9 的 Bauer-Köhne 加权例子。
   * 第一阶段 n1 个观测均值 ybar1，第二阶段 n2 个观测均值 ybar2（这里 n2=1）。
   */
  function weightedZ(ybar1, n1, ybar2, n2, v1) {
    const v2 = 1 - v1;
    const z1 = ybar1 * Math.sqrt(n1);
    const z2 = ybar2 * Math.sqrt(n2);
    const zstar = Math.sqrt(v1) * z1 + Math.sqrt(v2) * z2;
    const pooled = (n1 * ybar1 + n2 * ybar2) / (n1 + n2);
    const zpool = pooled * Math.sqrt(n1 + n2);
    return { z1, z2, zstar, zpool, pooled, pStar: pnorm(-zstar), pPool: pnorm(-zpool) };
  }

  /**
   * 表 19.1：给定最终两组人数与 2:1 -> 1:1 的切换，反解第一队列人数。
   * 干预 nI、对照 nC，第一队列干预 a、对照 2a。
   */
  function smokingTrial(nI, nC) {
    const a = nC - nI;
    return {
      firstInt: a, firstCtl: 2 * a,
      secondEach: nI - a,
      fracInt: a / nI, fracCtl: (2 * a) / nC,
      gap: (2 * a) / nC - a / nI,
    };
  }

  /** 效能：单侧 alpha、效应 delta、n 个观测（sigma = 1） */
  function oneSidedPower(delta, n, alpha) {
    alpha = alpha || 0.05;
    return pnorm(delta * Math.sqrt(n) - qnorm(1 - alpha));
  }

  /** Pocock / OBF 常数查表（K = 2..20，双侧 alpha = 0.05，n=801 求积）。
   *  数值来自 code/chapter-19.R 第 8b 节的同一递推，与 JS 的 gsCross 一致到 1e-6。 */
  var POCOCK_TAB = [2.178272, 2.289478, 2.361298, 2.413176, 2.453211, 2.485488,
    2.512336, 2.535195, 2.555013, 2.572445, 2.587962, 2.601911, 2.614554,
    2.626096, 2.636699, 2.646491, 2.655578, 2.664046, 2.671968];
  var OBF_TAB = [1.977431, 2.004036, 2.024295, 2.040073, 2.052793, 2.063317,
    2.072207, 2.079845, 2.086502, 2.092372, 2.097601, 2.102297, 2.106547,
    2.110417, 2.113962, 2.117225, 2.120242, 2.123042, 2.125652];

  function pocockC(K) { return POCOCK_TAB[Math.max(2, Math.min(20, K)) - 2]; }
  function obfC(K) { return OBF_TAB[Math.max(2, Math.min(20, K)) - 2]; }

  /** 三种方案在第 k 次查看（共 K 次）的标称双侧水平 */
  function nominalLevel(k, K, scheme) {
    var t = k / K;
    if (scheme === "pocock") return 2 * pnorm(-pocockC(K));
    if (scheme === "obf") return 2 * pnorm(-obfC(K) / Math.sqrt(t));
    if (scheme === "peto") return (k === K) ? 0.05 : 0.001;
    return 0.05;
  }

  /** 反复检验（每次固定双侧 0.05）的总 Ⅰ 类错误，K = 1..2000。
   *  表由 code/chapter-19.R 第 3 节的 gs_cross 算出（n=401，K>500 时 201）。 */
  var INFL_KS = [1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17,
    18, 19, 20, 25, 30, 40, 50, 75, 100, 150, 200, 300, 500, 750, 1000,
    1500, 2000];
  var INFL_TI = [0.050000, 0.083118, 0.107256, 0.126169, 0.141689, 0.154835,
    0.166227, 0.176270, 0.185247, 0.193357, 0.200749, 0.207539, 0.213814,
    0.219646, 0.225091, 0.230197, 0.235001, 0.239537, 0.243833, 0.247911,
    0.265668, 0.280163, 0.302933, 0.320450, 0.351816, 0.373619, 0.403593,
    0.424271, 0.452523, 0.486563, 0.512330, 0.529932, 0.553828, 0.570622];

  /** 对数线性插值：返回 {value, exact} */
  function inflationAt(K) {
    K = Math.max(1, Math.min(2000, K));
    for (var i = 0; i < INFL_KS.length; i++) {
      if (INFL_KS[i] === K) return { value: INFL_TI[i], exact: true };
    }
    for (var j = 1; j < INFL_KS.length; j++) {
      if (INFL_KS[j] > K) {
        var x0 = Math.log(INFL_KS[j - 1]), x1 = Math.log(INFL_KS[j]);
        var w = (Math.log(K) - x0) / (x1 - x0);
        return { value: INFL_TI[j - 1] + w * (INFL_TI[j] - INFL_TI[j - 1]), exact: false };
      }
    }
    return { value: INFL_TI[INFL_TI.length - 1], exact: false };
  }

  /**
   * Bauer-Köhne 权重的作用（19.2.9 的 1000 件产品例子）。
   * 前 n1 个观测均值 ybar1，权重 v1；第二个观测 y2，权重 1-v1。
   * 返回加权 Z*、未加权 Z、以及使 Z* 恰好显著的 v1 阈值。
   */
  function bauerKohne(ybar1, n1, y2, v1) {
    var z1 = ybar1 * Math.sqrt(n1), z2 = y2;
    var zstar = Math.sqrt(v1) * z1 + Math.sqrt(1 - v1) * z2;
    var pooled = (n1 * ybar1 + y2) / (n1 + 1);
    var zpool = pooled * Math.sqrt(n1 + 1);
    // 解 sqrt(v)*z1 + sqrt(1-v)*z2 = 1.645，用二分
    var lo = 0, hi = 1, target = 1.6448536269514722;
    for (var i = 0; i < 80; i++) {
      var mid = (lo + hi) / 2;
      var v = Math.sqrt(mid) * z1 + Math.sqrt(1 - mid) * z2;
      if (v > target) lo = mid; else hi = mid;
    }
    // 二分给出「Z* 恰好等于 1.645」的 v1。z1 < 0 < z2 时 Z* 随 v1 递减，
    // 所以 v1 小于这个数才显著。
    return { z1: z1, z2: z2, zstar: zstar, zpool: zpool, pooled: pooled,
             pStar: pnorm(-zstar), pPool: pnorm(-zpool), vCross: (lo + hi) / 2 };
  }

  /**
   * 随机截断的似然：p 为成功概率，k 个成功、n 个失败（这里 n 是总人数）。
   * 返回对数似然、MLE 与相对 p0 的似然比。
   */
  function truncLik(s, n, p0) {
    var lgammaTerm = lgamma(n + 1) - lgamma(s + 1) - lgamma(n - s + 1);
    function ll(p) {
      var t1 = s === 0 ? 0 : s * Math.log(p);
      var t2 = n - s === 0 ? 0 : (n - s) * Math.log(1 - p);
      return lgammaTerm + t1 + t2;
    }
    var mle = s / n;
    var ll0 = ll(p0);
    return { mle: mle, logLik0: ll0, logLikMle: ll(mle),
             lr: Math.exp(ll(mle) - ll0), p0: p0 };
  }

  /** 图 19.4 的重新绘制：从 N(0,25) 抽 m 个「真实效应」，用核密度估计看能否恢复 N(0,25)。
   *  纯 JS，固定种子，页面加载即可复现。 */
  function priorRecovery(m, seed, bw) {
    var rng = mulberry32(seed || 19041994);
    var x = [];
    for (var i = 0; i < m; i++) x.push(5 * rnorm(rng));
    bw = bw || 1.06 * 5 * Math.pow(m, -0.2);
    var grid = [], dens = [];
    for (var g = 0; g <= 120; g++) {
      var z = -15 + 30 * g / 120;
      var acc = 0;
      for (var j = 0; j < m; j++) {
        var d = (z - x[j]) / bw;
        acc += Math.exp(-0.5 * d * d);
      }
      grid.push(z); dens.push(acc / (m * bw * Math.sqrt(2 * Math.PI)));
    }
    return { x: x, grid: grid, dens: dens, bw: bw, m: m };
  }

  /* ==================== 第 20 章：剂量探索 ==================== */

  /**
   * 队列固定效应模型下「剂量 j 对安慰剂」的对比方差（单位 sigma^2）。
   * cohorts: 每个元素是 {dose:[...], n:[...]}；dose 0 = 安慰剂。
   * 模型：y = 队列截距 + 剂量效应 + 误差。用伪逆处理秩亏。
   */
  function designVar(cohorts, j) {
    var K = 0;
    cohorts.forEach(function (c) {
      c.dose.forEach(function (d) { if (d > K) K = d; });
    });
    var C = cohorts.length, P = C + K;
    var XtX = [];
    for (var a = 0; a < P; a++) XtX.push(new Array(P).fill(0));
    cohorts.forEach(function (c, ci) {
      var m = c.dose.length;
      for (var r = 0; r < m; r++) {
        var d = c.dose[r], n = c.n[r];
        var idx = [ci];
        if (d > 0) idx.push(C + d - 1);
        for (var p = 0; p < idx.length; p++) {
          for (var q = 0; q < idx.length; q++) XtX[idx[p]][idx[q]] += n;
        }
      }
    });
    var inv = pinvSym(XtX);
    var e = new Array(P).fill(0);
    e[C + j - 1] = 1;
    var s = 0;
    for (var p2 = 0; p2 < P; p2++) {
      for (var q2 = 0; q2 < P; q2++) s += e[p2] * inv[p2][q2] * e[q2];
    }
    return s;
  }

  /** 对称矩阵伪逆：先 Jacobi 对角化，再按容差截断。 */
  function pinvSym(A) {
    var n = A.length;
    var M = A.map(function (r) { return r.slice(); });
    var V = [];
    for (var i = 0; i < n; i++) {
      V.push(new Array(n).fill(0)); V[i][i] = 1;
    }
    for (var sweep = 0; sweep < 100; sweep++) {
      var off = 0;
      for (var i2 = 0; i2 < n; i2++)
        for (var j2 = i2 + 1; j2 < n; j2++) off += M[i2][j2] * M[i2][j2];
      if (off < 1e-24) break;
      for (var p = 0; p < n; p++) {
        for (var q = p + 1; q < n; q++) {
          if (Math.abs(M[p][q]) < 1e-30) continue;
          var theta = (M[q][q] - M[p][p]) / (2 * M[p][q]);
          var t = Math.sign(theta || 1) / (Math.abs(theta) + Math.sqrt(theta * theta + 1));
          var c = 1 / Math.sqrt(t * t + 1), s2 = t * c;
          for (var k = 0; k < n; k++) {
            var mkp = M[k][p], mkq = M[k][q];
            M[k][p] = c * mkp - s2 * mkq;
            M[k][q] = s2 * mkp + c * mkq;
          }
          for (var k2 = 0; k2 < n; k2++) {
            var mpk = M[p][k2], mqk = M[q][k2];
            M[p][k2] = c * mpk - s2 * mqk;
            M[q][k2] = s2 * mpk + c * mqk;
          }
          for (var k3 = 0; k3 < n; k3++) {
            var vkp = V[k3][p], vkq = V[k3][q];
            V[k3][p] = c * vkp - s2 * vkq;
            V[k3][q] = s2 * vkp + c * vkq;
          }
        }
      }
    }
    var maxAbs = 0;
    for (var i3 = 0; i3 < n; i3++) maxAbs = Math.max(maxAbs, Math.abs(M[i3][i3]));
    var tol = Math.max(maxAbs, 1) * 1e-10;
    var out = [];
    for (var a2 = 0; a2 < n; a2++) out.push(new Array(n).fill(0));
    for (var d2 = 0; d2 < n; d2++) {
      if (Math.abs(M[d2][d2]) <= tol) continue;
      for (var a3 = 0; a3 < n; a3++)
        for (var b3 = 0; b3 < n; b3++)
          out[a3][b3] += V[a3][d2] * V[b3][d2] / M[d2][d2];
    }
    return out;
  }

  // 表 20.1 的两个设计（原书数据）
  var TABLE201_HALVING = [
    { dose: [0, 1], n: [5, 5] },
    { dose: [0, 1, 2], n: [3, 2, 5] },
    { dose: [0, 1, 2, 3], n: [1, 1, 3, 5] },
    { dose: [0, 1, 2, 3, 4], n: [1, 1, 1, 2, 5] },
  ];
  var TABLE201_TRAD = [
    { dose: [0, 1], n: [5, 5] },
    { dose: [0, 2], n: [5, 5] },
    { dose: [0, 3], n: [5, 5] },
    { dose: [0, 4], n: [5, 5] },
  ];

  /** 折半设计在「做完 k 个队列」时、剂量 k 对安慰剂的相对方差。 */
  function halvingCurrent(k) {
    return designVar(TABLE201_HALVING.slice(0, k), k) / 0.4;
  }

  /** 折半设计做完四个队列后，剂量 j 对安慰剂的相对方差。 */
  function halvingFinal(j) {
    return designVar(TABLE201_HALVING, j) / 0.4;
  }

  /** 剂量度量 g(d) = log2(d/d0)/log2(dmax/d0)，把 d0..dmax 映到 0..1。 */
  function doseMetameter(d, d0, dmax) {
    return Math.log(d / d0) / Math.log(dmax / d0);
  }

  /**
   * 图 20.2 的三条曲线（教学构造）。
   * 原书只给了三个地标：最优剂量约 0.2（净获益约 0.5）、净获益在约 0.5 归零。
   * 本机把原书图 20.2（印刷页 409）逐点数字化后，用两组饱和曲线拟合：
   *   efficacy(d) = a (1 - exp(-(d/b)^c))
   *   harm(d)     = -h (1 - exp(-(d/k)^m))
   * 参数见下；拟合残差见 code/chapter-20.R 的对照。
   */
  var FIG202 = {
    a: 0.8840, b: 0.2005, c: 0.7710,
    h: 1.2993, k: 0.5366, m: 2.5130,
  };

  function fig202Efficacy(d, p) {
    p = p || FIG202;
    return p.a * (1 - Math.exp(-Math.pow(d / p.b, p.c)));
  }
  function fig202Harm(d, p) {
    p = p || FIG202;
    return -p.h * (1 - Math.exp(-Math.pow(d / p.k, p.m)));
  }
  function fig202Net(d, p) {
    return fig202Efficacy(d, p) + fig202Harm(d, p);
  }

  /** 在 [0, hi] 上找净获益的最大点与零点（二分法）。 */
  function fig202Landmarks(p) {
    p = p || FIG202;
    var best = 0, bestD = 0;
    for (var i = 0; i <= 2000; i++) {
      var d = i / 2000;
      var v = fig202Net(d, p);
      if (v > best) { best = v; bestD = d; }
    }
    var lo = bestD, hi = 1;
    if (fig202Net(hi, p) > 0) return { peak: bestD, peakVal: best, zero: null };
    for (var it = 0; it < 80; it++) {
      var mid = (lo + hi) / 2;
      if (fig202Net(mid, p) > 0) lo = mid; else hi = mid;
    }
    return { peak: bestD, peakVal: best, zero: (lo + hi) / 2 };
  }

  /**
   * CRM（幂工作模型 p_j(theta) = skeleton_j^exp(theta)）的剂量路径。
   * 返回给定毒性序列（"NNT" 这样的字符串）之后的下一个剂量与后验均值毒性。
   */
  var CRM_SKELETON = [0.02, 0.05, 0.10, 0.18, 0.30, 0.45];
  var CRM_TARGET = 0.25;
  var CRM_START = 3;   // 1 起算

  function crmPath(seq, opts) {
    var o = Object.assign({
      skel: CRM_SKELETON, target: CRM_TARGET, start: CRM_START,
      priorSd: 1.34, gridN: 201,
    }, opts || {});
    var th = [], w = [];
    for (var i = 0; i < o.gridN; i++) {
      var t = -4 + 8 * i / (o.gridN - 1);
      th.push(t);
      w.push(Math.exp(-0.5 * Math.pow(t / o.priorSd, 2)));
    }
    var sw = w.reduce(function (a, b) { return a + b; }, 0);
    w = w.map(function (v) { return v / sw; });
    var dcur = o.start, path = [];
    for (var k = 0; k < seq.length; k++) {
      var y = seq.charAt(k).toUpperCase() === "T" ? 1 : 0;
      var acc = 0;
      for (var g = 0; g < th.length; g++) {
        var p = Math.pow(o.skel[dcur - 1], Math.exp(th[g]));
        w[g] *= y ? p : 1 - p;
        acc += w[g];
      }
      for (var g2 = 0; g2 < th.length; g2++) w[g2] /= acc;
      var pm = postMeanTox(w, th, o.skel);
      dcur = 1;
      var bd = Math.abs(pm[0] - o.target);
      for (var j = 1; j < pm.length; j++) {
        var dd = Math.abs(pm[j] - o.target);
        if (dd < bd) { bd = dd; dcur = j + 1; }
      }
      path.push(dcur);
    }
    return { next: dcur, phat: postMeanTox(w, th, o.skel), path: path };
  }

  function postMeanTox(w, th, skel) {
    var out = [];
    for (var j = 0; j < skel.length; j++) {
      var s = 0;
      for (var g = 0; g < th.length; g++) s += w[g] * Math.pow(skel[j], Math.exp(th[g]));
      out.push(s);
    }
    return out;
  }

  /**
   * MCP-Mod 的对比系数与相关矩阵。
   * models: {name: function(d)}；doses: 剂量度量（0 起、1 止）。
   * 每个模型在最高剂量处归一到 1，再中心化并标准化到 Σc_j g_j = 1。
   */
  function mcpModContrasts(models, doses) {
    var names = Object.keys(models);
    var G = names.map(function (nm) {
      var raw = doses.map(models[nm]);
      var top = raw[raw.length - 1];
      return raw.map(function (v) { return v / top; });
    });
    var M = G.length, K = doses.length;
    var out = { names: names, G: G, C: [], S: [], R: [] };
    for (var m = 0; m < M; m++) {
      var gbar = G[m].reduce(function (a, b) { return a + b; }, 0) / K;
      var gc = G[m].map(function (v) { return v - gbar; });
      var s = gc.reduce(function (a, b) { return a + b * b; }, 0);
      out.S.push(s);
      out.C.push(gc.map(function (v) { return v / s; }));
    }
    // Cov(c_a'Y, c_b'Y) = sigma^2 * c_a'c_b；c = gc/S，故 R_ab = gc_a'gc_b / sqrt(S_a S_b)
    for (var a = 0; a < M; a++) {
      var row = [];
      for (var b = 0; b < M; b++) {
        var acc = 0;
        for (var k = 0; k < K; k++) {
          acc += (out.C[a][k] * out.S[a]) * (out.C[b][k] * out.S[b]);
        }
        row.push(acc / Math.sqrt(out.S[a] * out.S[b]));
      }
      out.R.push(row);
    }
    return out;
  }

  /** 最大统计量在零假设下的临界值：多元正态 + 卡方缩放（t 近似）。 */
  function maxTThreshold(R, df, alpha, sims, seed) {
    sims = sims || 200000;
    var rng = mulberry32(seed || 20261021);
    var M = R.length;
    var L = cholesky(R);
    var crit = 0;
    var vals = [];
    for (var s = 0; s < sims; s++) {
      var z = [];
      for (var i = 0; i < M; i++) z.push(rnorm(rng));
      var u = 0, mx = -Infinity;
      for (var i2 = 0; i2 < M; i2++) {
        var acc = 0;
        for (var j = 0; j < M; j++) acc += L[i2][j] * z[j];
        if (acc > mx) mx = acc;
      }
      // 卡方：df 个标准正态平方和
      for (var k = 0; k < df; k++) { var g = rnorm(rng); u += g * g; }
      vals.push(mx / Math.sqrt(u / df));
    }
    vals.sort(function (a, b) { return a - b; });
    var idx = Math.min(vals.length - 1, Math.floor((1 - alpha) * vals.length));
    crit = vals[idx];
    return { crit: crit, vals: vals };
  }

  /** 下三角 Cholesky（R 正定时）。 */
  function cholesky(R) {
    var n = R.length;
    var L = [];
    for (var i = 0; i < n; i++) L.push(new Array(n).fill(0));
    for (var i2 = 0; i2 < n; i2++) {
      for (var j = 0; j <= i2; j++) {
        var s = R[i2][j];
        for (var k = 0; k < j; k++) s -= L[i2][k] * L[j][k];
        if (i2 === j) L[i2][j] = Math.sqrt(Math.max(s, 1e-12));
        else L[i2][j] = s / L[j][j];
      }
    }
    return L;
  }


  /* ==================== 第 21 章：药代动力学与药效动力学 ==================== */

  /* ---- 一室口服模型 C(t) = A (e^{-ke t} - e^{-ka t})，A 只影响尺度 ---- */
  function concOral(t, ka, ke) {
    if (t <= 0) return 0;
    return Math.exp(-ke * t) - Math.exp(-ka * t);
  }
  function tmaxOral(ka, ke) { return Math.log(ka / ke) / (ka - ke); }
  function cmaxOral(ka, ke) { return concOral(tmaxOral(ka, ke), ka, ke); }
  /* 归一化曲线：C(t)/Cmax，最大值为 1 */
  function concOralNorm(t, ka, ke) {
    var cm = cmaxOral(ka, ke);
    return cm > 0 ? concOral(t, ka, ke) / cm : 0;
  }
  /* 多剂叠加（线性动力学）：t 时刻浓度 = sum_{j<n} C(t - j*tau) */
  function concStacked(t, ka, ke, tau, n) {
    var s = 0;
    for (var j = 0; j < n; j++) {
      var u = t - j * tau;
      if (u > 0) s += concOral(u, ka, ke);
    }
    return s;
  }
  /* 累积比 R = 1/(1 - exp(-ke*tau)) */
  function accumRatio(ke, tau) { return 1 / (1 - Math.exp(-ke * tau)); }
  /* 达 90% 稳态所需剂量数 = ln(10)/(ke*tau) */
  function dosesToSteady(ke, tau) { return Math.LN10 / (ke * tau); }

  /* ---- Emax / Hill ---- */
  function hillResp(C, ec50, gam) {
    if (C <= 0) return 0;
    var a = Math.pow(C, gam), b = Math.pow(ec50, gam);
    return a / (a + b);
  }
  /* 达 90% 最大效应所需浓度与 EC50 之比 = 9^(1/gamma) */
  function c90Ratio(gam) { return Math.pow(9, 1 / gam); }

  /* ---- 剂量比例性：三剂量的 beta 方差 ---- */
  /* 模型：Var(log AUC) = sigma^2 * (1 + (dref/d)^2)
     三剂量 d1、sqrt(d1*d3)、d3；返回 Var(beta_hat) */
  function dosePropVar(d1, d3, sigma, dref) {
    var ds = [d1, Math.sqrt(d1 * d3), d3];
    var w = [], x = [], i;
    for (i = 0; i < 3; i++) {
      x.push(Math.log(ds[i]));
      w.push(1 / (sigma * sigma * (1 + Math.pow(dref / ds[i], 2))));
    }
    var sw = 0, swx = 0;
    for (i = 0; i < 3; i++) { sw += w[i]; swx += w[i] * x[i]; }
    var xbar = swx / sw, den = 0;
    for (i = 0; i < 3; i++) den += w[i] * (x[i] - xbar) * (x[i] - xbar);
    return 1 / den;
  }
  /* 两剂量、n 个观测均分、对数间隔 h 时的 Var(beta_hat)（相对值） */
  function twoDoseVar(h, n, sigma) { return sigma * sigma / (n * h * h); }

  /* ---- 表 21.2：非洛地平收缩压的谷峰比 ---- */
  var TABLE212 = [
    { name: "安慰剂",              trough: -8,  peak: -11, printed: 70, corrected: false },
    { name: "非洛地平 10 mg",      trough: -10, peak: -17, printed: 56, corrected: false },
    { name: "非洛地平 20 mg",      trough: -14, peak: -23, printed: 61, corrected: false },
    { name: "非洛地平 10 mg（校正）", trough: -2, peak: -6,  printed: 33, corrected: true },
    { name: "非洛地平 20 mg（校正）", trough: -6, peak: -12, printed: 50, corrected: true }
  ];
  function tpRatio(trough, peak) { return Math.abs(trough) / Math.abs(peak); }

  /* 真实谷效应 Tt、峰效应 Pt（人人相同），每人每处测一次、单次读数 SD = sd。
     「不合格」= 观测比值 T/P < 0.5，等价于 T - 0.5 P < 0（P > 0）。
     T - 0.5P ~ N(Tt - 0.5 Pt, sd^2 (1 + 0.25))，于是
       P(不合格) = Phi( -(Tt - 0.5 Pt) / (sd * sqrt(1.25)) )。
     与 code/chapter-21.R 第 7 节的模拟逐位对得上。 */
  function tpFailProb(Tt, Pt, sd) {
    var m = Tt - 0.5 * Pt, s = sd * Math.sqrt(1.25);
    if (s <= 0) return m < 0 ? 1 : 0;
    return pnorm(-m / s);
  }

  /* ---- 21.2.9 低于定量限：各方法的偏倚（教学数据 mu=1500, sigma=400） ---- */
  var BQL_BIAS = [
    { p: 0.05, m1:   43.43, m3:  -4.55, m5:  -12.69, m7:  -33.75 },
    { p: 0.10, m1:   78.00, m3:  -4.71, m5:  -30.43, m7:  -79.80 },
    { p: 0.15, m1:  109.72, m3:  -5.01, m5:  -50.33, m7: -131.74 },
    { p: 0.20, m1:  139.98, m3:  -5.35, m5:  -71.68, m7: -188.02 },
    { p: 0.25, m1:  169.48, m3:  -5.57, m5:  -94.11, m7: -247.89 },
    { p: 0.30, m1:  198.68, m3:  -5.77, m5: -117.39, m7: -310.92 },
    { p: 0.35, m1:  227.94, m3:  -6.13, m5: -141.31, m7: -376.84 },
    { p: 0.40, m1:  257.56, m3:  -7.29, m5: -165.73, m7: -445.46 },
    { p: 0.45, m1:  287.86, m3:  -8.12, m5: -190.49, m7: -516.68 },
    { p: 0.50, m1:  319.15, m3:  -5.48, m5: -215.42, m7: -590.42 }
  ];
  /* 线性插值取任意删失比例下的偏倚 */
  function bqlBiasAt(p, key) {
    if (p <= BQL_BIAS[0].p) return BQL_BIAS[0][key];
    var n = BQL_BIAS.length;
    if (p >= BQL_BIAS[n - 1].p) return BQL_BIAS[n - 1][key];
    for (var i = 1; i < n; i++) {
      if (p <= BQL_BIAS[i].p) {
        var a = BQL_BIAS[i - 1], b = BQL_BIAS[i];
        var t = (p - a.p) / (b.p - a.p);
        return a[key] + t * (b[key] - a[key]);
      }
    }
    return BQL_BIAS[n - 1][key];
  }


  /* ---- 案例的 SE 失真表：平均报告 SE / beta_hat 的经验 SD（code/chapter-21.R 第 10.3 节） ---- */
  var SE_RATIO = [
    { tau: 0.00, A: 1.879, B: 1.008, E: 0.986 },
    { tau: 0.04, A: 1.803, B: 0.935, E: 0.960 },
    { tau: 0.08, A: 1.867, B: 0.904, E: 1.024 },
    { tau: 0.12, A: 1.839, B: 0.798, E: 0.988 },
    { tau: 0.20, A: 1.777, B: 0.665, E: 0.949 },
    { tau: 0.30, A: 1.821, B: 0.623, E: 0.973 },
    { tau: 0.45, A: 1.843, B: 0.598, E: 0.995 }
  ];
  /* 线性插值：给定 tau_beta 取三个模型的比值 */
  function seRatioAt(tau) {
    var n = SE_RATIO.length;
    if (tau <= SE_RATIO[0].tau) return { A: SE_RATIO[0].A, B: SE_RATIO[0].B, E: SE_RATIO[0].E };
    if (tau >= SE_RATIO[n - 1].tau) {
      var l = SE_RATIO[n - 1];
      return { A: l.A, B: l.B, E: l.E };
    }
    for (var i = 1; i < n; i++) {
      if (tau <= SE_RATIO[i].tau) {
        var a = SE_RATIO[i - 1], b = SE_RATIO[i];
        var t = (tau - a.tau) / (b.tau - a.tau);
        return {
          A: a.A + t * (b.A - a.A),
          B: a.B + t * (b.B - a.B),
          E: a.E + t * (b.E - a.E)
        };
      }
    }
    return { A: 1, B: 1, E: 1 };
  }

  /* ==================== 第 22 章：生物等效性研究 ==================== */
  var BE_DELTA = Math.log(1.25);          // 0.2231436

  // 对数尺度上是否落在等效界限内（lo, hi 为原始尺度）
  function beInLimits(theta, lo, hi) {
    return theta > Math.log(lo) && theta < Math.log(hi);
  }

  // 90% 置信区间（对数尺度）→ 原始尺度
  function beCI90(est, se, df) {
    var t = (df === undefined) ? 1.6448536269514722 : qt(0.95, df);
    return { lo: est - t * se, hi: est + t * se, loRaw: Math.exp(est - t * se), hiRaw: Math.exp(est + t * se) };
  }

  // TOST 的 p 值（正态近似）
  function tostP(est, se, lo, hi) {
    var pLo = 1 - pnorm((est - Math.log(lo)) / se);
    var pHi = 1 - pnorm((Math.log(hi) - est) / se);
    return Math.max(pLo, pHi);
  }

  // 在真实比值 theta 下判等效的概率（正态近似，90% CI 口径）
  function beAcceptProb(theta, se, lo, hi) {
    var z = qnorm(0.95);
    return pnorm((Math.log(hi) - theta) / se - z) - pnorm((Math.log(lo) - theta) / se + z);
  }

  // TOST 的实际 Ⅰ 类错误（上确界在 theta = delta 处）
  function tostSize(se) {
    var z = qnorm(0.95);
    if (se >= BE_DELTA / z) return 0;
    return 0.05 - pnorm(z - 2 * BE_DELTA / se);
  }

  // TOST 能判等效的最大 SE
  function tostMaxSE() { return BE_DELTA / qnorm(0.95); }

  // Kirkwood 临界边界：95% CI 落在界限内 → c = delta - 1.96*SE
  function kirkwoodC(se) { return Math.max(0, BE_DELTA - qnorm(0.975) * se); }

  // TOST 临界边界：c = delta - 1.645*SE
  function tostC(se) { return Math.max(0, BE_DELTA - qnorm(0.95) * se); }

  // Westlake 临界边界；无解时返回 null
  // 解 Phi(z2) - Phi(z2 - a) = 0.95，a = 2*delta/SE；要求 a >= 2*Phi^{-1}(0.975)
  function westlakeC(se) {
    if (se <= 0) return BE_DELTA;
    var a = 2 * BE_DELTA / se;
    if (a < 2 * qnorm(0.975)) return null;
    var f = function (z2) { return pnorm(z2) - pnorm(z2 - a) - 0.95; };
    var lo = 0, hi = a + 6;
    // f 在 (0, a/2) 上由负变正再变负，二分要找第一段
    var g = 0.0, step = 0.02, prev = f(g), cur;
    for (var x = step; x <= hi; x += step) {
      cur = f(x);
      if (prev === 0) { return BE_DELTA - x * se; }
      if (prev * cur < 0) {
        var u = g, v = x;
        for (var k = 0; k < 80; k++) {
          var m = (u + v) / 2;
          if (f(u) * f(m) <= 0) v = m; else u = m;
        }
        return BE_DELTA - ((u + v) / 2) * se;
      }
      prev = cur; g = x;
    }
    return null;
  }

  // 75/75 规则：单个受试者达标的概率（比值对称近似，CV = c）
  function p75ok(cv) {
    return 2 * pnorm(0.25 / (cv * Math.SQRT2)) - 1;
  }

  // n 名受试者中至少 k 名达标的概率
  function binomTail(n, k, p) {
    var s = 0;
    for (var i = k; i <= n; i++) {
      s += Math.exp(lgamma(n + 1) - lgamma(i + 1) - lgamma(n - i + 1) +
                   i * Math.log(p) + (n - i) * Math.log(1 - p));
    }
    return s;
  }

  // 溶出度 f2
  function f2diss(R, T) {
    var s = 0;
    for (var i = 0; i < R.length; i++) s += (R[i] - T[i]) * (R[i] - T[i]);
    return 50 * Math.log10(100 / Math.sqrt(1 + s / R.length));
  }

  // f2 反解：给定均方根差
  function f2FromRMS(rms) { return 50 * Math.log10(100 / Math.sqrt(1 + rms * rms)); }
  function rmsFromF2(f2) { return Math.sqrt(Math.pow(100 / Math.pow(10, f2 / 50), 2) - 1); }

  // 可互换性：个体×制剂交互作用 SD = omega 时，个体比值超出界限的概率
  function switchFailProb(omega, lo, hi) {
    return pnorm(Math.log(lo) / omega) + (1 - pnorm(Math.log(hi) / omega));
  }

  /* ==================== 第 23 章：安全性数据与药物流行病学 ==================== */
  // 表 23.1：泼尼松龙试验的生存时间（月）
  var TABLE231 = {
    placebo: {
      dead: [2, 3, 4, 7, 10, 22, 28, 29, 32, 37, 40, 41, 54, 61, 63, 71,
             127, 140, 146, 158, 167, 182],
      cens: []
    },
    prednisolone: {
      dead: [2, 6, 12, 54, 68, 89, 96, 96, 143, 146, 168],
      cens: [56, 125, 128, 131, 140, 141, 145, 148, 162, 173, 181]
    }
  };

  // Kaplan–Meier：返回 { t, nrisk, d, S, h }
  function kmEstimate(time, event) {
    var ord = time.map(function (t, i) { return i; })
      .sort(function (a, b) { return time[a] - time[b]; });
    var tt = ord.map(function (i) { return time[i]; });
    var ee = ord.map(function (i) { return event[i]; });
    var n = tt.length, atRisk = n, S = 1;
    var out = [];
    var i = 0;
    while (i < n) {
      var t0 = tt[i];
      var d = 0, c = 0, j = i;
      while (j < n && tt[j] === t0) { if (ee[j]) d++; else c++; j++; }
      if (d > 0) {
        S = S * (atRisk - d) / atRisk;
        out.push({ t: t0, nrisk: atRisk, d: d, S: S, h: d / atRisk });
      }
      atRisk -= (d + c);
      i = j;
    }
    return out;
  }

  function kmFromTable(group) {
    var g = TABLE231[group];
    var time = g.dead.concat(g.cens);
    var event = g.dead.map(function () { return true; })
      .concat(g.cens.map(function () { return false; }));
    return kmEstimate(time, event);
  }

  // 把 KM 结果转成 Chart.step 需要的 [[t, S], ...]（含起点）
  function kmSteps(group) {
    var km = kmFromTable(group);
    var pts = [[0, 1]];
    for (var i = 0; i < km.length; i++) pts.push([km[i].t, km[i].S]);
    return pts;
  }

  function kmMedian(group) {
    var km = kmFromTable(group);
    for (var i = 0; i < km.length; i++) if (km[i].S <= 0.5 + 1e-12) return km[i].t;
    return null;
  }

  // 几何分布 / 指数分布
  function geomPmf(i, p) { return Math.pow(1 - p, i - 1) * p; }
  function expSurv(t, lam) { return Math.exp(-lam * t); }
  function expDens(t, lam) { return lam * Math.exp(-lam * t); }

  // 线性递增风险率 h(t) = a + b t 下的 S、f、h
  function linHazSurv(t, a, b) { return Math.exp(-(a * t + b * t * t / 2)); }
  function linHazDens(t, a, b) { return (a + b * t) * linHazSurv(t, a, b); }
  function linHazMode(a, b) { return b > 0 ? (Math.sqrt(b) - a) / b : null; }

  // 两个恒定风险率亚组的等权混合
  function mixSurv(t, lam1, lam2) {
    return 0.5 * Math.exp(-lam1 * t) + 0.5 * Math.exp(-lam2 * t);
  }
  function mixHaz(t, lam1, lam2) {
    var num = 0.5 * lam1 * Math.exp(-lam1 * t) + 0.5 * lam2 * Math.exp(-lam2 * t);
    return num / mixSurv(t, lam1, lam2);
  }

  // 「三法则」：0 例时的上侧 95% 界限
  function ruleOfThree(n) { return 3 / n; }
  function exactUpperZero(n) { return 1 - Math.pow(0.05, 1 / n); }
  function bayesUpperZero(n) { return 1 - Math.pow(0.05, 1 / (n + 1)); }
  // 要把上侧 95% 界限压到 p 以下，需要多少例（精确公式）
  function nForUpperLimit(p) { return Math.log(0.05) / Math.log(1 - p); }

  // 药物警戒频数表：RR、PRR、泊松 Z
  function disproportionality(a, b, c, d) {
    var N = a + b + c + d;
    var E = (a + b) * (a + c) / N;
    return {
      N: N, E: E,
      RR: a / E,
      PRR: (a / (a + b)) / (c / (c + d)),
      PZ: (a - E) / Math.sqrt(E)
    };
  }

  // 零频数的 ½ 校正
  function halfCorrRiskDiff(nE, nC, aE, aC) {
    var pE = (aE + 0.5) / (nE + 1);
    var pC = (aC + 0.5) / (nC + 1);
    return pE - pC;
  }

  // Greenland–Robins 事先权重
  function grWeights(nE, nC) {
    var m = nE.map(function (v, i) { return 1 / v + 1 / nC[i]; });
    var inv = m.map(function (v) { return 1 / v; });
    var tot = inv.reduce(function (s, v) { return s + v; }, 0);
    return { m: m, w: inv.map(function (v) { return v / tot; }) };
  }

  // 标准化死亡比
  function smr(obs, py, stdRate) {
    var exp = 0;
    for (var i = 0; i < py.length; i++) exp += py[i] * stdRate[i] / 1000;
    return { observed: obs, expected: exp, smr: obs / exp };
  }

  // 风险-获益：净获益与获益:危害比
  function benefitRisk(pEff, pSpont, pHarm) {
    var net = pEff - pSpont;
    return { net: net, nnt: 1 / net, nnh: 1 / pHarm, ratio: net / pHarm };
  }
  // 让获益恰好等于危害的临界背景风险
  function criticalBackground(pEff, pHarm) { return pHarm / pEff; }

  /* ==================== 第 24 章：药物经济学与项目组合管理 ==================== */
  // 表 24.1：两个掷币游戏的朴素汇总
  var TABLE241 = {
    game1: { costToComplete: 3, pSuccess: 1 / 8, reward: 25 },
    game2: { costToComplete: 3, pSuccess: 1 / 8, reward: 20 }
  };

  // 表 24.2 / 24.3：八个序列的净赢
  var COIN_SEQS = ["HHH", "HHT", "HTH", "HTT", "THH", "THT", "TTH", "TTT"];

  // 游戏 1：预付 3，全正面得 25
  function coinGame1(seq) {
    return seq === "HHH" ? 25 - 3 : -3;
  }
  // 游戏 2：每抛一次付 1，遇到第一个 T 就停
  function coinTosses(seq) {
    var k = seq.indexOf("T");
    return k < 0 ? 3 : k + 1;
  }
  function coinGame2(seq) {
    var t = coinTosses(seq);
    return seq === "HHH" ? 20 - 3 : -t;
  }
  // 每抛一次的代价记作 c 时，两个游戏的期望净收益
  // 游戏 1：预付 3c；游戏 2：期望抛 1 + 1/2 + 1/4 = 1.75 次
  function coinExpect(c) {
    return { g1: 25 / 8 - 3 * c, g2: 20 / 8 - 1.75 * c };
  }
  // 两游戏等值的代价水平
  function coinBreakEven() {
    return (25 - 20) / 8 / (3 - 1.75);
  }

  // 式 (24.1)：Pearson 指数
  function pearsonIndex(costs, probs, reward) {
    var n = costs.length, reach = 1, eCost = 0, pAll = 1;
    for (var i = 0; i < n; i++) {
      eCost += costs[i] * reach;
      reach *= probs[i];
      pAll *= probs[i];
    }
    var eRev = reward * pAll;
    return {
      PI: (eRev - eCost) / eCost, eCost: eCost, eRev: eRev,
      net: eRev - eCost, pAll: pAll, totalCost: costs.reduce(function (a, b) { return a + b; }, 0)
    };
  }
  // 并行推进：成本在 t=0 全部承诺
  function pearsonParallel(costs, probs, reward) {
    var total = costs.reduce(function (a, b) { return a + b; }, 0);
    var pAll = probs.reduce(function (a, b) { return a * b; }, 1);
    var eRev = reward * pAll;
    return { PI: (eRev - total) / total, eCost: total, eRev: eRev, net: eRev - total, pAll: pAll };
  }
  // 序贯/并行期望成本比：(1-p^n)/(n(1-p))
  function seqParRatio(n, p) {
    if (Math.abs(1 - p) < 1e-12) return 1;
    return (1 - Math.pow(p, n)) / (n * (1 - p));
  }

  // 表 24.4：Star 与 Chain 的方差（沿路径相加）
  var NET_NODES = ["S", "A", "B", "C", "D"];
  var EDGES_STAR = [["S", "A"], ["S", "B"], ["S", "C"], ["S", "D"]];
  var EDGES_CHAIN = [["S", "A"], ["A", "B"], ["B", "C"], ["C", "D"]];

  function netVariances(edges, nodes) {
    var idx = {}, i, j, k;
    for (i = 0; i < nodes.length; i++) idx[nodes[i]] = i;
    var n = nodes.length, m = [];
    for (i = 0; i < n; i++) {
      m.push([]);
      for (j = 0; j < n; j++) m[i].push(i === j ? 0 : Infinity);
    }
    for (var e = 0; e < edges.length; e++) {
      var a = idx[edges[e][0]], b = idx[edges[e][1]];
      m[a][b] = 1; m[b][a] = 1;
    }
    for (k = 0; k < n; k++) for (i = 0; i < n; i++) for (j = 0; j < n; j++) {
      if (m[i][k] + m[k][j] < m[i][j]) m[i][j] = m[i][k] + m[k][j];
    }
    return m;
  }
  function netAverage(edges, nodes) {
    var m = netVariances(edges, nodes), s = 0, cnt = 0;
    for (var i = 0; i < nodes.length; i++) {
      for (var j = i + 1; j < nodes.length; j++) { s += m[i][j]; cnt++; }
    }
    return s / cnt;
  }

  // 两试验 vs 单试验的人数
  function twoVsOne(nBio, nEcon) {
    return { two: 2 * nBio + 2 * nEcon, one: 3 * nEcon };
  }

  // 成本-效果比
  function costEffRatio(dCost, dEffect) { return dCost / dEffect; }

  // 成本-效果可接受性曲线：p(R) = Phi((R*muE - muC)/sqrt(...))
  function ceAccept(R, muC, muE, sdC, sdE, rho) {
    var num = R * muE - muC;
    var den = Math.sqrt(sdC * sdC - 2 * R * rho * sdC * sdE + R * R * sdE * sdE);
    return pnorm(num / den);
  }
  // Delta 法的比值标准误
  function ratioSE(muC, muE, sdC, sdE, rho) {
    var v = sdC * sdC / (muC * muC) + sdE * sdE / (muE * muE) -
      2 * rho * sdC * sdE / (muC * muE);
    return Math.abs(muC / muE) * Math.sqrt(Math.max(0, v));
  }

  // Kwerel：式 (24.4) 与 (24.5)
  function kwerelPrice(pi, beta, L, C) { return (C + beta - pi * L) / (2 * beta); }
  function kwerelMR(pi, beta, L, C) {
    var d = beta - pi * L - C;
    return d > 0 ? d * d / (4 * beta) : 0;
  }
  // 给定价格下的每处方边际收益
  function kwerelRevAt(p, pi, beta, L, C) {
    return Math.max(0, 1 - (pi * L + p) / beta) * (p - C);
  }
  // 公开基因分型后的混合收益（单一定价，患者按自身风险决定）
  function kwerelMixRev(p, phi, pi1, pi2, beta, L, C) {
    return phi * kwerelRevAt(p, pi1, beta, L, C) +
      (1 - phi) * kwerelRevAt(p, pi2, beta, L, C);
  }
  // 不公开（消费者信 pi0）
  function kwerelRev(p, pi0, beta, L, C) { return kwerelRevAt(p, pi0, beta, L, C); }

  // ICER
  function icer(dCost, dQaly) { return dCost / dQaly; }

  // 成本结局的每臂样本量
  function nPerArm(sigma, delta, alpha, power) {
    alpha = alpha === undefined ? 0.05 : alpha;
    power = power === undefined ? 0.8 : power;
    var za = qnorm(1 - alpha / 2), zb = qnorm(power);
    return Math.ceil(2 * Math.pow(za + zb, 2) * sigma * sigma / (delta * delta));
  }

  /* ==================== 第 25 章：药物遗传学与个体化医学 ==================== */

  // 式 (25.1) Hill 方程
  function hillResp25(x, delta, gamma) {
    if (x <= 0) return 0;
    return Math.pow(x, gamma) / (Math.pow(x, gamma) + Math.pow(delta, gamma));
  }

  // Hardy–Weinberg：p 为等位基因 a 的概率
  function hwFreq(p) {
    return { AA: (1 - p) * (1 - p), Aa: 2 * p * (1 - p), aa: p * p };
  }

  // 式 (25.4)：a 对疾病显性时，入组者中 Aa 与 aa 的比例
  function hwSelected(p) {
    var elig = 2 * p * (1 - p) + (1 - p) * (1 - p);
    return { eligible: elig, Aa: 2 * p * (1 - p) / elig, aa: (1 - p) * (1 - p) / elig };
  }

  // 表 25.6 的对比权重与方差乘子
  var TABLE256 = [
    { name: "线性", w: [-1, 0, 1], vm: 2 },
    { name: "二次", w: [-1, 2, -1], vm: 6 },
    { name: "显性", w: [-2, 1, 1], vm: 6 },
    { name: "隐于 a 内", w: [0, -1, 1], vm: 2 },
    { name: "隐性", w: [-1, -1, 2], vm: 6 },
    { name: "隐于 A 内", w: [-1, 1, 0], vm: 2 }
  ];

  // 表 25.6 中「线性/二次」这一对：加权平方对比之和 = 组间平方和
  function ssBetweenFromContrasts(y) {
    var lin = (y[2] - y[0]);
    var quad = (2 * y[1] - y[0] - y[2]);
    return lin * lin / 2 + quad * quad / 6;
  }

  // 技术附录 25.A：线性对比的权重（H–W 平衡下随 p 变化）
  function linWeights(p) {
    return [-2 * (1 - p), 2 * (1 - 2 * p), 2 * p];
  }

  // 图 25.7 的三条权重线
  function linWeightsCurve(p) {
    return {
      AA: -2 * (1 - p),
      Aa: 2 * (1 - 2 * p),
      aa: 2 * p
    };
  }

  // 图 25.8：四种估计量的方差乘子（相对 sigma^2/N）
  function varMultiplier(p, model) {
    var f = hwFreq(p);
    var denom = [f.AA, f.Aa, f.aa];
    if (model === "linear") {
      var w = linWeights(p);
      var s = 0;
      for (var i = 0; i < 3; i++) s += w[i] * w[i] / denom[i];
      return s;
    }
    if (model === "dominant") {
      return 1 / denom[0] + 1 / (denom[1] + denom[2]);
    }
    if (model === "recessive") {
      return 1 / denom[2] + 1 / (denom[0] + denom[1]);
    }
    if (model === "universal") {
      return 1 / denom[0] + 1 / denom[2];
    }
    return NaN;
  }

  // 交叉试验残差自由度 (t-1)(n-2)
  function crossoverResidDf(n, t) { return (t - 1) * (n - 2); }

  // 富集设计：要筛查多少人才能凑够两组各 m 名携带者
  function enrichmentScreen(q, mArm) { return 2 * mArm / q; }

  // 25.2.7：检测后分派的期望获益
  function benefitNoTest(theta) { return theta; }
  function benefitTest(theta, phi) { return (1 - theta) * phi + theta; }
  function benefitGain(theta, phi) { return (1 - theta) * phi; }

  // 25.2.9：指数愈合模型下的 NNT 随测量时间 t 变化
  function nntAtTime(t, lamE, lamP) {
    var pE = 1 - Math.exp(-lamE * t);
    var pP = 1 - Math.exp(-lamP * t);
    return 1 / (pE - pP);
  }
  // NNT 最小的时刻
  function nntMinTime(lamE, lamP) {
    return Math.log(lamE / lamP) / (lamE - lamP);
  }

  // 两周期重复交叉：给定 rho 生成患者的两个周期差异
  // 先抽标准正态对，再线性组合，保证样本相关≈理论 rho
  function repeatCrossover(rng, n, mu, tau, sigma) {
    var out = [];
    var sd = Math.sqrt(tau * tau + sigma * sigma);
    var rho = tau * tau / (tau * tau + sigma * sigma);
    var k   = Math.sqrt(1 - rho * rho);
    for (var i = 0; i < n; i++) {
      var z1 = rnorm(rng), z2 = rnorm(rng);
      out.push({
        y1: mu + sd * z1,
        y2: mu + sd * (rho * z1 + k * z2)
      });
    }
    return out;
  }

  // 由 rho 反推 tau（sigma 固定）
  function tauFromRho(rho, sigma) {
    return sigma * Math.sqrt(rho / (1 - rho));
  }

  global.Senn = {
    erf, pnorm, qnorm, lgamma, pchisq, pchisqUpper, fmt,
    mulberry32, rnorm, rexp, solve, invert, ols,
    Chart, niceTicks,
    // 第 1 章
    STAGES, DEFAULT_P, DEFAULT_DUR, cumulativePass, geometric, sunkTime,
    // 第 2 章
    binom, arbuthnott, bayes2, signTestP,
    // 第 3 章
    regressionToMean, postStratify,
    // 第 4 章
    betacf, ibeta, qbeta, betaBinom, ciCoverage, pt, qt,
    // 第 5 章
    powerTwoSample, sampleSizeTwoSample, trialTimeline,
    // 第 6 章
    binomCoeff, splitTable, expectedEfficiencyLoss, allocationCounts,
    cutOffVariance, inferiorAllocations, playTheWinnerProportion,
    playTheWinner, minimizationScores, clusterVariance,
    // 第 7 章
    baselineTable, binaryCovariateDf, estimatorVariance, conditionalTypeI,
    tauVariance, ancovaPenalty, ciSimulation, lordParadox, lordStratified,
    lateBaseline, varianceCurves, FIG71, fig71Estimates, fig71Slide,
    // 第 8 章
    dnorm, additivityTable, logitCurve, logitMax, logitAt,
    bronchProportion, bronchCurve, pitmanAre, pitmanCurve,
    bpEdge, bpResponds, bpResponseProb, SUMMARY_WEIGHTS, optimalCombo,
    nntRisk, overlapProb, counterfactualTrial, responderSplit,
    // 第 9 章
    TABLE91, table91Rates, simpsonSweep, recruitFactor, recruitCurve,
    mseCurve, optimalWeight, optimalCurve, subgroupP, subgroupPCurve,
    subgroupThreshold, qualitativeBound, representationTypes,
    // 第 10 章
    dhyper, phyperUpper, table103, minAttainableP,
    bonferroniPower, bonferroniPowerCurve,
    disjunctivePower, disjunctiveCurve,
    psiConditional, allSignificant, conditionalErrorRate, conditionalErrorCurve,
    fwerEquicorrelated, fwerCompare,
    holmReject, bhReject, closedTest,
    posteriorMean, posteriorVar, westfallThreshold,
    // 第 11 章
    plogis, qlogis,
    TABLE111, table111Totals, pbivnorm, tetrachoric, table111Stats,
    ittPp, ittPpCurve, missingMechanism, missingMechanismG, missingSweep,
    summaryEfficiency, summaryCurve,
    locfLinearBias, locfExpectedBias,
    appendixVariance, mixtureVariance, gouldRanks,
    acceptProb, qualityRule, probabilityRule, acceptanceCurves,
    // 第 12 章
    table121Prob, table121, table121OneSided, table121Doubled, table121AbsDev,
    table121Sweep,
    twoTrialsPower, pooledTrialsPower, trialsRuleCurves, muForPower,
    replicationProbSame, replicationBelow, replicationIfNull,
    posteriorNullProb, posteriorSweep,
    tgn1412Fisher, tgn1412Barnard,
    // 第 13 章
    nFormula, decisionPrecision, applicationAmbiguity, nFromFactors,
    powerCurve, powerAt, conjunctivePerEndpoint, conjunctiveInflation,
    likelihoodNormal, criticalLikelihoodRatio, likelihoodCurves,
    assurance, assuranceCurve, severity, severityCurve, severityLimit,
    signMagnitude,
    // 第 14 章
    gammaP, pgamma, qgamma, dbinom, recruitTime,
    centreWeights, typeIIIPenalty, typeIIIEfficiencyCurve,
    effectReversalProb, effectReversalCurve,
    multicentrePower, multicentrePowerCurve,
    logOddsRatio, table141Codings,
    // 第 15 章
    tost, tostBoundary, tostPower,
    riskDiffFromOR, orFromRiskDiff, maxRiskDiff, orForMaxRiskDiff,
    FIG151, nEquivalence,
    // 第 16 章
    fisherCombine, probSuperiority, errorDf,
    fixedEffect, derSimonianLaird, iSquared,
    table161Codings, codingSweep,
    twoTrialsRule, baselineSlope, qualityWeight, pairwiseCount,
    // 第 17 章
    abbaMeans, abbaCells, TABLE175, TABLE176, carryBiasCoefs, carryBias,
    STEADY_ALT, twoStageError, pbivRect, carryPower, carryN, crossoverDf,
    // 第 18 章
    pvalDensity, powerToDelta, nof1VarFixed, nof1VarRandom, nof1ContrastVar,
    shrinkWeight, TABLE181, nof1LogLik, nof1Fit, maxMinProb, guessProb,
    vasExample, expit, binomPmf,
    // 第 19 章
    pbivnorm2, gs2, gsSim, gsCross, pocockConstant, obfConstant,
    spendPocock, spendOBF, survivalExample, weightedZ, smokingTrial,
    oneSidedPower, pocockC, obfC, nominalLevel, inflationAt, bauerKohne,
    truncLik, priorRecovery,
    // 第 20 章
    designVar, pinvSym, TABLE201_HALVING, TABLE201_TRAD,
    halvingCurrent, halvingFinal, doseMetameter,
    FIG202, fig202Efficacy, fig202Harm, fig202Net, fig202Landmarks,
    CRM_SKELETON, CRM_TARGET, CRM_START, crmPath,
    mcpModContrasts, maxTThreshold, cholesky,
    // 第 21 章
    concOral, tmaxOral, cmaxOral, concOralNorm, concStacked,
    accumRatio, dosesToSteady,
    hillResp, c90Ratio,
    dosePropVar, twoDoseVar,
    TABLE212, tpRatio, tpFailProb,
    BQL_BIAS, bqlBiasAt,
    SE_RATIO, seRatioAt,
    // 第 22 章
    BE_DELTA, beInLimits, beCI90, tostP, beAcceptProb, tostSize, tostMaxSE,
    kirkwoodC, tostC, westlakeC,
    p75ok, binomTail,
    f2diss, f2FromRMS, rmsFromF2,
    switchFailProb,
    // 第 23 章
    TABLE231, kmEstimate, kmFromTable, kmSteps, kmMedian,
    geomPmf, expSurv, expDens,
    linHazSurv, linHazDens, linHazMode,
    mixSurv, mixHaz,
    ruleOfThree, exactUpperZero, bayesUpperZero, nForUpperLimit,
    disproportionality, halfCorrRiskDiff, grWeights,
    smr, benefitRisk, criticalBackground,
    // 第 24 章
    TABLE241, COIN_SEQS, coinGame1, coinTosses, coinGame2, coinExpect, coinBreakEven,
    pearsonIndex, pearsonParallel, seqParRatio,
    NET_NODES, EDGES_STAR, EDGES_CHAIN, netVariances, netAverage,
    twoVsOne, costEffRatio, ceAccept, ratioSE,
    kwerelPrice, kwerelMR, kwerelRevAt, kwerelMixRev, kwerelRev,
    icer, nPerArm,
    // 第 25 章
    hillResp25, hwFreq, hwSelected, TABLE256, ssBetweenFromContrasts,
    linWeights, linWeightsCurve, varMultiplier,
    crossoverResidDf, enrichmentScreen,
    benefitNoTest, benefitTest, benefitGain,
    nntAtTime, nntMinTime,
    repeatCrossover, tauFromRho,
  };
})(typeof window !== "undefined" ? window : globalThis);
