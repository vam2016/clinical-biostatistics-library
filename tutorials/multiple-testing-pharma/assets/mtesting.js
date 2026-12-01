/* ============================================================
   mtesting.js — 多重检验教学计算库 + 轻量 SVG 绘图
   纯浏览器端，无依赖。所有计算均在页面内实时完成。

   本文件由《Multiple Testing Problems in Pharmaceutical
   Statistics》（Dmitrienko / Tamhane / Bretz 编，2010）驱动。

   构成：
     1. 基础分布函数（pnorm/qnorm/pchisq…）—— 通用工具
     2. 可复现随机数 mulberry32 —— 通用工具
     3. 线性代数 solve/invert/ols —— 通用工具
     4. Chart 类 —— 通用 SVG 绘图（与主题无关）
     5. 本书专属（随各讲追加）
   ============================================================ */
(function (global) {
  "use strict";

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

  // pnorm 调用的 gammaP：与 lowerGamma 同一算法，单独命名以便阅读
  function gammaP(a, x) { return lowerGamma(a, x); }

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
     5. 本书专属：多重性基础
     ------------------------------------------------------------
     这一节只放「与具体章节无关」的核心量：误差率、p 值调整、
     等相关下的 FWER。各章专属的检验程序在写该讲时再追加。
     ============================================================ */

  /** 不调整时，m 个独立检验至少一个假阳性的概率。 */
  function fwerIndependent(m, alpha) {
    return 1 - Math.pow(1 - alpha, m);
  }

  /** Bonferroni 上界 min(1, m·alpha)。 */
  function fwerBonferroni(m, alpha) {
    return Math.min(1, m * alpha);
  }

  /** Šidák 阈值 1-(1-alpha)^(1/m)。 */
  function sidakThreshold(m, alpha) {
    return 1 - Math.pow(1 - alpha, 1 / m);
  }

  /** Bonferroni 阈值 alpha/m。 */
  function bonferroniThreshold(m, alpha) {
    return alpha / m;
  }

  /** 期望假阳性数 m·alpha。 */
  function expectedFalseRejections(m, alpha) {
    return m * alpha;
  }

  /**
   * 等相关标准正态检验统计量下，不调整的 FWER。
   * rho = 0 独立；rho → 1 完全相关。sided = 2（双侧）或 1（单侧）。
   * 用一维积分（Simpson）算精确值，不靠模拟。
   */
  function fwerEquicorr(m, alpha, rho, sided) {
    sided = sided || 2;
    if (m <= 0) return 0;
    if (rho >= 0.9999) return alpha;
    const c = sided === 2 ? qnorm(1 - alpha / 2) : qnorm(1 - alpha);
    const a = Math.sqrt(Math.max(0, rho));
    const b = Math.sqrt(Math.max(1e-12, 1 - rho));
    const f = (z) => {
      const hi = pnorm((c - a * z) / b);
      const lo = sided === 2 ? pnorm((-c - a * z) / b) : 0;
      const q = Math.max(0, hi - lo);
      return Math.pow(q, m) * Math.exp(-z * z / 2) / Math.sqrt(2 * Math.PI);
    };
    const N = rho > 0.9 ? 8000 : 2000;
    const lo = -8, h = 16 / N;
    let s = f(lo) + f(8);
    for (let i = 1; i < N; i++) s += (i % 2 === 1 ? 4 : 2) * f(lo + i * h);
    return Math.max(0, Math.min(1, 1 - (s * h) / 3));
  }

  /**
   * 共同主要终点（co-primary endpoints）的把握度。
   * m 个等相关标准正态检验统计量，单侧显著性水平 alpha；
   * 每个终点的非中心参数 mu = delta * sqrt(n/2)（两组等样本、标准差 1）。
   * 只有 m 个终点全部拒绝才算成功，所以这是 intersection-union 检验的把握度。
   */
  function coPrimaryPower(m, mu, rho, alpha) {
    alpha = alpha || 0.025;
    const c = qnorm(1 - alpha);
    if (m <= 1) return 1 - pnorm(c - mu);
    if (rho >= 0.9999) return 1 - pnorm(c - mu);
    const a = Math.sqrt(Math.max(0, rho));
    const b = Math.sqrt(Math.max(1e-12, 1 - rho));
    const f = (z) => {
      const q = 1 - pnorm((c - mu - a * z) / b);
      return Math.pow(Math.max(0, q), m) * Math.exp(-z * z / 2) / Math.sqrt(2 * Math.PI);
    };
    const N = rho > 0.9 ? 8000 : 2000;
    const lo = -8, h = 16 / N;
    let s = f(lo) + f(8);
    for (let i = 1; i < N; i++) s += (i % 2 === 1 ? 4 : 2) * f(lo + i * h);
    return Math.max(0, Math.min(1, (s * h) / 3));
  }

  /** 给定 m、rho、alpha、目标把握度，反解每个终点的非中心参数 mu。 */
  function coPrimaryMu(m, rho, alpha, power) {
    alpha = alpha || 0.025;
    power = power || 0.8;
    if (m <= 1 || rho >= 0.9999) return qnorm(1 - alpha) + qnorm(power);
    let lo = 0, hi = 12;
    for (let k = 0; k < 80; k++) {
      const mid = (lo + hi) / 2;
      if (coPrimaryPower(m, mid, rho, alpha) < power) lo = mid; else hi = mid;
    }
    return (lo + hi) / 2;
  }

  /** 每组所需样本量（两组等样本、标准差 1、效应量 delta）。 */
  function coPrimaryN(m, delta, rho, alpha, power) {
    const mu = coPrimaryMu(m, rho, alpha, power);
    return 2 * Math.pow(mu / delta, 2);
  }

  /** Simes 全局 p 值：min_k m·p_(k)/k。 */
  function simesP(p) {
    const m = p.length;
    if (!m) return 1;
    const s = p.slice().sort((x, y) => x - y);
    let g = 1;
    for (let k = 1; k <= m; k++) g = Math.min(g, (m * s[k - 1]) / k);
    return Math.min(1, g);
  }

  /** 固定序列的调整 p 值：p_adj_i = max(p_adj_{i-1}, p_i)。 */
  function fixedSequenceAdjust(p) {
    const out = [];
    let run = 0;
    p.forEach((v) => { run = Math.max(run, v); out.push(run); });
    return out;
  }

  /**
   * p 值调整。method:
   *   "none" | "bonferroni" | "holm" | "hochberg" | "simes"
   * 返回与输入同序的调整 p 值。
   */
  function pAdjust(p, method) {
    const m = p.length;
    const out = new Array(m);
    method = method || "holm";
    if (method === "none") {
      p.forEach((v, i) => { out[i] = v; });
      return out;
    }
    if (method === "bonferroni") {
      p.forEach((v, i) => { out[i] = Math.min(1, m * v); });
      return out;
    }
    if (method === "simes") {
      const g = simesP(p);
      p.forEach((v, i) => { out[i] = g; });
      return out;
    }
    const idx = p.map((v, i) => i).sort((i, j) => p[i] - p[j]);
    if (method === "holm") {
      let run = 0;
      idx.forEach((i, k) => {
        run = Math.max(run, Math.min(1, (m - k) * p[i]));
        out[i] = run;
      });
      return out;
    }
    if (method === "hochberg") {
      let run = 1;
      for (let k = m - 1; k >= 0; k--) {
        const i = idx[k];
        run = Math.min(run, Math.min(1, (m - k) * p[i]));
        out[i] = run;
      }
      return out;
    }
    throw new Error("unknown method: " + method);
  }

  /** 按 alpha 拒绝的假设下标（0 起）。 */
  function rejectSet(p, alpha, method) {
    const adj = pAdjust(p, method || "holm");
    const out = [];
    adj.forEach((v, i) => { if (v <= alpha) out.push(i); });
    return out;
  }

  // ---- t 分布与对比检验功效（第 3 章） ----

  // 正则化不完全 beta 的连分式
  function betacf(a, b, x) {
    const MAXIT = 300, EPS = 3e-14, FPMIN = 1e-300;
    const qab = a + b, qap = a + 1, qam = a - 1;
    let c = 1, d = 1 - qab * x / qap;
    if (Math.abs(d) < FPMIN) d = FPMIN;
    d = 1 / d;
    let h = d;
    for (let m = 1; m <= MAXIT; m++) {
      const m2 = 2 * m;
      let aa = m * (b - m) * x / ((qam + m2) * (a + m2));
      d = 1 + aa * d; if (Math.abs(d) < FPMIN) d = FPMIN;
      c = 1 + aa / c; if (Math.abs(c) < FPMIN) c = FPMIN;
      d = 1 / d; h *= d * c;
      aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2));
      d = 1 + aa * d; if (Math.abs(d) < FPMIN) d = FPMIN;
      c = 1 + aa / c; if (Math.abs(c) < FPMIN) c = FPMIN;
      d = 1 / d;
      const del = d * c; h *= del;
      if (Math.abs(del - 1) < EPS) break;
    }
    return h;
  }

  // 正则化不完全 beta I_x(a,b)
  function betai(a, b, x) {
    if (x <= 0) return 0;
    if (x >= 1) return 1;
    const bt = Math.exp(lgamma(a + b) - lgamma(a) - lgamma(b) +
      a * Math.log(x) + b * Math.log(1 - x));
    if (x < (a + 1) / (a + b + 2)) return bt * betacf(a, b, x) / a;
    return 1 - bt * betacf(b, a, 1 - x) / b;
  }

  // t 分布 CDF，nu 自由度
  function tCDF(t, nu) {
    const x = nu / (nu + t * t);
    const tail = 0.5 * betai(nu / 2, 0.5, x);
    return t > 0 ? 1 - tail : tail;
  }

  // t 分布分位数（二分法，p in (0,1)）
  function tQuantile(p, nu) {
    let lo = -40, hi = 40;
    for (let i = 0; i < 120; i++) {
      const mid = (lo + hi) / 2;
      if (tCDF(mid, nu) < p) lo = mid; else hi = mid;
    }
    return (lo + hi) / 2;
  }

  // 单侧对比检验功效：T=(Z+theta)/sqrt(chi2_nu/nu)，P(T>crit)
  // = ∫_0^∞ [1-Φ(crit·u-theta)] h_nu(u) du
  function contrastPower(theta, crit, nu) {
    const n = 800, hi = 4, h = hi / n;
    const dens = (u) => {
      if (u <= 0) return 0;
      return Math.exp(Math.log(2) + (nu / 2) * Math.log(nu / 2) -
        lgamma(nu / 2) + (nu - 1) * Math.log(u) - nu * u * u / 2);
    };
    const f = (u) => (1 - pnorm(crit * u - theta)) * dens(u);
    let sum = f(0) + f(hi);
    for (let i = 1; i < n; i++) sum += (i % 2 ? 4 : 2) * f(i * h);
    return sum * h / 3;
  }

  global.MTest = {
    // 通用层
    pnorm, qnorm, pchisq, pchisqUpper, gammaP, lgamma,
    fmt, mulberry32, rnorm, rexp,
    solve, invert, ols,
    Chart, niceTicks,
    // 多重性基础
    fwerIndependent, fwerBonferroni, fwerEquicorr,
    sidakThreshold, bonferroniThreshold, expectedFalseRejections,
    coPrimaryPower, coPrimaryMu, coPrimaryN,
    simesP, fixedSequenceAdjust, pAdjust, rejectSet,
    // 第 3 章
    betai, tCDF, tQuantile, contrastPower,
  };
})(typeof window !== "undefined" ? window : globalThis);
