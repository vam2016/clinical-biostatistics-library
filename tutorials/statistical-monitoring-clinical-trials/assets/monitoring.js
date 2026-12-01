/* ============================================================
   monitoring.js — 临床试验统计监测教学计算库 + 轻量 SVG 绘图
   纯浏览器端，无依赖。所有计算均在页面内实时完成。

   本文件由《Statistical Monitoring of Clinical Trials:
   A Unified Approach》（Proschan / Lan / Wittes，Springer 2006）
   驱动。

   构成：
     1. 基础分布函数（pnorm/qnorm/pchisq…）—— 通用工具
     2. 可复现随机数 mulberry32 —— 通用工具
     3. 线性代数 solve/invert/ols —— 通用工具
     4. Chart 类 —— 通用 SVG 绘图（与主题无关）
     5. 本书专属：监测与成组序贯的基础计算（随各讲追加）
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
        t.setAttribute("transform", `translate(24,${(this.m.top + this.H - this.m.bottom) / 2}) rotate(-90)`);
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
     5. 本书专属：监测与成组序贯的基础计算
     ------------------------------------------------------------
     只放「与具体章节无关」的监测基础量：给定信息分数与边界，
     计算首次越界概率；反解常数边界；生成布朗运动路径。
     各章专属的边界族与推断量在写该讲时再追加。
     ============================================================ */

  /** 等距网格上的辛普森积分；点数自动取奇数。 */
  function simpson(y, x) {
    let n = x.length, yy = y, xx = x;
    if (n % 2 === 0) { yy = y.slice(0, n - 1); xx = x.slice(0, n - 1); n -= 1; }
    if (n < 3) return 0;
    const h = (xx[n - 1] - xx[0]) / (n - 1);
    let s = yy[0] + yy[n - 1];
    for (let i = 1; i < n - 1; i++) s += (i % 2 ? 4 : 2) * yy[i];
    return s * h / 3;
  }

  function grid(lo, hi, n) {
    const out = new Array(n), h = (hi - lo) / (n - 1);
    for (let i = 0; i < n; i++) out[i] = lo + i * h;
    return out;
  }

  /** 等距查看的信息分数：t_k = k/K。 */
  function equalTimes(K) {
    return Array.from({ length: K }, (_, i) => (i + 1) / K);
  }

  /**
   * 双侧对称边界 bounds（Z 尺度）下，K 次查看的首次越界概率。
   * 在 B 尺度上递推：B(t_k) 的密度只在 |B| < c_k sqrt(t_k) 内累积。
   * bounds 长度 K；t 为递增的信息分数，末项为 1；n 为每段网格点数。
   */
  function crossProb(bounds, t, n) {
    n = n || 121;
    if (n % 2 === 0) n += 1;
    const K = bounds.length;
    if (K === 1) return 2 * pnorm(-bounds[0]);
    let x = grid(-bounds[0] * Math.sqrt(t[0]), bounds[0] * Math.sqrt(t[0]), n);
    let dens = x.map((b) => Math.exp(-b * b / (2 * t[0])) / Math.sqrt(2 * Math.PI * t[0]));
    for (let k = 1; k < K; k++) {
      const dt = t[k] - t[k - 1];
      const xn = grid(-bounds[k] * Math.sqrt(t[k]), bounds[k] * Math.sqrt(t[k]), n);
      const nd = new Array(n);
      const cst = 1 / Math.sqrt(2 * Math.PI * dt);
      for (let j = 0; j < n; j++) {
        const b = xn[j], vals = new Array(n);
        for (let i = 0; i < n; i++) {
          const d = b - x[i];
          vals[i] = dens[i] * cst * Math.exp(-d * d / (2 * dt));
        }
        nd[j] = simpson(vals, x);
      }
      x = xn; dens = nd;
    }
    return 1 - simpson(dens, x);
  }

  /** 反解常数边界 c，使 K 次查看的总（双侧）I 类错误为 alpha。 */
  function constBoundary(K, alpha, t, n) {
    t = t || equalTimes(K);
    let lo = 0.2, hi = 8;
    for (let i = 0; i < 50; i++) {
      const mid = (lo + hi) / 2;
      if (crossProb(new Array(K).fill(mid), t, n) > alpha) lo = mid; else hi = mid;
    }
    return (lo + hi) / 2;
  }

  /** 不调整：每次都用 ±z_{1-alpha/2} 时的实际总 I 类错误。 */
  function naiveError(K, alpha, t) {
    t = t || equalTimes(K);
    return crossProb(new Array(K).fill(qnorm(1 - alpha / 2)), t);
  }

  /** Bonferroni：每次用 ±z_{1-alpha/(2K)} 时的实际总 I 类错误。 */
  function bonferroniError(K, alpha, t) {
    t = t || equalTimes(K);
    return crossProb(new Array(K).fill(qnorm(1 - alpha / (2 * K))), t);
  }

  /** 标准布朗运动路径（含 drift θ）：返回 [{t:[...], b:[...]}, ...]。 */
  function brownianPaths(nPaths, nSteps, drift, seed) {
    const rng = mulberry32(seed || 20261103);
    const ts = [0];
    for (let i = 1; i <= nSteps; i++) ts.push(i / nSteps);
    const out = [];
    for (let p = 0; p < nPaths; p++) {
      let b = 0;
      const bs = [0];
      for (let i = 1; i <= nSteps; i++) {
        const dt = ts[i] - ts[i - 1];
        b += drift * dt + Math.sqrt(dt) * rnorm(rng);
        bs.push(b);
      }
      out.push({ t: ts.slice(), b: bs });
    }
    return out;
  }

  /** B 值与 Z 分数的互换：B(t)=sqrt(t) Z(t)。 */
  function bValue(z, t) { return Math.sqrt(t) * z; }
  function zScore(b, t) { return b / Math.sqrt(t); }

  /**
   * 给定 t 时刻的 Z 分数 z，最终 Z(1) 超过 c 的条件概率。
   * 布朗运动：B(t)=θt+W(t)，Z(t)=B(t)/sqrt(t)。
   * 条件于 B(t)=z sqrt(t)，B(1)-B(t) ~ N(θ(1-t), 1-t)。
   */
  function condPowerZ(z, t, drift, c) {
    c = c === undefined ? 1.959964 : c;
    return 1 - pnorm((c - Math.sqrt(t) * z - drift * (1 - t)) / Math.sqrt(1 - t));
  }

  /**
   * 从 (t0, b0) 出发的布朗运动路径，含 drift θ。
   * 用于「早期趋势已知，最终会不会反转」的图示。
   */
  function brownianBridgePaths(nPaths, nSteps, t0, b0, drift, seed) {
    const rng = mulberry32(seed || 20261103);
    const out = [];
    for (let p = 0; p < nPaths; p++) {
      const ts = [t0], bs = [b0];
      let b = b0;
      for (let i = 1; i <= nSteps; i++) {
        const t = t0 + (1 - t0) * i / nSteps;
        const dt = t - ts[ts.length - 1];
        b += drift * dt + Math.sqrt(dt) * rnorm(rng);
        ts.push(t); bs.push(b);
      }
      out.push({ t: ts, b: bs });
    }
    return out;
  }

  global.Monitor = {
    // 通用层
    pnorm, qnorm, pchisq, pchisqUpper, gammaP, lgamma,
    fmt, mulberry32, rnorm, rexp,
    solve, invert, ols,
    Chart, niceTicks,
    // 监测基础
    simpson, grid, equalTimes,
    crossProb, constBoundary, naiveError, bonferroniError,
    brownianPaths, brownianBridgePaths, condPowerZ, bValue, zScore,
  };
})(typeof window !== "undefined" ? window : globalThis);
