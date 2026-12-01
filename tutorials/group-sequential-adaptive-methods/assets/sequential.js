/* ============================================================
   Jennison & Turnbull, Group Sequential and Adaptive Methods for
   Clinical Trials (2e, 2026) — 浏览器内计算库
   ------------------------------------------------------------
   导出 window.Sequential。本文件只放两类东西：
     1. 通用数值层：正态分布、随机数、轻量 SVG 图表；
     2. 成组序贯基础：信息水平、典型联合分布、首次越界概率、
        Pocock / O'Brien–Fleming 边界、naive 与 Bonferroni 对照。
   各章专属的边界族、推断量与自适应设计计算，在写该讲时再追加。
   ============================================================ */
(function (global) {
  "use strict";

  /* ============================================================
     1. 分布函数与格式化
     ============================================================ */

  // 正则化下不完全 gamma P(a,x)（级数 / 连分式）
  function lowerGamma(a, x) {
    if (x <= 0) return 0;
    const eps = 1e-15, itmax = 500;
    if (x < a + 1) {
      let ap = a, sum = 1 / a, del = sum;
      for (let n = 1; n <= itmax; n++) {
        ap += 1;
        del *= x / ap;
        sum += del;
        if (Math.abs(del) < Math.abs(sum) * eps) break;
      }
      return sum * Math.exp(-x + a * Math.log(x) - lgamma(a));
    }
    let b = x + 1 - a, c = 1e300, d = 1 / b, h = d;
    for (let i = 1; i <= itmax; i++) {
      const an = -i * (i - a);
      b += 2;
      d = an * d + b;
      if (Math.abs(d) < 1e-300) d = 1e-300;
      c = b + an / c;
      if (Math.abs(c) < 1e-300) c = 1e-300;
      d = 1 / d;
      const del = d * c;
      h *= del;
      if (Math.abs(del - 1) < eps) break;
    }
    return 1 - Math.exp(-x + a * Math.log(x) - lgamma(a)) * h;
  }

  const pnorm = (z) => {
    const p = lowerGamma(0.5, (z * z) / 2);
    return z >= 0 ? 0.5 + 0.5 * p : 0.5 - 0.5 * p;
  };

  const dnorm = (z) => Math.exp(-0.5 * z * z) / Math.sqrt(2 * Math.PI);

  // 标准正态分位数（Acklam 近似 + 一步 Halley 修正）
  function qnorm(p) {
    if (p <= 0) return -Infinity;
    if (p >= 1) return Infinity;
    const a = [-3.969683028665376e1, 2.209460984245205e2, -2.759285104469687e2,
      1.383577518672690e2, -3.066479806614716e1, 2.506628277459239],
      b = [-5.447609879822406e1, 1.615858368580409e2, -1.556989798598866e2,
        6.680131188771972e1, -1.328068155288572e1],
      c = [-7.784894002430293e-3, -3.223964580411365e-1, -2.400758277161838,
        -2.549732539343734, 4.374664141464968, 2.938163982698783],
      d = [7.784695709041462e-3, 3.224671290700398e-1, 2.445134137142996,
        3.754408661907416];
    const pl = 0.02425;
    let x;
    if (p < pl) {
      const q = Math.sqrt(-2 * Math.log(p));
      x = (((((c[0] * q + c[1]) * q + c[2]) * q + c[3]) * q + c[4]) * q + c[5]) /
        ((((d[0] * q + d[1]) * q + d[2]) * q + d[3]) * q + 1);
    } else if (p <= 1 - pl) {
      const q = p - 0.5, r = q * q;
      x = (((((a[0] * r + a[1]) * r + a[2]) * r + a[3]) * r + a[4]) * r + a[5]) * q /
        (((((b[0] * r + b[1]) * r + b[2]) * r + b[3]) * r + b[4]) * r + 1);
    } else {
      const q = Math.sqrt(-2 * Math.log(1 - p));
      x = -(((((c[0] * q + c[1]) * q + c[2]) * q + c[3]) * q + c[4]) * q + c[5]) /
        ((((d[0] * q + d[1]) * q + d[2]) * q + d[3]) * q + 1);
    }
    // Halley 修正
    const e = pnorm(x) - p;
    const u = e / dnorm(x);
    return x - u / (1 + 0.5 * x * u);
  }

  function lgamma(x) {
    const g = [76.18009172947146, -86.50532032941677, 24.01409824083091,
      -1.231739572450155, 0.1208650973866179e-2, -0.5395239384953e-5];
    let y = x, tmp = x + 5.5;
    tmp -= (x + 0.5) * Math.log(tmp);
    let ser = 1.000000000190015;
    for (let j = 0; j < 6; j++) ser += g[j] / ++y;
    return -tmp + Math.log((2.5066282746310005 * ser) / x);
  }

  // 正则化不完全 beta 的连分式（Numerical Recipes betacf）
  function betacf(a, b, x) {
    const MAXIT = 300, EPS = 3e-14, FPMIN = 1e-300;
    const qab = a + b, qap = a + 1, qam = a - 1;
    let c = 1, d = 1 - (qab * x) / qap;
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

  // 正则化不完全 beta I_x(a,b)
  function ibeta(x, a, b) {
    if (x <= 0) return 0;
    if (x >= 1) return 1;
    const bt = Math.exp(
      lgamma(a + b) - lgamma(a) - lgamma(b) +
      a * Math.log(x) + b * Math.log(1 - x)
    );
    if (x < (a + 1) / (a + b + 2)) return (bt * betacf(a, b, x)) / a;
    return 1 - (bt * betacf(b, a, 1 - x)) / b;
  }

  // t 分布 CDF 与分位数
  function pt(t, nu) {
    if (!isFinite(t)) return t > 0 ? 1 : 0;
    const p = 0.5 * ibeta(nu / (nu + t * t), nu / 2, 0.5);
    return t >= 0 ? 1 - p : p;
  }

  function qt(p, nu) {
    if (p <= 0) return -Infinity;
    if (p >= 1) return Infinity;
    let lo = -1, hi = 1;
    for (let i = 0; i < 200 && pt(lo, nu) > p; i++) lo *= 2;
    for (let i = 0; i < 200 && pt(hi, nu) < p; i++) hi *= 2;
    for (let i = 0; i < 200; i++) {
      const mid = (lo + hi) / 2;
      if (pt(mid, nu) < p) lo = mid; else hi = mid;
    }
    return (lo + hi) / 2;
  }

  const fmt = (v, d = 3) =>
    (Math.abs(v) < 1e-12 ? 0 : v).toFixed(d);

  /* ============================================================
     2. 随机数（模拟用）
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
    let u = 0, v = 0;
    while (u === 0) u = rng();
    while (v === 0) v = rng();
    return Math.sqrt(-2 * Math.log(u)) * Math.cos(2 * Math.PI * v);
  }

  /* ============================================================
     3. 轻量 SVG 图表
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

    path(d, { color = "var(--series-1)", width = 2, dash = null, opacity = 1, fill = "none" } = {}) {
      el("path", {
        d, fill, stroke: color, "stroke-width": width,
        "stroke-linejoin": "round", "stroke-linecap": "round",
        "stroke-dasharray": dash || "none", opacity,
      }, this.plotG);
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
     4. 成组序贯基础：信息、典型联合分布、边界与越界概率
     ------------------------------------------------------------
     记号沿用原书：
       I_k      第 k 次分析的信息水平（information level）
       Z_k      Wald / 标准化统计量，Z_k ~ N(θ√I_k, 1)
       S_k      得分统计量，S_k = Z_k√I_k，增量独立
       t_k      I_k / I_K（信息分数；等距查看时 t_k = k/K）
       d = θ√I_K  末次分析的漂移（drift），E[Z_K] = d
     在 B 尺度上 B(t_k) = S_k/√I_K = √t_k Z_k，
     B(t) ~ N(d t, t)，且增量独立。
     ============================================================ */

  /** 等距网格上的辛普森积分；点数自动取奇数。 */
  function simpson(y, x) {
    let n = x.length, yy = y, xx = x;
    if (n % 2 === 0) { yy = y.slice(0, n - 1); xx = x.slice(0, n - 1); n -= 1; }
    if (n < 3) return 0;
    const h = (xx[n - 1] - xx[0]) / (n - 1);
    let s = yy[0] + yy[n - 1];
    for (let i = 1; i < n - 1; i++) s += (i % 2 ? 4 : 2) * yy[i];
    return (s * h) / 3;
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

  /** 典型联合分布的相关结构：corr(Z_{k1}, Z_{k2}) = sqrt(t_{k1}/t_{k2})。 */
  function canonicalCorr(t1, t2) {
    return Math.sqrt(Math.min(t1, t2) / Math.max(t1, t2));
  }

  /**
   * 双侧对称边界 bounds（Z 尺度）下的首次越界概率。
   * 在 B 尺度上递推：B(t_k) 的密度只在 |B| < c_k sqrt(t_k) 内累积。
   * bounds 长度 K；t 为递增信息分数，末项为 1；n 为每段网格点数。
   */
  function crossProb(bounds, t, n, drift) {
    n = n || 121;
    if (n % 2 === 0) n += 1;
    drift = drift || 0;
    const K = bounds.length;
    if (K === 1) return 2 * pnorm(-bounds[0] - drift);
    let x = grid(-bounds[0] * Math.sqrt(t[0]), bounds[0] * Math.sqrt(t[0]), n);
    let dens = x.map((b) =>
      Math.exp(-((b - drift * t[0]) ** 2) / (2 * t[0])) / Math.sqrt(2 * Math.PI * t[0])
    );
    for (let k = 1; k < K; k++) {
      const dt = t[k] - t[k - 1];
      const xn = grid(-bounds[k] * Math.sqrt(t[k]), bounds[k] * Math.sqrt(t[k]), n);
      const nd = new Array(n);
      const cst = 1 / Math.sqrt(2 * Math.PI * dt);
      for (let j = 0; j < n; j++) {
        const b = xn[j], vals = new Array(n);
        for (let i = 0; i < n; i++) {
          const d = b - x[i] - drift * dt;
          vals[i] = dens[i] * cst * Math.exp(-(d * d) / (2 * dt));
        }
        nd[j] = simpson(vals, x);
      }
      x = xn; dens = nd;
    }
    return 1 - simpson(dens, x);
  }

  /** 反解常数边界 c，使 K 次查看的总（双侧）I 类错误为 alpha。 */
  function pocockBoundary(K, alpha, t, n) {
    t = t || equalTimes(K);
    let lo = 0.2, hi = 8;
    for (let i = 0; i < 50; i++) {
      const mid = (lo + hi) / 2;
      if (crossProb(new Array(K).fill(mid), t, n) > alpha) lo = mid; else hi = mid;
    }
    return (lo + hi) / 2;
  }

  /**
   * O'Brien–Fleming 边界：Z 尺度上 c_k = C / sqrt(t_k)。
   * 反解 C，使总双侧 I 类错误为 alpha；返回 {C, bounds}。
   */
  function obfBoundary(K, alpha, t, n) {
    t = t || equalTimes(K);
    let lo = 0.2, hi = 8;
    const b = (C) => t.map((tt) => C / Math.sqrt(tt));
    for (let i = 0; i < 50; i++) {
      const mid = (lo + hi) / 2;
      if (crossProb(b(mid), t, n) > alpha) lo = mid; else hi = mid;
    }
    const C = (lo + hi) / 2;
    return { C, bounds: b(C) };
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

  /* ============================================================
     5. 教学补充：Bernoulli SPRT 的精确运行特征
     ------------------------------------------------------------
     检验 H0: p=p0 对 H1: p=p1。对数似然比
       LLR_n = S_n log(p1/p0) + (n-S_n) log((1-p1)/(1-p0))
     的继续域为 (B,A)，A=log((1-beta)/alpha)，B=log(beta/(1-alpha))。
     下面的动态规划按 n 与成功数 S_n 精确传播概率，不靠模拟。
     ============================================================ */

  /** Wald 近似边界与两个设计点上的 ASN。 */
  function sprtWald(p0, p1, alpha, beta) {
    const A = Math.log((1 - beta) / alpha);
    const B = Math.log(beta / (1 - alpha));
    const e0 = p0 * Math.log(p1 / p0) + (1 - p0) * Math.log((1 - p1) / (1 - p0));
    const e1 = p1 * Math.log(p1 / p0) + (1 - p1) * Math.log((1 - p1) / (1 - p0));
    return {
      A, B,
      asn0: (alpha * A + (1 - alpha) * B) / e0,
      asn1: ((1 - beta) * A + beta * B) / e1,
    };
  }

  /** 单侧固定样本检验的样本量（正态近似），作为量级对照。 */
  function sprtFixedN(p0, p1, alpha, power) {
    const zA = qnorm(1 - alpha), zB = qnorm(power);
    const n = Math.pow((zA * Math.sqrt(p0 * (1 - p0)) + zB * Math.sqrt(p1 * (1 - p1))) / (p1 - p0), 2);
    return Math.ceil(n);
  }

  /**
   * Bernoulli SPRT 的精确分布。
   * @param {number} p0 原假设成功率
   * @param {number} p1 备择成功率
   * @param {number} alpha I 类错误设计值
   * @param {number} beta  II 类错误设计值
   * @param {number} p   真实成功率
   * @param {number} [Nmax] 截断样本量；省略则一直算到继续概率 < 1e-14
   * @returns {{A:number,B:number,reject:number,accept:number,en:number,dist:number[],nlast:number,truncated:boolean}}
   */
  function sprtExact(p0, p1, alpha, beta, p, Nmax) {
    const trunc = Number.isFinite(Nmax) && Nmax > 0;
    const limit = trunc ? Math.floor(Nmax) : 20000;
    const A = Math.log((1 - beta) / alpha);
    const B = Math.log(beta / (1 - alpha));
    const a = Math.log(p1 / p0);
    const b = Math.log((1 - p1) / (1 - p0));
    let contS = [0], contP = [1];
    let rej = 0, acc = 0, en = 0;
    const dist = [];
    let n = 0;
    while (n < limit) {
      n += 1;
      const newP = new Array(n + 1).fill(0);
      for (let i = 0; i < contS.length; i++) {
        const s = contS[i], mass = contP[i];
        newP[s] += mass * (1 - p);
        newP[s + 1] += mass * p;
      }
      let r = 0, ac = 0;
      const keepS = [], keepP = [];
      for (let s = 0; s <= n; s++) {
        const mass = newP[s];
        if (mass === 0) continue;
        const llr = s * a + (n - s) * b;
        if (llr >= A) r += mass;
        else if (llr <= B) ac += mass;
        else { keepS.push(s); keepP.push(mass); }
      }
      rej += r; acc += ac;
      const stop = r + ac;
      dist.push(stop);
      en += n * stop;
      if (trunc && n >= limit) {
        let rr = 0, aa = 0;
        for (let i = 0; i < keepS.length; i++) {
          const s = keepS[i], mass = keepP[i];
          const llr = s * a + (n - s) * b;
          if (llr >= 0) rr += mass; else aa += mass;
        }
        rej += rr; acc += aa;
        en += n * (rr + aa);
        dist[dist.length - 1] += rr + aa;
        break;
      }
      let rem = 0;
      for (const mass of keepP) rem += mass;
      if (rem < 1e-14) break;
      contS = keepS; contP = keepP;
    }
    return { A, B, reject: rej, accept: acc, en, dist, nlast: n, truncated: trunc };
  }

  /** Wang–Tsiatis 边界：c_k = C (k/K)^(Delta-1/2)。反解 C 使总双侧 I 类错误为 alpha。 */
  function wangTsiatisBoundary(K, alpha, Delta, t, n) {
    t = t || equalTimes(K);
    const b = (C) => t.map((tt, i) => C * Math.pow((i + 1) / K, Delta - 0.5));
    let lo = 0.2, hi = 10;
    for (let i = 0; i < 50; i++) {
      const mid = (lo + hi) / 2;
      if (crossProb(b(mid), t, n) > alpha) lo = mid; else hi = mid;
    }
    const C = (lo + hi) / 2;
    return { C, bounds: b(C) };
  }

  /** Haybittle–Peto 边界：前 K-1 次为 3，末次 C_HP 反解使总 I 类错误为 alpha。 */
  function haybittlePetoBoundary(K, alpha, t, n) {
    t = t || equalTimes(K);
    if (K === 1) return { C: qnorm(1 - alpha / 2), bounds: [qnorm(1 - alpha / 2)] };
    const b = (C) => t.map((tt, i) => i < K - 1 ? 3 : C);
    let lo = 0.2, hi = 5;
    for (let i = 0; i < 50; i++) {
      const mid = (lo + hi) / 2;
      if (crossProb(b(mid), t, n) > alpha) lo = mid; else hi = mid;
    }
    const C = (lo + hi) / 2;
    return { C, bounds: b(C) };
  }

  /**
   * 各阶段的拒绝 / 接受概率与终止时组数分布。
   * 返回 {reject, accept, stop, en, sd, ps}; ps[k] 为第 k 阶段终止概率。
   * 与 crossProb 一样在 B 尺度递推；accept 只在末阶段非零。
   */
  function stageProbs(bounds, t, n, drift) {
    n = n || 201;
    if (n % 2 === 0) n += 1;
    drift = drift || 0;
    const K = bounds.length;
    const reject = new Array(K).fill(0), accept = new Array(K).fill(0);
    if (K === 1) {
      const b = bounds[0] * Math.sqrt(t[0]);
      const sd = Math.sqrt(t[0]);
      reject[0] = pnorm((-b - drift * t[0]) / sd) + 1 - pnorm((b - drift * t[0]) / sd);
      accept[0] = 1 - reject[0];
      return { reject, accept, stop: [1], en: 1, sd: 0, ps: [1] };
    }
    let bk = bounds[0] * Math.sqrt(t[0]);
    let x = grid(-bk, bk, n);
    let dens = x.map((b) => dnorm((b - drift * t[0]) / Math.sqrt(t[0])) / Math.sqrt(t[0]));
    let cont = simpson(dens, x);
    reject[0] = 1 - cont;
    for (let k = 1; k < K; k++) {
      const dt = t[k] - t[k - 1];
      const bnew = bounds[k] * Math.sqrt(t[k]);
      const xn = grid(-bnew, bnew, n);
      const nd = new Array(n);
      const cst = 1 / Math.sqrt(dt);
      for (let j = 0; j < n; j++) {
        const vals = new Array(n);
        for (let i = 0; i < n; i++) {
          const d = xn[j] - x[i] - drift * dt;
          vals[i] = dens[i] * cst * dnorm(d / Math.sqrt(dt));
        }
        nd[j] = simpson(vals, x);
      }
      const inside = simpson(nd, xn);
      reject[k] = cont - inside;
      if (k === K - 1) accept[k] = inside;
      x = xn; dens = nd; cont = inside;
    }
    const ps = reject.map((r, k) => r + accept[k]);
    let en = 0, en2 = 0;
    for (let k = 0; k < K; k++) { en += (k + 1) * ps[k]; en2 += (k + 1) * (k + 1) * ps[k]; }
    return { reject, accept, stop: ps, en, sd: Math.sqrt(Math.max(0, en2 - en * en)), ps };
  }

  /**
   * 第 3 章：给定边界族、α、δ 与目标功效，反解最大信息量 I_K。
   * 等距信息分数 t_k=k/K；δ 是 θ 的标准化效应（Z 尺度末次漂移为 δ√I_K）。
   */
  function informationForPower(K, alpha, family, delta, power, n) {
    n = n || 201;
    const t = equalTimes(K);
    let bounds;
    if (family === "OBF") bounds = obfBoundary(K, alpha, t, n).bounds;
    else if (family === "WT") bounds = wangTsiatisBoundary(K, alpha, 0.25, t, n).bounds;
    else if (family === "HP") bounds = haybittlePetoBoundary(K, alpha, t, n).bounds;
    else bounds = new Array(K).fill(pocockBoundary(K, alpha, t, n));
    let lo = 0.5, hi = 20000;
    for (let i = 0; i < 60; i++) {
      const mid = (lo + hi) / 2;
      if (crossProb(bounds, t, n, delta * Math.sqrt(mid)) < power) lo = mid; else hi = mid;
    }
    const IK = (lo + hi) / 2;
    return { IK, bounds, t, power: crossProb(bounds, t, n, delta * Math.sqrt(IK)) };
  }

  /**
   * 第 3 章：Z 尺度上的次密度 g_k(z;θ)，式 (3.10)-(3.11)。
   * 返回 [{z:[], g:[]}, ...]，每段网格覆盖 (-c_k, c_k)。
   */
  function subDensities(bounds, t, drift, n) {
    n = n || 161;
    if (n % 2 === 0) n += 1;
    drift = drift || 0;
    const K = bounds.length;
    const out = [];
    let z = grid(-bounds[0], bounds[0], n);
    let g = z.map((zz) => dnorm(zz - drift * Math.sqrt(t[0])));
    out.push({ z, g });
    for (let k = 1; k < K; k++) {
      const dt = t[k] - t[k - 1];
      const zk = grid(-bounds[k], bounds[k], n);
      const gk = new Array(n);
      const cst = Math.sqrt(t[k] / dt);
      for (let j = 0; j < n; j++) {
        const vals = new Array(n);
        for (let i = 0; i < n; i++) {
          const d = (zk[j] * Math.sqrt(t[k]) -
            z[i] * Math.sqrt(t[k - 1]) - dt * drift) / Math.sqrt(dt);
          vals[i] = g[i] * cst * dnorm(d);
        }
        gk[j] = simpson(vals, z);
      }
      z = zk; g = gk;
      out.push({ z, g });
    }
    return out;
  }

  /** 由次密度计算各阶段拒绝/接受概率与总功效。 */
  function subDensityProbs(sd, bounds, t) {
    const K = bounds.length;
    const inside = sd.map((s) => simpson(s.g, s.z));
    const reject = new Array(K).fill(0), accept = new Array(K).fill(0);
    reject[0] = 1 - inside[0];
    for (let k = 1; k < K; k++) reject[k] = inside[k - 1] - inside[k];
    accept[K - 1] = inside[K - 1];
    let en = 0;
    for (let k = 0; k < K; k++) en += (k + 1) * (reject[k] + accept[k]);
    return { inside, reject, accept, power: reject.reduce((a, b) => a + b, 0), en };
  }

  /** B 值与 Z 分数的互换：B(t)=sqrt(t) Z(t)。 */
  function bValue(z, t) { return Math.sqrt(t) * z; }
  function zScore(b, t) { return b / Math.sqrt(t); }

  global.Sequential = {
    // 通用数值层
    pnorm, qnorm, dnorm, lgamma, ibeta, pt, qt, fmt,
    mulberry32, rnorm,
    Chart, niceTicks,
    // 成组序贯基础
    simpson, grid, equalTimes, canonicalCorr,
    crossProb, pocockBoundary, obfBoundary, naiveError, bonferroniError,
    wangTsiatisBoundary, haybittlePetoBoundary, stageProbs,
    informationForPower, subDensities, subDensityProbs,
    bValue, zScore,
    sprtWald, sprtFixedN, sprtExact,
  };
})(typeof window !== "undefined" ? window : globalThis);
