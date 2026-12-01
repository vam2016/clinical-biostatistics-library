/* ============================================================
   尹国圣、石昊伦《临床试验设计的统计方法》（高等教育出版社，2018）
   — 浏览器内计算库
   ------------------------------------------------------------
   导出 window.CTDSM。本文件只放两类东西：
     1. 通用数值层：分布函数、随机数、轻量 SVG 图表；
     2. 书中反复出现的基础量：正态均值置信区间、覆盖模拟、
        Beta-Binomial 后验与可信区间（第 2、7、10 章共用）。
   各章专属的剂量探索、成组序贯、样本量算法在写该讲时追加，
   不在脚手架阶段预置未经核对的模型。
   ============================================================ */
(function (global) {
  "use strict";

  /* ============================================================
     1. 分布函数
     ============================================================ */

  function lgamma(x) {
    const g = [76.18009172947146, -86.50532032941677, 24.01409824083091,
      -1.231739572450155, 0.1208650973866179e-2, -0.5395239384953e-5];
    let y = x, tmp = x + 5.5;
    tmp -= (x + 0.5) * Math.log(tmp);
    let ser = 1.000000000190015;
    for (let j = 0; j < 6; j++) ser += g[j] / ++y;
    return -tmp + Math.log((2.5066282746310005 * ser) / x);
  }

  const lbeta = (a, b) => lgamma(a) + lgamma(b) - lgamma(a + b);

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
    const e = pnorm(x) - p;
    const u = e / dnorm(x);
    return x - u / (1 + 0.5 * x * u);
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

  function pbeta(x, a, b) {
    if (x <= 0) return 0;
    if (x >= 1) return 1;
    const bt = Math.exp(lgamma(a + b) - lgamma(a) - lgamma(b) + a * Math.log(x) + b * Math.log(1 - x));
    if (x < (a + 1) / (a + b + 2)) return (bt * betacf(a, b, x)) / a;
    return 1 - (bt * betacf(b, a, 1 - x)) / b;
  }

  function dbeta(x, a, b) {
    if (x < 0 || x > 1) return 0;
    if (x === 0) return a < 1 ? Infinity : a === 1 ? b : 0;
    if (x === 1) return b < 1 ? Infinity : b === 1 ? a : 0;
    return Math.exp((a - 1) * Math.log(x) + (b - 1) * Math.log(1 - x) - lbeta(a, b));
  }

  // 二分法求 Beta 分位数；单调，稳健，足够画图与区间
  function qbeta(p, a, b) {
    if (p <= 0) return 0;
    if (p >= 1) return 1;
    let lo = 0, hi = 1;
    for (let i = 0; i < 100; i++) {
      const mid = (lo + hi) / 2;
      if (pbeta(mid, a, b) < p) lo = mid; else hi = mid;
    }
    return (lo + hi) / 2;
  }

  /* ============================================================
     2. 随机数与初等统计量（固定种子即可复现）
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

  function rbinom(rng, n, p) {
    let k = 0;
    for (let i = 0; i < n; i++) if (rng() < p) k++;
    return k;
  }

  const mean = (xs) => xs.reduce((a, b) => a + b, 0) / xs.length;
  const sd = (xs) => {
    const m = mean(xs);
    return Math.sqrt(xs.reduce((a, b) => a + (b - m) * (b - m), 0) / (xs.length - 1));
  };

  const fmt = (v, d = 3) => (Math.abs(v) < 1e-12 ? 0 : v).toFixed(d);
  const pct = (v, d = 1) => (100 * v).toFixed(d) + "%";

  /* ============================================================
     3. 轻量 SVG 图表（通用，无外部依赖）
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
        const t = el("text", { class: "axis-title y-axis-title", x: 0, y: 0, "text-anchor": "middle", text: o.yLabel }, g);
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

  /* ============================================================
     4. 第 1、11 章共用：均值置信区间与覆盖模拟
     ------------------------------------------------------------
     已知 σ 的正态均值区间 xbar ± z_{1-α/2} σ/√n。
     coverageSim 返回 reps 次重复实验的区间与覆盖指示，
     用于讲清“95% 置信区间”的频率解释。
     ============================================================ */

  function zCI(xbar, sigma, n, level) {
    const z = qnorm(1 - (1 - level) / 2);
    const se = sigma / Math.sqrt(n);
    return [xbar - z * se, xbar + z * se];
  }

  function coverageSim(n, level, reps, seed, mu = 0, sigma = 1) {
    const rng = mulberry32(seed == null ? 20261201 : seed);
    const out = [];
    let covered = 0;
    for (let r = 0; r < reps; r++) {
      let s = 0;
      for (let i = 0; i < n; i++) s += mu + sigma * rnorm(rng);
      const xbar = s / n;
      const [lo, hi] = zCI(xbar, sigma, n, level);
      const ok = lo <= mu && mu <= hi;
      if (ok) covered++;
      out.push({ xbar, lo, hi, ok });
    }
    return { intervals: out, covered, reps, rate: covered / reps };
  }

  // Clopper–Pearson 精确二项区间（第 1、10 章用到）
  function binomCI(k, n, level = 0.95) {
    const a = 1 - level;
    const lo = k === 0 ? 0 : qbeta(a / 2, k, n - k + 1);
    const hi = k === n ? 1 : qbeta(1 - a / 2, k + 1, n - k);
    return [lo, hi];
  }

  /* ============================================================
     5. 第 2、7、10 章共用：Beta-Binomial
     ============================================================ */

  function betaPosterior(x, n, a, b) {
    const A = a + x, B = b + n - x;
    return {
      a: A, b: B,
      mean: A / (A + B),
      var: (A * B) / ((A + B) * (A + B) * (A + B + 1)),
      cri: [qbeta(0.025, A, B), qbeta(0.975, A, B)],
    };
  }

  global.CTDSM = {
    lgamma, lbeta, dnorm, pnorm, qnorm, dbeta, pbeta, qbeta,
    mulberry32, rnorm, rbinom, mean, sd, fmt, pct,
    Chart, niceTicks,
    zCI, coverageSim, binomCI, betaPosterior,
  };
})(typeof window !== "undefined" ? window : globalThis);
