/* ============================================================
   Guosheng Yin, Clinical Trial Design: Bayesian and Frequentist
   Adaptive Methods (Wiley, 2012) — 浏览器内计算库
   ------------------------------------------------------------
   导出 window.Clinical。本文件只放两类东西：
     1. 通用数值层：分布函数、随机数、轻量 SVG 图表；
     2. 贯穿全书的贝叶斯/频率学派基础量：Beta-Binomial 后验、
        后验可信区间、后验预测概率、正态-正态后验。
   各章专属的剂量探索、预测概率、自适应随机化与样本量计算，
   在写该讲时再追加，不在这里预置未经核对的模型。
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

  // 正则化不完全 beta I_x(a,b)
  function ibeta(x, a, b) {
    if (x <= 0) return 0;
    if (x >= 1) return 1;
    const bt = Math.exp(lgamma(a + b) - lgamma(a) - lgamma(b) +
      a * Math.log(x) + b * Math.log(1 - x));
    if (x < (a + 1) / (a + b + 2)) return (bt * betacf(a, b, x)) / a;
    return 1 - (bt * betacf(b, a, 1 - x)) / b;
  }

  const pbeta = (x, a, b) => {
    if (!(a > 0) || !(b > 0)) return NaN;
    return ibeta(Math.max(0, Math.min(1, x)), a, b);
  };

  const dbeta = (x, a, b) => {
    if (x < 0 || x > 1) return 0;
    if (x === 0) return a < 1 ? Infinity : a === 1 ? b : 0;
    if (x === 1) return b < 1 ? Infinity : b === 1 ? a : 0;
    return Math.exp((a - 1) * Math.log(x) + (b - 1) * Math.log(1 - x) - lbeta(a, b));
  };

  function qbeta(p, a, b) {
    if (p <= 0) return 0;
    if (p >= 1) return 1;
    let lo = 0, hi = 1;
    for (let i = 0; i < 200; i++) {
      const mid = (lo + hi) / 2;
      if (pbeta(mid, a, b) < p) lo = mid; else hi = mid;
    }
    return (lo + hi) / 2;
  }

  function dbinom(k, n, p) {
    if (k < 0 || k > n) return 0;
    if (p === 0) return k === 0 ? 1 : 0;
    if (p === 1) return k === n ? 1 : 0;
    return Math.exp(lgamma(n + 1) - lgamma(k + 1) - lgamma(n - k + 1) +
      k * Math.log(p) + (n - k) * Math.log(1 - p));
  }

  function pbinom(k, n, p) {
    let s = 0;
    for (let j = 0; j <= Math.floor(k); j++) s += dbinom(j, n, p);
    return Math.min(1, s);
  }

  function qbinom(p, n, prob) {
    let s = 0;
    for (let k = 0; k <= n; k++) {
      s += dbinom(k, n, prob);
      if (s >= p) return k;
    }
    return n;
  }

  const fmt = (v, d = 3) =>
    (Math.abs(v) < 1e-12 ? 0 : v).toFixed(d);

  const pct = (v, d = 1) => (100 * v).toFixed(d) + "%";

  /* ============================================================
     2. 随机数（模拟用；种子固定即可复现）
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

  // Marsaglia–Tsang gamma（shape ≥ 1）；shape < 1 用提升公式
  function rgamma(rng, shape, scale = 1) {
    if (shape < 1) {
      const u = rng();
      return rgamma(rng, shape + 1, scale) * Math.pow(u, 1 / shape);
    }
    const d = shape - 1 / 3, c = 1 / Math.sqrt(9 * d);
    for (;;) {
      let x, v;
      do { x = rnorm(rng); v = 1 + c * x; } while (v <= 0);
      v = v * v * v;
      const u = rng();
      if (u < 1 - 0.0331 * x * x * x * x) return d * v * scale;
      if (Math.log(u) < 0.5 * x * x + d * (1 - v + Math.log(v))) return d * v * scale;
    }
  }

  function rbeta(rng, a, b) {
    const x = rgamma(rng, a), y = rgamma(rng, b);
    return x / (x + y);
  }

  function rbinom(rng, n, p) {
    let k = 0;
    for (let i = 0; i < n; i++) if (rng() < p) k++;
    return k;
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

  /* ============================================================
     4. 全书反复使用的贝叶斯基础量
     ------------------------------------------------------------
     Beta-Binomial 是第 4、5、7、9 章的共同语言：先验 Beta(a,b)，
     观测 x 例应答 / n 例受试者，后验 Beta(a+x, b+n-x)。
     后验预测概率用 Beta-Binomial 分布，不把 p 的点估计当成真值。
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

  /** 未来 m 例中恰有 y 例应答的后验预测概率（Beta-Binomial）。 */
  function betaPredictive(x, n, a, b, y, m) {
    const A = a + x, B = b + n - x;
    return Math.exp(
      lgamma(m + 1) - lgamma(y + 1) - lgamma(m - y + 1) +
      lbeta(A + y, B + m - y) - lbeta(A, B)
    );
  }

  /** 未来 m 例中至少 y 例应答的后验预测概率。 */
  function betaPredictiveAtLeast(x, n, a, b, y, m) {
    let s = 0;
    for (let j = y; j <= m; j++) s += betaPredictive(x, n, a, b, j, m);
    return Math.min(1, s);
  }

  /**
   * 两个独立 Beta 后验的差值概率：Pr(p1 > p2 + delta)。
   * p1 ~ Beta(a1,b1)，p2 ~ Beta(a2,b2)。中点法则积分，
   * 对本章 5.5–5.6 节的预测概率枚举足够精确（默认 128 格）。
   */
  function betaDiffProb(a1, b1, a2, b2, delta = 0, grid = 128) {
    if (delta <= 0) delta = 0;
    if (delta >= 1) return 0;
    const span = 1 - delta;
    let s = 0;
    for (let g = 0; g < grid; g++) {
      const p = delta + span * ((g + 0.5) / grid);
      s += dbeta(p, a1, b1) * pbeta(p - delta, a2, b2);
    }
    return s * span / grid;
  }

  /** Beta-二项预测分布的质量函数：未来 m 例中恰有 x 例应答。 */
  function betaBinomPmf(x, m, a, b) {
    if (x < 0 || x > m) return 0;
    return Math.exp(
      lgamma(m + 1) - lgamma(x + 1) - lgamma(m - x + 1) +
      lbeta(a + x, b + m - x) - lbeta(a, b)
    );
  }

  /** 正态-正态共轭：先验 θ~N(m0,s0²)，观测 ybar~N(θ, se²)。 */
  function normalPosterior(m0, s0, ybar, se) {
    const prec = 1 / (s0 * s0) + 1 / (se * se);
    const mean = (m0 / (s0 * s0) + ybar / (se * se)) / prec;
    const sd = Math.sqrt(1 / prec);
    return { mean, sd, cri: [mean - 1.96 * sd, mean + 1.96 * sd] };
  }

  /* ============================================================
     4b. 成组序贯边界（第 6 章）
     ------------------------------------------------------------
     记信息分数 0 < t_1 < ... < t_K = 1，Z(t_k) 联合正态，
     Cov{Z(t_j),Z(t_k)} = sqrt(t_j/t_k)。子密度按 Markov 性递推：
     Z_k | Z_{k-1}=z ~ N(sqrt(t_{k-1}/t_k) z
                       + eta (1 - t_{k-1}/t_k) sqrt(t_k),
                       1 - t_{k-1}/t_k)。
     gsCross 返回每次分析的越界概率；gsDesign 求给定边界形状的
     临界常数与样本量膨胀因子 IF。数值积分用梯形法 + 边界线性插值。
     ============================================================ */

  function gsTrapz(f, h) {
    let s = 0;
    for (let i = 0; i < f.length - 1; i++) s += (f[i] + f[i + 1]) * 0.5 * h;
    return s;
  }

  function gsMass(f, lo, h, a, b) {
    if (b <= a) return 0;
    const n = f.length;
    const at = (u) => {
      let p = (u - lo) / h;
      if (p <= 0) return f[0];
      if (p >= n - 1) return f[n - 1];
      const i = Math.floor(p), w = p - i;
      return f[i] * (1 - w) + f[i + 1] * w;
    };
    let s = 0, prev = at(a), prevX = a;
    const i0 = Math.max(0, Math.ceil((a - lo) / h));
    const i1 = Math.min(n - 1, Math.floor((b - lo) / h));
    for (let i = i0; i <= i1; i++) {
      const xx = lo + i * h;
      if (xx <= a || xx >= b) continue;
      s += (prev + f[i]) * 0.5 * (xx - prevX);
      prev = f[i]; prevX = xx;
    }
    s += (prev + at(b)) * 0.5 * (b - prevX);
    return s;
  }

  function gsCross(t, b, eta = 0, grid = 241, lo = -8, hi = 8) {
    const h = (hi - lo) / (grid - 1);
    const x = new Float64Array(grid);
    for (let i = 0; i < grid; i++) x[i] = lo + i * h;
    const dnormMs = (z, mu, sd) => dnorm((z - mu) / sd) / sd;
    let f = new Float64Array(grid);
    for (let i = 0; i < grid; i++) f[i] = dnormMs(x[i], eta * Math.sqrt(t[0]), 1);
    let m = 1;
    const cross = new Array(t.length).fill(0);
    for (let k = 0; k < t.length; k++) {
      if (k > 0) {
        const r = Math.sqrt(t[k - 1] / t[k]);
        const sd = Math.sqrt(1 - t[k - 1] / t[k]);
        const shift = eta * (1 - t[k - 1] / t[k]) * Math.sqrt(t[k]);
        const fn = new Float64Array(grid);
        for (let i = 0; i < grid; i++) {
          const fi = f[i];
          if (fi === 0) continue;
          const mu = r * x[i] + shift;
          for (let j = 0; j < grid; j++) fn[j] += fi * dnormMs(x[j], mu, sd) * h;
        }
        f = fn;
      }
      const cen = gsMass(f, lo, h, -b[k], b[k]);
      cross[k] = m - cen;
      for (let i = 0; i < grid; i++) {
        if (x[i] <= -b[k] || x[i] >= b[k]) f[i] = 0;
      }
      const tot = gsTrapz(f, h);
      if (tot > 0) {
        const sc = cen / tot;
        for (let i = 0; i < grid; i++) f[i] *= sc;
      }
      m = cen;
    }
    return cross;
  }

  function gsCritical(t, shape, alpha, eta = 0, grid = 241) {
    const f = (c) => {
      const b = shape.map((s) => c * s);
      return gsCross(t, b, eta, grid).reduce((a, b) => a + b, 0) - alpha;
    };
    let lo = 0.5, hi = 7;
    for (let it = 0; it < 60; it++) {
      const mid = (lo + hi) / 2;
      if (f(mid) > 0) lo = mid; else hi = mid;
    }
    return (lo + hi) / 2;
  }

  function gsDrift(t, b, power, grid = 241) {
    const f = (eta) => gsCross(t, b, eta, grid).reduce((a, b) => a + b, 0) - power;
    let lo = 0.01, hi = 8;
    for (let it = 0; it < 60; it++) {
      const mid = (lo + hi) / 2;
      if (f(mid) < 0) lo = mid; else hi = mid;
    }
    return (lo + hi) / 2;
  }

  /**
   * 成组序贯设计：design = "Pocock" | "OF" | "WT"（gamma 默认 0.25），
   * t 为信息分数，alpha 为双侧总错误率，power 为目标效能。
   * 返回边界 b、最终临界常数 cK、漂移 eta、膨胀因子 IF。
   */
  function gsDesign(t, design, alpha, power, gamma = 0.25, grid = 241) {
    let shape;
    if (design === "Pocock") shape = t.map(() => 1);
    else if (design === "OF") shape = t.map((x) => 1 / Math.sqrt(x));
    else shape = t.map((x) => Math.pow(x, gamma - 0.5));
    const cK = gsCritical(t, shape, alpha, 0, grid);
    const b = shape.map((s) => cK * s);
    const eta = gsDrift(t, b, power, grid);
    const denom = qnorm(1 - alpha / 2) + qnorm(power);
    return { b, cK, eta, IF: Math.pow(eta / denom, 2) };
  }


  /* ============================================================
     5. 随机化与分配（第 1、7 章共用）
     ------------------------------------------------------------
     rpwSim 实现 randomized play-the-winner：
     瓮中初始各一球；抽中某臂后观察结局，成功则给该臂加一球，
     失败则给另一臂加一球。返回每个受试者的分配与累计失败数。
     equalSim 为独立 1:1 随机分配的对照。
     ============================================================ */

  function rpwSim(n, pA, pB, seed) {
    const rng = mulberry32(seed == null ? 20260101 : seed);
    let bA = 1, bB = 1, na = 0, nb = 0, fails = 0;
    const propB = [], cumFail = [];
    for (let i = 0; i < n; i++) {
      const toB = rng() < bB / (bA + bB);
      const p = toB ? pB : pA;
      const success = rng() < p;
      if (toB) nb++; else na++;
      if (!success) fails++;
      if (success) { if (toB) bB++; else bA++; }
      else { if (toB) bA++; else bB++; }
      propB.push(nb / (na + nb));
      cumFail.push(fails);
    }
    return { propB, cumFail, na, nb, fails };
  }

  /* ---------- 第 7 章：随机化与自适应分配 ---------- */

  function shuffle(arr, rng) {
    for (let i = arr.length - 1; i > 0; i--) {
      const j = Math.floor(rng() * (i + 1));
      const t = arr[i]; arr[i] = arr[j]; arr[j] = t;
    }
    return arr;
  }

  function simpleAlloc(n, K, rng) {
    const out = [];
    for (let i = 0; i < n; i++) out.push(Math.floor(rng() * K));
    return out;
  }

  function blockAlloc(n, blockSizes, K, rng) {
    const out = [];
    while (out.length < n) {
      const size = blockSizes[Math.floor(rng() * blockSizes.length)];
      const block = [];
      for (let k = 0; k < K; k++) {
        for (let j = 0; j < size / K; j++) block.push(k);
      }
      shuffle(block, rng);
      for (let j = 0; j < block.length && out.length < n; j++) out.push(block[j]);
    }
    return out;
  }

  // 2 臂或 K 臂最小化：factors 为 n×F 的 0/1 矩阵，probs 为各因素水平概率。
  function minimizationAlloc(n, F, K, pBest, rng) {
    const factors = [];
    for (let i = 0; i < n; i++) {
      const row = [];
      for (let f = 0; f < F; f++) row.push(rng() < 0.5 ? 0 : 1);
      factors.push(row);
    }
    const counts = [];
    for (let f = 0; f < F; f++) {
      counts.push([new Array(K).fill(0), new Array(K).fill(0)]);
    }
    const arms = [], gaps = [];
    for (let i = 0; i < n; i++) {
      const row = factors[i];
      const G = new Array(K).fill(0);
      for (let k = 0; k < K; k++) {
        for (let f = 0; f < F; f++) {
          const c = counts[f][row[f]].slice();
          c[k]++;
          let mx = 0;
          for (let a = 0; a < K; a++) {
            for (let b = a + 1; b < K; b++) mx = Math.max(mx, Math.abs(c[a] - c[b]));
          }
          G[k] += mx;
        }
      }
      let best = 0;
      for (let k = 1; k < K; k++) if (G[k] < G[best]) best = k;
      let arm;
      if (G.every((g) => g === G[best])) arm = Math.floor(rng() * K);
      else arm = rng() < pBest ? best : (best + 1 + Math.floor(rng() * (K - 1))) % K;
      arms.push(arm);
      for (let f = 0; f < F; f++) counts[f][row[f]][arm]++;
      let mx = 0;
      for (let a = 0; a < K; a++) {
        for (let b = a + 1; b < K; b++) {
          const ca = counts.reduce((s, cf) => s + cf[0][a] + cf[1][a], 0);
          const cb = counts.reduce((s, cf) => s + cf[0][b] + cf[1][b], 0);
          mx = Math.max(mx, Math.abs(ca - cb));
        }
      }
      gaps.push(mx);
    }
    return { arms, factors, gaps };
  }

  function bcdSim(n, p, seed) {
    const rng = mulberry32(seed == null ? 20260701 : seed);
    let na = 0, nb = 0;
    const propA = [];
    for (let i = 0; i < n; i++) {
      let pa;
      if (na < nb) pa = p;
      else if (na > nb) pa = 1 - p;
      else pa = 0.5;
      if (rng() < pa) na++; else nb++;
      propA.push(na / (na + nb));
    }
    return { propA, na, nb };
  }

  function dropLoserSim(n, pA, pB, seed) {
    const rng = mulberry32(seed == null ? 20260702 : seed);
    let a = 1, b = 1, imm = 1, na = 0, nb = 0;
    const propA = [];
    for (let i = 0; i < n; i++) {
      let arm = null;
      while (arm === null) {
        const u = rng() * (a + b + imm);
        if (u < a) arm = 0;
        else if (u < a + b) arm = 1;
        else {
          a++; b++; // immigration ball: add one A and one B, redraw
        }
      }
      const success = rng() < (arm === 0 ? pA : pB);
      if (arm === 0) {
        na++;
        // 抽到的球已在瓮外：成功则放回（球数不变），失败则弃去
        if (!success) a = Math.max(0, a - 1);
      } else {
        nb++;
        if (!success) b = Math.max(0, b - 1);
      }
      propA.push(na / (na + nb));
    }
    return { propA, na, nb };
  }

  function neymanBinary(p1, p2) {
    return Math.sqrt(p1 * (1 - p1) / (p2 * (1 - p2)));
  }

  function optimalBinary(p1, p2) {
    return Math.sqrt(p1 / p2);
  }

  function neymanContinuous(s1, s2) {
    return s1 / s2;
  }

  // 较小反应更优时，最小化 n1 mu1 + n2 mu2（方差固定）
  function optimalContinuous(s1, s2, m1, m2) {
    return (s1 / s2) * Math.sqrt(m2 / m1);
  }

  function neymanSurvival(l1, l2, d1, d2) {
    return (l1 / l2) * Math.sqrt(d2 / d1);
  }

  function optimalSurvival(l1, l2, d1, d2) {
    return Math.sqrt(l1 * d2 / (l2 * d1));
  }

  // 正态近似下的 Pr(p1 > p2)，用于贝叶斯 AR 的实时计算
  function probGreater(m1, v1, m2, v2) {
    return pnorm((m1 - m2) / Math.sqrt(v1 + v2));
  }

  function betaMoments(y, n) {
    const a = 1 + y, b = 1 + n - y;
    const mean = a / (a + b);
    return { mean, v: a * b / ((a + b) * (a + b) * (a + b + 1)) };
  }

  function fixedRefProbs(posts, ref = 0.5, gamma = 1) {
    const lam = posts.map((p) => probGreater(p.mean, p.v, ref, 0));
    const w = lam.map((x) => Math.pow(x, gamma));
    const s = w.reduce((a, b) => a + b, 0);
    return s > 0 ? w.map((x) => x / s) : posts.map(() => 1 / posts.length);
  }

  // 固定参考的第二种写法：以第 1 组为参考，lambda_1 = 0.5
  function fixedFirstProbs(posts, gamma = 1) {
    const base = posts[0];
    const lam = posts.map((p, k) =>
      k === 0 ? 0.5 : probGreater(p.mean, p.v, base.mean, base.v));
    const w = lam.map((x) => Math.pow(x, gamma));
    const s = w.reduce((a, b) => a + b, 0);
    return s > 0 ? w.map((x) => x / s) : posts.map(() => 1 / posts.length);
  }

  function movingRefProbs(posts, gamma = 1) {
    const K = posts.length;
    const pi = new Array(K).fill(0);
    let S = posts.map((_, k) => k);
    let spent = 0;
    while (S.length) {
      const mbar = S.reduce((s, k) => s + posts[k].mean, 0) / S.length;
      const vbar = S.reduce((s, k) => s + posts[k].v, 0) / (S.length * S.length);
      const lam = {};
      S.forEach((k) => { lam[k] = probGreater(posts[k].mean, posts[k].v, mbar, vbar); });
      let ell = S[0];
      S.forEach((k) => { if (lam[k] < lam[ell]) ell = k; });
      const w = S.map((k) => Math.pow(lam[k], gamma));
      const sum = w.reduce((a, b) => a + b, 0);
      const share = sum > 0 ? Math.pow(lam[ell], gamma) / sum : 1 / S.length;
      pi[ell] = (1 - spent) * share;
      spent += pi[ell];
      S = S.filter((k) => k !== ell);
    }
    return pi;
  }

  function bayesARSim(n, pTrue, mode, seed, gamma = 2, ref = 0.5) {
    const rng = mulberry32(seed == null ? 20260703 : seed);
    const K = pTrue.length;
    const y = new Array(K).fill(0), m = new Array(K).fill(0);
    const prop = [];
    for (let i = 0; i < n; i++) {
      const posts = [];
      for (let k = 0; k < K; k++) posts.push(betaMoments(y[k], m[k]));
      let pi;
      if (mode === "moving") pi = movingRefProbs(posts, gamma);
      else if (mode === "fixed1") pi = fixedFirstProbs(posts, gamma);
      else pi = fixedRefProbs(posts, ref, gamma);
      let u = rng(), arm = K - 1;
      for (let k = 0; k < K; k++) { if (u < pi[k]) { arm = k; break; } u -= pi[k]; }
      m[arm]++;
      if (rng() < pTrue[arm]) y[arm]++;
      prop.push(m.map((x) => x / (i + 1)));
    }
    return { counts: m, prop };
  }

  function nonresponderReduction(p1, p2, K) {
    if (Math.abs(p1 - p2) < 1e-12) return 0;
    const a = Math.sqrt(p1) * (1 - p1) + Math.sqrt(p2) * (1 - p2);
    const den = (p1 * (1 - p1) + K * p2 * (1 - p2)) * (K * (1 - p1) + 1 - p2);
    return 1 - K * a * a / den;
  }

  function equalSim(n, pA, pB, seed) {
    const rng = mulberry32(seed == null ? 20260102 : seed);
    let na = 0, nb = 0, fails = 0;
    const propB = [], cumFail = [];
    for (let i = 0; i < n; i++) {
      const toB = rng() < 0.5;
      const p = toB ? pB : pA;
      if (toB) nb++; else na++;
      if (rng() >= p) fails++;
      propB.push(nb / (na + nb));
      cumFail.push(fails);
    }
    return { propB, cumFail, na, nb, fails };
  }

  // 第 9 章：联合试验
  function loeweIndex(dA, DA, dB, DB) {
    const tau = dA / DA + dB / DB;
    const cls = tau < 1 ? "synergy" : tau > 1 ? "antagonism" : "additivity";
    return { tau, cls, rho: DA / DB };
  }

  function claytonJoint(p, q, alpha, beta, gamma) {
    const u = Math.pow(p, alpha), v = Math.pow(q, beta);
    if (gamma < 1e-8) return 1 - (1 - u) * (1 - v);
    const s = Math.pow(1 - u, -gamma) + Math.pow(1 - v, -gamma) - 1;
    return 1 - Math.pow(s, -1 / gamma);
  }

  function gumbelBivariate(p, q, alpha, beta, gamma) {
    const a = Math.pow(p, alpha), b = Math.pow(q, beta);
    const delta = (Math.exp(gamma) - 1) / (Math.exp(gamma) + 1);
    const base = (x, y) =>
      Math.pow(a, x) * Math.pow(1 - a, 1 - x) *
      Math.pow(b, y) * Math.pow(1 - b, 1 - y);
    const inter = a * (1 - a) * b * (1 - b) * delta;
    const p11 = base(1, 1) + inter;
    const p10 = base(1, 0) - inter;
    const p01 = base(0, 1) - inter;
    const p00 = base(0, 0) + inter;
    return { p11, p10, p01, p00, any: 1 - p00 };
  }

  function sequentialSizes(J, K, jMid) {
    const full = J * K;
    const middle = J;
    const low = J - jMid + 1;
    const high = jMid;
    return { full, middle, low, high, total: middle + low + high,
      saved: full - (middle + low + high) };
  }

  // ---- 第 10 章：靶向治疗设计 ----
  // 2×2 应答率表：行是标准/靶向，列是标志物阴性/阳性
  function markerEffects(stdNeg, stdPos, trtNeg, trtPos) {
    const prog = stdPos - stdNeg;
    const pred = (trtPos - stdPos) - (trtNeg - stdNeg);
    return { prog, pred };
  }

  // 基于标志物策略：q 为非标志物组接受靶向治疗的比例
  function markerStrategy(prev, s, tpos, tneg, q) {
    const markerArm = prev * tpos + (1 - prev) * s;
    const nonMarker = s;
    const modified = q * (prev * tpos + (1 - prev) * tneg) + (1 - q) * s;
    return {
      markerArm, nonMarker, modified,
      diff: markerArm - nonMarker,
      modDiff: modified - nonMarker,
      dilution: markerArm === nonMarker ? null : (modified - nonMarker) / (markerArm - nonMarker),
    };
  }

  // X ~ Uniform(0,1)，敏感组 X > c；亚组 HR 为 hrSub
  function thresholdOverallHR(c, hrSub) {
    return c + (1 - c) * hrSub;
  }

  function adaptiveThresholdStat(r0, rmax, offset) {
    const d = offset === undefined ? 2.2 : offset;
    return Math.max(r0 + d, rmax);
  }

  function permPvalue(obs, perm) {
    let ge = 0;
    for (let i = 0; i < perm.length; i++) if (perm[i] >= obs) ge++;
    return (1 + ge) / (1 + perm.length);
  }

  function rddSplit(n, pResp, pProg) {
    const nResp = n * pResp;
    const nProg = n * pProg;
    const nRand = n - nResp - nProg;
    return { nResp, nProg, nRand, randFrac: nRand / n };
  }

  global.Clinical = {
    // 数值层
    lgamma, lbeta, pnorm, qnorm, dnorm, pbeta, qbeta, dbeta,
    dbinom, pbinom, qbinom, fmt, pct,
    // 随机数
    mulberry32, rnorm, rgamma, rbeta, rbinom,
    // 图表
    Chart, niceTicks,
    // 贝叶斯基础量
    betaPosterior, betaPredictive, betaPredictiveAtLeast,
    betaDiffProb, betaBinomPmf, normalPosterior,
    gsCross, gsCritical, gsDrift, gsDesign,
    rpwSim, equalSim,
    shuffle, simpleAlloc, blockAlloc, minimizationAlloc, bcdSim, dropLoserSim,
    neymanBinary, optimalBinary, neymanContinuous, optimalContinuous,
    neymanSurvival, optimalSurvival, probGreater, betaMoments,
    fixedRefProbs, fixedFirstProbs, movingRefProbs, bayesARSim, nonresponderReduction,
    loeweIndex, claytonJoint, gumbelBivariate, sequentialSizes,
    markerEffects, markerStrategy, thresholdOverallHR, adaptiveThresholdStat,
    permPvalue, rddSplit,
  };
})(typeof window !== "undefined" ? window : globalThis);
