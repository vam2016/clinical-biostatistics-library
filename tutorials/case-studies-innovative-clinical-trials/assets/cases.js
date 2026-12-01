/* ============================================================
   Broglio & Yu (eds.), Case Studies in Innovative Clinical Trials
   (Chapman & Hall/CRC, 2024) — 浏览器内计算与制图库
   ------------------------------------------------------------
   导出 window.Cases。本文件只放两类东西：
     1. 通用数值层与轻量 SVG 图表（各讲的交互图共用）；
     2. 全书 16 章的页码、主线与单元划分（00 讲的地图与换算器用）。
   各章专属的模型（预测概率、获胜优势、BOIN 边界、借用权重等）
   在写该讲时再追加，不在这里预先堆砌。
   ============================================================ */
(function (global) {
  "use strict";

  var OFFSET = 11;          // PDF 物理页 = 印刷页 + 11
  var BODY_END = 282;       // 正文末页（印刷）
  var PRINTED_END = 292;    // 索引末页（印刷）

  /* 四条主线 + 总览。与工作计划第 3.7 节一致。 */
  var THREADS = {
    overview: { label: "总览", short: "总览", color: "var(--ink-3)" },
    bayes:    { label: "贝叶斯自适应与主方案", short: "贝叶斯自适应", color: "var(--series-1)" },
    endpoint: { label: "终点与分析方法", short: "终点与方法", color: "var(--series-2)" },
    data:     { label: "RWD/RWE、数字工具与 AI/ML", short: "数据与 AI", color: "var(--series-3)" },
    early:    { label: "早期剂量、安全与运营", short: "早期与运营", color: "var(--series-4)" },
  };

  /* 印刷页范围已用 PDF 逐章首核实（2026-11-08）。
     units 只给在第 N 讲内需要拆分的长章；页边界来自译本小节页标换算，
     用于学习规划，不作为原书章节页码的独立证据。 */
  var CHAPTERS = [
    { num: 1,  title: "复杂创新试验研究进展综述", short: "创新试验综述", start: 1,   end: 18,  thread: "overview",
      units: [{ label: "1.1–1.5", start: 1, end: 18 }] },
    { num: 2,  title: "ANBL1531：COG 运用贝叶斯方法的经验", short: "ANBL1531", start: 19,  end: 27,  thread: "bayes" },
    { num: 3,  title: "让慢性病管理的行为干预试验做到 SMART", short: "SMART", start: 28,  end: 44,  thread: "early" },
    { num: 4,  title: "TULIP 2 主要终点的适应性调整", short: "TULIP 2", start: 45,  end: 55,  thread: "bayes" },
    { num: 5,  title: "非盲样本量重新估计：一项案例研究", short: "非盲 SSR", start: 56,  end: 67,  thread: "endpoint" },
    { num: 6,  title: "确证性 Ⅲ 期试验的样本量重新估计", short: "两治疗 SSR", start: 68,  end: 94,  thread: "endpoint",
      units: [{ label: "6.1–6.4 正文", start: 68, end: 86 }, { label: "6.5 附录", start: 87, end: 92 }] },
    { num: 7,  title: "COVID-19 中的层级复合终点：DARE-19", short: "DARE-19", start: 95,  end: 148, thread: "endpoint",
      units: [{ label: "7.1 层级复合终点", start: 96, end: 107 }, { label: "7.2 DARE-19", start: 108, end: 115 }, { label: "附录 A 获胜优势", start: 116, end: 144 }] },
    { num: 8,  title: "深度学习构造统计量及其在自适应设计中的应用", short: "深度学习", start: 149, end: 155, thread: "data" },
    { num: 9,  title: "借助 BART 扩展纳入历史数据预测 Ⅲ 期结果", short: "BART", start: 156, end: 172, thread: "data" },
    { num: 10, title: "释放临床试验中数字工具的力量", short: "数字工具", start: 173, end: 190, thread: "data" },
    { num: 11, title: "临床开发中替代终点的使用", short: "替代终点", start: 191, end: 204, thread: "endpoint" },
    { num: 12, title: "利用真实世界证据的先进临床试验设计", short: "RWE 设计", start: 205, end: 220, thread: "data" },
    { num: 13, title: "统计安全性监测案例研究", short: "安全监测", start: 221, end: 236, thread: "early" },
    { num: 14, title: "贝叶斯动态借用信息与监管考量", short: "动态借用", start: 237, end: 247, thread: "bayes" },
    { num: 15, title: "贝叶斯最优区间设计（BOIN）", short: "BOIN", start: 248, end: 273, thread: "early",
      units: [{ label: "15.1–15.2 方法与理论", start: 248, end: 259 }, { label: "15.3–15.5 示例与讨论", start: 260, end: 272 }] },
    { num: 16, title: "创新临床试验设计中的项目管理", short: "项目管理", start: 274, end: 282, thread: "early" },
  ];

  var INDEX_RANGE = { start: 283, end: 292 };

  /* ============================================================
     1. 通用数值与格式
     ============================================================ */

  function fmt(v, d) {
    if (d === undefined) d = 2;
    if (!isFinite(v)) return "—";
    return v.toFixed(d);
  }

  function clamp(v, lo, hi) { return Math.max(lo, Math.min(hi, v)); }

  function niceTicks(min, max, count) {
    if (!isFinite(min) || !isFinite(max) || min === max) return [min];
    var span = max - min;
    var raw = span / Math.max(1, count);
    var mag = Math.pow(10, Math.floor(Math.log10(raw)));
    var norm = raw / mag;
    var step;
    if (norm <= 1) step = 1; else if (norm <= 2) step = 2;
    else if (norm <= 2.5) step = 2.5; else if (norm <= 5) step = 5; else step = 10;
    step *= mag;
    var out = [];
    var start = Math.ceil(min / step) * step;
    for (var v = start; v <= max + 1e-9; v += step) out.push(Math.abs(v) < 1e-12 ? 0 : v);
    return out;
  }

  /* ============================================================
     2. 轻量 SVG 图表（与各讲的交互图共用）
     ============================================================ */

  var NS = "http://www.w3.org/2000/svg";

  function el(tag, attrs, parent) {
    var e = document.createElementNS(NS, tag);
    attrs = attrs || {};
    for (var k in attrs) {
      if (k === "text") e.textContent = attrs[k];
      else e.setAttribute(k, attrs[k]);
    }
    if (parent) parent.appendChild(e);
    return e;
  }

  class Chart {
    constructor(host, opts) {
      this.host = host;
      this.opts = Object.assign({
        height: 300, margin: { top: 16, right: 20, bottom: 44, left: 56 },
        xLabel: "", yLabel: "", xType: "linear",
        yDomain: null, xDomain: null, yTicks: 5, xTicks: 6,
        yFormat: function (v) { return fmt(v, v >= 10 ? 0 : 2); },
        xFormat: function (v) { return fmt(v, v >= 10 ? 0 : 1); },
      }, opts || {});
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
      var o = this.opts;
      var x0 = o.xDomain ? o.xDomain[0] : Math.min.apply(null, dataX);
      var x1 = o.xDomain ? o.xDomain[1] : Math.max.apply(null, dataX);
      if (!o.xDomain) x0 = Math.min(0, x0);
      if (x0 === x1) x1 = x0 + 1;
      var y0 = o.yDomain ? o.yDomain[0] : Math.min.apply(null, dataY);
      var y1 = o.yDomain ? o.yDomain[1] : Math.max.apply(null, dataY);
      if (!o.yDomain) y1 = y1 + (y1 - y0) * 0.06;
      if (y0 === y1) y1 = y0 + 1;
      this.x0 = x0; this.x1 = x1; this.y0 = y0; this.y1 = y1;
      this.x = function (v) { return this.m.left + ((v - x0) / (x1 - x0)) * (this.W - this.m.left - this.m.right); }.bind(this);
      this.y = function (v) { return this.H - this.m.bottom - ((v - y0) / (y1 - y0)) * (this.H - this.m.top - this.m.bottom); }.bind(this);
      this.xInv = function (px) { return x0 + ((px - this.m.left) / (this.W - this.m.left - this.m.right)) * (x1 - x0); }.bind(this);
      this.yInv = function (py) { return y0 + ((this.H - this.m.bottom - py) / (this.H - this.m.top - this.m.bottom)) * (y1 - y0); }.bind(this);
      return this;
    }

    axes() {
      var o = this.opts;
      var g = el("g", {}, this.svg);
      var yTicks = o.yTickValues || niceTicks(this.y0, this.y1, o.yTicks);
      for (var i = 0; i < yTicks.length; i++) {
        var v = yTicks[i];
        if (o.yGrid !== false) el("line", { class: "grid-line", x1: this.m.left, x2: this.W - this.m.right, y1: this.y(v), y2: this.y(v) }, g);
        el("text", { x: this.m.left - 9, y: this.y(v) + 4, "text-anchor": "end", text: o.yFormat(v) }, g);
      }
      var xTicks = o.xTickValues || niceTicks(this.x0, this.x1, o.xTicks);
      for (var j = 0; j < xTicks.length; j++) {
        el("text", { x: this.x(xTicks[j]), y: this.H - this.m.bottom + 19, "text-anchor": "middle", text: o.xFormat(xTicks[j]) }, g);
      }
      el("line", { class: "axis-line", x1: this.m.left, x2: this.W - this.m.right, y1: this.H - this.m.bottom, y2: this.H - this.m.bottom }, g);
      el("line", { class: "axis-line", x1: this.m.left, x2: this.m.left, y1: this.m.top, y2: this.H - this.m.bottom }, g);
      if (o.xLabel) el("text", { class: "axis-title", x: (this.m.left + this.W - this.m.right) / 2, y: this.H - 8, "text-anchor": "middle", text: o.xLabel }, g);
      if (o.yLabel) {
        var t = el("text", { class: "axis-title", x: 0, y: 0, "text-anchor": "middle", text: o.yLabel }, g);
        t.setAttribute("transform", "translate(24," + ((this.m.top + this.H - this.m.bottom) / 2) + ") rotate(-90)");
      }
      this.plotG = el("g", {}, this.svg);
      return this;
    }

    line(points, opts) {
      opts = opts || {};
      if (!points.length) return this;
      var d = points.map(function (p, i) { return (i ? "L" : "M") + " " + this.x(p[0]) + " " + this.y(p[1]); }.bind(this)).join(" ");
      el("path", {
        d: d, fill: "none", stroke: opts.color || "var(--series-1)", "stroke-width": opts.width || 2,
        "stroke-linejoin": "round", "stroke-linecap": "round",
        "stroke-dasharray": opts.dash || "none", opacity: opts.opacity === undefined ? 1 : opts.opacity,
      }, this.plotG);
      return this;
    }

    area(points, opts) {
      opts = opts || {};
      if (!points.length) return this;
      var b = opts.baseline === undefined || opts.baseline === null ? this.y0 : opts.baseline;
      var d = "M " + this.x(points[0][0]) + " " + this.y(b);
      for (var i = 0; i < points.length; i++) d += " L " + this.x(points[i][0]) + " " + this.y(points[i][1]);
      d += " L " + this.x(points[points.length - 1][0]) + " " + this.y(b) + " Z";
      el("path", { d: d, fill: opts.color || "var(--series-1)", opacity: opts.opacity === undefined ? 0.1 : opts.opacity, stroke: "none" }, this.plotG);
      return this;
    }

    dots(points, opts) {
      opts = opts || {};
      for (var i = 0; i < points.length; i++) {
        var p = points[i];
        if (opts.ring !== false) el("circle", { cx: this.x(p[0]), cy: this.y(p[1]), r: (opts.r || 4.5) + 2, fill: "var(--surface-1)" }, this.plotG);
        el("circle", { cx: this.x(p[0]), cy: this.y(p[1]), r: opts.r || 4.5, fill: opts.color || "var(--series-1)" }, this.plotG);
      }
      return this;
    }

    hline(y, opts) {
      opts = opts || {};
      el("line", {
        x1: this.m.left, x2: this.W - this.m.right, y1: this.y(y), y2: this.y(y),
        stroke: opts.color || "var(--line-strong)", "stroke-width": 1, "stroke-dasharray": opts.dash || "4 4",
      }, this.plotG);
      if (opts.label) el("text", { x: this.W - this.m.right - 4, y: this.y(y) - 6, "text-anchor": "end", text: opts.label, class: "data-label" }, this.plotG);
      return this;
    }

    vline(x, opts) {
      opts = opts || {};
      el("line", {
        x1: this.x(x), x2: this.x(x), y1: this.m.top, y2: this.H - this.m.bottom,
        stroke: opts.color || "var(--line-strong)", "stroke-width": 1, "stroke-dasharray": opts.dash || "4 4",
      }, this.plotG);
      if (opts.label) el("text", { x: this.x(x) + 5, y: this.m.top + 12, text: opts.label, class: "data-label" }, this.plotG);
      return this;
    }

    rect(x, y, w, h, opts) {
      opts = opts || {};
      var x0 = this.x(x), y0 = this.y(y + h);
      var ww = Math.max(0, this.x(x + w) - x0), hh = Math.max(0, this.y(y) - y0);
      el("rect", {
        x: x0, y: y0, width: ww, height: hh, rx: opts.radius || 0,
        fill: opts.color || "var(--series-1)", opacity: opts.opacity === undefined ? 1 : opts.opacity,
        stroke: opts.stroke || "none", "stroke-width": opts.strokeWidth || 0,
      }, this.plotG);
      return this;
    }

    /* 像素坐标文本，用于分类轴或图例 */
    text(px, py, str, opts) {
      opts = opts || {};
      el("text", {
        x: px, y: py, text: str,
        "text-anchor": opts.anchor || "start",
        "dominant-baseline": opts.baseline || "middle",
        fill: opts.color || "var(--ink-2)",
        "font-size": opts.size || 12,
        "font-weight": opts.weight || 400,
        opacity: opts.opacity === undefined ? 1 : opts.opacity,
        "font-family": opts.mono ? "ui-monospace, SFMono-Regular, Menlo, monospace" : undefined,
      }, this.plotG);
      return this;
    }
  }

  /* ============================================================
     3. 章节定位
     ============================================================ */

  function chapterAt(page) {
    page = +page;
    if (page >= 1 && page <= BODY_END) {
      for (var i = 0; i < CHAPTERS.length; i++) {
        var c = CHAPTERS[i];
        if (page >= c.start && page <= c.end) {
          return { kind: "chapter", chapter: c, pageInChapter: page - c.start + 1, pages: c.end - c.start + 1 };
        }
      }
    }
    if (page >= INDEX_RANGE.start && page <= INDEX_RANGE.end) {
      return { kind: "index", pageInChapter: page - INDEX_RANGE.start + 1, pages: INDEX_RANGE.end - INDEX_RANGE.start + 1 };
    }
    return null;
  }

  function threadLabel(key) { return THREADS[key] ? THREADS[key].label : key; }
  function threadColor(key) { return THREADS[key] ? THREADS[key].color : "var(--series-1)"; }

  global.Cases = {
    OFFSET: OFFSET,
    BODY_END: BODY_END,
    PRINTED_END: PRINTED_END,
    THREADS: THREADS,
    CHAPTERS: CHAPTERS,
    INDEX_RANGE: INDEX_RANGE,
    fmt: fmt,
    clamp: clamp,
    niceTicks: niceTicks,
    el: el,
    Chart: Chart,
    chapterAt: chapterAt,
    threadLabel: threadLabel,
    threadColor: threadColor,
  };
})(window);
