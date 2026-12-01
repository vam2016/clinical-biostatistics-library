/* ============================================================
   Shein-Chung Chow, Innovative Statistics in Regulatory Science
   (CRC Press / Taylor & Francis, 2020) — 浏览器内计算与制图库
   ------------------------------------------------------------
   导出 window.RegStats。本文件只放两类东西：
     1. 通用数值层与轻量 SVG 图表（各讲的交互图共用）；
     2. 全书 18 章的页码、四条线索与译本文件映射（00 讲的地图与换算器用）。
   各章专属的计算（TOST、非劣效界值、样本量、缺失/多重性程序、
   一致性/外推、特殊产品评估等）在写该讲时再追加，不在这里预先堆砌。
   ============================================================ */
(function (global) {
  "use strict";

  var OFFSET = 23;          // PDF 物理页 = 印刷页 + 23
  var BODY_END = 482;       // 正文末页（印刷）
  var BIB_START = 483;      // 参考文献首页（印刷）
  var BIB_END = 516;        // 参考文献末页（印刷；516 为空白页）
  var INDEX_START = 517;    // 索引首页（印刷）
  var INDEX_END = 530;      // 索引末页（印刷）
  var PDF_END = 553;        // PDF 末页

  /* 四条线索。与工作计划第 3.8 节的阅读建议一致；这是教学编排，不是原书分部。 */
  var PARTS = {
    base:    { label: "监管统计的概念底座", short: "概念底座", color: "var(--series-1)" },
    quality: { label: "证据质量",           short: "证据质量", color: "var(--series-2)" },
    product: { label: "产品与设计专题",     short: "产品设计", color: "var(--series-3)" },
    frontier:{ label: "前沿与特殊人群",     short: "前沿人群", color: "var(--series-4)" },
  };

  /* 印刷页范围已用 PDF 逐章首与页脚核实（2026-11-15）。
     blankEnd：章末空白页（印刷页号），计入章范围但没有正文。
     appendix：随章 Appendix 的印刷页范围（不单独成讲）。
     figures / tables：译本正文中 <figure> 与 <table> 的计数；
     每个 <figure> 含 1 个 <img>，所以「图/图片元素」按元素计会把图数翻倍。 */
  var CHAPTERS = [
    { num: 1,  title: "导论",                        short: "导论",       start: 1,   end: 46,  part: "base",     translation: "chapter08.html", figures: 15, tables: 9,  blankEnd: 46 },
    { num: 2,  title: "证据总体",                    short: "证据总体",   start: 47,  end: 64,  part: "base",     translation: "chapter09.html", figures: 6,  tables: 3,  blankEnd: 64 },
    { num: 3,  title: "假设检验与置信区间",          short: "假设与区间", start: 65,  end: 92,  part: "base",     translation: "chapter10.html", figures: 14, tables: 12, appendix: [91, 92] },
    { num: 4,  title: "终点选择",                    short: "终点选择",   start: 93,  end: 122, part: "base",     translation: "chapter11.html", figures: 14, tables: 13 },
    { num: 5,  title: "非劣效性/等效性界值",         short: "NI/EQ 界值", start: 123, end: 152, part: "base",     translation: "chapter12.html", figures: 28, tables: 4 },
    { num: 6,  title: "缺失数据",                    short: "缺失数据",   start: 153, end: 178, part: "quality",  translation: "chapter13.html", figures: 2,  tables: 1,  blankEnd: 178 },
    { num: 7,  title: "多重性",                      short: "多重性",     start: 179, end: 194, part: "quality",  translation: "chapter14.html", figures: 3,  tables: 2,  blankEnd: 194 },
    { num: 8,  title: "样本量",                      short: "样本量",     start: 195, end: 218, part: "quality",  translation: "chapter15.html", figures: 2,  tables: 1 },
    { num: 9,  title: "可重复性研究",                short: "可重复性",   start: 219, end: 240, part: "quality",  translation: "chapter16.html", figures: 5,  tables: 5 },
    { num: 10, title: "外推",                        short: "外推",       start: 241, end: 262, part: "quality",  translation: "chapter17.html", figures: 2,  tables: 2,  appendix: [260, 262] },
    { num: 11, title: "一致性评价",                  short: "一致性评价", start: 263, end: 292, part: "quality",  translation: "chapter18.html", figures: 20, tables: 18, blankEnd: 292 },
    { num: 12, title: "多组分药物——中医药开发",     short: "TCM",        start: 293, end: 340, part: "product",  translation: "chapter19.html", figures: 7,  tables: 7 },
    { num: 13, title: "自适应试验设计",              short: "自适应设计", start: 341, end: 366, part: "product",  translation: "chapter20.html", figures: 7,  tables: 1,  blankEnd: 366 },
    { num: 14, title: "剂量选择标准",                short: "剂量选择",   start: 367, end: 386, part: "product",  translation: "chapter21.html", figures: 9,  tables: 9 },
    { num: 15, title: "仿制药与生物类似药",          short: "仿制药/生物类似药", start: 387, end: 410, part: "product", translation: "chapter22.html", figures: 4, tables: 1, blankEnd: 410 },
    { num: 16, title: "精准医学",                    short: "精准医学",   start: 411, end: 432, part: "frontier", translation: "chapter23.html", figures: 9,  tables: 4,  blankEnd: 432 },
    { num: 17, title: "大数据分析",                  short: "大数据",     start: 433, end: 456, part: "frontier", translation: "chapter24.html", figures: 6,  tables: 4 },
    { num: 18, title: "罕见病药物开发",              short: "罕见病",     start: 457, end: 482, part: "frontier", translation: "chapter25.html", figures: 9,  tables: 8 },
  ];

  /* 前置材料：PDF 物理页，无印刷页码（或只有小写罗马数字）。 */
  var FRONT_MATTER = [
    { start: 1,  end: 1,  label: "封面" },
    { start: 2,  end: 2,  label: "半扉页" },
    { start: 3,  end: 3,  label: "丛书信息（Chapman & Hall/CRC Biostatistics Series）" },
    { start: 4,  end: 4,  label: "扉页" },
    { start: 5,  end: 5,  label: "版权页（© 2020；ISBN 978-0-3672-2476-9）" },
    { start: 6,  end: 16, label: "目录（印刷 v–xv）" },
    { start: 17, end: 17, label: "空白页" },
    { start: 18, end: 20, label: "前言（印刷 xvii–xix）" },
    { start: 21, end: 21, label: "空白页" },
    { start: 22, end: 22, label: "作者页（印刷 xxi）" },
    { start: 23, end: 23, label: "空白页" },
  ];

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
        el("text", { class: "axis-tick", x: this.m.left - 9, y: this.y(v) + 4, "text-anchor": "end", text: o.yFormat(v) }, g);
      }
      var xTicks = o.xTickValues || niceTicks(this.x0, this.x1, o.xTicks);
      for (var j = 0; j < xTicks.length; j++) {
        el("text", { class: "axis-tick", x: this.x(xTicks[j]), y: this.H - this.m.bottom + 19, "text-anchor": "middle", text: o.xFormat(xTicks[j]) }, g);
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
      var attrs = {
        x: px, y: py, text: str,
        "text-anchor": opts.anchor || "start",
        "dominant-baseline": opts.baseline || "middle",
        fill: opts.color || "var(--ink-2)",
        "font-size": opts.size || 12,
        "font-weight": opts.weight || 400,
        opacity: opts.opacity === undefined ? 1 : opts.opacity,
        "font-family": opts.mono ? "ui-monospace, SFMono-Regular, Menlo, monospace" : undefined,
      };
      /* 内联 style 的优先级高于 .chart text 的 CSS fill，否则颜色选项会被覆盖 */
      if (opts.color) attrs.style = "fill:" + opts.color;
      el("text", attrs, this.plotG);
      return this;
    }
  }

  /* ============================================================
     3. 章节定位与页码换算
     ============================================================ */

  function chapterAt(page) {
    page = +page;
    if (page >= 1 && page <= BODY_END) {
      for (var i = 0; i < CHAPTERS.length; i++) {
        var c = CHAPTERS[i];
        if (page >= c.start && page <= c.end) {
          return {
            kind: "chapter", chapter: c,
            pageInChapter: page - c.start + 1,
            pages: c.end - c.start + 1,
            blank: c.blankEnd === page,
            appendix: c.appendix && page >= c.appendix[0] && page <= c.appendix[1],
          };
        }
      }
    }
    if (page >= BIB_START && page <= BIB_END) {
      return { kind: "bibliography", pageInChapter: page - BIB_START + 1, pages: BIB_END - BIB_START + 1, blank: page === BIB_END };
    }
    if (page >= INDEX_START && page <= INDEX_END) {
      return { kind: "index", pageInChapter: page - INDEX_START + 1, pages: INDEX_END - INDEX_START + 1 };
    }
    return null;
  }

  function frontMatterAt(pdfPage) {
    pdfPage = +pdfPage;
    for (var i = 0; i < FRONT_MATTER.length; i++) {
      var f = FRONT_MATTER[i];
      if (pdfPage >= f.start && pdfPage <= f.end) return f;
    }
    return null;
  }

  function partLabel(key) { return PARTS[key] ? PARTS[key].label : key; }
  function partColor(key) { return PARTS[key] ? PARTS[key].color : "var(--series-1)"; }

  function printedAt(pdfPage) { return +pdfPage - OFFSET; }
  function pdfAt(printedPage) { return +printedPage + OFFSET; }

  global.RegStats = {
    OFFSET: OFFSET,
    BODY_END: BODY_END,
    BIB_START: BIB_START,
    BIB_END: BIB_END,
    INDEX_START: INDEX_START,
    INDEX_END: INDEX_END,
    PDF_END: PDF_END,
    PARTS: PARTS,
    CHAPTERS: CHAPTERS,
    FRONT_MATTER: FRONT_MATTER,
    fmt: fmt,
    clamp: clamp,
    niceTicks: niceTicks,
    el: el,
    Chart: Chart,
    chapterAt: chapterAt,
    frontMatterAt: frontMatterAt,
    partLabel: partLabel,
    partColor: partColor,
    printedAt: printedAt,
    pdfAt: pdfAt,
  };
})(window);
