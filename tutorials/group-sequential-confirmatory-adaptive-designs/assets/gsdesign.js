/* ============================================================
   Wassmer & Brannath, Group Sequential and Confirmatory Adaptive
   Designs in Clinical Trials (Springer, 2e, 2025)
   — 浏览器内计算与制图库
   ------------------------------------------------------------
   导出 window.GSDesign。本文件只放两类东西：
     1. 通用数值层与轻量 SVG 图表（各讲交互图共用）；
     2. 全书 12 章、三部分、26 个译本文件与 EPUB 章起点的映射。
   各章专属计算（递归积分、α 消耗、组合检验、条件功效等）
   在写该讲时再追加，不在这里预先堆砌。
   ============================================================ */
(function (global) {
  "use strict";

  /* 三部分。原书分部；页码为 EPUB 目录所载章起点（印刷页），
     不是 PDF 页，也没有用 PDF 复核。 */
  var PARTS = {
    start:  { label: "开始",                               short: "开始",       color: "var(--ink-3)" },
    seq:    { label: "第一部分　成组序贯设计",             short: "成组序贯",   color: "var(--series-1)" },
    single: { label: "第二部分　单一假设的确证性自适应设计", short: "单假设自适应", color: "var(--series-2)" },
    multi:  { label: "第三部分　多重假设下的自适应设计",     short: "多重自适应", color: "var(--series-3)" },
    back:   { label: "附录与后置材料",                     short: "附录/后置",  color: "var(--ink-3)" },
  };

  /* 12 章。start = EPUB 目录（Contents）明示的章起点印刷页；
     目录没有逐章给出章末页，所以本教程只引用章起点，不声称精确页数。
     sections = 该章一级小节数（据 EPUB 导航，即 1.1、1.2 … 的个数）；
     figures / tables = EPUB 的 List of Figures / List of Tables 里属于该章的条数。 */
  var CHAPTERS = [
    { num: 1,  title: "重复显著性检验",                       short: "重复显著性", start: 3,   part: "seq",    translation: "chapter10.html", sections: 4, figures: 4,  tables: 1 },
    { num: 2,  title: "各阶段规模相同的程序",                 short: "等规模阶段", start: 27,  part: "seq",    translation: "chapter11.html", sections: 5, figures: 7,  tables: 15 },
    { num: 3,  title: "各阶段规模不同的设计",                 short: "不等规模",   start: 79,  part: "seq",    translation: "chapter12.html", sections: 5, figures: 3,  tables: 8 },
    { num: 4,  title: "置信区间、p 值与点估计",               short: "区间与估计", start: 115, part: "seq",    translation: "chapter13.html", sections: 3, figures: 3,  tables: 0 },
    { num: 5,  title: "应用",                                 short: "应用",       start: 137, part: "seq",    translation: "chapter14.html", sections: 4, figures: 1,  tables: 6 },
    { num: 6,  title: "自适应成组序贯检验",                   short: "自适应检验", start: 193, part: "single", translation: "chapter16.html", sections: 5, figures: 10, tables: 4 },
    { num: 7,  title: "自适应设计的决策工具",                 short: "决策工具",   start: 237, part: "single", translation: "chapter17.html", sections: 5, figures: 4,  tables: 0 },
    { num: 8,  title: "最优自适应设计",                       short: "最优设计",   start: 261, part: "single", translation: "chapter18.html", sections: 4, figures: 2,  tables: 2 },
    { num: 9,  title: "两阶段自适应设计的估计与 p 值",        short: "估计与 p 值", start: 277, part: "single", translation: "chapter19.html", sections: 4, figures: 4,  tables: 0 },
    { num: 10, title: "生存数据下的自适应设计",               short: "生存数据",   start: 313, part: "single", translation: "chapter20.html", sections: 4, figures: 0,  tables: 0 },
    { num: 11, title: "自适应设计中的多重检验",               short: "多重检验",   start: 327, part: "multi",  translation: "chapter22.html", sections: 3, figures: 4,  tables: 1 },
    { num: 12, title: "应用与案例研究",                       short: "案例研究",   start: 335, part: "multi",  translation: "chapter23.html", sections: 4, figures: 6,  tables: 3 },
  ];

  /* 章起点之后的下一个结构起点，用于把「条长」画成到下一章开始之前。
     第 5 章之后是第二部分分隔页（第 6 章起点 193）；第 12 章之后是附录 377。
     这些条长是「起点之差」，含章间分隔页，不能当精确章长。 */
  var NEXT_START = {
    1: 27, 2: 79, 3: 115, 4: 137, 5: 193,
    6: 237, 7: 261, 8: 277, 9: 313, 10: 327, 11: 335, 12: 377,
  };

  var APPENDIX = { start: 377, next: 383 };
  var REFERENCES = { start: 383, next: 405 };
  var INDEX = { start: 405, next: null };

  /* 26 个译本文件的实际内容。HTML 编号不是章号；这是全书最容易错的地方。 */
  var TRANSLATION = [
    { file: "chapter01.html", kind: "front",    label: "封面",                 printed: null, lecture: null, note: "只有封面图，无正文块" },
    { file: "chapter02.html", kind: "front",    label: "丛书页",               printed: null, lecture: null, note: "Springer Series in Pharmaceutical Statistics 丛书信息" },
    { file: "chapter03.html", kind: "front",    label: "扉页与版权页",         printed: null, lecture: null, note: "含 ISBN、DOI、© 2016, 2025" },
    { file: "chapter04.html", kind: "front",    label: "第二版前言",           printed: null, lecture: null, note: "说明第 2 版的增补与 rpact" },
    { file: "chapter05.html", kind: "front",    label: "第一版前言",           printed: null, lecture: null, note: "说明全书三部分与排除主题" },
    { file: "chapter06.html", kind: "front",    label: "目录",                 printed: null, lecture: null, note: "章起点与全书小节结构" },
    { file: "chapter07.html", kind: "front",    label: "图目录",               printed: null, lecture: null, note: "List of Figures" },
    { file: "chapter08.html", kind: "front",    label: "表目录",               printed: null, lecture: null, note: "List of Tables" },
    { file: "chapter09.html", kind: "part",     label: "第一部分 分隔页",       printed: null, lecture: null, note: "Part I: Group Sequential Designs；EPUB 目录未给分隔页页码" },
    { file: "chapter10.html", kind: "chapter",  label: "第 1 章　重复显著性检验", printed: 3,  lecture: "01", note: "重复显著性检验与递归积分" },
    { file: "chapter11.html", kind: "chapter",  label: "第 2 章　各阶段规模相同的程序", printed: 27, lecture: "02", note: "Pocock、O'Brien–Fleming、Wang–Tsiatis 等" },
    { file: "chapter12.html", kind: "chapter",  label: "第 3 章　各阶段规模不同的设计", printed: 79, lecture: "03", note: "α 消耗、β 消耗、延迟应答" },
    { file: "chapter13.html", kind: "chapter",  label: "第 4 章　置信区间、p 值与点估计", printed: 115, lecture: "04", note: "样本空间排序、重复置信区间、点估计" },
    { file: "chapter14.html", kind: "chapter",  label: "第 5 章　应用",            printed: 137, lecture: "05", note: "正态、二分类、生存与计数数据" },
    { file: "chapter15.html", kind: "part",     label: "第二部分 分隔页",       printed: null, lecture: null, note: "Part II: Confirmatory Adaptive Designs with a Single Hypothesis；EPUB 目录未给分隔页页码" },
    { file: "chapter16.html", kind: "chapter",  label: "第 6 章　自适应成组序贯检验", printed: 193, lecture: "06", note: "组合检验、条件错误函数、CRP" },
    { file: "chapter17.html", kind: "chapter",  label: "第 7 章　自适应设计的决策工具", printed: 237, lecture: "07", note: "条件功效、样本量重估、贝叶斯预测功效" },
    { file: "chapter18.html", kind: "chapter",  label: "第 8 章　最优自适应设计", printed: 261, lecture: "08", note: "条件功效控制下的最优条件错误函数" },
    { file: "chapter19.html", kind: "chapter",  label: "第 9 章　两阶段自适应设计的估计与 p 值", printed: 277, lecture: "09", note: "整体 p 值、自适应置信区间、点估计" },
    { file: "chapter20.html", kind: "chapter",  label: "第 10 章　生存数据下的自适应设计", printed: 313, lecture: "10", note: "对数秩检验组合、信息限制、样本量重估" },
    { file: "chapter21.html", kind: "part",     label: "第三部分 分隔页",       printed: null, lecture: null, note: "Part III: Adaptive Designs with Multiple Hypotheses；EPUB 目录未给分隔页页码" },
    { file: "chapter22.html", kind: "chapter",  label: "第 11 章　自适应设计中的多重检验", printed: 327, lecture: "11", note: "闭合检验与自适应闭合检验" },
    { file: "chapter23.html", kind: "chapter",  label: "第 12 章　应用与案例研究", printed: 335, lecture: "12", note: "自适应治疗选择、富集设计、监管与运营" },
    { file: "chapter24.html", kind: "appendix", label: "附录　自适应设计的软件", printed: 377, lecture: "12", note: "rpact、gsDesign 等软件与包；并入第 12 讲" },
    { file: "chapter25.html", kind: "back",     label: "References",           printed: 383, lecture: null, note: "参考文献，不单独成讲" },
    { file: "chapter26.html", kind: "back",     label: "Index",                printed: 405, lecture: null, note: "索引，不单独成讲；查术语用" },
  ];

  /* 13 讲（00 + 12 章）。第 12 讲含软件附录。 */
  var LECTURES = [
    { num: "00", title: "学习规划与工作流", part: "start", chapter: null },
    { num: "01", title: "重复显著性检验", part: "seq", chapter: 1 },
    { num: "02", title: "各阶段规模相同的程序", part: "seq", chapter: 2 },
    { num: "03", title: "各阶段规模不同的设计", part: "seq", chapter: 3 },
    { num: "04", title: "置信区间、p 值与点估计", part: "seq", chapter: 4 },
    { num: "05", title: "应用", part: "seq", chapter: 5 },
    { num: "06", title: "自适应成组序贯检验", part: "single", chapter: 6 },
    { num: "07", title: "自适应设计的决策工具", part: "single", chapter: 7 },
    { num: "08", title: "最优自适应设计", part: "single", chapter: 8 },
    { num: "09", title: "两阶段自适应设计的估计与 p 值", part: "single", chapter: 9 },
    { num: "10", title: "生存数据下的自适应设计", part: "single", chapter: 10 },
    { num: "11", title: "自适应设计中的多重检验", part: "multi", chapter: 11 },
    { num: "12", title: "应用与案例研究（含软件附录）", part: "multi", chapter: 12 },
  ];

  /* 三条学习路径。数组是讲次编号；00 是所有路径的入口。 */
  var PATHS = {
    full: {
      label: "完整路径",
      lectures: ["00","01","02","03","04","05","06","07","08","09","10","11","12"],
      why: "按原书三部分顺序：先把成组序贯的边界与推断学扎实，再进入单一假设的自适应设计，最后处理多重假设与案例。",
    },
    classic: {
      label: "经典成组序贯",
      lectures: ["00","01","02","03","04","05"],
      why: "只读第一部分：重复显著性、等/不等规模阶段、区间与 p 值、四类数据的应用。适合只想做经典期中分析的人。",
    },
    adaptive: {
      label: "自适应单假设",
      lectures: ["00","01","02","03","04","06","07","08","09","10"],
      why: "保留成组序贯的边界与推断基础，略过第 5 章的应用专题，直接进入组合检验、条件功效、最优设计与自适应估计。",
    },
    multi: {
      label: "多重假设与案例",
      lectures: ["00","01","02","03","06","11","12"],
      why: "最短方法路径：先懂重复检验与组合检验，再学闭合检验与自适应多重性，最后用第 12 章的治疗选择与富集案例落地。",
    },
  };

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

  /* 标准正态分布函数与分位数（Abramowitz–Stegun 7.1.26 / Acklam 近似）。
     精度足以画教学图；讲义里的数值复核以 R 的输出为准。 */
  function pnorm(z) {
    var t = 1 / (1 + 0.2316419 * Math.abs(z));
    var d = 0.3989422804014327 * Math.exp(-z * z / 2);
    var p = d * t * (0.319381530 + t * (-0.356563782 + t * (1.781477937 + t * (-1.821255978 + t * 1.330274429))));
    return z > 0 ? 1 - p : p;
  }

  function qnorm(p) {
    if (p <= 0) return -Infinity;
    if (p >= 1) return Infinity;
    var a = [-3.969683028665376e+01, 2.209460984245205e+02, -2.759285104469687e+02,
             1.383577518672690e+02, -3.066479806614716e+01, 2.506628277459239e+00];
    var b = [-5.447609879822406e+01, 1.615858368580409e+02, -1.556989798598866e+02,
             6.680131188771972e+01, -1.328068155288572e+01];
    var c = [-7.784894002430293e-03, -3.223964580411365e-01, -2.400758277161838e+00,
             -2.549732539343734e+00, 4.374664141464968e+00, 2.938163982698783e+00];
    var d = [7.784695709041462e-03, 3.224671290700398e-01, 2.445134137142996e+00,
             3.754408661907416e+00];
    var plow = 0.02425, phigh = 1 - plow, q, r;
    if (p < plow) {
      q = Math.sqrt(-2 * Math.log(p));
      return (((((c[0] * q + c[1]) * q + c[2]) * q + c[3]) * q + c[4]) * q + c[5]) /
             ((((d[0] * q + d[1]) * q + d[2]) * q + d[3]) * q + 1);
    }
    if (p > phigh) {
      q = Math.sqrt(-2 * Math.log(1 - p));
      return -(((((c[0] * q + c[1]) * q + c[2]) * q + c[3]) * q + c[4]) * q + c[5]) /
              ((((d[0] * q + d[1]) * q + d[2]) * q + d[3]) * q + 1);
    }
    q = p - 0.5; r = q * q;
    return (((((a[0] * r + a[1]) * r + a[2]) * r + a[3]) * r + a[4]) * r + a[5]) * q /
           (((((b[0] * r + b[1]) * r + b[2]) * r + b[3]) * r + b[4]) * r + 1);
  }

  /* ---------- 1b. 第 1 章起用到的正态积分 ---------- */

  function dnorm(x) { return 0.3989422804014327 * Math.exp(-0.5 * x * x); }

  function linspace(a, b, n) {
    var out = new Array(n), h = (b - a) / (n - 1);
    for (var i = 0; i < n; i++) out[i] = a + i * h;
    return out;
  }

  function simpsonWeights(n) {
    var w = new Array(n);
    for (var i = 0; i < n; i++) w[i] = (i === 0 || i === n - 1) ? 1 : (i % 2 ? 4 : 2);
    return w;
  }

  /* 相关系数 rho 的二维标准正态矩形概率 P(l1<Z1<h1, l2<Z2<h2)，
     允许均值平移。对 z1 做 Simpson 积分；±Inf 用 ±9 代替（差 <1e-18）。 */
  function bvnRect(l1, h1, l2, h2, rho, mu1, mu2) {
    rho = (rho === undefined) ? 1 / Math.SQRT2 : rho;
    mu1 = mu1 || 0; mu2 = mu2 || 0;
    var a = Math.max(isFinite(l1) ? l1 - mu1 : -9, -9);
    var b = Math.min(isFinite(h1) ? h1 - mu1 : 9, 9);
    if (b <= a) return 0;
    l2 -= mu2; h2 -= mu2;
    var s = Math.sqrt(1 - rho * rho), n = 240, h = (b - a) / n, sum = 0;
    for (var i = 0; i <= n; i++) {
      var z = a + i * h;
      var w = (i === 0 || i === n) ? 1 : (i % 2 ? 4 : 2);
      var up = isFinite(h2) ? (h2 - rho * z) / s : 9;
      var lo = isFinite(l2) ? (l2 - rho * z) / s : -9;
      sum += w * dnorm(z) * (pnorm(up) - pnorm(lo));
    }
    return Math.max(0, Math.min(1, sum * h / 3));
  }

  /* 等阶段规模、常数临界值 u、双侧检验：各阶段首次越界的概率。
     Armitage et al. (1969) 递归积分，S_k = sqrt(k) Z_k* 尺度，241 点 Simpson。
     与 R 版 code/chapter-01.R 对照：表 1.1 的 42 个格点在 5 位小数一致。 */
  function gsExitProbs(u, K, npts) {
    npts = npts || 241;
    var w = simpsonWeights(npts), i, j, k;
    var exit = new Array(K);
    var survPrev = pnorm(u) - pnorm(-u);
    exit[0] = 1 - survPrev;
    if (K === 1) return exit;
    var gx = linspace(-u, u, npts), hx = gx[1] - gx[0], px = new Array(npts);
    for (i = 0; i < npts; i++) px[i] = dnorm(gx[i]);
    for (k = 2; k <= K; k++) {
      var lo = -u * Math.sqrt(k), hi = u * Math.sqrt(k);
      var gy = linspace(lo, hi, npts), hy = gy[1] - gy[0];
      var py = new Array(npts);
      for (i = 0; i < npts; i++) {
        var y = gy[i], s = 0;
        for (j = 0; j < npts; j++) s += w[j] * px[j] * dnorm(y - gx[j]);
        py[i] = s * hx / 3;
      }
      var surv = 0;
      for (i = 0; i < npts; i++) surv += w[i] * py[i];
      surv *= hy / 3;
      exit[k - 1] = survPrev - surv;
      if (k < K) { survPrev = surv; gx = gy; hx = hy; px = py; }
    }
    return exit;
  }

  /* 两阶段、常数临界值 u、继续域 (fut,u)∪(-u,-fut) 的效能；
     fut = 0 表示没有无效性停止。与 R 版 power2() 对应。 */
  function power2(u, n, delta, fut) {
    var N = 2 * n, m1 = Math.sqrt(n) * delta, m2 = Math.sqrt(N) * delta;
    var p1 = pnorm(-u - m1) + 1 - pnorm(u - m1), p2;
    if (!fut) {
      p2 = bvnRect(-u, u, u, Infinity, undefined, m1, m2) +
           bvnRect(-u, u, -Infinity, -u, undefined, m1, m2);
    } else {
      p2 = bvnRect(fut, u, u, Infinity, undefined, m1, m2) +
           bvnRect(fut, u, -Infinity, -u, undefined, m1, m2) +
           bvnRect(-u, -fut, u, Infinity, undefined, m1, m2) +
           bvnRect(-u, -fut, -Infinity, -u, undefined, m1, m2);
    }
    return p1 + p2;
  }

  function asn2(u, n, delta, fut) {
    var m1 = Math.sqrt(n) * delta, pc;
    if (!fut) {
      pc = pnorm(u - m1) - pnorm(-u - m1);
    } else {
      pc = (pnorm(u - m1) - pnorm(fut - m1)) + (pnorm(-fut - m1) - pnorm(-u - m1));
    }
    return n + n * pc;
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
      if (opts.color) attrs.style = "fill:" + opts.color;
      el("text", attrs, this.plotG);
      return this;
    }
  }

  /* ============================================================
     3. 查询与定位
     ============================================================ */

  function chapterByNum(n) {
    for (var i = 0; i < CHAPTERS.length; i++) if (CHAPTERS[i].num === +n) return CHAPTERS[i];
    return null;
  }

  function chapterByTranslation(file) {
    for (var i = 0; i < CHAPTERS.length; i++) if (CHAPTERS[i].translation === file) return CHAPTERS[i];
    return null;
  }

  function translationAt(file) {
    for (var i = 0; i < TRANSLATION.length; i++) if (TRANSLATION[i].file === file) return TRANSLATION[i];
    return null;
  }

  function partLabel(key) { return PARTS[key] ? PARTS[key].label : key; }
  function partShort(key) { return PARTS[key] ? PARTS[key].short : key; }
  function partColor(key) { return PARTS[key] ? PARTS[key].color : "var(--series-1)"; }

  global.GSDesign = {
    PARTS: PARTS,
    CHAPTERS: CHAPTERS,
    NEXT_START: NEXT_START,
    APPENDIX: APPENDIX,
    REFERENCES: REFERENCES,
    INDEX: INDEX,
    TRANSLATION: TRANSLATION,
    LECTURES: LECTURES,
    PATHS: PATHS,
    fmt: fmt,
    clamp: clamp,
    niceTicks: niceTicks,
    pnorm: pnorm,
    qnorm: qnorm,
    dnorm: dnorm,
    linspace: linspace,
    bvnRect: bvnRect,
    gsExitProbs: gsExitProbs,
    power2: power2,
    asn2: asn2,
    el: el,
    Chart: Chart,
    chapterByNum: chapterByNum,
    chapterByTranslation: chapterByTranslation,
    translationAt: translationAt,
    partLabel: partLabel,
    partShort: partShort,
    partColor: partColor,
  };
})(window);
