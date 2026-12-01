/* ============================================================
   Carpenter, Bartlett, Morris, Wood, Quartagno & Kenward
   Multiple Imputation and its Application (Wiley, 2e, 2023)
   — 浏览器内数据与制图库
   ------------------------------------------------------------
   导出 window.MI。本文件只放两类东西：
     1. 通用数值层与轻量 SVG 图表（各讲交互图共用）；
     2. 全书 14 章、三部分、33 个译本文件与章起点的映射。
   各章专属计算（朱家规则、FMI、潜正态、SMC、模式混合等）
   在写该讲时再追加，不在这里预先堆砌。
   ============================================================ */
(function (global) {
  "use strict";

  /* 三部分。页码为印刷页（已用 PDF 复核：印刷页 = PDF 物理页 − 22）。 */
  var PARTS = {
    start:       { label: "开始",                                 short: "开始",       color: "var(--ink-3)" },
    foundations: { label: "第一部分　基础",                       short: "基础",       color: "var(--series-1)" },
    simple:      { label: "第二部分　面向简单数据结构的多重填补", short: "简单数据结构", color: "var(--series-2)" },
    practice:    { label: "第三部分　多重填补的实践",             short: "实践",       color: "var(--series-3)" },
    back:        { label: "附录与后置材料",                       short: "附录/后置",  color: "var(--ink-3)" },
  };

  /* 14 章。start / end = 该章在纸书上的起止印刷页。
     译本每个 PDF 物理页都有 p.N 锚点；连续覆盖已核对。
     sections = 一级小节（x.1、x.2 …）的个数，据目录。 */
  var CHAPTERS = [
    { num: 1,  title: "引言",                                       short: "引言",           start: 3,   end: 38,  part: "foundations", translation: "chapter10.html", sections: 7  },
    { num: 2,  title: "多重填补程序及其理据",                       short: "MI 程序与理据",  start: 39,  end: 78,  part: "foundations", translation: "chapter11.html", sections: 10 },
    { num: 3,  title: "定量数据的多重填补",                         short: "定量数据",       start: 81,  end: 95,  part: "simple",      translation: "chapter13.html", sections: 6  },
    { num: 4,  title: "二元与有序数据的多重填补",                   short: "二元与有序",     start: 96,  end: 118, part: "simple",      translation: "chapter14.html", sections: 9  },
    { num: 5,  title: "无序分类数据的填补",                         short: "无序分类",       start: 119, end: 132, part: "simple",      translation: "chapter15.html", sections: 8  },
    { num: 6,  title: "非线性关系、交互作用与其他派生变量",         short: "非线性与派生",   start: 135, end: 174, part: "practice",    translation: "chapter17.html", sections: 5  },
    { num: 7,  title: "生存数据",                                   short: "生存数据",       start: 175, end: 199, part: "practice",    translation: "chapter18.html", sections: 5  },
    { num: 8,  title: "预后模型、缺失数据与多重填补",               short: "预后模型",       start: 200, end: 212, part: "practice",    translation: "chapter19.html", sections: 8  },
    { num: 9,  title: "多水平多重填补",                             short: "多水平",         start: 213, end: 244, part: "practice",    translation: "chapter20.html", sections: 7  },
    { num: 10, title: "敏感性分析：解放 MI",                        short: "敏感性分析",     start: 245, end: 293, part: "practice",    translation: "chapter21.html", sections: 7  },
    { num: 11, title: "测量误差与误分类的多重填补",                 short: "测量误差",       start: 294, end: 311, part: "practice",    translation: "chapter22.html", sections: 5  },
    { num: 12, title: "加权多重填补",                               short: "加权 MI",        start: 312, end: 332, part: "practice",    translation: "chapter23.html", sections: 6  },
    { num: 13, title: "因果推断的多重填补",                         short: "因果推断",       start: 333, end: 354, part: "practice",    translation: "chapter24.html", sections: 5  },
    { num: 14, title: "在实践中使用多重填补",                       short: "实践与软件",     start: 355, end: 383, part: "practice",    translation: "chapter25.html", sections: 12 },
  ];

  var NEXT_START = {
    1: 39, 2: 79, 3: 96, 4: 119, 5: 133, 6: 175, 7: 200,
    8: 213, 9: 245, 10: 294, 11: 312, 12: 333, 13: 355, 14: 384,
  };

  var APPENDIX = { a: 384, b: 388, c: 394, next: 398 };
  var REFERENCES = { start: 398, next: 419 };
  var AUTHOR_INDEX = { start: 419, next: 429 };
  var EXAMPLE_INDEX = { start: 429, next: 431 };
  var SUBJECT_INDEX = { start: 431, next: 446 };

  /* 33 个译本文件的实际内容。HTML 编号不是章号。 */
  var TRANSLATION = [
    { file: "chapter01.html", kind: "front",    label: "封面",                         printed: null, lecture: null, note: "封面；译本标 p.1（PDF 物理页）" },
    { file: "chapter02.html", kind: "front",    label: "扉页",                         printed: null, lecture: null, note: "六位作者与单位；译本标 p.5（PDF 物理页）" },
    { file: "chapter03.html", kind: "front",    label: "Copyright",                    printed: null, lecture: null, note: "© 2023 Wiley；ISBN 9781119756088 / 9781119756095 / 9781119756101" },
    { file: "chapter04.html", kind: "front",    label: "目录",                         printed: null, lecture: null, note: "Contents；含章起点印刷页与全部小节" },
    { file: "chapter05.html", kind: "front",    label: "第二版前言",                   printed: 13,   lecture: null, note: "罗马页码 xiii；三部分结构与本书主页" },
    { file: "chapter06.html", kind: "front",    label: "数据致谢",                     printed: 15,   lecture: null, note: "罗马页码 xv；列出各章数据来源与许可" },
    { file: "chapter07.html", kind: "front",    label: "致谢",                         printed: 17,   lecture: null, note: "罗马页码 xvii" },
    { file: "chapter08.html", kind: "front",    label: "Glossary",                     printed: 19,   lecture: null, note: "罗马页码 xix；缩写、概率分布与记号" },
    { file: "chapter09.html", kind: "part",     label: "第一部分 分隔页",               printed: 1,    lecture: null, note: "PART I FOUNDATIONS" },
    { file: "chapter10.html", kind: "chapter",  label: "第 1 章　引言",                 printed: 3,    lecture: "01", note: "缺失机制、模式与回归中的后果" },
    { file: "chapter11.html", kind: "chapter",  label: "第 2 章　多重填补程序及其理据", printed: 39,   lecture: "02", note: "MI 流程、贝叶斯理据、Rubin 规则、congeniality" },
    { file: "chapter12.html", kind: "part",     label: "第二部分 分隔页",               printed: 79,   lecture: null, note: "PART II MULTIPLE IMPUTATION FOR SIMPLE DATA STRUCTURES" },
    { file: "chapter13.html", kind: "chapter",  label: "第 3 章　定量数据的多重填补",   printed: 81,   lecture: "03", note: "回归填补、MVN 联合模型、FCS" },
    { file: "chapter14.html", kind: "chapter",  label: "第 4 章　二元与有序数据的多重填补", printed: 96, lecture: "04", note: "潜正态、一般位置模型、FCS 与过拟合" },
    { file: "chapter15.html", kind: "chapter",  label: "第 5 章　无序分类数据的填补",   printed: 119,  lecture: "05", note: "最大指示模型、一般位置模型、完美预测" },
    { file: "chapter16.html", kind: "part",     label: "第三部分 分隔页",               printed: 133,  lecture: null, note: "PART III MULTIPLE IMPUTATION IN PRACTICE" },
    { file: "chapter17.html", kind: "chapter",  label: "第 6 章　非线性关系、交互作用与其他派生变量", printed: 135, lecture: "06", note: "变换/派生变量、PMM、SMC 填补" },
    { file: "chapter18.html", kind: "chapter",  label: "第 7 章　生存数据",             printed: 175,  lecture: "07", note: "缺失协变量、删失时间、热 deck、病例–队列" },
    { file: "chapter19.html", kind: "chapter",  label: "第 8 章　预后模型、缺失数据与多重填补", printed: 200, lecture: "08", note: "模型构建、表现、验证、实施时缺失" },
    { file: "chapter20.html", kind: "chapter",  label: "第 9 章　多水平多重填补",       printed: 213,  lecture: "09", note: "多水平模型、MCMC、收敛、IPD 元分析" },
    { file: "chapter21.html", kind: "chapter",  label: "第 10 章　敏感性分析：解放 MI",  printed: 245,  lecture: "10", note: "MNAR、模式混合、参照臂、重要性加权" },
    { file: "chapter22.html", kind: "chapter",  label: "第 11 章　测量误差与误分类的多重填补", printed: 294, lecture: "11", note: "验证数据、重复测量、非差异误差" },
    { file: "chapter23.html", kind: "chapter",  label: "第 12 章　加权多重填补",        printed: 312,  lecture: "12", note: "抽样权重、方差偏倚、多水平方法" },
    { file: "chapter24.html", kind: "chapter",  label: "第 13 章　因果推断的多重填补",  printed: 333,  lecture: "13", note: "点暴露、倾向评分、主分层、工具变量" },
    { file: "chapter25.html", kind: "chapter",  label: "第 14 章　在实践中使用多重填补", printed: 355, lecture: "14", note: "工作流、报告、诊断、M 的选择、模拟" },
    { file: "chapter26.html", kind: "appendix", label: "附录 A　Markov Chain Monte Carlo", printed: 384, lecture: "02", note: "Metropolis–Hastings、Gibbs、缺失数据；并入第 02 讲" },
    { file: "chapter27.html", kind: "appendix", label: "附录 B　Probability distributions", printed: 388, lecture: "02", note: "常用分布与多元正态后验；并入第 02 讲" },
    { file: "chapter28.html", kind: "appendix", label: "附录 C　Overview of multiple imputation in R, Stata", printed: 394, lecture: "14", note: "R 的 mice 与 Stata 的 mi；并入第 14 讲" },
    { file: "chapter29.html", kind: "back",     label: "References",                   printed: 398,  lecture: null, note: "参考文献，不单独成讲" },
    { file: "chapter30.html", kind: "back",     label: "Author Index",                 printed: 419,  lecture: null, note: "作者索引，不单独成讲" },
    { file: "chapter31.html", kind: "back",     label: "Index of Examples",            printed: 429,  lecture: null, note: "实例索引，不单独成讲" },
    { file: "chapter32.html", kind: "back",     label: "Subject Index",                printed: 431,  lecture: null, note: "主题索引，不单独成讲" },
    { file: "chapter33.html", kind: "back",     label: "EULA",                         printed: null, lecture: null, note: "Wiley 最终用户许可协议；PDF 物理页 467" },
  ];

  /* 15 讲（00 + 14 章）。附录 A/B 并入第 02 讲，附录 C 并入第 14 讲。 */
  var LECTURES = [
    { num: "00", title: "学习规划与工作流", part: "start", chapter: null },
    { num: "01", title: "引言", part: "foundations", chapter: 1 },
    { num: "02", title: "多重填补程序及其理据", part: "foundations", chapter: 2 },
    { num: "03", title: "定量数据的多重填补", part: "simple", chapter: 3 },
    { num: "04", title: "二元与有序数据的多重填补", part: "simple", chapter: 4 },
    { num: "05", title: "无序分类数据的填补", part: "simple", chapter: 5 },
    { num: "06", title: "非线性关系、交互作用与其他派生变量", part: "practice", chapter: 6 },
    { num: "07", title: "生存数据", part: "practice", chapter: 7 },
    { num: "08", title: "预后模型、缺失数据与多重填补", part: "practice", chapter: 8 },
    { num: "09", title: "多水平多重填补", part: "practice", chapter: 9 },
    { num: "10", title: "敏感性分析：解放 MI", part: "practice", chapter: 10 },
    { num: "11", title: "测量误差与误分类的多重填补", part: "practice", chapter: 11 },
    { num: "12", title: "加权多重填补", part: "practice", chapter: 12 },
    { num: "13", title: "因果推断的多重填补", part: "practice", chapter: 13 },
    { num: "14", title: "在实践中使用多重填补（含附录 C）", part: "practice", chapter: 14 },
  ];

  /* 四条学习路径。数组是讲次编号；00 是所有路径的入口。 */
  var PATHS = {
    full: {
      label: "完整路径",
      lectures: ["00","01","02","03","04","05","06","07","08","09","10","11","12","13","14"],
      why: "按原书三部分顺序：先建立缺失机制与 MI 理据，再学连续/分类数据的标准填补，最后进入非线性、生存、多水平、敏感性、测量误差、加权与因果推断。",
    },
    core: {
      label: "基础与标准回归",
      lectures: ["00","01","02","03","04","05","14"],
      why: "只读第一、第二部分加第 14 章：缺失机制、MI 理据、定量与分类数据的联合模型/FCS，最后用第 14 章的工作流收口。适合只想把标准回归做对的人。",
    },
    applied: {
      label: "实践专题",
      lectures: ["00","01","02","03","06","07","08","09","10","14"],
      why: "保留缺失机制、MI 理据与定量数据填补，略过二元/有序/无序分类的细节，直接进入非线性、生存、预后模型、多水平与敏感性分析。",
    },
    special: {
      label: "进阶专题",
      lectures: ["00","02","03","06","07","08","09","10","11","12","13","14"],
      why: "假设你已熟悉缺失机制与标准回归；从第 2 章的理据与第 3 章的定量填补出发，集中读第 6–13 章的复杂数据与专题，再用第 14 章收口。",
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

  function dnorm(x) { return 0.3989422804014327 * Math.exp(-0.5 * x * x); }

  function linspace(a, b, n) {
    var out = new Array(n), h = (b - a) / (n - 1);
    for (var i = 0; i < n; i++) out[i] = a + i * h;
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

  global.MI = {
    PARTS: PARTS,
    CHAPTERS: CHAPTERS,
    NEXT_START: NEXT_START,
    APPENDIX: APPENDIX,
    REFERENCES: REFERENCES,
    AUTHOR_INDEX: AUTHOR_INDEX,
    EXAMPLE_INDEX: EXAMPLE_INDEX,
    SUBJECT_INDEX: SUBJECT_INDEX,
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
