/* ============================================================
   Molenberghs, Fitzmaurice, Kenward, Tsiatis & Verbeke (eds.)
   Handbook of Missing Data Methodology (CRC Press, 2015)
   — 浏览器内数据与制图库
   ------------------------------------------------------------
   导出 window.MDM。本文件只放两类东西：
     1. 通用数值层与轻量 SVG 图表（各讲交互图共用）；
     2. 全书 24 章、6 个 Part、39 个译本文件与章起点的映射。
   各章专属计算（似然、模式混合、半参数、MI、敏感性分析等）
   在写该讲时再追加，不在这里预先堆砌。
   ============================================================ */
(function (global) {
  "use strict";

  /* 六个 Part。页码为印刷页（已用 PDF 复核：印刷页 = PDF 物理页 − 25）。 */
  var PARTS = {
    start:       { label: "开始",             short: "开始",       color: "var(--ink-3)" },
    prelim:      { label: "第 1 部分　预备知识", short: "预备",     color: "var(--series-1)" },
    likelihood:  { label: "第 2 部分　似然与贝叶斯方法", short: "似然/贝叶斯", color: "var(--series-2)" },
    semiparam:   { label: "第 3 部分　半参数方法", short: "半参数",   color: "var(--series-3)" },
    mi:          { label: "第 4 部分　多重填补", short: "多重填补",   color: "var(--series-4)" },
    sensitivity: { label: "第 5 部分　敏感性分析", short: "敏感性",   color: "var(--series-5)" },
    special:     { label: "第 6 部分　专题",     short: "专题",       color: "var(--series-6)" },
  };

  /* 24 章。start / end = 该章在纸书上的起止印刷页。
     译本每个 PDF 物理页都有 p.N 锚点；章起点已逐章核对。
     sections = 一级小节（x.1、x.2 …）的个数，据目录。 */
  var CHAPTERS = [
    { num: 1,  title: "缺失数据：导论与统计预备知识", short: "导论与预备", start: 3,   end: 22,  part: "prelim",      translation: "chapter10.html", sections: 6 },
    { num: 2,  title: "部分观测数据分析方法的发展与对 ad hoc 方法的评析", short: "方法史与 ad hoc", start: 23, end: 46, part: "prelim", translation: "chapter11.html", sections: 6 },
    { num: 3,  title: "似然与贝叶斯方法：导论与概述", short: "似然/贝叶斯概述", start: 49, end: 52, part: "likelihood", translation: "chapter13.html", sections: 4 },
    { num: 4,  title: "选择模型、模式混合模型与共享参数模型的视角与历史概述", short: "选择/模式混合/共享参数", start: 53, end: 90, part: "likelihood", translation: "chapter14.html", sections: 6 },
    { num: 5,  title: "不完全数据的贝叶斯方法", short: "贝叶斯方法", start: 91, end: 116, part: "likelihood", translation: "chapter15.html", sections: 7 },
    { num: 6,  title: "纵向数据与事件发生时间数据的联合建模", short: "联合建模", start: 117, end: 136, part: "likelihood", translation: "chapter16.html", sections: 7 },
    { num: 7,  title: "半参数方法：导论与概述", short: "半参数概述", start: 139, end: 148, part: "semiparam", translation: "chapter18.html", sections: 4 },
    { num: 8,  title: "缺失数据方法：半参数视角", short: "半参数视角", start: 149, end: 184, part: "semiparam", translation: "chapter19.html", sections: 7 },
    { num: 9,  title: "双重稳健方法", short: "双重稳健", start: 185, end: 212, part: "semiparam", translation: "chapter20.html", sections: 7 },
    { num: 10, title: "不完全数据的伪似然方法", short: "伪似然", start: 213, end: 232, part: "semiparam", translation: "chapter21.html", sections: 6 },
    { num: 11, title: "多重填补：引言", short: "MI 引言", start: 235, end: 238, part: "mi", translation: "chapter23.html", sections: 3 },
    { num: 12, title: "多重填补：视角与历史概述", short: "MI 视角与历史", start: 239, end: 266, part: "mi", translation: "chapter24.html", sections: 7 },
    { num: 13, title: "完全条件设定", short: "FCS", start: 267, end: 294, part: "mi", translation: "chapter25.html", sections: 7 },
    { num: 14, title: "多水平多重填补", short: "多水平 MI", start: 295, end: 316, part: "mi", translation: "chapter26.html", sections: 6 },
    { num: 15, title: "敏感性分析：导论与概述", short: "敏感性概述", start: 319, end: 324, part: "sensitivity", translation: "chapter28.html", sections: 4 },
    { num: 16, title: "敏感性分析的似然视角", short: "似然敏感性", start: 325, end: 378, part: "sensitivity", translation: "chapter29.html", sections: 8 },
    { num: 17, title: "敏感性分析：半参数视角", short: "半参数敏感性", start: 379, end: 404, part: "sensitivity", translation: "chapter30.html", sections: 6 },
    { num: 18, title: "贝叶斯视角：评估对未观测数据假定的敏感性", short: "贝叶斯敏感性", start: 405, end: 434, part: "sensitivity", translation: "chapter31.html", sections: 7 },
    { num: 19, title: "结合多重填补的敏感性分析", short: "MI 敏感性", start: 435, end: 470, part: "sensitivity", translation: "chapter32.html", sections: 8 },
    { num: 20, title: "敏感性分析：专家意见的提炼与使用", short: "专家意见", start: 471, end: 490, part: "sensitivity", translation: "chapter33.html", sections: 6 },
    { num: 21, title: "专题：导论与概述", short: "专题概述", start: 493, end: 498, part: "special", translation: "chapter35.html", sections: 4 },
    { num: 22, title: "临床试验中的缺失数据", short: "临床试验", start: 499, end: 524, part: "special", translation: "chapter36.html", sections: 7 },
    { num: 23, title: "抽样调查中的缺失数据", short: "抽样调查", start: 525, end: 546, part: "special", translation: "chapter37.html", sections: 6 },
    { num: 24, title: "模型诊断", short: "模型诊断", start: 547, end: 564, part: "special", translation: "chapter38.html", sections: 6 },
  ];

  var NEXT_START = {
    1: 23, 2: 49, 3: 53, 4: 91, 5: 117, 6: 139, 7: 149, 8: 185,
    9: 213, 10: 235, 11: 239, 12: 267, 13: 295, 14: 319, 15: 325,
    16: 379, 17: 405, 18: 435, 19: 471, 20: 493, 21: 499, 22: 525,
    23: 547, 24: 565,
  };

  var APPENDIX = null;
  var REFERENCES = { start: 565, next: 565 };

  /* 39 个译本文件的实际内容。HTML 编号不是章号。 */
  var TRANSLATION = [
    { file: "chapter01.html", kind: "front",   label: "封面",           printed: null, lecture: null, note: "Front Cover" },
    { file: "chapter02.html", kind: "front",   label: "丛书页",         printed: null, lecture: null, note: "Chapman & Hall/CRC Handbooks of Modern Statistical Methods" },
    { file: "chapter03.html", kind: "front",   label: "出版书目",       printed: null, lecture: null, note: "Published Titles" },
    { file: "chapter04.html", kind: "front",   label: "献词",           printed: null, lecture: null, note: "Dedication" },
    { file: "chapter05.html", kind: "front",   label: "目录",           printed: null, lecture: null, note: "Contents；PDF 8–19" },
    { file: "chapter06.html", kind: "front",   label: "前言",           printed: null, lecture: null, note: "Preface；PDF 20–21" },
    { file: "chapter07.html", kind: "front",   label: "编者",           printed: null, lecture: null, note: "Editors；PDF 22–23" },
    { file: "chapter08.html", kind: "front",   label: "撰稿人名单",     printed: null, lecture: null, note: "List of Contributors；PDF 24–25" },
    { file: "chapter09.html", kind: "part",    label: "第 1 部分 分隔页", printed: 1,   lecture: null, note: "Part 1 Preliminaries；PDF 26–27；含第 1–2 章" },
    { file: "chapter10.html", kind: "chapter", label: "第 1 章　缺失数据：导论与统计预备知识", printed: 3, lecture: "01", note: "缺失机制、模式、统计预备" },
    { file: "chapter11.html", kind: "chapter", label: "第 2 章　部分观测数据分析方法的发展与对 ad hoc 方法的评析", printed: 23, lecture: "02", note: "方法史、ad hoc 方法评析" },
    { file: "chapter12.html", kind: "part",    label: "第 2 部分 分隔页", printed: 47,  lecture: null, note: "Part 2 Likelihood and Bayesian Methods；PDF 72–73；含第 3–6 章" },
    { file: "chapter13.html", kind: "chapter", label: "第 3 章　似然与贝叶斯方法：导论与概述", printed: 49, lecture: "03", note: "似然与贝叶斯总览" },
    { file: "chapter14.html", kind: "chapter", label: "第 4 章　选择模型、模式混合模型与共享参数模型的视角与历史概述", printed: 53, lecture: "04", note: "三大模型族的历史与视角" },
    { file: "chapter15.html", kind: "chapter", label: "第 5 章　不完全数据的贝叶斯方法", printed: 91, lecture: "05", note: "先验、后验、MCMC" },
    { file: "chapter16.html", kind: "chapter", label: "第 6 章　纵向数据与事件发生时间数据的联合建模", printed: 117, lecture: "06", note: "纵向与生存联合模型" },
    { file: "chapter17.html", kind: "part",    label: "第 3 部分 分隔页", printed: 137, lecture: null, note: "Part 3 Semi-Parametric Methods；PDF 162–163；含第 7–10 章" },
    { file: "chapter18.html", kind: "chapter", label: "第 7 章　半参数方法：导论与概述", printed: 139, lecture: "07", note: "半参数总览" },
    { file: "chapter19.html", kind: "chapter", label: "第 8 章　缺失数据方法：半参数视角", printed: 149, lecture: "08", note: "IPW、增强 IPW、双稳健" },
    { file: "chapter20.html", kind: "chapter", label: "第 9 章　双重稳健方法", printed: 185, lecture: "09", note: "双稳健估计与理论" },
    { file: "chapter21.html", kind: "chapter", label: "第 10 章　不完全数据的伪似然方法", printed: 213, lecture: "10", note: "伪似然、复合似然" },
    { file: "chapter22.html", kind: "part",    label: "第 4 部分 分隔页", printed: 233, lecture: null, note: "Part 4 Multiple Imputation；PDF 258–259；含第 11–14 章" },
    { file: "chapter23.html", kind: "chapter", label: "第 11 章　多重填补：引言", printed: 235, lecture: "11", note: "MI 的基本思想与步骤" },
    { file: "chapter24.html", kind: "chapter", label: "第 12 章　多重填补：视角与历史概述", printed: 239, lecture: "12", note: "Rubin 规则、proper MI、历史" },
    { file: "chapter25.html", kind: "chapter", label: "第 13 章　完全条件设定", printed: 267, lecture: "13", note: "FCS、条件模型、收敛" },
    { file: "chapter26.html", kind: "chapter", label: "第 14 章　多水平多重填补", printed: 295, lecture: "14", note: "多水平结构、随机效应" },
    { file: "chapter27.html", kind: "part",    label: "第 5 部分 分隔页", printed: 317, lecture: null, note: "Part 5 Sensitivity Analysis；PDF 342–343；含第 15–20 章" },
    { file: "chapter28.html", kind: "chapter", label: "第 15 章　敏感性分析：导论与概述", printed: 319, lecture: "15", note: "敏感性分析总览" },
    { file: "chapter29.html", kind: "chapter", label: "第 16 章　敏感性分析的似然视角", printed: 325, lecture: "16", note: "选择模型与模式混合的似然敏感性" },
    { file: "chapter30.html", kind: "chapter", label: "第 17 章　敏感性分析：半参数视角", printed: 379, lecture: "17", note: "半参数敏感性方法" },
    { file: "chapter31.html", kind: "chapter", label: "第 18 章　贝叶斯视角：评估对未观测数据假定的敏感性", printed: 405, lecture: "18", note: "贝叶斯敏感性、先验的作用" },
    { file: "chapter32.html", kind: "chapter", label: "第 19 章　结合多重填补的敏感性分析", printed: 435, lecture: "19", note: "MI 下的敏感性分析" },
    { file: "chapter33.html", kind: "chapter", label: "第 20 章　敏感性分析：专家意见的提炼与使用", printed: 471, lecture: "20", note: "专家意见的 elicitation" },
    { file: "chapter34.html", kind: "part",    label: "第 6 部分 分隔页", printed: 491, lecture: null, note: "Part 6 Special Topics；PDF 516–517；含第 21–24 章" },
    { file: "chapter35.html", kind: "chapter", label: "第 21 章　专题：导论与概述", printed: 493, lecture: "21", note: "专题总览" },
    { file: "chapter36.html", kind: "chapter", label: "第 22 章　临床试验中的缺失数据", printed: 499, lecture: "22", note: "临床试验、估计目标、敏感性" },
    { file: "chapter37.html", kind: "chapter", label: "第 23 章　抽样调查中的缺失数据", printed: 525, lecture: "23", note: "调查设计、权重、无应答" },
    { file: "chapter38.html", kind: "chapter", label: "第 24 章　模型诊断", printed: 547, lecture: "24", note: "残差、影响点、诊断" },
    { file: "chapter39.html", kind: "back",    label: "封底",           printed: null, lecture: null, note: "Back Cover；PDF 590" },
  ];

  /* 25 讲（00 + 24 章）。Part 分隔页不单独成讲。 */
  var LECTURES = [
    { num: "00", title: "学习规划与工作流", part: "start", chapter: null },
    { num: "01", title: "缺失数据：导论与统计预备知识", part: "prelim", chapter: 1 },
    { num: "02", title: "部分观测数据分析方法的发展与对 ad hoc 方法的评析", part: "prelim", chapter: 2 },
    { num: "03", title: "似然与贝叶斯方法：导论与概述", part: "likelihood", chapter: 3 },
    { num: "04", title: "选择模型、模式混合模型与共享参数模型", part: "likelihood", chapter: 4 },
    { num: "05", title: "不完全数据的贝叶斯方法", part: "likelihood", chapter: 5 },
    { num: "06", title: "纵向数据与事件发生时间数据的联合建模", part: "likelihood", chapter: 6 },
    { num: "07", title: "半参数方法：导论与概述", part: "semiparam", chapter: 7 },
    { num: "08", title: "缺失数据方法：半参数视角", part: "semiparam", chapter: 8 },
    { num: "09", title: "双重稳健方法", part: "semiparam", chapter: 9 },
    { num: "10", title: "不完全数据的伪似然方法", part: "semiparam", chapter: 10 },
    { num: "11", title: "多重填补：引言", part: "mi", chapter: 11 },
    { num: "12", title: "多重填补：视角与历史概述", part: "mi", chapter: 12 },
    { num: "13", title: "完全条件设定", part: "mi", chapter: 13 },
    { num: "14", title: "多水平多重填补", part: "mi", chapter: 14 },
    { num: "15", title: "敏感性分析：导论与概述", part: "sensitivity", chapter: 15 },
    { num: "16", title: "敏感性分析的似然视角", part: "sensitivity", chapter: 16 },
    { num: "17", title: "敏感性分析：半参数视角", part: "sensitivity", chapter: 17 },
    { num: "18", title: "贝叶斯视角：评估对未观测数据假定的敏感性", part: "sensitivity", chapter: 18 },
    { num: "19", title: "结合多重填补的敏感性分析", part: "sensitivity", chapter: 19 },
    { num: "20", title: "敏感性分析：专家意见的提炼与使用", part: "sensitivity", chapter: 20 },
    { num: "21", title: "专题：导论与概述", part: "special", chapter: 21 },
    { num: "22", title: "临床试验中的缺失数据", part: "special", chapter: 22 },
    { num: "23", title: "抽样调查中的缺失数据", part: "special", chapter: 23 },
    { num: "24", title: "模型诊断", part: "special", chapter: 24 },
  ];

  /* 四条学习路径。数组是讲次编号；00 是所有路径的入口。 */
  var PATHS = {
    full: {
      label: "完整路径",
      lectures: ["00","01","02","03","04","05","06","07","08","09","10","11","12","13","14","15","16","17","18","19","20","21","22","23","24"],
      why: "按原书六个 Part 顺序：预备知识 → 似然/贝叶斯 → 半参数 → 多重填补 → 敏感性分析 → 专题。",
    },
    mi: {
      label: "MI 主线",
      lectures: ["00","01","02","11","12","13","14","19","24"],
      why: "只读与多重填补直接相关的部分：缺失机制、方法史、MI 引言与 Rubin 规则、FCS、多水平 MI、MI 下的敏感性分析，最后以模型诊断收口。",
    },
    likelihood: {
      label: "似然/贝叶斯路径",
      lectures: ["00","01","02","03","04","05","06","15","16","18","24"],
      why: "从缺失机制出发，走似然与贝叶斯路线：选择/模式混合/共享参数模型、贝叶斯方法、联合建模、似然与贝叶斯敏感性分析。",
    },
    applied: {
      label: "应用路径",
      lectures: ["00","01","02","12","13","14","22","23","24"],
      why: "面向应用：缺失机制与方法史、MI 的 Rubin 规则与 FCS、多水平 MI，再读临床试验、抽样调查与模型诊断三个专题。",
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

  global.MDM = {
    PARTS: PARTS,
    CHAPTERS: CHAPTERS,
    NEXT_START: NEXT_START,
    APPENDIX: APPENDIX,
    REFERENCES: REFERENCES,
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
