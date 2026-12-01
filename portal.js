(function () {
  "use strict";

  /* ─────────────────────────────────────────────────────────────
     书库数据
     新增一本书：复制一个对象，改字段，插入到 BOOKS 里即可。
     没有现成教程时写 soon: true（或省略 path），卡片会显示为「筹备中」，
     不会产生死链。字段说明见同目录 PORTAL.md。
     ───────────────────────────────────────────────────────────── */

  const CATEGORIES = [
    { id: "all", label: "全部" },
    { id: "core", label: "方法学总纲" },
    { id: "survival", label: "生存与纵向" },
    { id: "categorical", label: "分类数据" },
    { id: "missing", label: "缺失数据与估计目标" },
    { id: "design", label: "设计与监查" },
    { id: "multiplicity", label: "多重性与监管" },
    { id: "early", label: "早期与案例" },
    { id: "chinese", label: "中文原创" }
  ];

  const BOOKS = [
    {
      id: "chinese-design",
      title: "临床试验设计的统计方法",
      original: "",
      author: "尹国圣、石昊伦",
      edition: "第 1 版",
      year: 2018,
      category: "chinese",
      path: "tutorials/clinical-trial-design-statistical-methods/index.html",
      source: "books/临床试验设计的统计方法/原书整理/landing.html",
      sourceLabel: "原文",
      lectures: 14,
      figures: 49,
      exercises: 237,
      color: "#8a4b2f",
      blurb: "中文原创系统教材：从基本概念到成组序贯、自适应与贝叶斯设计，适合作为第一本系统读物。",
      tags: ["中文原创", "临床试验", "设计"]
    },
    {
      id: "piantadosi",
      title: "临床试验：方法学视角",
      original: "Clinical Trials: A Methodologic Perspective",
      author: "Steven Piantadosi",
      edition: "4e",
      year: null,
      category: "core",
      path: "tutorials/clinical-trials-methodologic/course/index.html",
      source: "books/Clinical Trials A Methodologic Perspective/中文译本/landing.html",
      lectures: 30,
      figures: 88,
      exercises: 240,
      color: "#19354b",
      blurb: "方法学总纲：从试验目的、比较、随机化到分析集与报告，建立完整的临床试验统计链条。",
      tags: ["方法学", "临床试验", "总纲"]
    },
    {
      id: "senn",
      title: "药物开发中的统计问题",
      original: "Statistical Issues in Drug Development",
      author: "Stephen Senn",
      edition: "3e",
      year: 2021,
      category: "core",
      path: "tutorials/senn-drug-development/index.html",
      source: "books/Statistical Issues in Drug Development/中文译本/landing.html",
      lectures: 26,
      figures: 84,
      exercises: 250,
      color: "#8a3a2f",
      blurb: "Senn 对药物开发统计的批判性随笔：证据、决策、亚组、等效性与统计文化，适合建立判断力。",
      tags: ["药物开发", "统计观点", "决策"]
    },
    {
      id: "survival-handbook",
      title: "生存分析手册",
      original: "Handbook of Survival Analysis",
      author: "Klein 等（编）",
      edition: "",
      year: 2014,
      category: "survival",
      path: "tutorials/handbook-survival-analysis/index.html",
      source: "books/Handbook of Survival Analysis/中文译本/landing.html",
      lectures: 31,
      figures: 140,
      exercises: 242,
      color: "#0f5f5c",
      blurb: "生存与时间事件数据的案头参考：非参数、半参数与参数模型，以及竞争风险和复发事件。",
      tags: ["生存分析", "时间事件", "手册"]
    },
    {
      id: "modelling-survival",
      title: "医学研究中的生存数据建模",
      original: "Modelling Survival Data in Medical Research",
      author: "David Collett",
      edition: "4e",
      year: 2023,
      category: "survival",
      path: "tutorials/modelling-survival-data/index.html",
      source: "books/Modelling Survival Data in Medical Research/中文译本/landing.html",
      lectures: 19,
      figures: 89,
      exercises: 204,
      color: "#0f5f5c",
      blurb: "面向医学研究的生存建模：Cox、参数模型、诊断与预测，强调模型怎样回答临床问题。",
      tags: ["生存分析", "Cox 模型", "医学研究"]
    },
    {
      id: "applied-longitudinal",
      title: "应用纵向分析",
      original: "Applied Longitudinal Analysis",
      author: "Fitzmaurice、Laird、Ware",
      edition: "2e",
      year: 2011,
      category: "survival",
      path: "tutorials/applied-longitudinal-analysis/index.html",
      source: "books/Applied Longitudinal Analysis/中文译本/landing.html",
      lectures: 24,
      figures: 81,
      exercises: 196,
      color: "#825124",
      blurb: "纵向与重复测量数据的统一框架：边际模型、随机效应与 GEE 的假设、解释和选择。",
      tags: ["纵向数据", "混合模型", "重复测量"]
    },
    {
      id: "categorical",
      title: "分类数据分析导论",
      original: "An Introduction to Categorical Data Analysis",
      author: "Alan Agresti",
      edition: "3e",
      year: 2019,
      category: "categorical",
      path: "tutorials/categorical-data-analysis/index.html",
      source: "books/An Introduction to Categorical Data Analysis/中文译本/landing.html",
      lectures: 14,
      figures: 56,
      exercises: 161,
      color: "#0f5f5c",
      blurb: "Agresti 的分类数据入门：列联表、广义线性模型、logistic 回归与模型选择。",
      tags: ["分类数据", "列联表", "logistic 回归"]
    },
    {
      id: "missing-data-handbook",
      title: "缺失数据方法手册",
      original: "Handbook of Missing Data Methodology",
      author: "Molenberghs 等（编）",
      edition: "",
      year: 2015,
      category: "missing",
      path: "tutorials/handbook-of-missing-data-methodology/index.html",
      source: "books/Handbook of Missing Data Methodology/中文译本/landing.html",
      lectures: 25,
      figures: 74,
      exercises: 250,
      color: "#33517a",
      blurb: "缺失数据方法学手册：机制、似然、IPW、MI、MNAR 与因果框架的系统参考。",
      tags: ["缺失数据", "方法学", "手册"]
    },
    {
      id: "missing-data-clinical",
      title: "临床试验缺失数据",
      original: "Clinical Trials with Missing Data",
      author: "O'Kelly、Ratitch",
      edition: "",
      year: 2014,
      category: "missing",
      path: "tutorials/missing-data-clinical-trials/index.html",
      source: "books/Clinical Trials with Missing Data A Guide for Practitioners/中文译本/landing.html",
      lectures: 9,
      figures: 25,
      exercises: 80,
      color: "#0b5f6b",
      blurb: "临床试验中的缺失机制、防缺失设计、混合模型与敏感性分析，落到监管可接受的做法。",
      tags: ["缺失数据", "临床试验", "敏感性分析"]
    },
    {
      id: "multiple-imputation",
      title: "多重填补及其应用",
      original: "Multiple Imputation and its Application",
      author: "Carpenter 等",
      edition: "2e",
      year: 2023,
      category: "missing",
      path: "tutorials/multiple-imputation-application/index.html",
      source: "books/Multiple Imputation and its Application/中文译本/landing.html",
      lectures: 15,
      figures: 45,
      exercises: 153,
      color: "#8a2f4a",
      blurb: "多重填补的理论与应用：从 MI 原理、FCS 到方差估计和敏感性分析，含可复现案例。",
      tags: ["多重填补", "缺失数据", "MI"]
    },
    {
      id: "estimands",
      title: "估计目标",
      original: "Estimands in Clinical Trials",
      author: "J. Wei 等（编）",
      edition: "",
      year: 2025,
      category: "missing",
      path: "tutorials/estimands-clinical-trials/index.html",
      source: "books/Estimands in Clinical Trials A Practical Guide/中文译本/landing.html",
      lectures: 24,
      figures: 52,
      exercises: 230,
      color: "#3b4a8f",
      blurb: "以 ICH E9(R1) 为线索，把估计目标写成可执行的分析定义，处理伴发事件与敏感性分析。",
      tags: ["ICH E9(R1)", "估计目标", "敏感性分析"]
    },
    {
      id: "group-sequential",
      title: "成组序贯与自适应方法",
      original: "Group Sequential and Adaptive Methods for Clinical Trials",
      author: "Jennison、Turnbull",
      edition: "2e",
      year: 2026,
      category: "design",
      path: "tutorials/group-sequential-adaptive-methods/index.html",
      source: "books/Group Sequential and Adaptive Methods for Clinical Trials/中文译本/landing.html",
      lectures: 32,
      figures: 122,
      exercises: 418,
      color: "#7d3c5e",
      blurb: "成组序贯与自适应方法的系统教材：边界构造、信息分数、重复置信区间与实施细节。",
      tags: ["成组序贯", "α 消耗", "样本量重估"]
    },
    {
      id: "confirmatory-adaptive",
      title: "成组序贯与确证性自适应设计",
      original: "Group Sequential and Confirmatory Adaptive Designs in Clinical Trials",
      author: "Wassmer、Brannath",
      edition: "2e",
      year: 2025,
      category: "design",
      path: "tutorials/group-sequential-confirmatory-adaptive-designs/index.html",
      source: "books/Group Sequential and Confirmatory Adaptive Designs in Clinical Trials/中文译本/landing.html",
      lectures: 13,
      figures: 39,
      exercises: 171,
      color: "#554a6b",
      blurb: "确证性自适应设计：从成组序贯到样本量重估，兼顾操作性、盲态与监管要求。",
      tags: ["确证性", "自适应", "成组序贯"]
    },
    {
      id: "adaptive-design",
      title: "临床试验设计：贝叶斯与频率自适应方法",
      original: "Clinical Trial Design: Bayesian and Frequentist Adaptive Methods",
      author: "Guosheng Yin",
      edition: "",
      year: 2012,
      category: "design",
      path: "tutorials/clinical-trial-design-adaptive-methods/index.html",
      source: "books/Clinical Trial Design Bayesian and Frequentist Adaptive Methods/中文译本/landing.html",
      lectures: 11,
      figures: 28,
      exercises: 130,
      color: "#2f5d46",
      blurb: "贝叶斯与频率学派自适应设计的对照：先验、决策边界、样本量重估与仿真评估。",
      tags: ["自适应设计", "贝叶斯", "频率学派"]
    },
    {
      id: "monitoring",
      title: "临床试验统计监查",
      original: "Statistical Monitoring of Clinical Trials: A Unified Approach",
      author: "Proschan、Lan、Wittes",
      edition: "",
      year: 2006,
      category: "design",
      path: "tutorials/statistical-monitoring-clinical-trials/index.html",
      source: "books/Statistical monitoring of clinical trials/中文译本/landing.html",
      lectures: 14,
      figures: 14,
      exercises: 136,
      color: "#4a6b3a",
      blurb: "把期中分析与统计监查看作一个统一决策问题：消耗函数、边界与操作特性。",
      tags: ["监查", "期中分析", "统计中心"]
    },
    {
      id: "multiple-testing",
      title: "制药统计中的多重检验问题",
      original: "Multiple Testing Problems in Pharmaceutical Statistics",
      author: "Dmitrienko 等（编）",
      edition: "",
      year: 2010,
      category: "multiplicity",
      path: "tutorials/multiple-testing-pharma/index.html",
      source: "books/Multiple Testing Problems in Pharmaceutical Statistics/中文译本/landing.html",
      lectures: 8,
      figures: 19,
      exercises: 73,
      color: "#5b3a7a",
      blurb: "制药环境中的多重性：从 gatekeeping 到图形法，控制族错误率而不牺牲检验功效。",
      tags: ["多重检验", "假阳性", "药物统计"]
    },
    {
      id: "innovative-regulatory",
      title: "监管科学中的创新统计",
      original: "Innovative Statistics in Regulatory Science",
      author: "Shein-Chung Chow",
      edition: "",
      year: 2020,
      category: "multiplicity",
      path: "tutorials/innovative-statistics-regulatory-science/index.html",
      source: "books/Innovative Statistics in Regulatory Science/中文译本/landing.html",
      lectures: 19,
      figures: 58,
      exercises: 247,
      color: "#5a2f45",
      blurb: "监管科学中的创新统计：真实世界证据、贝叶斯方法、复杂创新设计与审评挑战。",
      tags: ["监管科学", "创新统计", "证据"]
    },
    {
      id: "bayesian-phase",
      title: "贝叶斯 I–II 期设计",
      original: "Bayesian Designs for Phase I-II Clinical Trials",
      author: "Yuan、Nguyen、Thall",
      edition: "",
      year: 2016,
      category: "early",
      path: "tutorials/bayesian-phase-i-ii-designs/index.html",
      source: "books/Bayesian Designs for Phase I-II Clinical Trials/中文译本/landing.html",
      lectures: 15,
      figures: 78,
      exercises: 165,
      color: "#6b5a1f",
      blurb: "贝叶斯 I–II 期设计：剂量探索、毒性—疗效联合建模、暂停规则与决策标准。",
      tags: ["贝叶斯", "I–II 期", "剂量探索"]
    },
    {
      id: "case-studies",
      title: "创新临床试验案例研究",
      original: "Case Studies in Innovative Clinical Trials",
      author: "Broglio、Yu（编）",
      edition: "",
      year: 2024,
      category: "early",
      path: "tutorials/case-studies-innovative-clinical-trials/index.html",
      source: "books/Case Studies in Innovative Clinical Trials/中文译本/landing.html",
      lectures: 17,
      figures: 46,
      exercises: 173,
      color: "#1f5a78",
      blurb: "真实创新试验的案例集：从设计动机到监管沟通，展示方法在具体疾病领域的取舍。",
      tags: ["案例", "创新设计", "实践"]
    }
  ];

  /* ───────────────────────────────────────────────────────────── */

  const THEME_KEY = "tutorial-portal-theme";
  const DATA = BOOKS.map(function (book, index) {
    return Object.assign({}, book, {
      order: index + 1,
      tags: book.tags || [],
      soon: !!book.soon || !book.path
    });
  });

  const categoryMap = {};
  CATEGORIES.forEach(function (cat) { categoryMap[cat.id] = cat; });

  const state = {
    q: "",
    category: "all",
    sort: "recommended"
  };

  function esc(value) {
    return String(value == null ? "" : value).replace(/[&<>"']/g, function (ch) {
      return { "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;", "'": "&#39;" }[ch];
    });
  }

  function normalize(value) {
    return String(value == null ? "" : value).toLowerCase().replace(/\s+/g, " ").trim();
  }

  function categoryLabel(id) {
    return categoryMap[id] ? categoryMap[id].label : "其他";
  }

  function chineseNumber(n) {
    const digits = ["零", "一", "二", "三", "四", "五", "六", "七", "八", "九"];
    if (!Number.isFinite(n) || n < 0) return String(n);
    if (n < 10) return digits[n];
    if (n < 20) return "十" + (n % 10 ? digits[n % 10] : "");
    if (n < 100) return digits[Math.floor(n / 10)] + "十" + (n % 10 ? digits[n % 10] : "");
    return String(n);
  }

  function totalsOf(list) {
    return list.reduce(function (acc, book) {
      acc.lectures += Number(book.lectures) || 0;
      acc.figures += Number(book.figures) || 0;
      acc.exercises += Number(book.exercises) || 0;
      return acc;
    }, { lectures: 0, figures: 0, exercises: 0 });
  }

  function matches(book) {
    if (state.category !== "all" && book.category !== state.category) return false;
    const query = normalize(state.q);
    if (!query) return true;
    const haystack = normalize([
      book.title,
      book.original,
      book.author,
      book.edition,
      book.year,
      book.blurb,
      categoryLabel(book.category)
    ].concat(book.tags).join(" "));
    return query.split(" ").every(function (term) { return haystack.indexOf(term) !== -1; });
  }

  function sortBooks(list) {
    const out = list.slice();
    if (state.sort === "lectures") {
      out.sort(function (a, b) { return b.lectures - a.lectures || a.order - b.order; });
    } else if (state.sort === "title") {
      out.sort(function (a, b) { return a.title.localeCompare(b.title, "zh-Hans-CN"); });
    } else {
      out.sort(function (a, b) { return a.order - b.order; });
    }
    return out;
  }

  function cardHTML(book) {
    const hasLink = !book.soon;
    const label = esc(book.title);
    const heading = hasLink
      ? '<a href="' + esc(book.path) + '" aria-label="进入《' + label + '》教程">' + label + "</a>"
      : label;
    const stats = book.soon
      ? '<span class="pill">筹备中</span>'
      : '<span class="pill">' + book.lectures + " 讲</span>" +
        '<span class="pill">' + book.figures + " 图</span>" +
        '<span class="pill">' + book.exercises + " 练习</span>";
    const tags = book.tags.slice(0, 2).map(function (tag) {
      return '<span class="pill">' + esc(tag) + "</span>";
    }).join("");
    const action = hasLink
      ? '<a class="enter" href="' + esc(book.path) + '" aria-label="进入《' + label + '》教程">进入教程 <span aria-hidden="true">→</span></a>'
      : '<span class="enter" aria-disabled="true">筹备中</span>';
    const sourceLabel = book.sourceLabel || "原文 / 译本";
    const source = hasLink && book.source
      ? '<a class="source-link" href="' + esc(encodeURI(book.source)) + '" aria-label="打开《' + label + '》的' + esc(sourceLabel) + ' HTML">' + esc(sourceLabel) + ' <span aria-hidden="true">↗</span></a>'
      : "";
    const meta = [book.author, book.edition, book.year].filter(Boolean).map(esc).join(" · ");

    return '<article class="book-card' + (book.soon ? " is-soon" : "") + '" style="--c:' + esc(book.color) + '">' +
      '<div class="cover">' +
        '<div class="cover-top"><span>' + esc(categoryLabel(book.category)) + '</span>' +
          '<span class="badge">' + String(book.order).padStart(2, "0") + "</span></div>" +
        "<div>" +
          '<h3 class="cover-title">' + heading + "</h3>" +
          '<p class="cover-sub">' + esc(book.original || "中文原创教材") + "</p>" +
        "</div>" +
      "</div>" +
      '<div class="card-body">' +
        '<p class="meta">' + meta + "</p>" +
        '<p class="desc">' + esc(book.blurb) + "</p>" +
        '<div class="pills">' + stats + tags + "</div>" +
        source +
        '<div class="card-foot">' +
          '<span class="status" title="material_ready：资料已生成，不代表已学习">' +
            (book.soon ? "即将上线" : "资料就绪") + "</span>" +
          action +
        "</div>" +
      "</div>" +
    "</article>";
  }

  function futureCardHTML() {
    return '<article class="book-card future-card" aria-label="预留的下一本书入口">' +
      '<div class="cover">' +
        '<div class="cover-top"><span>扩展位</span><span class="badge">' + String(DATA.length + 1).padStart(2, "0") + '</span></div>' +
        "<div>" +
          '<h3 class="cover-title">下一本书</h3>' +
          '<p class="cover-sub">等待加入 BOOKS</p>' +
        "</div>" +
      "</div>" +
      '<div class="card-body">' +
        '<p class="meta">portal.js · 一个对象</p>' +
        '<p class="desc">把新教程的首页路径、讲次/图表/练习数和一句简介加进 BOOKS 数组，刷新后就会出现在这里。</p>' +
        '<div class="pills"><span class="pill">可扩展</span><span class="pill">soon: true</span></div>' +
        '<div class="card-foot">' +
          '<span class="status">预留入口</span>' +
          '<a class="enter" href="PORTAL.md">如何新增 <span aria-hidden="true">→</span></a>' +
        "</div>" +
      "</div>" +
    "</article>";
  }

  function renderShelf(shelf) {
    if (!shelf) return;
    const max = Math.max.apply(null, DATA.map(function (b) { return b.figures; }).concat([1]));
    const min = Math.min.apply(null, DATA.map(function (b) { return b.figures; }).concat([0]));
    shelf.innerHTML = DATA.map(function (book) {
      const span = max === min ? 1 : (book.figures - min) / (max - min);
      const height = Math.round(32 + span * 68);
      return '<i style="height:' + height + "%;background:" + esc(book.color) +
        '" title="' + esc(book.title + " · " + book.figures + " 图") + '"></i>';
    }).join("");
  }

  function renderChips(chips, onSelect) {
    chips.innerHTML = CATEGORIES.map(function (cat) {
      const count = cat.id === "all"
        ? DATA.length
        : DATA.filter(function (b) { return b.category === cat.id; }).length;
      return '<button class="chip" type="button" data-cat="' + cat.id +
        '" aria-pressed="' + (state.category === cat.id) + '">' +
        esc(cat.label) + '<span class="count">' + count + "</span></button>";
    }).join("");
    chips.addEventListener("click", function (event) {
      const chip = event.target.closest(".chip");
      if (!chip) return;
      state.category = chip.dataset.cat;
      onSelect();
    });
  }

  function syncChips(chips) {
    chips.querySelectorAll(".chip").forEach(function (chip) {
      chip.setAttribute("aria-pressed", String(chip.dataset.cat === state.category));
    });
  }

  function setTotals() {
    const total = totalsOf(DATA);
    const years = DATA.map(function (book) { return Number(book.year); }).filter(function (year) { return year > 0; });
    const yearRange = years.length ? Math.min.apply(null, years) + "–" + Math.max.apply(null, years) : "";
    const values = {
      "hero-count": chineseNumber(DATA.length),
      "year-range": yearRange,
      "total-books": DATA.length,
      "total-lectures": total.lectures,
      "total-figures": total.figures,
      "total-exercises": total.exercises,
      "foot-books": DATA.length,
      "foot-lectures": total.lectures,
      "foot-figures": total.figures,
      "foot-exercises": total.exercises
    };
    Object.keys(values).forEach(function (id) {
      const el = document.getElementById(id);
      if (el) el.textContent = values[id];
    });
    document.title = "临床试验统计学书库 · " + DATA.length + " 本教程统一入口";
    const meta = document.querySelector('meta[name="description"]');
    if (meta) {
      meta.setAttribute("content", DATA.length + " 本临床试验与生物统计教程的统一入口：方法学、生存分析、缺失数据、成组序贯、监管科学与案例。全部离线可读。");
    }
  }

  function applyTheme(theme, persist) {
    const next = theme === "dark" ? "dark" : "light";
    document.documentElement.dataset.theme = next;
    const button = document.getElementById("theme-toggle");
    if (button) {
      const label = next === "dark" ? "切换到浅色主题" : "切换到深色主题";
      button.setAttribute("aria-label", label);
      button.title = label;
    }
    if (persist) {
      try { localStorage.setItem(THEME_KEY, next); } catch (err) { /* file:// 下可能不可用 */ }
    }
  }

  function initialTheme() {
    const current = document.documentElement.dataset.theme;
    if (current === "dark" || current === "light") return current;
    try {
      const saved = localStorage.getItem(THEME_KEY);
      if (saved === "dark" || saved === "light") return saved;
    } catch (err) { /* ignore */ }
    return window.matchMedia && window.matchMedia("(prefers-color-scheme: dark)").matches ? "dark" : "light";
  }

  function init() {
    const grid = document.getElementById("grid");
    if (!grid) return;

    const chips = document.getElementById("chips");
    const empty = document.getElementById("empty");
    const count = document.getElementById("result-count");
    const qInput = document.getElementById("q");
    const sortSelect = document.getElementById("sort");
    const reset = document.getElementById("reset");
    const themeButton = document.getElementById("theme-toggle");
    const shelf = document.getElementById("shelf");

    setTotals();
    renderShelf(shelf);
    applyTheme(initialTheme(), false);

    function render() {
      const list = sortBooks(DATA.filter(matches));
      const showFuture = state.category === "all" && !normalize(state.q);
      grid.innerHTML = list.map(cardHTML).join("") + (showFuture ? futureCardHTML() : "");
      empty.hidden = list.length !== 0;
      const totals = totalsOf(list);
      const prefix = list.length === DATA.length
        ? "共 " + DATA.length + " 本"
        : "显示 " + list.length + " / " + DATA.length + " 本";
      count.textContent = prefix + " · " + totals.lectures + " 讲 · " +
        totals.figures + " 图 · " + totals.exercises + " 练习";
      syncChips(chips);
    }

    renderChips(chips, render);

    qInput.addEventListener("input", function () {
      state.q = qInput.value;
      render();
    });

    sortSelect.addEventListener("change", function () {
      state.sort = sortSelect.value;
      render();
    });

    reset.addEventListener("click", function () {
      state.q = "";
      state.category = "all";
      state.sort = "recommended";
      qInput.value = "";
      sortSelect.value = "recommended";
      render();
      qInput.focus();
    });

    if (themeButton) {
      themeButton.addEventListener("click", function () {
        const next = document.documentElement.dataset.theme === "dark" ? "light" : "dark";
        applyTheme(next, true);
      });
    }

    document.addEventListener("keydown", function (event) {
      const tag = document.activeElement && document.activeElement.tagName;
      const editing = tag === "INPUT" || tag === "TEXTAREA" || tag === "SELECT" ||
        (document.activeElement && document.activeElement.isContentEditable);
      if (event.key === "/" && !editing) {
        event.preventDefault();
        qInput.focus();
        qInput.select();
      } else if (event.key === "Escape" && document.activeElement === qInput) {
        if (qInput.value) {
          qInput.value = "";
          state.q = "";
          render();
        } else {
          qInput.blur();
        }
      }
    });

    render();
  }

  if (typeof window !== "undefined") {
    window.TUTORIAL_PORTAL = { books: DATA, categories: CATEGORIES };
  }

  if (document.readyState === "loading") {
    document.addEventListener("DOMContentLoaded", init);
  } else {
    init();
  }
})();
