/* 页面行为：KaTeX、主题、侧栏、滚动高亮 */
(function () {
  "use strict";

  function renderMath(root) {
    if (!window.renderMathInElement) return;
    renderMathInElement(root || document.body, {
      // 已渲染的 KaTeX 节点整棵跳过，重复调用才不会把 \text 里的 $ 再吃一遍
      ignoredClasses: ["katex"],
      delimiters: [
        { left: "$$", right: "$$", display: true },
        { left: "\\[", right: "\\]", display: true },
        { left: "\\(", right: "\\)", display: false },
        { left: "$", right: "$", display: false },
      ],
      throwOnError: false,
      errorColor: "#b03a3a",
      strict: false,
      trust: true,
      macros: {
        "\\P": "\\mathrm{P}",
        "\\E": "\\mathrm{E}",
        "\\var": "\\operatorname{var}",
        "\\se": "\\operatorname{se}",
        "\\HR": "\\mathrm{HR}",
        "\\dd": "\\mathrm{d}",
      },
    });
  }

  function initTheme() {
    const btn = document.getElementById("theme-toggle");
    let saved = null;
    try { saved = localStorage.getItem("cda-theme"); } catch (e) {}
    const prefersDark = window.matchMedia && window.matchMedia("(prefers-color-scheme: dark)").matches;
    const theme = saved || (prefersDark ? "dark" : "light");
    document.documentElement.setAttribute("data-theme", theme);
    if (btn) {
      btn.textContent = theme === "dark" ? "☀" : "◐";
      btn.addEventListener("click", () => {
        const cur = document.documentElement.getAttribute("data-theme");
        const next = cur === "dark" ? "light" : "dark";
        document.documentElement.setAttribute("data-theme", next);
        btn.textContent = next === "dark" ? "☀" : "◐";
        try { localStorage.setItem("cda-theme", next); } catch (e) {}
        // 主题切换后重绘交互图；重绘会重建读数栏的 innerHTML，
        // 所以随后要再渲染一次公式，否则读数里的 $...$ 会露出来。
        document.querySelectorAll("[data-viz]").forEach((n) => {
          if (n.__redraw) n.__redraw();
          renderMath(n);
        });
      });
    }
  }

  function initSidebar() {
    const btn = document.getElementById("toc-toggle");
    const side = document.getElementById("sidebar");
    if (!btn || !side) return;
    btn.addEventListener("click", () => side.classList.toggle("open"));
    side.addEventListener("click", (e) => {
      if (e.target.tagName === "A" && window.innerWidth <= 980) side.classList.remove("open");
    });
  }

  function initScrollSpy() {
    const links = [...document.querySelectorAll(".toc a")];
    if (!links.length) return;
    const map = new Map();
    links.forEach((a) => {
      const id = decodeURIComponent(a.getAttribute("href").slice(1));
      const target = document.getElementById(id);
      if (target) map.set(target, a);
    });
    const obs = new IntersectionObserver(
      (entries) => {
        entries.forEach((en) => {
          if (en.isIntersecting) {
            links.forEach((l) => l.classList.remove("active"));
            const a = map.get(en.target);
            if (a) {
              a.classList.add("active");
              const rect = a.getBoundingClientRect();
              if (rect.top < 70 || rect.bottom > window.innerHeight - 20) {
                a.scrollIntoView({ block: "nearest" });
              }
            }
          }
        });
      },
      { rootMargin: "-70px 0px -72% 0px", threshold: 0 }
    );
    map.forEach((_, target) => obs.observe(target));
  }

  function initViz() {
    // 每个交互图脚本自行注册：window.__viz.push(fn)
    (window.__viz || []).forEach((fn) => {
      try { fn(); } catch (e) { console.error("viz error", e); }
    });
    // 交互图的读数由脚本拼字符串生成，DOMContentLoaded 时还不存在，
    // 所以初始化之后对每块图再渲染一次公式（KaTeX 会跳过已渲染节点）。
    document.querySelectorAll("[data-viz]").forEach((n) => {
      renderMath(n);
      // 之后每次重绘（切模型、拖滑块）都会重写读数栏的 innerHTML，
      // 新写进去的 $...$ 还没被渲染。用 MutationObserver 补一次，
      // 否则读数里会露出 LaTeX 源码。
      const out = n.querySelector(".viz-readout");
      if (out && window.MutationObserver) {
        let queued = false;
        new MutationObserver(() => {
          if (queued) return;
          queued = true;
          requestAnimationFrame(() => { queued = false; renderMath(out); });
        }).observe(out, { childList: true, subtree: true });
      }
    });
  }

  /* 复习清单的勾选状态按页面记住 */
  function initChecklist() {
    const boxes = [...document.querySelectorAll(".task-list-item-checkbox")];
    const key = "cda-check:" + location.pathname;
    let saved = {};
    try { saved = JSON.parse(localStorage.getItem(key) || "{}"); } catch (e) {}
    boxes.forEach((b, i) => {
      b.disabled = false;
      b.checked = !!saved[i];
      b.addEventListener("change", () => {
        saved[i] = b.checked;
        try { localStorage.setItem(key, JSON.stringify(saved)); } catch (e) {}
      });
    });
  }

  document.addEventListener("DOMContentLoaded", function () {
    renderMath();
    initTheme();
    initSidebar();
    initScrollSpy();
    initViz();
    initChecklist();
  });
  // Reflow figures when the available reading width changes.
  let resizeTimer;
  window.addEventListener("resize", function () {
    clearTimeout(resizeTimer);
    resizeTimer = setTimeout(function () {
      document.querySelectorAll("[data-viz]").forEach(function (n) {
        if (n.__redraw) n.__redraw();
      });
    }, 150);
  });
  // Printed copies include answers; returning to the page restores prior folds.
  let printStates = [];
  window.addEventListener("beforeprint", function () {
    printStates = [...document.querySelectorAll("details")].map(function (d) {
      const state = [d, d.open]; d.open = true; return state;
    });
  });
  window.addEventListener("afterprint", function () {
    printStates.forEach(function (state) { state[0].open = state[1]; });
    printStates = [];
  });
})();
