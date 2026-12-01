/* 页面行为：KaTeX、主题、侧栏、滚动高亮（多重检验制药统计教程） */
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
    try { saved = localStorage.getItem("mtest-theme"); } catch (e) {}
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
        try { localStorage.setItem("mtest-theme", next); } catch (e) {}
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
    const side = document.getElementById("sidebar");
    const pairs = links.map((a) => {
      const id = decodeURIComponent(a.getAttribute("href").slice(1));
      return { a, target: document.getElementById(id) };
    }).filter((p) => p.target);
    if (!pairs.length) return;

    function setActive(a) {
      links.forEach((l) => l.classList.remove("active"));
      a.classList.add("active");
      // 只滚侧栏，不能对链接调用 scrollIntoView：链接在 sticky 侧栏里，
      // 部分浏览器会连带滚动整个页面，表现为“页面被拉回去、滑不下去”。
      if (!side || side.scrollHeight <= side.clientHeight + 1) return;
      const linkTop = a.getBoundingClientRect().top -
        side.getBoundingClientRect().top + side.scrollTop;
      const linkBottom = linkTop + a.offsetHeight;
      const viewTop = side.scrollTop;
      const viewBottom = viewTop + side.clientHeight;
      if (linkTop < viewTop + 8 || linkBottom > viewBottom - 8) {
        side.scrollTop = Math.max(0, linkTop - side.clientHeight * 0.35);
      }
    }

    function update() {
      // 取最后一个已经越过视口上方判定线的标题；比 IntersectionObserver
      // 的窄带判定更稳，快速拖动滚动条后也不会停在旧标题上。
      let current = pairs[0];
      for (const p of pairs) {
        if (p.target.getBoundingClientRect().top <= 96) current = p;
        else break;
      }
      setActive(current.a);
    }

    let ticking = false;
    function onScroll() {
      if (ticking) return;
      ticking = true;
      requestAnimationFrame(() => {
        ticking = false;
        update();
      });
    }
    window.addEventListener("scroll", onScroll, { passive: true });
    window.addEventListener("resize", onScroll);
    update();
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
    const key = "mtest-check:" + location.pathname.split("/").pop();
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
})();
