# 门户维护说明（完整版）

完整版由私有源项目中的 `clinical-biostatistics-library/tools/build_web_edition.py --include-books` 生成。

- 书目、计数、分类、搜索与排序逻辑都在 `portal.js` 的 `BOOKS` 数组中
- 每本书的 `source:` 字段指向 `books/<原书目录>/中文译本/landing.html`（中文原书用 `原书整理/`）
- 教程正文中指向 `../../books/...` 的相对链接随 `books/` 一同发布，可直接回查原书
- 原书 PDF 未随站发布（体积超限），教程里的 `.pdf` 链接统一改到 `pdf-unavailable.html`
- 重新生成后，用普通 git 提交并推送到本仓库即可更新 Pages
