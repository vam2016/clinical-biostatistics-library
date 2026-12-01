# 门户维护说明（公开版）

公开版由私有源项目中的 `clinical-biostatistics-library/tools/build_web_edition.py` 生成。

- 书目、计数、分类、搜索与排序逻辑都在 `portal.js` 的 `BOOKS` 数组中
- 公开版构建时移除了每本书的 `source:` 字段（原书入口），并把教程正文中的
  `books/` 链接替换为 `books-unavailable.html`
- 重新生成后，用普通 git 提交并推送到本仓库即可更新 Pages
