# 《空间数据结构与算法》讲义

理论课讲义源码仓库。正文为 Markdown，配图在 `docs/images/`，上机实验代码在 `docs/labs/`。

- 在线阅读（正文入口）：[Git Docs](https://zhangfeng0826.github.io/SpatialDataStructuresAndAlgorithms-Lecture)
- 目录：[docs/SUMMARY.md](docs/SUMMARY.md)
- 许可：[docs/LICENSE](docs/LICENSE) —— 文字与插图 CC BY-NC-SA 4.0；配套代码（独立仓库）MIT

## 仓库结构

```
docs/                 讲义正文、附录、配图与实验代码（GitBook 根目录；MkDocs 的 docs_dir）
  README.md           讲义封面页，同时充当 MkDocs 站点首页
  SUMMARY.md          GitBook 目录
  ch01-introduction.md ~ ch10-network-algorithms.md
  app-a-python-libraries.md ~ app-d-labs.md
  revision-notes.md   V2 → V4 修订记录
  images/             全书插图
  labs/               16 组实验代码
mkdocs.yml            GitHub Pages（MkDocs Material）配置
.gitbook.yaml         GitBook 配置（root 指向 docs/）
.github/workflows/    推送后自动构建并发布到 GitHub Pages
```

## 两种发布方式

- **GitBook**：在 gitbook.com 中 Import from GitHub，按 `docs/SUMMARY.md` 生成侧边栏。
- **MkDocs（兜底）**：`pip install mkdocs-material && mkdocs serve`；推送后由 `.github/workflows/docs.yml` 自动发布到 GitHub Pages（仓库 Settings → Pages 的 Source 选 “GitHub Actions”）。

## 配套代码

每章的示例程序与 16 组实验代码在独立仓库：[SpatialDataStructuresAndAlgorithms](https://github.com/zhangfeng0826/SpatialDataStructuresAndAlgorithms)（MIT 许可，含 `run_all.py` 批量自检）。

## 引用

张峰.《空间数据结构与算法》（V4 修订版）. 山东农业大学, 2026.
