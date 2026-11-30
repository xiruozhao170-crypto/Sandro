# 中英文 LaTeX 结项报告

以修订后的报告为基础整理为论文格式，2026-11-30 按最新要求精简背景与资料章节，并将未来功率谱重算为 r1、r2、r5。作者顺序采用赵溪若、朱颜。封面包含学号，导师为 Sandro Miguel Ferreira Veiga；未填写项目编号。

- `report_zh.tex`：中文入口文件；编译结果为 `report_zh.pdf`。
- `report_en.tex`：英文入口文件；编译结果为 `report_en.pdf`。
- `content_zh.tex` / `content_en.tex`：可直接修改的正文。
- `abstract_*.tex` / `appendix_*.tex`：摘要和附录。
- `references.tex`：两版共用的 25 条参考文献，正文采用作者–年份引用。
- `preamble.tex`：A4 单栏版式、字体、图表和页码设置。
- `figures/`：完整的 25 幅选图；`figure_manifest.json` 记录来源和 SHA-256。

正文 22 幅、附录 3 幅，图号连续为 1–25；海温及降水部分严格保留指定的 MIROC6 六幅和 ACCESS-CM2 七幅。图 2 的观测面板保持与成员相同的宽高。宽幅多子图使用横向 A4 整页，正文仍为单栏。图 22 使用相同结果重新排成适合 A4 阅读的矢量图；原版结构图保留在项目仓库。仅保留摘要页通往两个附录的跳转，不为正文引用、目录或 DOI 添加跳转。

## 编译

推荐使用 XeLaTeX（TeX Live / MiKTeX，或 Overleaf 中选择 XeLaTeX）。在本文件夹运行：

```text
xelatex -interaction=nonstopmode -halt-on-error report_zh.tex
xelatex -interaction=nonstopmode -halt-on-error report_zh.tex
xelatex -interaction=nonstopmode -halt-on-error report_en.tex
xelatex -interaction=nonstopmode -halt-on-error report_en.tex
```

也可使用 Tectonic；首次运行需要联网下载宏包及字体：

```text
tectonic report_zh.tex
tectonic report_en.tex
```

中文版使用 TeX 发行版自带 Fandol 中文字体，两版西文字体使用 TeX Gyre Termes；不依赖本机宋体或商业字体。参考文献已写入 `references.tex`，不需要另行运行 BibTeX。

## 修改与重建

提交包里的 `.tex` 文件和 `figures/` 足够独立编译，不需要原始气候数据。若直接修改 `.tex`，不要再运行生成脚本，以免覆盖改动。

项目维护时可以编辑 `docs/Report_2026-11-23.md`（中文正文来源）、本目录的 `source_en.md`（完整英文译文）和 `appendix_source_*.md`，然后在仓库根目录执行：

```text
python scripts/build_latex_report.py
```

需要重新排制 A4 机制图时，先运行 `python scripts/plot_latex_mechanism_summary.py`。该脚本读取已保存的统计量，不重新拟合或改变科学分析。图像、表格数值和关键结果由 `scripts/validate_latex_report.py` 复核。

学院英文名称采用南京大学学院官网的正式名称：Nanjing-Helsinki Institute in Atmospheric and Earth System Sciences。来源：https://nh.nju.edu.cn/en/Institute_Profile/Introduction.htm 。英文署名采用 Xiruo Zhao、Yan Zhu。
