"""Update figure integrity metadata and export the mechanism chapter to E:."""
import hashlib
import importlib.metadata
import json
from pathlib import Path
import platform
import re
import shutil
import sys
import markdown
from PIL import Image
from pdo_wpsh_mechanism import ROOT,OUT,WORK


def main():
    figures=sorted((ROOT/'figures/pdo_wpsh_mechanism').glob('M*.png'))
    titles=['PDO 与副高的直接关联','环流水汽与陆地降水回归','副高与区域降水',
            'PDO 副高 降水统计路径','时滞与年代际敏感性','Task7变化的不确定性','分层水汽输送与辐合']
    manifest_path=ROOT/'results/report_figure_manifest_2026-11-23.json'
    manifest=json.loads(manifest_path.read_text(encoding='utf-8'))
    existing={f['repo_path']:f for f in manifest['figures']}
    manifest['figures']=[f for f in manifest['figures'] if '/pdo_wpsh_mechanism/' not in f['repo_path']]
    for i,(p,title) in enumerate(zip(figures,titles),1):
        with Image.open(p) as im:size=list(im.size)
        entry=dict(source_index=f'M{i}',title=title,
            repo_path=p.relative_to(ROOT).as_posix(),source_file=str(p),
            source_sha256=hashlib.sha256(p.read_bytes()).hexdigest(),image_size=size,
            batch='J: PDO-WPSH joint mechanism analysis 2026-11-29',
            scope='Observations 1979-2014 / NCEP 1948-2014; ACCESS r1,r2,r5 historical and SSP245/585',
            note='Statistical associations and sensitivity diagnostics; no identified PDO causal effect',figure_label=f'图 M{i}')
        # Preserve curated report labels/titles and refresh image integrity fields.
        entry.update(existing.get(entry['repo_path'], {}))
        entry.update(source_sha256=hashlib.sha256(p.read_bytes()).hexdigest(),image_size=size)
        manifest['figures'].append(entry)
    main_text=(ROOT/'docs/Report_2026-11-23.md').read_text(encoding='utf-8')
    main_count=len(re.findall(r'^!\[',main_text,re.M))
    manifest.update(included_research_figures=len(manifest['figures']),main_figures=main_count,
                    appendix_research_figures=len(manifest['figures'])-main_count)
    manifest_path.write_text(json.dumps(manifest,indent=2,ensure_ascii=False)+'\n',encoding='utf-8')
    versions={x:importlib.metadata.version(x) for x in ['numpy','scipy','pandas','xarray','netCDF4','statsmodels','matplotlib','cartopy']}
    (OUT/'runtime.json').write_text(json.dumps(dict(python=sys.version,platform=platform.platform(),packages=versions,
        skyborn='0.4.5, isolated E:/Sandro Dachuang/pdo_wpsh_mechanism_20261129/python_packages'),indent=2)+'\n')
    delivery=WORK/'deliverables';delivery.mkdir(exist_ok=True)
    for folder in ['figures/pdo_wpsh_mechanism','results/pdo_wpsh_mechanism']:
        shutil.copytree(ROOT/folder,delivery/folder,dirs_exist_ok=True)
    text=(ROOT/'docs/Report_2026-11-23.md').read_text(encoding='utf-8')
    chapter=text[text.index('### 8.3'):text.index('## 9　')]
    appendix=(ROOT/'docs/Report_figure_appendix_2026-11-23.md').read_text(encoding='utf-8')
    appendix=appendix[appendix.index('## 新增机制检验图'):]
    body='# PDO 与副高 水汽和降水的联合机制检验\n\n2026 年 11 月 29 日计算结果与报告章节。\n\n'+chapter+'\n\n'+appendix
    body=body.replace('../figures/','figures/').replace('../results/','results/')
    body=body.replace('](Report_data_provenance_2026-11-23.md)','](https://github.com/xiruozhao170-crypto/Sandro/blob/main/docs/Report_data_provenance_2026-11-23.md)')
    html=markdown.markdown(body,extensions=['tables','fenced_code'])
    css='body{font:17px/1.8 "Microsoft YaHei",sans-serif;color:#20313d;max-width:1080px;margin:48px auto;padding:0 28px}h1,h2,h3{line-height:1.4;color:#164f6a}img{width:100%;height:auto}table{border-collapse:collapse;width:100%;font-size:15px}th,td{border:1px solid #ccd6dd;padding:8px}th{background:#edf3f6}a{color:#126c9e}code{font-size:14px}p{margin:1em 0}@media print{body{font-size:11pt;margin:0}h3{break-after:avoid}img,table{break-inside:avoid}}'
    output='<!doctype html><html lang="zh-CN"><head><meta charset="utf-8"><title>PDO 副高机制检验</title><style>'+css+'</style></head><body>'+html+'</body></html>'
    (delivery/'PDO_WPSH_Report_20261129.html').write_text(output,encoding='utf-8')
    (delivery/'先读说明.txt').write_text('本文件夹包含 PDO—副高—水汽—降水新增机制检验。\n\n先打开 PDO_WPSH_Report_20261129.html，可直接阅读和复制报告章节。\nfigures 中有七张高清 PNG 和 PDF；results 中有逐年数据、全部统计和验证记录。\n完整项目报告：C:\\Users\\86133\\Sandro\\docs\\Report_2026-11-23.md\n\n主要发现：副高—西侧低层北向输送、辐合—长江降水有较强统计证据；近期 ERA5 副高—长江降水偏相关约 0.397。PDO—副高独立联系依赖时段和成员，尚不能写成已证实的因果链。长期低频负联系、时滞探索及不显著结果均已保留。\n',encoding='utf-8')
    # Failed downloads created in this task only; never touch original project inputs.
    for name in ['data/ncep_uwnd_850_1948_2014.part.nc','data/ncep_shum_850_1948_2014.part']:
        p=(WORK/name).resolve()
        assert p.is_relative_to(WORK.resolve())
        if p.exists():p.unlink()
    sources=list((WORK/'data').rglob('*.nc'))+list((WORK/'papers').glob('*.pdf'))
    print(json.dumps(dict(delivery=str(delivery),downloaded_files=len(sources),
                         downloaded_bytes=sum(p.stat().st_size for p in sources),figures=len(figures)),indent=2),flush=True)


if __name__=='__main__':main()
