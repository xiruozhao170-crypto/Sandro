"""Prepare the bilingual LaTeX report from the reviewed report and translation.

Run from any directory. Compile report_zh.tex/report_en.tex with XeLaTeX twice
or Tectonic. This script does not recalculate or edit scientific figures.
"""
from pathlib import Path
import hashlib
import json
import re
import shutil

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / 'report_latex'
DOCS = ROOT / 'docs'

REF_KEYS = ['Yu2013', 'Dong2016', 'Reichle2023', 'Liu2024', 'Lehner2023',
            'Veiga2020', 'Yang2022', 'Newman2016', 'Li2018', 'Zhang2018',
            'Veiga2022', 'Wu2024', 'Tatebe2019', 'Bi2020', 'Eyring2016',
            'ONeill2016', 'Huang2015', 'Schneider2018', 'Hersbach2020',
            'Kalnay1996', 'Gilman1963', 'Dawson2016', 'Xie2016', 'Newey1987',
            'Benjamini1995']
REF_LABELS = ['Yu(2013)', 'Dong(2016)', 'Reichle(2023)', 'Liu et al.(2024)',
              'Lehner and Deser(2023)', 'Veiga et al.(2020)', 'Yang et al.(2022)',
              'Newman et al.(2016)', 'Li et al.(2018)', 'Zhang et al.(2018)',
              'Veiga and Yuan(2022)', 'Wu and Jiang(2024)', 'Tatebe et al.(2019)',
              'Bi et al.(2020)', 'Eyring et al.(2016)', "O'Neill et al.(2016)",
              'Huang et al.(2015)', 'Schneider et al.(2018)', 'Hersbach et al.(2020)',
              'Kalnay et al.(1996)', 'Gilman et al.(1963)', 'Dawson(2016)',
              'Xie et al.(2016)', 'Newey and West(1987)', 'Benjamini and Hochberg(1995)']

TABLE_TITLES = {
 'zh': ['研究资料、成员与情景', 'ACCESS-CM2 历史海温及降水表现',
        'ACCESS-CM2 未来海温与降水合成差', 'PDO 主谱峰与峰带方差',
        '等面积阈值及 PDO 位相对应的副高西界', '未来副高变率与强事件发生率',
        '控制 ENSO 后的 PDO—副高偏相关'],
 'en': ['Data, ensemble members and scenarios', 'Historical SST and rainfall performance in ACCESS-CM2',
        'Future SST patterns and rainfall composite differences in ACCESS-CM2',
        'Dominant PDO spectral peaks and peak-band variance',
        'Equivalent-area thresholds and western WPSH boundaries by PDO phase',
        'Future WPSH variability and strong-event frequency',
        'PDO–WPSH partial correlations after controlling for ENSO']
}

def escape(s):
    """Escape prose while retaining explicitly delimited mathematical expressions."""
    slots = []
    def save(v):
        slots.append(v)
        return f'ZZTOKEN{len(slots)-1}ZZ'
    s = re.sub(r'\$([^$]+)\$', lambda m: save('$'+m[1]+'$'), s)
    for a,b in [('\\', r'\textbackslash{}'), ('&', r'\&'), ('%', r'\%'),
                ('#', r'\#'), ('_', r'\_'), ('{', r'\{'), ('}', r'\}')]:
        # Backslashes occur only inside saved math in the report prose.
        if a != '\\':
            s = s.replace(a,b)
    symbols = {'−':r'\ensuremath{-}', '×':r'\ensuremath{\times}',
               '±':r'\ensuremath{\pm}', '√cosφ':r'\ensuremath{\sqrt{\cos\phi}}',
               'φ':r'\ensuremath{\phi}', 'Δ':r'\ensuremath{\Delta}',
               '²':r'\textsuperscript{2}', '⁻':r'\textsuperscript{-}',
               '¹':r'\textsuperscript{1}', '°':r'\textdegree{}',
               '→':r'\ensuremath{\rightarrow}', '≤':r'\ensuremath{\leq}',
               '≥':r'\ensuremath{\geq}', '—':'--', '–':'--', '’':"'", '‘':"'",
               '…':r'\ldots{}', '“':'``', '”':"''"}
    for a,b in symbols.items(): s=s.replace(a,b)
    s = re.sub(r'`([^`]+)`', r'\1', s)
    s = re.sub(r'\*\*([^*]+)\*\*', r'\\textbf{\1}', s)
    s = re.sub(r'\*([^*]+)\*', r'\\emph{\1}', s)
    s = s.replace('/',r'/\allowbreak{}')
    for i,v in enumerate(slots): s=s.replace(f'ZZTOKEN{i}ZZ',v)
    return s

def cite_prose(s):
    # Convert the reviewed author-year citations to real LaTeX citations.
    for key, lab in zip(REF_KEYS, REF_LABELS):
        who,year=lab.split('('); year=year.rstrip(')')
        en=who.replace('et al.','et al.')+f' ({year})'
        s=s.replace(en, f'\\citet{{{key}}}')
    zh = {
      'Yu':'Yu2013','Dong':'Dong2016','Newman 等':'Newman2016','Zhang 等':'Zhang2018',
      'Li 等':'Li2018','Veiga 与 Yuan':'Veiga2022','Wu 与 Jiang':'Wu2024',
      'Reichle':'Reichle2023','Liu 等':'Liu2024','Lehner 与 Deser':'Lehner2023',
      'Huang 等':'Huang2015','Schneider 等':'Schneider2018','Hersbach 等':'Hersbach2020',
      'Kalnay 等':'Kalnay1996','Tatebe 等':'Tatebe2019','Bi 等':'Bi2020','Eyring 等':'Eyring2016',
      "O'Neill 等":'ONeill2016','Dawson':'Dawson2016','Veiga 等':'Veiga2020',
      'Gilman 等':'Gilman1963','Yang 等':'Yang2022','Newey 与 West':'Newey1987',
      'Benjamini 与 Hochberg':'Benjamini1995','Xie 等':'Xie2016'}
    for who,key in zh.items():
        yr=key[-4:]
        s=s.replace(f'{who}（{yr}）',f'\\citet{{{key}}}')
        s=s.replace(f'{who}，{yr}',f'\\citealp{{{key}}}')
    return s

def prose(s):
    s=cite_prose(escape(s))
    return re.sub(r'\(\\citet\{([^}]+)\}; \\citet\{([^}]+)\}\)',r'\\citep{\1,\2}',s)

def body_to_tex(md, lang, appendix=False):
    lines=md.splitlines(); out=[]; pending=[]; i=0; table=0
    def flush_figures():
        if pending:
            out.append('\\FloatBarrier\n')
            out.extend(pending)
            out.append('\\FloatBarrier\n\\clearpage\n')
            pending.clear()
    while i<len(lines):
        line=lines[i].strip()
        if not line: i+=1; continue
        if line=='@@APPENDIX_DATA@@':
            flush_figures()
            out.append('\\FloatBarrier\n\\clearpage\n\\end{NoHyper}\n\\hypertarget{appendixdata}{}\n\\begin{NoHyper}\n\\setstretch{1.15}\n')
            if lang=='en':out.append('\\small\n\\setstretch{1.05}\n')
            i+=1;continue
        if line=='$$':
            j=i+1
            while lines[j].strip()!='$$': j+=1
            formula='\n'.join(lines[i+1:j]).replace('为强事件', 'denotes a strong event' if lang=='en' else '为强事件')
            out.append('\\begin{equation}\n'+formula+'\n\\end{equation}\n'); i=j+1;continue
        m=re.match(r'!\[(?:图|Figure)\s*(\d+)[^\]]*\]\(([^)]+)\)',line)
        if m:
            number=int(m[1]);j=i+1
            while j<len(lines) and not lines[j].strip():j+=1
            cap=lines[j].strip()
            cm=re.match(r'\*\*(?:图|Figure)\s*\d+[　 .:：]*(.*?)\*\*(.*)',cap)
            if not cm:raise ValueError(f'Missing caption for figure {number}')
            title=cm[1].rstrip('。.')
            caption='\\textbf{'+prose(title)+'}'+('。' if lang=='zh' else '. ')+prose(cm[2].strip())
            suffix=ASSETS[number]['extension']
            # All source images keep their aspect ratio, including the obs. PC1 panel.
            max_height=0.70 if number==24 else 0.77
            landscape=False
            prefix='\\FloatBarrier\n\\begin{landscape}\n' if landscape else ''
            postfix='\\end{landscape}\n' if landscape else ''
            height='0.70\\textwidth' if landscape else f'{max_height}\\textheight'
            placement='p' if landscape else 'htbp'
            pending.append(prefix+f'\\begin{{figure}}[{placement}]\n\\centering\n'
                       f'\\includegraphics[width=\\linewidth,height={height},keepaspectratio]'
                       f'{{figures/figure{number:02d}{suffix}}}\n'
                       f'\\caption[{prose(title)}]{{{caption}}}\\label{{fig:{number}}}\n\\end{{figure}}\n'+postfix)
            i=j+1;continue
        if line.startswith('|'):
            rows=[]
            while i<len(lines) and lines[i].strip().startswith('|'):
                row=[x.strip() for x in lines[i].strip().strip('|').split('|')]
                if not all(re.fullmatch(r':?-+:?',x) for x in row):rows.append(row)
                i+=1
            table+=1;n=len(rows[0]);title=TABLE_TITLES[lang][table-1]
            weights={4:[.9,1,1.1,1.4],5:[.65,.95,1.4,.9,1.5],6:[.65,.6,.9,1.3,.9,1.65]}.get(n,[1]*n)
            mean=sum(weights)/n;weights=[w/mean for w in weights]
            cols=''.join('>{\\hsize='+f'{w:.4f}'+r'\hsize\linewidth=\hsize\raggedright\arraybackslash}X' for w in weights)
            out.append('\\begin{table}[htbp]\n\\centering\n\\caption{'+prose(title)+'}\n'
                       '\\small\n\\setlength{\\tabcolsep}{4pt}\n\\renewcommand{\\arraystretch}{1.25}\n'
                       '\\begin{tabularx}{\\linewidth}{'+cols+'}\n\\toprule\n'+
                       ' & '.join('\\textbf{'+prose(x)+'}' for x in rows[0])+r' \\'+'\n\\midrule\n'+
                       '\n'.join(' & '.join(prose(x) for x in row)+r' \\' for row in rows[1:])+
                       '\n\\bottomrule\n\\end{tabularx}\n\\end{table}\n')
            continue
        heading=re.match(r'^(#{2,4})\s+(.*)',line)
        if heading:
            level=len(heading[1]); title=re.sub(r'^\d+(?:\.\d+)*[　 .]+','',heading[2])
            cmd={2:'section',3:'subsection',4:'subsubsection'}[level]
            if appendix and re.match(r'(图|Figure)\s*\d+',title): i+=1;continue
            # Drain figures at section boundaries; prose stays in reading order.
            if level==2:
                flush_figures()
                out.append('\\FloatBarrier\n')
                if re.match(r'^10[　 .]',heading[2]):out.append('\\clearpage\n')
            elif re.match(r'^8\.',heading[2]):
                flush_figures()
            if appendix and level==2:
                out.append('\\section*{'+prose(title)+'}\\addcontentsline{toc}{section}{'+prose(title)+'}\n')
                i+=1;continue
            out.append('\\'+cmd+'{'+prose(title)+'}\n');i+=1;continue
        if re.match(r'^\d+\. ',line):
            out.append('\\begin{enumerate}[leftmargin=*,itemsep=0.7em]\n')
            while i<len(lines):
                if not lines[i].strip():i+=1;continue
                m=re.match(r'^\d+\. (.*)',lines[i].strip())
                if not m:break
                out.append('\\item '+prose(m[1])+'\n');i+=1
            out.append('\\end{enumerate}\n');continue
        # Ordinary paragraphs; markdown source has one line per paragraph.
        out.append(prose(line)+'\n\n');i+=1
    flush_figures()
    return ''.join(out).rstrip()+'\n'

def prepare_assets():
    assets={}; (OUT/'figures').mkdir(parents=True,exist_ok=True)
    for name in ['Report_2026-11-23.md']:
        txt=(DOCS/name).read_text(encoding='utf-8')
        for n,p in re.findall(r'!\[图\s+(\d+)[^\]]*\]\(([^)]+)\)',txt):
            source=(DOCS/p).resolve(); number=int(n)
            if number==24:
                print_layout=ROOT/'figures/pdo_wpsh_mechanism/PDO_EASM_summary_A4.pdf'
                if print_layout.exists():source=print_layout
            # Mechanism figures have native vector counterparts from the same plotting run.
            vector=source.with_suffix('.pdf')
            if vector.exists() and 'pdo_wpsh_mechanism' in source.parts: source=vector
            portrait=ROOT/'figures/report_portrait'/source.with_suffix('.pdf').name
            if portrait.exists():source=portrait
            target=OUT/'figures'/f'figure{number:02d}{source.suffix}'
            shutil.copy2(source,target)
            assets[number]={'source':str(source.relative_to(ROOT)).replace('\\','/'),
                            'extension':source.suffix,
                            'sha256':hashlib.sha256(source.read_bytes()).hexdigest()}
    assert sorted(assets)==list(range(1,25))
    expected={f'figure{n:02d}{m["extension"]}' for n,m in assets.items()}
    for p in (OUT/'figures').glob('figure*'):
        if p.is_file() and p.name not in expected:p.unlink()
    (OUT/'figure_manifest.json').write_text(json.dumps(assets,ensure_ascii=False,indent=2),encoding='utf-8')
    return assets

def chinese_source(full):
    text=full.split('## 参考文献')[0]
    text=text[text.index('## 摘要'):]
    # Remove development notes while retaining the calculation definitions.
    text=text.replace(' `sst.mnmean.v4.nc`','').replace(' `precip.mon.total.v2018.nc`','')
    text=text.replace('2026-11-29 更新的 MIROC6 降水图也使用','MIROC6 降水图使用')
    text=text.replace(' 数据来源：Z-current：现行 500 hPa 流程。','')
    text=text.replace(' 数据来源：W：850 hPa 风场与流函数 EOF 分析。','')
    return text

def write_reference_list(full):
    refs=re.findall(r'^\d+\. (.+)$',full.split('## 参考文献')[1],re.M)
    assert len(refs)==25
    out=['\\begin{thebibliography}{25}\n']
    for key,label,entry in sorted(zip(REF_KEYS,REF_LABELS,refs),key=lambda x:x[2].split(',')[0].lower()+x[0][-4:]):
        # Allow long DOI identifiers to wrap without making them hyperlinks.
        if ' DOI: ' in entry:
            entry,doi=entry.rsplit(' DOI: ',1)
            text=escape(entry)+' DOI: \\nolinkurl{'+doi.rstrip('.')+'}.'
        else:text=escape(entry)
        out.append('\\bibitem['+label+']{'+key+'} '+text+'\n\n')
    out.append('\\end{thebibliography}\n')
    (OUT/'references.tex').write_text(''.join(out),encoding='utf-8')

def write_document(lang,md):
    abstract,body=md.split('## 1',1)
    abstract=re.sub(r'^## (摘要|Abstract)\s*','',abstract)
    (OUT/f'abstract_{lang}.tex').write_text(prose(abstract.strip()),encoding='utf-8')
    (OUT/f'content_{lang}.tex').write_text(body_to_tex('## 1'+body,lang),encoding='utf-8')

if __name__=='__main__':
    OUT.mkdir(exist_ok=True)
    ASSETS=prepare_assets()
    full=(DOCS/'Report_2026-11-23.md').read_text(encoding='utf-8')
    zh=chinese_source(full)
    (OUT/'source_zh.md').write_text(zh.rstrip()+'\n',encoding='utf-8')
    write_reference_list(full)
    write_document('zh',zh)
    if (OUT/'source_en.md').exists():write_document('en',(OUT/'source_en.md').read_text(encoding='utf-8'))
    for lang in ['zh','en']:
        p=OUT/f'appendix_source_{lang}.md'
        if p.exists():(OUT/f'appendix_{lang}.tex').write_text(body_to_tex(p.read_text(encoding='utf-8'),lang,True),encoding='utf-8')
    print(f'Prepared {len(ASSETS)} unchanged figure assets and bilingual source files in {OUT}')
