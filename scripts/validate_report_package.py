"""Validate the 24-figure report, one text appendix, and figure provenance."""
from pathlib import Path
from urllib.parse import unquote
import hashlib,json,re
ROOT=Path(__file__).resolve().parents[1]
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def main():
    main=(ROOT/'docs/Report_2026-11-23.md').read_text(encoding='utf-8')
    appendix=(ROOT/'docs/Report_data_provenance_2026-11-23.md').read_text(encoding='utf-8')
    assert not (ROOT/'docs/Report_figure_appendix_2026-11-23.md').exists()
    assert not re.search(r'!\[',appendix)
    matches=re.findall(r'!\[图 (\d+)[^\]]*\]\(([^)]+)\)',main)
    assert [int(n) for n,_ in matches]==list(range(1,25))
    images=[(ROOT/'docs'/unquote(p)).resolve() for _,p in matches]
    assert len(set(images))==24 and all(p.is_file() for p in images)
    assert not any(p.name=='access_overview.png' for p in images)
    assert images[18].name=='M6_Task7_change_uncertainty.png'
    assert images[22].name=='M3_WPSH_regional_rainfall.png'
    assert main.index('![图 19 ')<main.index('### 8.4')
    assert main.index('![图 23 ')<main.index('### 8.7')
    assert '时间尺度与关系的稳定性' not in main
    for text in [main,appendix]:
        visible=re.sub(r'\]\([^)]+\)',']',text)
        assert not re.search(r'\btask\s*[1-8]|\b[MA]\d+\b',visible,re.I)
        assert '\ufffd' not in text
    nav=re.findall(r'(?<!!)\[[^\]]+\]\(([^)]+)\)',main)
    assert nav==['Report_data_provenance_2026-11-23.md']
    miroc=[p for p in images if 'report_miroc6' in p.parts]
    access=[p for p in images if 'report_access' in p.parts]
    assert len(miroc)==6 and {int(p.name.split('_')[1]) for p in miroc}=={13,14,15,17,18,22}
    assert len(access)==7
    manifest=json.loads((ROOT/'results/report_figure_manifest_2026-11-23.json').read_text(encoding='utf-8'))
    assert manifest['main_figures']==manifest['included_research_figures']==24
    assert manifest['appendix_research_figures']==0 and manifest['appendix_selection']==[]
    for (number,_),entry,path in zip(matches,manifest['figures'],images):
        assert entry['figure_label']==f'图 {number}'
        assert (ROOT/entry['repo_path']).resolve()==path
        assert sha(path)==entry['source_sha256']
    portrait=json.loads((ROOT/'results/report_portrait_validation.json').read_text())
    assert portrait['numerical_inputs_unchanged'] and len(portrait['outputs'])==16
    for path,digest in {**portrait['inputs'],**portrait['outputs']}.items():assert sha(ROOT/path)==digest,path
    spectra=json.loads((ROOT/'results/task5_recalculation_2026-11-30.json').read_text())
    assert spectra['future_members']==['r1','r2','r5']
    assert sha(ROOT/'results/task5_summary.json')==spectra['summary_sha256']
    for path,digest in spectra['input_sha256'].items():assert sha(ROOT/path)==digest
    for item in spectra['redrawn_figures']:assert sha(ROOT/item['path'])==item['sha256']
    conclusions=main.split('## 10　结论')[1].split('## 参考文献')[0]
    assert re.findall(r'^(\d+)\. ',conclusions,re.M)==['1','2','3','4']
    assert '完整因果链仍没有得到确认' in conclusions
    result={'report_documents':2,'research_figures':24,'main_figures':24,'appendix_figures':0,
            'single_text_appendix':True,'portrait_layouts':8,'numerical_inputs_unchanged':True,
            'original_selected_miroc6_figures':6,'original_selected_access_figures':7,
            'continuous_numeric_figure_labels':True,'all_figure_hashes_match':True,
            'moved_figures_follow_relevant_subsections':True,'conclusions_answer_four_questions':True}
    (ROOT/'results/report_package_validation_2026-11-23.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result,indent=2))
if __name__=='__main__':main()
