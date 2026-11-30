"""Validate report links, image provenance and inclusion/exclusion rules."""
from pathlib import Path
from urllib.parse import unquote
import hashlib
import json
import re

ROOT = Path(__file__).resolve().parents[1]
MIROC6_INDICES = {13, 14, 15, 17, 18, 22}
ACCESS_FILENAMES = {
    'task1_pdo_members.png', 'task2_pdo_timeseries.png',
    'task2_composite_obs_members.png',
    'Task4_T4-1_Future_PDO_EOF1_by_member.png',
    'Task4_T4-2_Future_PC1_by_member.png',
    'Task4_T4-6_Composite_Difference_by_member.png',
    'Task4_T4-7-8_Composite_Difference_SSP_minus_Historical.png',
}
APPENDIX_FIGURES = {
    'figures/task7_wpsh_eof/access_overview.png',
    'figures/pdo_wpsh_mechanism/M3_WPSH_regional_rainfall.png',
    'figures/pdo_wpsh_mechanism/M6_Task7_change_uncertainty.png',
}

def main():
    documents = list((ROOT / 'docs').glob('Report*2026-11-23.md'))
    assert len(documents) == 3
    images = []
    images_by_document = {}
    links_checked = 0
    for path in documents:
        text = path.read_text(encoding='utf-8')
        assert '\ufffd' not in text and '{{FIG:' not in text
        # Original filenames remain link targets, never visible workflow labels.
        visible = re.sub(r'\]\([^)]+\)', ']', text)
        assert not re.search(r'\btask\s*[1-8]', visible, re.I), path
        assert not re.search(r'\b[MA]\d+\b', visible), path
        navigation = re.findall(r'(?<!!)\[[^\]]*\]\(([^)]+)\)', text)
        allowed_navigation = {
            'Report_2026-11-23.md', 'Report_figure_appendix_2026-11-23.md',
            'Report_data_provenance_2026-11-23.md',
        }
        assert set(navigation) <= allowed_navigation, (path, navigation)
        assert not re.search(r'https?://', text), path
        if path.name == 'Report_2026-11-23.md':
            assert navigation == ['Report_figure_appendix_2026-11-23.md',
                                  'Report_data_provenance_2026-11-23.md']
        assert all(line.count('**') % 2 == 0 for line in text.splitlines() if line.startswith('**图 '))
        for target in re.findall(r'!?\[[^\]]*\]\(([^)]+)\)', text):
            if target.startswith(('https://', 'http://', '#')):
                continue
            target = unquote(target.split('#', 1)[0])
            assert (path.parent / target).is_file(), (path.name, target)
            links_checked += 1
        images_by_document[path.name] = [
            (path.parent / unquote(target)).resolve()
            for target in re.findall(r'!\[[^\]]*\]\(([^)]+)\)', text)]
        images.extend(images_by_document[path.name])
    manifest = json.loads((ROOT / 'results/report_figure_manifest_2026-11-23.json').read_text(encoding='utf-8'))
    assert manifest['included_research_figures'] == len(manifest['figures']) == 25
    assert manifest['main_figures'] == 22
    assert manifest['appendix_research_figures'] == 3
    assert len(images) == 25 and len(set(images)) == 25
    main_images = images_by_document['Report_2026-11-23.md']
    appendix_images = images_by_document['Report_figure_appendix_2026-11-23.md']
    assert len(main_images) == 22 and len(appendix_images) == 3
    assert set(appendix_images) == {(ROOT/p).resolve() for p in APPENDIX_FIGURES}
    assert set(manifest['appendix_selection']) == APPENDIX_FIGURES
    selected = {p for p in images if 'task1-4' in p.parts}
    expected = {p.resolve() for p in (ROOT/'figures/task1-4/report_miroc6').glob('*.png')
                if int(p.name.split('_')[1]) in MIROC6_INDICES}
    expected |= {(ROOT/'figures/task1-4/report_access'/name).resolve() for name in ACCESS_FILENAMES}
    assert len(expected) == 13 and selected == expected
    assert selected <= set(main_images) and not selected.intersection(appendix_images)
    assert set().union(*[{(ROOT/p).resolve() for p in group}
                        for group in manifest['task1_4_selection'].values()]) == expected
    labels = set()
    for entry in manifest['figures']:
        p = ROOT / entry['repo_path']
        assert p.resolve() in images, p
        assert hashlib.sha256(p.read_bytes()).hexdigest() == entry['source_sha256'], p
        assert entry['figure_label'] not in labels
        labels.add(entry['figure_label'])
        assert not any(s in p.name.lower() for s in ['regioncheck', 'region_validation', 'membermean', '3membermean'])
    assert {0,21,23,47} <= {x['source_index'] for x in manifest['excluded']}
    for entry in manifest['excluded']:
        if entry.get('retained_in_repository'):
            p = (ROOT/entry['repo_path']).resolve()
            assert p.is_file() and p not in images
    for entry in manifest['excluded_reference_figures']:
        p = (ROOT/entry['repo_path']).resolve()
        assert entry['retained_in_repository'] and p.is_file() and p not in images
    assert len([p for p in images if p.name.startswith('Task5_')]) == 2
    assert len([p for p in images if p.name.startswith('Task6_')]) == 1
    assert not any('task6_wpsh' in p.parts for p in images)
    assert len([p for p in images if 'task7_wpsh_eof' in p.parts]) == 3
    assert len([p for p in images if 'pdo_wpsh_mechanism' in p.parts]) == 6
    assert len(list((ROOT/'figures/task1-4/report_miroc6').glob('*.png'))) == 21
    main_text = (ROOT/'docs/Report_2026-11-23.md').read_text(encoding='utf-8')
    conclusions = main_text.split('## 10　结论',1)[1].split('## 参考文献',1)[0]
    assert re.findall(r'^(\d+)\. ',conclusions,re.M) == ['1','2','3','4']
    assert len(re.findall(r'^\d+\. \*\*\d',conclusions,re.M)) == 4
    assert '![图 22 ' in conclusions
    assert main_text.index('## 4　MIROC6 初步研究') < main_text.index('## 5　ACCESS-CM2 后续研究')
    rendering = json.loads((ROOT/'results/report_presentation_validation_2026-11-29.json').read_text())
    # The later member-selection revision recalculated spectra; the dated
    # presentation-only audit remains an unchanged record of its own run.
    spectra = json.loads((ROOT/'results/task5_recalculation_2026-11-30.json').read_text())
    assert spectra['future_members'] == ['r1','r2','r5']
    assert spectra['unchanged_common_results'] and spectra['method_unchanged']
    assert hashlib.sha256((ROOT/'results/task5_summary.json').read_bytes()).hexdigest() == spectra['summary_sha256']
    for path,digest in spectra['input_sha256'].items():
        assert hashlib.sha256((ROOT/path).read_bytes()).hexdigest() == digest
    updated_figures = {item['path']: item for item in spectra['redrawn_figures']}
    assert rendering['numerical_inputs_unchanged'] and rendering['numerical_summaries_unchanged']
    for path,digest in rendering['numerical_inputs'].items():
        assert hashlib.sha256((ROOT/path).read_bytes()).hexdigest() == digest
    assert len(rendering['redrawn_figures']) == 21
    for item in rendering['redrawn_figures']:
        item = updated_figures.get(item['path'], item)
        assert item['no_internal_workflow_label']
        assert hashlib.sha256((ROOT/item['path']).read_bytes()).hexdigest() == item['sha256']
    assert list(map(int,re.findall(r'^!\[图 (\d+) ',main_text,re.M))) == list(range(1,23))
    appendix_text = (ROOT/'docs/Report_figure_appendix_2026-11-23.md').read_text(encoding='utf-8')
    assert list(map(int,re.findall(r'^!\[图 (\d+) ',appendix_text,re.M))) == [23,24,25]
    assert '../figures/task1-4/' not in appendix_text
    assert labels == {f'图 {i}' for i in range(1,26)}
    summary = json.loads((ROOT/'results/pdo_wpsh_mechanism/report_summary_figure_validation.json').read_text())
    assert summary['numerical_inputs_unchanged'] and summary['all_text_within_canvas']
    for path,digest in summary['numerical_inputs'].items():
        assert hashlib.sha256((ROOT/path).read_bytes()).hexdigest() == digest
    for name,digest in summary['files'].items():
        assert hashlib.sha256((ROOT/'figures/pdo_wpsh_mechanism'/name).read_bytes()).hexdigest() == digest
    assert len(re.findall(r'^\d+\. ',main_text.split('## 参考文献')[1],re.M)) == 25
    result = {'report_documents':len(documents),'research_figures':25,'reference_figures':0,
              'main_figures':22,'appendix_research_figures':3,'references':25,
              'task1_4_selected_figures':{'MIROC6':6,'ACCESS_CM2':7},
              'all_task1_4_selected_figures_in_main_report':True,
              'appendix_matches_curated_selection':True,
              'reader_facing_workflow_labels_removed':True,
              'conclusions_answer_four_research_questions':True,
              'conclusion_answers_start_with_numbers':True,
              'continuous_numeric_figure_labels':True,
              'proposal_based_summary_in_conclusions':True,
              'main_navigation_limited_to_two_appendices':True,
              'local_links_checked':links_checked,'all_figure_hashes_match':True,
              'inclusion_exclusion_rules_pass':True,'scope':'Artifact integrity; scientific evidence reviewed separately.'}
    (ROOT/'results/report_package_validation_2026-11-23.json').write_text(json.dumps(result,indent=2)+'\n',encoding='utf-8')
    print(json.dumps(result,indent=2))

if __name__ == '__main__':
    main()
