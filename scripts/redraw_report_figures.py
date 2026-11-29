"""Redraw selected report panels with research titles, using saved numerical results.

Internal filenames remain stable. No original SST, precipitation or wind data
are recomputed, and no raster image is edited. Numerical input hashes and the
rendered text audit are recorded for this presentation-only revision.
"""
from pathlib import Path
import hashlib
import json
import re

import numpy as np
import pandas as pd
import xarray as xr
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.figure import Figure
from matplotlib.text import Text
from PIL import Image

ROOT = Path(__file__).resolve().parents[1]
RES = ROOT/'results'
AUDIT = RES/'report_presentation_validation_2026-11-29.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def access_future():
    from task4_future import FIG, MEMBERS, SCENARIOS, grid_maps, pc_grid
    cells = [(s,m) for s in SCENARIOS for m in MEMBERS]
    data = {}
    for s,m in cells:
        with xr.open_dataset(RES/f'task4_{s}_{m}.nc') as ds:
            data[s,m] = ds.load()
    grid_maps(
        [(data[c].pdo_eof.values,data[c].lat.values,data[c].lon.values) for c in cells],
        [f'{s} {m} EOF1 ({data[s,m].attrs["pdo_eof1_varfrac"]*100:.0f}%)' for s,m in cells],
        FIG/'Task4_T4-1_Future_PDO_EOF1_by_member.png',
        'Future PDO EOF1 Covariance Patterns (r1–r5)\nACCESS-CM2 2015–2100  (°C per normalized PC1)',
        'RdBu_r','°C per normalized PC1',east_china=False)
    pdos=[dict(pc_raw=pd.Series(data[c].pdo_pc.values,index=pd.DatetimeIndex(data[c].time.values)),
               pc_smooth=pd.Series(data[c].pdo_pc_smooth.values,index=pd.DatetimeIndex(data[c].time.values))) for c in cells]
    pc_grid(pdos,[f'{s} {m} PC1  (pos={data[s,m].attrs["n_pos"]}yr  neg={data[s,m].attrs["n_neg"]}yr)' for s,m in cells],
            FIG/'Task4_T4-2_Future_PC1_by_member.png',
            'Future PDO PC1 and 9-yr Running Mean (r1–r5)\nACCESS-CM2 2015–2100')
    grid_maps([(data[c].rain_diff.values,data[c].rlat.values,data[c].rlon.values) for c in cells],
              [f'{s} {m} (Pos$-$Neg)' for s,m in cells],
              FIG/'Task4_T4-6_Composite_Difference_by_member.png',
              'JJA Rainfall Composite Difference (Pos$-$Neg) by member\nACCESS-CM2 2015–2100',
              'BrBG','mm/day')


def contours():
    from task6_wpsh import MEMBERS, SCENARIOS, THRESH, phase_years, composites, area_frac, eq_thresh, west_edge, plot_results
    comps={}
    for key in ['obs']+[f'{s}_{m}' for s in ['historical']+SCENARIOS for m in MEMBERS]:
        with xr.open_dataset(RES/f'task6_wpsh/{key}.nc') as ds:
            yearly=ds.z500_jja.sortby('lat').load()
        if key=='obs':
            ck='obs'; phase=RES/'task2_obs.nc'
        else:
            s,m=key.split('_');ck=(s,m)
            phase=RES/(f'task2_{m}.nc' if s=='historical' else f'task4_{s}_{m}.nc')
        comps[ck]=composites(yearly,*phase_years(phase))
    frac=area_frac(comps['obs']['clim'],THRESH)
    thresholds={k:round(eq_thresh(c['clim'],frac),1) for k,c in comps.items() if k!='obs'}
    summary=json.loads((RES/'task6_summary.json').read_text())
    for (s,m),threshold in thresholds.items():
        expected=summary[f'{s}_equivalent_threshold'][m]
        assert threshold==expected['threshold_gpm']
        for phase in ['pos','neg']:
            assert west_edge(comps[s,m][phase],threshold)==expected[f'west_edge_{phase}']
    plot_results(comps,frac,thresholds)


def main():
    inputs=sorted(set(
        list((RES/'miroc6_report').glob('*.npz'))+
        list(RES.glob('task1_pdo_*.nc'))+list(RES.glob('task2_*.nc'))+list(RES.glob('task4_*.nc'))+
        [RES/f'task6_wpsh/{tag}.nc' for tag in ['obs']+[f'{s}_{m}' for s in ['historical','ssp245','ssp585'] for m in ['r1','r2','r5']]]+
        [RES/f'pdo_wpsh_mechanism/{name}.csv' for name in ['associations','path_products','task7_uncertainty']]))
    before={p.relative_to(ROOT).as_posix():sha(p) for p in inputs}
    summaries={name:json.loads((RES/name).read_text()) for name in ['task1_summary.json','task5_summary.json','task6_summary.json']}
    saved=[]
    original_save=Figure.savefig

    def checked_save(fig,path,*args,**kwargs):
        texts=[obj.get_text() for obj in fig.findobj(Text) if obj.get_text()]
        assert not any(re.search(r'\bTask\s*\d',s,re.I) for s in texts),path
        result=original_save(fig,path,*args,**kwargs)
        path=Path(path)
        if path.suffix.lower()=='.png':
            saved.append(dict(path=path.relative_to(ROOT).as_posix(),sha256=sha(path),
                              title=fig._suptitle.get_text() if fig._suptitle else '',
                              text_elements_checked=len(texts),no_internal_workflow_label=True))
            print(f'Redrawn {path.name}',flush=True)
        return result

    Figure.savefig=checked_save
    try:
        import miroc6_report as miroc
        miroc.plot_historical([miroc.load_case(f'historical_r{i}') for i in range(1,11)],miroc.load_case('observation'),selected_only=True)
        miroc.plot_future(selected_only=True)
        import task1_compare, task2_composite_grid, task4_historical_comparison, task5_spectrum
        task1_compare.main();plt.close('all')
        task2_composite_grid.main()
        access_future()
        task4_historical_comparison.main()
        task5_spectrum.main()
        contours()
        import plot_pdo_wpsh_mechanism as mech
        associations=pd.read_csv(RES/'pdo_wpsh_mechanism/associations.csv')
        mech.correlation_figure(associations)
        mech.paths_figure(associations)
        mech.future_figure()
    finally:
        Figure.savefig=original_save
        plt.close('all')
    assert len(saved)==21,len(saved)
    assert all(sha(ROOT/path)==digest for path,digest in before.items())
    for name,expected in summaries.items():
        assert json.loads((RES/name).read_text())==expected,name
    manifest_path=RES/'report_figure_manifest_2026-11-23.json'
    manifest=json.loads(manifest_path.read_text(encoding='utf-8'))
    for entry in manifest['figures']:
        path=ROOT/entry['repo_path']
        entry['source_sha256']=sha(path)
        with Image.open(path) as im:entry['image_size']=list(im.size)
    # Titles in the curated index follow the report, rather than internal filenames.
    for doc in ['Report_2026-11-23.md','Report_figure_appendix_2026-11-23.md']:
        from urllib.parse import unquote
        for alt,target in re.findall(r'!\[([^\]]+)\]\(([^)]+)\)',(ROOT/'docs'/doc).read_text(encoding='utf-8')):
            path=(ROOT/'docs'/unquote(target)).resolve()
            match=re.match(r'(图 [MA]?\d+)\s+(.+)',alt)
            if match:
                for entry in manifest['figures']:
                    if (ROOT/entry['repo_path']).resolve()==path:
                        entry['figure_label'],entry['title']=match.groups()
    manifest_path.write_text(json.dumps(manifest,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
    AUDIT.write_text(json.dumps(dict(numerical_inputs=before,numerical_inputs_unchanged=True,
                    numerical_summaries_unchanged=True,redrawn_figures=saved),indent=2)+'\n',encoding='utf-8')
    print(f'Validated {len(inputs)} unchanged numerical inputs and {len(saved)} figure titles.',flush=True)


if __name__=='__main__':
    main()
