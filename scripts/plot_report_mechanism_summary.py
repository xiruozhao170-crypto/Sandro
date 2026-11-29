"""Draw the proposal-to-results scientific schematic from saved statistics.

The proposal's positive/negative PDO contrast is a conceptual reference, not
an estimated causal model. No numerical analysis is changed by this renderer.
"""
from pathlib import Path
import hashlib
import json

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Ellipse, FancyArrowPatch, FancyBboxPatch
from matplotlib.text import Text
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / 'results/pdo_wpsh_mechanism'
FIG = ROOT / 'figures/pdo_wpsh_mechanism'
NAME = 'M4_Mechanism_path_audit'


def _draw_summary():
    inputs = [OUT/f'{name}.csv' for name in
              ['associations', 'physical_links', 'column_links', 'task7_uncertainty', 'path_products']]
    before = {p.relative_to(ROOT).as_posix(): hashlib.sha256(p.read_bytes()).hexdigest() for p in inputs}
    a, physical, column, future, paths = [pd.read_csv(p) for p in inputs]
    select = lambda frame, case, test: frame[(frame.case == case) & (frame.test == test)].iloc[0]
    direct = select(a, 'obs_era5', 'pdo_wpsh_adjusted')
    rain = select(a, 'obs_era5', 'wpsh_rain_yangtze')
    model = a[a.case.str.startswith('access_') & (a.test == 'wpsh_rain_yangtze')]
    qv = physical[physical.test == 'wpsh_to_qv']
    convergence = column[column.test == 'mfc_to_rain_given_wpsh']
    wpsh_mfc = select(column, 'obs_era5', 'wpsh_to_mfc')
    indirect = paths[(paths.case == 'obs_era5') & (paths.region == 'yangtze') & (paths.block == 5)].iloc[0]
    assert len(model) == 9 and (model.r > 0).all() and (model.q_bh < .05).all() and (model.r_lo > 0).all()

    ink, muted, edge = '#203448', '#647384', '#cbd6de'
    teal, pale, orange = '#147a72', '#eaf5f1', '#b27327'
    red, blue = '#d56b61', '#3e8db8'
    plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 11,
                         'savefig.facecolor': 'white', 'pdf.fonttype': 42})
    fig = plt.figure(figsize=(17, 12.8), facecolor='white')
    ax = fig.add_axes([0, 0, 1, 1]); ax.set(xlim=(0, 1), ylim=(0, 1)); ax.axis('off')
    texts = []

    def text(x, y, s, size=11, color=ink, weight='normal', ha='center', va='center'):
        t = ax.text(x, y, s, fontsize=size, color=color, weight=weight,
                    ha=ha, va=va, linespacing=1.35)
        texts.append(t)
        return t

    def box(x, y, w, h, color='white', border=edge, radius=.008, lw=1.15):
        ax.add_patch(FancyBboxPatch((x, y), w, h,
                     boxstyle=f'round,pad=0,rounding_size={radius}', fc=color, ec=border, lw=lw))

    def arrow(start, end, color=teal, dashed=False, scale=17, lw=2):
        ax.add_patch(FancyArrowPatch(start, end, arrowstyle='-|>', mutation_scale=scale,
                     lw=lw, color=color, linestyle=(0, (4, 3)) if dashed else '-',
                     shrinkA=2, shrinkB=2))

    text(.5, .973, 'PDO–EASM: from the proposal to the project findings', 20, weight='bold')
    text(.035, .927, '(a) Proposal framework', 14, weight='bold', ha='left')
    text(.965, .927, 'A phase-based hypothesis for East China summer rainfall', 11, muted, ha='right')

    for x, positive in [(.035, True), (.52, False)]:
        w = .445; cx = x+w/2
        box(x, .606, w, .296, '#f8fafc')
        text(cx, .878, 'Positive PDO' if positive else 'Negative PDO', 15,
             red if positive else blue, 'bold')
        center, flank = (blue, red) if positive else (red, blue)
        ax.add_patch(Ellipse((cx, .816), .29, .068, fc='#edf3f7', ec=edge, lw=1))
        ax.add_patch(Ellipse((cx, .816), .20, .055, fc=center, ec='none'))
        for dx in [-.115, .115]:
            ax.add_patch(Ellipse((cx+dx, .816), .060, .044, fc=flank, ec='none'))
            text(cx+dx, .816, 'Warm' if positive else 'Cool', 9, 'white', 'bold')
        text(cx, .816, 'Cool' if positive else 'Warm', 11, 'white', 'bold')
        text(cx, .767, 'North Pacific SST pattern', 10, muted)
        arrow((cx, .754), (cx, .737), muted, True, 13, 1.3)
        box(x+.052, .685, .341, .050, '#f0f3f6')
        text(cx, .710, ('Proposed: stronger WPSH / weaker EASM' if positive else
                       'Proposed: weaker WPSH / stronger EASM'), 10.5)
        arrow((cx, .682), (cx, .663), muted, True, 13, 1.3)
        for j, region in enumerate(['North China', 'Yangtze', 'South China']):
            wet = (j == 1) if positive else (j != 1)
            bx = x+.021+j*.138
            box(bx, .619, .127, .042, '#dceff5' if wet else '#fff0d9',
                '#8db7c9' if wet else '#dfbb81', radius=.004, lw=.8)
            text(bx+.0635, .640, region+'\n'+('WET' if wet else 'DRY'), 9.5,
                 '#216184' if wet else '#975e18')

    text(.035, .575, '(b) Project findings: the clearest link is WPSH–Yangtze rainfall',
         14, weight='bold', ha='left')
    text(.035, .548, 'Coefficients below are conditional correlations; controls and time windows are given in the caption.',
         10, muted, ha='left')

    # Main pathway. Arrow direction organizes the physical explanation; it does
    # not turn contemporaneous conditional associations into causal estimates.
    box(.035, .400, .220, .083, '#f4f6f8')
    text(.145, .451, 'PDO background', 14, weight='bold')
    text(.145, .421, 'Period and member dependent', 10, muted)
    box(.405, .400, .190, .083, pale, teal)
    text(.500, .451, 'WPSH', 16, teal, 'bold')
    text(.500, .421, 'Annual circulation variability', 10)
    box(.745, .400, .220, .083, pale, teal)
    text(.855, .451, 'Yangtze rainfall', 14, teal, 'bold')
    text(.855, .421, 'ERA5 + ACCESS evidence', 10)
    arrow((.258, .441), (.402, .441), muted, True)
    text(.330, .503, f'ERA5 r = {direct.r:.3f}\nNo common sign across cases', 9.7, muted)
    arrow((.598, .441), (.742, .441), teal)
    text(.670, .503, f'ACCESS: {len(model)}/9 positive\nr = {model.r.min():.3f}–{model.r.max():.3f}', 10.5, teal, 'bold')
    text(.670, .411, f'ERA5 r = {rain.r:.3f}', 10, teal)

    # Two separately estimated physical links, with no invented transport-to-
    # convergence coefficient or closed-budget interpretation.
    box(.405, .229, .190, .073, '#f3f8fb', '#95b6c9')
    text(.500, .266, 'Northward moisture\ntransport west of WPSH', 11)
    arrow((.500, .397), (.500, .305), teal)
    text(.487, .349, f'r = {qv.r.min():.3f}–{qv.r.max():.3f}\nThree reanalysis cases', 10,
         teal, ha='right')
    box(.745, .229, .220, .073, '#f3f8fb', '#95b6c9')
    text(.855, .266, 'Column moisture convergence\nover the Yangtze region', 11)
    arrow((.855, .305), (.855, .397), teal)
    text(.842, .349, f'r = {convergence.r.min():.3f}–{convergence.r.max():.3f}\nConvergence–rainfall', 10,
         teal, ha='right')
    arrow((.597, .401), (.743, .302), orange, True, 16, 1.6)
    text(.670, .267, f'WPSH–convergence\nERA5 r = {wpsh_mfc.r:.3f}\n95% CI includes zero', 9.5, orange)

    box(.035, .229, .290, .134, '#fbf8f3', '#dfc9a7')
    text(.052, .341, 'What changes in the future?', 11.5, orange, 'bold', ha='left')
    sd_change = (future.sd_ratio - 1) * 100
    assert (sd_change > 0).all()
    assert future.loc[future.sd_ratio_lo > 1, 'case'].tolist() == ['access_ssp585_r5']
    text(.052, .307, f'WPSH SD: +{sd_change.min():.1f}% to +{sd_change.max():.1f}%', 13, ink, 'bold', ha='left')
    text(.052, .270, 'Six estimates rise; only SSP585 r5 has\na 95% interval wholly above no change.', 10, ha='left')

    text(.035, .202,
         f'Full PDO → WPSH → rain path: ERA5 indirect association = {indirect.indirect:.3f}; '
         f'95% CI [{indirect.lo:.3f}, {indirect.hi:.3f}]. The full causal chain is not established.',
         10, muted, ha='left')
    arrow((.038, .174), (.072, .174), teal, False, 12, 1.7)
    text(.080, .174, 'More consistent conditional link', 9.5, ha='left')
    arrow((.345, .174), (.379, .174), muted, True, 12, 1.7)
    text(.387, .174, 'Proposal or sensitive link', 9.5, ha='left')
    text(.965, .174, 'Arrows do not imply proven causation', 9.5, muted, ha='right')

    box(.035, .052, .930, .090, '#eef3f7', edge)
    for x, title, detail in [(.180, 'MIROC6 finding', 'Rainfall patterns vary across members'),
                              (.500, 'ACCESS recheck', 'Member differences remain'),
                              (.820, 'Mechanism focus', 'WPSH + moisture + Yangtze rainfall')]:
        text(x, .109, title, 12, weight='bold')
        text(x, .078, detail, 10)
    arrow((.324, .096), (.353, .096), muted, False, 14, 1.5)
    arrow((.644, .096), (.673, .096), muted, False, 14, 1.5)
    text(.035, .024, 'EASM = East Asian summer monsoon; WPSH = western Pacific subtropical high. '
         'This project measures the rainfall response, not a separate EASM strength index.', 9, muted, ha='left')

    # Inspectable text audit and bounds check supplement manual visual review.
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    bounds = fig.bbox
    for t in texts:
        b=t.get_window_extent(renderer)
        assert b.x0 >= 0 and b.y0 >= 0 and b.x1 <= bounds.x1 and b.y1 <= bounds.y1, t.get_text()
    FIG.mkdir(exist_ok=True)
    for suffix in ['png', 'pdf', 'svg']:
        fig.savefig(FIG/f'{NAME}.{suffix}', dpi=240)
    assert all(hashlib.sha256((ROOT/p).read_bytes()).hexdigest() == h for p,h in before.items())
    audit = dict(numerical_inputs=before, numerical_inputs_unchanged=True,
        title=texts[0].get_text(), text_elements_checked=len(texts),
        no_internal_workflow_label=True, all_text_within_canvas=True,
        text_content=[t.get_text() for t in texts],
        proposal_reference='PDO-EASM Relationship Conceptual Scheme; embedded images 1, 4 and 5 in the project proposal',
        files={f'{NAME}.{s}': hashlib.sha256((FIG/f'{NAME}.{s}').read_bytes()).hexdigest()
               for s in ['png','pdf','svg']})
    (OUT/'report_summary_figure_validation.json').write_text(json.dumps(audit, indent=2)+'\n', encoding='utf-8')
    plt.close(fig)
    print('Rendered proposal-to-results summary from unchanged numerical inputs.', flush=True)


def draw_summary():
    # Do not change the style of other figures in the shared redraw workflow.
    with plt.rc_context():
        _draw_summary()


if __name__ == '__main__':
    draw_summary()
