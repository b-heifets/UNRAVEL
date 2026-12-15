"""Regression checks for compact cmis anatomical plots.

Run inside an installed UNRAVEL environment:
    python -m pytest tests/test_cmis_plot_layout.py -q
"""
from pathlib import Path
import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import pytest

from unravel.cluster_stats import mean_intensity_summary as cmis


def _anatomy(**overrides):
    result = {
        'general_region': 'Lobule II',
        'general_region_color': '#ffff99',
        'dominant_region': 'CENT2',
        'dominant_color': '#ffff99',
        'top_regions': 'CENT2 (75.8%); AQ (24.2%)',
        'top_region_colors': '#ffff99; #aaaaaa',
    }
    result.update(overrides)
    return result


def test_original_atlas_color_used_unless_very_light():
    assert cmis.readable_anatomy_color('#488acf') == '#488acf'
    assert cmis.readable_anatomy_color('#b99a61') == '#b99a61'
    adjusted = cmis.readable_anatomy_color('#ffff99')
    assert adjusted != '#ffff99'
    rgb = np.array(mpl.colors.to_rgb(adjusted))
    # A pale yellow stays recognizably yellow after selective darkening.
    assert rgb[0] >= rgb[2]


def test_compact_header_and_artist_widths():
    fig, ax = plt.subplots(figsize=(4.4, 4.1))
    try:
        rows = pd.DataFrame({'group': ['Control', 'Control', 'Treatment', 'Treatment'],
                             'mean_intensity': [0.1, 0.2, 1.0, .9]})
        cmis.draw_mean_barplot(ax, rows, ['Control', 'Treatment'], ['Control', 'Treatment'], 'Mean z-score')
        cmis.style_cluster_mean_axes(ax)
        cmis.layout_cluster_anatomy_header(fig, ax, 'Cluster: 16', _anatomy())
        assert fig.legends
        assert ax.get_position().y1 > .78  # More height than old 0.73.
        assert ax.get_position().x0 < .19  # Tighter left margin.
        assert all(p.get_linewidth() <= 1.01 for p in ax.patches)
        assert all(abs(s.get_linewidth()-1.0)<.01 for s in (ax.spines['left'],ax.spines['bottom']))
        assert fig.legends[0].legend_handles[0].get_facecolor()[:3] == pytest.approx(mpl.colors.to_rgb('#ffff99'))

        fig.canvas.draw()
        renderer = fig.canvas.get_renderer()
        legend = fig.legends[0].get_window_extent(renderer)
        title, subtitle = fig.texts[:2]
        assert subtitle.get_window_extent(renderer).y0 > legend.y1 - 2
        assert legend.y0 >= ax.get_window_extent(renderer).y1
    finally:
        plt.close(fig)


def test_long_subtitle_and_multiline_legend_no_overlap():
    anatomy = _anatomy(
        general_region='Very long anatomical cerebellar region name including multiple subdivisions',
        top_regions='Extremely long region abbreviation XYZ (42.1%); Region A (30%); Region B (27.9%)',
        top_region_colors='#ffff99; #444444; #aaaaaa',
    )
    fig, ax = plt.subplots()
    try:
        cmis.layout_cluster_anatomy_header(fig, ax, 'Cluster: 16', anatomy)
        fig.canvas.draw()
        renderer=fig.canvas.get_renderer()
        assert fig.texts[1].get_window_extent(renderer).y0 >= fig.legends[0].get_window_extent(renderer).y1-2
        assert fig.legends[0].get_window_extent(renderer).y0 >= ax.get_window_extent(renderer).y1 - 2
    finally:
        plt.close(fig)


def test_plot_data_produces_pdf(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    groups={'F-control':[.17,.29,.23,.33], 'F-SD':[.75,.92,.96],
            'M-control':[-.11,.3,.25,-.06], 'M-SD':[-.2,.04,.06]}
    df=pd.DataFrame([{'cluster_ID':16,'group':group, 'mean_intensity':v}
                     for group,values in groups.items() for v in values])
    result=cmis.plot_data(df,16,order=list(groups),labels=list(groups),
                          test_type='tukey',ylabel='Mean z-score',anatomy=_anatomy(),
                          measure_name='z')
    assert not result.empty
    files=list(Path('cluster_mean_z_summary').glob('*cluster_16.pdf'))
    assert len(files)==1 and files[0].stat().st_size>1000
