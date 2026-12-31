#!/usr/bin/env python3
"""Nutrient functional-family bubble plot adapted from the supplied warming script.
Place beside '1. Eurytemora_nutrient_family_regulation_summary.csv'.
Saves PNG and editable SVG in the same directory.
"""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm
from matplotlib.cm import ScalarMappable

HERE = Path(__file__).resolve().parent
INPUT = HERE / '1. Eurytemora_nutrient_family_regulation_summary.csv'
if not INPUT.exists():
    candidates = sorted(HERE.glob('*Eurytemora_nutrient_family_regulation_summary*.csv'))
    if len(candidates) == 1:
        INPUT = candidates[0]
    else:
        raise FileNotFoundError(f'Cannot uniquely locate nutrient summary CSV in {HERE}: {candidates}')

OUT = HERE / 'Eurytemora_nutrient_bubble_plot_original_style'
df = pd.read_csv(INPUT)
required = {'contrast', 'functional_family', 'unique_transcripts', 'median_log2FoldChange'}
if not required.issubset(df.columns):
    raise ValueError(f'Missing columns: {sorted(required - set(df.columns))}')
contrasts = ['High_P_vs_Control', 'Moderate_P_vs_Control', 'High_P_vs_Moderate_P']
families = df.loc[df['contrast'] == contrasts[0], 'functional_family'].tolist()
if len(families) != 9 or len(set(families)) != 9:
    raise ValueError('Expected nine distinct functional families for High_P_vs_Control')
if df.duplicated(['contrast', 'functional_family']).any():
    raise ValueError('Duplicate contrast/family pairs')
values = df.set_index(['contrast', 'functional_family'])
for c in contrasts:
    for f in families:
        if (c, f) not in values.index:
            raise ValueError(f'Missing row: {c} / {f}')
if df.loc[df['contrast'].isin(contrasts), ['unique_transcripts', 'median_log2FoldChange']].isna().any().any():
    raise ValueError('Missing bubble counts or fold changes')

plt.rcParams.update({'font.family': 'DejaVu Sans', 'svg.fonttype': 'none', 'axes.unicode_minus': True})
fig = plt.figure(figsize=(15.04, 10.09), facecolor='white')
ax = fig.add_axes([0.311, 0.183, 0.537, 0.625])
for i in range(len(families)):
    if i % 2 == 0:
        ax.axhspan(i - .5, i + .5, color='#F2F5F8', zorder=0)
for x in range(len(contrasts)):
    ax.axvline(x, color='#E1E8EF', lw=1, zorder=1)

cmap = LinearSegmentedColormap.from_list('blue_white_orange', ['#3676AC', '#F8FAFC', '#C94E27'])
max_abs = max(0.85, float(np.nanmax(np.abs(df.loc[df['contrast'].isin(contrasts), 'median_log2FoldChange']))))
limit = np.ceil(max_abs * 10) / 10
norm = TwoSlopeNorm(vmin=-limit, vcenter=0, vmax=limit)
SIZE_FACTOR = 1.85
for x, c in enumerate(contrasts):
    for y, f in enumerate(families):
        r = values.loc[(c, f)]
        n = float(r['unique_transcripts'])
        fc = float(r['median_log2FoldChange'])
        ax.scatter(x, y, s=n * SIZE_FACTOR, c=[fc], cmap=cmap, norm=norm,
                   edgecolors='white', linewidths=1.6, zorder=3)
        rgba = cmap(norm(fc))
        luminance = .2126 * rgba[0] + .7152 * rgba[1] + .0722 * rgba[2]
        ax.text(x, y, f'{fc:+.2f}', ha='center', va='center', fontsize=12.2,
                fontweight='bold', color='white' if luminance < .66 else '#183044', zorder=4)

ax.set_xlim(-.55, 2.55)
ax.set_ylim(len(families) - .5, -.5)
ax.set_yticks(range(len(families)), families, fontsize=13.8)
ax.set_xticks(range(3), ['High P vs Control', 'Moderate P vs Control', 'High P vs Moderate P'],
              fontsize=12.5, fontweight='bold')
ax.tick_params(axis='both', length=0, pad=12)
for spine in ax.spines.values():
    spine.set_visible(False)

fig.text(.021, .953, 'FUNCTIONAL TRANSCRIPT RESPONSES', fontsize=14.3, fontweight='bold', color='#4C7189')
fig.text(.021, .903, r'$\it{Eurytemora\ affinis}$  |  Nutrient experiment',
         fontsize=26, fontweight='bold', color='#122D42')
fig.text(.021, .858, 'Median log₂ fold change across functional families', fontsize=16, color='#587185')
fig.text(.885, .784, 'REGULATION', fontsize=12.6, fontweight='bold', color='#365B73')
cax = fig.add_axes([.893, .367, .024, .365])
cb = fig.colorbar(ScalarMappable(norm=norm, cmap=cmap), cax=cax)
cb.set_label('Median log₂ fold change', fontsize=12, labelpad=12)
cb.outline.set_visible(False)
cb.ax.tick_params(length=0, labelsize=10.5)
fig.text(.885, .284, 'TRANSCRIPTS', fontsize=12.6, fontweight='bold', color='#365B73')
legax = fig.add_axes([.88, .09, .11, .18])
legax.set_xlim(0, 1)
legax.set_ylim(0, 1)
legax.axis('off')
for count, y in [(100, .78), (300, .48), (600, .15)]:
    legax.scatter(.25, y, s=count * SIZE_FACTOR, color='#9CAEBB',
                  edgecolors='white', linewidths=1.2)
    legax.text(.56, y, str(count), va='center', fontsize=12, color='#38576C')
fig.text(.021, .066, 'Bubble area = unique transcripts per family  •  Values inside bubbles = median log₂ fold change',
         fontsize=12.2, color='#47677E')
fig.text(.021, .036, 'Descriptive summaries; statistical significance is not indicated.',
         fontsize=11.5, color='#6D8599')
for suffix in ('png', 'svg'):
    dest = OUT.with_suffix('.' + suffix)
    fig.savefig(dest, dpi=600 if suffix == 'png' else 300, facecolor='white')
    print('Saved:', dest)
plt.close(fig)
