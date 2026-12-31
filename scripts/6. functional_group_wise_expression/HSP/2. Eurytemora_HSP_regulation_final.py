from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter

P = Path(__file__).resolve().parent
matches = sorted(P.glob('1. Eurytemora_HSP_subfamily_regulation_summary*.csv'))
if not matches:
    raise FileNotFoundError('Place the HSP subfamily regulation summary CSV beside this script.')
d = pd.read_csv(matches[0])
required = {'contrast','hsp_subfamily','Upregulated','Downregulated'}
if not required.issubset(d.columns):
    raise ValueError(f'Missing columns: {sorted(required-set(d.columns))}')
for col in ['Upregulated','Downregulated']:
    d[col] = pd.to_numeric(d[col],errors='raise')
if d.duplicated(['contrast','hsp_subfamily']).any():
    raise ValueError('Duplicate contrast/subfamily rows: aggregate or resolve before plotting.')
contrasts = [c for c in ['Warm vs Control','Hot vs Control','Hot vs Warm'] if c in set(d.contrast)]
contrasts += [c for c in d.contrast.unique() if c not in contrasts]
subfamilies = list(dict.fromkeys(d.hsp_subfamily))
fig, axes = plt.subplots(1,len(contrasts),figsize=(17.5,7.6),sharey=True)
fig.subplots_adjust(left=.23,right=.985,bottom=.17,top=.73,wspace=.24)
axes = np.atleast_1d(axes)
plt.rcParams['font.family'] = 'Arial'
blue,red = '#0072B2','#D55E00'
max_count = max(d[['Upregulated','Downregulated']].max())
lim = max_count * 1.32
for ax, contrast in zip(axes,contrasts):
    t = d[d.contrast.eq(contrast)].set_index('hsp_subfamily').reindex(subfamilies).fillna(0)
    y = np.arange(len(subfamilies))
    ax.barh(y,-t['Downregulated'].to_numpy(),height=.67,color=blue,label='Downregulated')
    ax.barh(y,t['Upregulated'].to_numpy(),height=.67,color=red,label='Upregulated')
    ax.axvline(0,color='#444444',lw=.9)
    ax.set_title(contrast,fontsize=14,fontweight='bold',pad=14)
    ax.set_xlim(-lim,lim)
    ax.set_yticks(y,subfamilies,fontsize=11,fontweight='bold')
    ax.invert_yaxis()
    ax.xaxis.set_major_formatter(FuncFormatter(lambda x,pos: f'{abs(int(x))}'))
    ax.tick_params(axis='x',labelsize=10)
    ax.grid(axis='x',alpha=.15)
    ax.set_axisbelow(True)
    for spine in ax.spines.values():spine.set_visible(False)
    for i,(down,up) in enumerate(zip(t['Downregulated'],t['Upregulated'])):
        if down: ax.text(-down-max_count*.035,i,f'{int(down)}',ha='right',va='center',fontsize=9,fontweight='bold')
        if up: ax.text(up+max_count*.035,i,f'{int(up)}',ha='left',va='center',fontsize=9,fontweight='bold')
fig.suptitle('Eurytemora affinis | HSP-associated regulation',fontsize=20,fontweight='bold',y=.975)

handles=[plt.Rectangle((0,0),1,1,color=blue),plt.Rectangle((0,0),1,1,color=red)]

output=P/'Eurytemora_HSP_subfamily_diverging_bars.png'

# Legend centered above the middle panel
from matplotlib.patches import Patch

legend_handles = [
    Patch(facecolor=blue, label="Downregulated"),
    Patch(facecolor=red, label="Upregulated")
]

axes[1].legend(
    handles=legend_handles,
    loc="lower center",
    bbox_to_anchor=(0.5, 1.18),
    ncol=2,
    frameon=False,
    fontsize=13
)

# X-axis label directly below middle panel
axes[1].set_xlabel(
    "Number of Transcripts",
    fontsize=15,
    fontweight="bold",
    labelpad=30
)

# Center main title at the top of the entire figure
if fig._suptitle is not None:
    fig._suptitle.set_position((0.5, 0.98))
    fig._suptitle.set_ha("center")


# Main title centered above the legend
if fig._suptitle is not None:
    fig._suptitle.set_position((0.5, 0.98))
    fig._suptitle.set_ha("center")

# Legend centered beneath the title, above the middle panel
legend = axes[1].get_legend()
if legend is not None:
    legend.set_loc("lower center")
    legend.set_bbox_to_anchor((0.5, 1.12))

fig.savefig(output,dpi=int(__import__('os').environ.get('HSP_DPI','1200')),bbox_inches='tight',pad_inches=.12)
plt.close(fig)
print('Saved:',output)
