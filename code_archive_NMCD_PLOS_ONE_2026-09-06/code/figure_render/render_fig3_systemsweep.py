#!/usr/bin/env python3
"""Figure 3: exploratory high-DM subgroup HR across marker-set breadth.

Values are read from the local, re-executed cycle-I/J analysis output.
"""
import json, matplotlib
from pathlib import Path
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / 'data' / 'validated_numbers.json'
FIGURES = ROOT / 'figures'
d = json.load(open(DATA, encoding='utf-8'))
p = d['cycIJ_pooled']['IJ_pooled']

# rows: lab3 -> full8 -> noCRP (adding systems), from pooled I+J
rows = [
    ('Lab-only\n(CRP+TC+HDL)',      p['lab3_crp_tc_hdl']),
    ('Full6\n(+SBP+DBP+BMI)',       p['full6_crp_tc_hdl_sbp_dbp_bmi']),
    ('Full8\n(+creatinine+glucose)',p['full8_+creat+glu']),
    ('Full6 no-CRP',                p['full6_nocrp']),
]
names = [r[0] for r in rows]
hrs   = [r[1]['HR'] for r in rows]
lows  = [r[1]['CI_low'] for r in rows]
highs = [r[1]['CI_high'] for r in rows]
ps    = [r[1]['P'] for r in rows]

# palette (memory: blue-purple-pink low saturation)
blue   = '#4C6EF5'
purple = '#7B5FA6'
pink   = '#D0637C'
mid_gray= '#8A8F98'

fig, ax = plt.subplots(figsize=(7.0, 5.1), dpi=300)
y = np.arange(len(names))[::-1]
cols = [blue, pink, pink, purple]
for yi, hr, lo, hi, c in zip(y, hrs, lows, highs, cols):
    ax.plot([lo, hi], [yi, yi], color=c, lw=2.2, zorder=3)
    ax.plot(hr, yi, 'o', color=c, ms=9, zorder=4)
    ax.text(hi*1.08, yi, f'{hr:.2f}', va='center', ha='left', fontsize=9, color=c, fontweight='bold')

ax.axvline(1, color=mid_gray, lw=1.2, ls=(0,(4,3)), zorder=1)
ax.set_xscale('log')
ax.set_xlim(0.4, 24)
ax.set_yticks(y)
ax.set_yticklabels(names, fontsize=10)
ax.set_xlabel('Hazard ratio: high-DM vs low-DM subgroup\n(all-cause mortality, log scale)', fontsize=11)
fig.suptitle('Exploratory high-DM subgroup association\nby marker-set breadth',
             fontsize=15, y=0.98)
fig.text(0.5, 0.855,
         'NHANES cycles I+J (N=5,761); operational low-risk proxy',
         ha='center', va='center', fontsize=9, style='italic', color='#555')
ax.spines[['top','right']].set_visible(False)
ax.grid(axis='x', color='#DDD', lw=0.7, zorder=0)
ax.set_axisbelow(True)
plt.tight_layout(rect=(0, 0, 1, 0.80))
plt.savefig(FIGURES / 'fig3_systemsweep_EJPC_draft.pdf')
plt.savefig(FIGURES / 'fig3_systemsweep_EJPC_draft.png', dpi=300)
plt.savefig(FIGURES / 'fig3_systemsweep_EJPC_draft.svg')
print('saved Figure 3 EJPC draft as PDF/PNG/SVG')
