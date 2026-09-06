#!/usr/bin/env python3
"""Create an explanatory EJPC graphical-abstract draft.

This enhancement graphic deliberately contains no hazard ratios, P values, or
causal claims. It explains the score construction and its evidence boundary.
"""
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, FancyBboxPatch, FancyArrowPatch


ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / 'figures'

INK = '#25364A'
BLUE = '#4D86B8'
TEAL = '#4E9B91'
ROSE = '#C96A7B'
PALE_BLUE = '#EAF2F8'
PALE_TEAL = '#E8F5F2'
PALE_ROSE = '#FBEDEF'
PALE_GRAY = '#F4F6F8'
GRAY = '#687785'


def rounded_box(ax, x, y, width, height, color, title, body, title_color=INK):
    box = FancyBboxPatch(
        (x, y), width, height,
        boxstyle='round,pad=0.02,rounding_size=0.04',
        linewidth=1.5, edgecolor=color, facecolor='white', zorder=2,
    )
    ax.add_patch(box)
    ax.text(x + width / 2, y + height - 0.11, title, ha='center', va='top',
            fontsize=13, weight='bold', color=title_color, zorder=3)
    ax.text(x + width / 2, y + height / 2 - 0.05, body, ha='center', va='center',
            fontsize=10.5, color=INK, linespacing=1.45, zorder=3)


def arrow(ax, x1, y1, x2, y2, color=GRAY):
    ax.add_patch(FancyArrowPatch(
        (x1, y1), (x2, y2), arrowstyle='-|>', mutation_scale=18,
        linewidth=1.8, color=color, zorder=1,
    ))


fig, ax = plt.subplots(figsize=(12, 5.6), dpi=300)
fig.patch.set_facecolor('white')
ax.set_xlim(0, 12)
ax.set_ylim(0, 5.6)
ax.axis('off')

fig.suptitle('Routine biomarker network distance and mortality association',
             x=0.5, y=0.965, fontsize=19, weight='bold', color=INK)
fig.text(0.5, 0.912,
         'A binational population-cohort analysis: interpretation is exploratory, not a clinical prediction tool',
         ha='center', va='center', fontsize=10.5, color=GRAY)

# Panel 1: inputs
rounded_box(ax, 0.45, 1.35, 3.05, 2.8, BLUE,
            '1. Routine inputs',
            'Lipids\nInflammation marker when available\nBlood pressure and BMI\nGlucose and creatinine where available')
for x, y, c in [(0.92, 3.55, BLUE), (1.35, 3.55, TEAL), (1.78, 3.55, ROSE),
                (1.14, 3.14, TEAL), (1.57, 3.14, BLUE)]:
    ax.add_patch(Circle((x, y), 0.12, facecolor=c, edgecolor='white', linewidth=1.0, zorder=4))

# Panel 2: method
rounded_box(ax, 4.48, 1.35, 3.05, 2.8, TEAL,
            '2. Network distance',
            'Compare each biomarker pattern\nwith a healthy reference\nusing covariance structure')
for x, y, c, size in [(5.20, 3.45, TEAL, 0.18), (5.52, 3.63, BLUE, 0.13),
                      (5.79, 3.33, ROSE, 0.13), (6.06, 3.63, TEAL, 0.12),
                      (6.25, 3.22, BLUE, 0.11)]:
    ax.add_patch(Circle((x, y), size, facecolor=c, edgecolor='white', linewidth=0.8, zorder=4))
ax.add_patch(Circle((6.67, 3.72), 0.16, facecolor='white', edgecolor=ROSE, linewidth=2, zorder=4))
ax.text(6.67, 3.72, 'DM', ha='center', va='center', fontsize=7.4, weight='bold', color=ROSE, zorder=5)

# Panel 3: evidence and boundary
rounded_box(ax, 8.51, 1.35, 3.05, 2.8, ROSE,
            '3. Observed association',
            'CHARLS and NHANES cohorts\nHigher DM was associated\nwith mortality')
ax.text(10.04, 2.08, 'External validation against established\ncardiovascular risk models is required',
        ha='center', va='center', fontsize=9.2, color=ROSE, weight='bold', zorder=4)

arrow(ax, 3.63, 2.75, 4.31, 2.75)
arrow(ax, 7.66, 2.75, 8.34, 2.75)

# Evidence boundary strip
boundary = FancyBboxPatch((0.72, 0.38), 10.56, 0.53,
                          boxstyle='round,pad=0.02,rounding_size=0.08',
                          linewidth=0, facecolor=PALE_GRAY, zorder=0)
ax.add_patch(boundary)
ax.text(6.0, 0.645,
        'Evidence boundary: observational association only - no claim of causal effect, clinical reclassification, or treatment benefit',
        ha='center', va='center', fontsize=10.2, color=INK, weight='bold')

for x, color in [(1.12, PALE_BLUE), (5.12, PALE_TEAL), (9.12, PALE_ROSE)]:
    ax.add_patch(FancyBboxPatch((x, 4.43), 2.0, 0.27,
                                boxstyle='round,pad=0.01,rounding_size=0.04',
                                linewidth=0, facecolor=color, zorder=0))

plt.tight_layout(rect=(0, 0.02, 1, 0.88))
for ext in ('pdf', 'svg', 'png'):
    fig.savefig(OUT / f'graphical_abstract_EJPC_draft.{ext}', dpi=300,
                bbox_inches='tight', facecolor='white')
print('saved graphical abstract draft as PDF/SVG/PNG')
