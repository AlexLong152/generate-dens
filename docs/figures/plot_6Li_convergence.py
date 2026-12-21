#!/usr/bin/env python3
"""Convergence of 6Li with N_max, FC-SRG against the standard SRG: figure from 6Li-convergence.csv of this folder.

    python3 docs/figures/plot_6Li_convergence.py

writes 6Li-convergence.png next to the table and prints the change of every quantity per step of N_max.
"""
import os

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
BLUE, ORANGE, INK, GREY = '#257de0', '#f47230', '#1f2328', '#6e7781'
SETS = (('fc', 'FC-SRG 32→16 (default)', BLUE, 'o'),
        ('standard', r'standard: SRG evolved at the working $\hbar\omega$ (24 MeV)', ORANGE, 's'))
PUBLISHED, PUBLISHED_ERR = -31.32, 0.06
# column, title, axis label, unit of the step, where the note on the last step goes (above or below the last point)
PANELS = (('E_MeV', 'Ground-state energy', '$E$ (MeV)', 'MeV', {'fc': 'above', 'standard': 'above'}),
          ('n0_fm3', r'Two-nucleon density at pair momentum $p\to 0$', '$n$ (fm$^3$)', '%',
           {'fc': 'above', 'standard': 'below'}),
          ('A_1e-4_per_MeV', 'Two-nucleon Compton amplitude', r'$A$ at 60 MeV, 40° ($10^{-4}$ MeV$^{-1}$)', '%',
           {'fc': 'above', 'standard': 'below'}))


def read_table():
    """The table as a dict: set-up -> column name -> array (nan where the table has no entry)."""
    with open(os.path.join(HERE, '6Li-convergence.csv')) as f:
        rows = [line.strip().split(',') for line in f if line.strip() and not line.startswith('#')]
    names = rows[0]
    out = {}
    for key in sorted(set(r[0] for r in rows[1:])):
        mine = [r for r in rows[1:] if r[0] == key]
        out[key] = {name: np.array([float(r[i]) if r[i] else np.nan for r in mine]) for i, name in enumerate(names) if i}
    return out


def steps(x, unit):
    """Change from one N_max to the next: absolute for the energy, otherwise in per cent of the magnitude."""
    x = x[np.isfinite(x)]
    return np.diff(x) if unit == 'MeV' else 100.0 * np.diff(x) / np.abs(x[:-1])


def main():
    """Prints the steps and draws the three panels."""
    t = read_table()
    fig, axes = plt.subplots(1, 3, figsize=(13.2, 4.5))
    for ax, (col, title, ylabel, unit, where) in zip(axes, PANELS):
        if col == 'E_MeV':
            ax.axhspan(PUBLISHED - PUBLISHED_ERR, PUBLISHED + PUBLISHED_ERR, color=GREY, alpha=0.35, lw=0)
            ax.text(5.6, PUBLISHED - 0.16, 'published for this Hamiltonian: −31.32(6) MeV', color=INK, fontsize=10, va='top')
        for key, label, colour, marker in SETS:
            n, y = t[key]['N_max'], t[key][col]
            d = np.isfinite(y)
            st = steps(y, unit)
            print('%-16s %-9s' % (col, key), ' '.join(('%+.3f' if unit == 'MeV' else '%+.2f') % s for s in st), unit)
            ax.plot(n[d], y[d], color=colour, lw=2, marker=marker, ms=6.5, mec='white', mew=1, label=label)
            last = ('%+.2f MeV' if unit == 'MeV' else ('%+.1f %%' if abs(st[-1]) >= 0.05 else '%+.2f %%')) % st[-1]
            up = where[key] == 'above'
            ax.annotate('last step\n' + last.replace('-', '−'), (n[d][-1], y[d][-1]), xytext=(0, 11 if up else -11),
                        textcoords='offset points', ha='center', va='bottom' if up else 'top', color=INK, fontsize=10,
                        linespacing=1.15)
        ax.set_title(title, color=INK, fontsize=11.5, loc='left')
        ax.set_xlabel(r'$N_{\max}$', color=INK, fontsize=11)
        ax.set_ylabel(ylabel, color=INK, fontsize=11)
        ax.set_xlim(5.2, 17.8)
        ax.set_xticks(range(6, 17, 2))
        ax.margins(y=0.25)
        ax.grid(color='#d0d7de', lw=0.6)
        ax.set_axisbelow(True)
        for side in ('top', 'right'):
            ax.spines[side].set_visible(False)
        for side in ('left', 'bottom'):
            ax.spines[side].set_color(GREY)
        ax.tick_params(colors=INK, labelsize=10)
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc='lower center', ncol=2, frameon=False, fontsize=11)
    fig.suptitle('$^6$Li: convergence with the model space, FC-SRG against the standard three-nucleon SRG', color=INK, fontsize=13)
    fig.tight_layout(rect=(0, 0.07, 1, 0.96), w_pad=1.5)
    out = os.path.join(HERE, '6Li-convergence.png')
    fig.savefig(out, dpi=150, facecolor='white')
    print('written', os.path.relpath(out))


if __name__ == '__main__':
    main()
