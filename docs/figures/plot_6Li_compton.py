#!/usr/bin/env python3
"""6Li Compton scattering against experiment: figure and table from 6Li-compton.csv of this folder.

    python3 docs/figures/plot_6Li_compton.py

writes 6Li-compton-vs-experiment.png next to the table and prints, for each energy, the ratio of experiment to
theory, chi^2, and the fits of a scale factor and of an angle-independent addition to the theory.
"""
import os

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
BLUE, ORANGE, INK, GREY = '#257de0', '#f47230', '#1f2328', '#6e7781'


def read_table():
    """The table as a dict: column name -> array (nan where the table has no entry)."""
    with open(os.path.join(HERE, '6Li-compton.csv')) as f:
        rows = [line.strip().split(',') for line in f if line.strip() and not line.startswith('#')]
    return {name: np.array([float(r[i]) if r[i] else np.nan for r in rows[1:]]) for i, name in enumerate(rows[0])}


def fits(exp, err, th):
    """chi^2 of the theory, and of the theory with a fitted scale factor or a fitted constant added."""
    w = 1.0 / err**2
    scale = np.sum(w * th * exp) / np.sum(w * th**2)
    add = np.sum(w * (exp - th)) / np.sum(w)

    def chi(model):
        """chi^2 of the data against the values model."""
        return float(np.sum(w * (exp - model)**2))

    return dict(chi2=chi(th), scale=scale, scale_err=1.0 / np.sqrt(np.sum(w * th**2)), chi2_scale=chi(scale * th),
                add=add, add_err=1.0 / np.sqrt(np.sum(w)), chi2_add=chi(th + add))


def main():
    """Prints the comparison and draws the two panels."""
    t = read_table()
    fig, axes = plt.subplots(1, 2, figsize=(9.6, 4.3), sharey=True)
    notes = {60: 'data lie 13 % below the theory', 86: 'data lie 10 to 78 % above the theory'}
    for ax, energy in zip(axes, (60, 86)):
        m = t['energy_MeV'] == energy
        th, ours, down = t['theta_deg'][m], t['ours_O4'][m], t['down_O4'][m]
        exp, err = t['exp'][m], t['exp_err'][m]
        d = np.isfinite(exp)
        f = fits(exp[d], err[d], ours[d])
        print('%d MeV: theta, experiment, theory, experiment / theory' % energy)
        for a, e, de, o in zip(th[d], exp[d], err[d], ours[d]):
            print('  %4d  %5.0f +- %4.1f  %7.2f  %5.2f' % (a, e, de, o, e / o))
        print('  chi2 = %.1f for %d points; scale %.3f +- %.3f: chi2 = %.1f; addition %.1f +- %.1f nb/sr: chi2 = %.1f'
              % (f['chi2'], d.sum(), f['scale'], f['scale_err'], f['chi2_scale'], f['add'], f['add_err'], f['chi2_add']))
        if np.isfinite(down).any():
            ax.plot(th, down, color=ORANGE, lw=2, ls=(0, (4, 2)), label='theory, downloaded densities (60 MeV only)')
        ax.plot(th, ours, color=BLUE, lw=2, marker='o', ms=5, mec='white', mew=1, label='theory, densities of this repository')
        ax.errorbar(th[d], exp[d], yerr=err[d], fmt='D', ms=6, color=INK, mec='white', mew=1, ecolor=INK, elinewidth=1.2,
                    capsize=3, label='experiment (HI$\\gamma$S)', zorder=5)
        ax.set_title('%d MeV' % energy, color=INK, fontsize=13)
        ax.text(0.5, 0.06, notes[energy], transform=ax.transAxes, ha='center', color=INK, fontsize=11)
        ax.set_xlabel('scattering angle (degrees)', color=INK, fontsize=11)
        ax.set_xlim(-5, 185)
        ax.set_xticks(range(0, 181, 30))
        ax.set_ylim(0, 360)
        ax.grid(color='#d0d7de', lw=0.6)
        ax.set_axisbelow(True)
        for side in ('top', 'right'):
            ax.spines[side].set_visible(False)
        for side in ('left', 'bottom'):
            ax.spines[side].set_color(GREY)
        ax.tick_params(colors=INK, labelsize=10)
    axes[0].set_ylabel('d$\\sigma$/d$\\Omega$ (nb/sr)', color=INK, fontsize=11)
    handles, labels = axes[0].get_legend_handles_labels()
    order = [labels.index(x) for x in sorted(labels, key=lambda s: (not s.startswith('exp'), 'downloaded' in s))]
    fig.legend([handles[i] for i in order], [labels[i] for i in order], loc='lower center', ncol=3, frameon=False, fontsize=10)
    fig.suptitle('Compton scattering on $^6$Li: calculation with one- and two-nucleon currents against experiment',
                 color=INK, fontsize=12)
    fig.tight_layout(rect=(0, 0.07, 1, 0.96))
    out = os.path.join(HERE, '6Li-compton-vs-experiment.png')
    fig.savefig(out, dpi=150, facecolor='white')
    print('written', os.path.relpath(out))


if __name__ == '__main__':
    main()
