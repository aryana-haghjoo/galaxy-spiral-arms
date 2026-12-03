"""Dispersion relation w^2/kappa^2 = 1 - x + (Q^2/4) x^2, x = k/k_crit, with the dominant term shaded.
Regions: whichever of rotation (1), self-gravity (x) and pressure (Q^2 x^2/4) is largest, for Q = 1."""
import numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':13,'axes.spines.top':False,'axes.spines.right':False})
x = np.linspace(0, 5, 600)
fig, ax = plt.subplots(figsize=(6.4, 4.2), dpi=200)
# for Q = 1: rotation (1) > gravity (x) for x < 1; gravity > pressure (x^2/4) for x < 4
bands = [(0, 1, '#2C6FB0', 'rotation\nwins', 'κ²'), (1, 4, '#C4561E', 'self-gravity\nwins', '2πGΣ|k|'), (4, 5, '#5B8C3A', 'pressure\nwins', 'cₛ²k²')]
for a, b, c, lab, term in bands:
    ax.axvspan(a, b, color=c, alpha=0.10, lw=0)
    ax.text((a + b) / 2, 1.88, lab, ha='center', va='top', color=c, fontsize=11, fontweight='bold')
    ax.text((a + b) / 2, 1.38, term, ha='center', va='top', color=c, fontsize=11)
for Q, c in [(0.8, '#C4561E'), (1.0, '#1B1E33'), (1.5, '#2C6FB0')]:
    ax.plot(x, 1 - x + Q**2 / 4 * x**2, color=c, lw=2.4, label=f'Q = {Q}')
ax.axhline(0, color='k', lw=0.8)
ax.text(3.0, -0.2, 'unstable: ω² < 0', color='#C4561E', fontsize=10, ha='center')
ax.text(4.95, -0.62, 'regions for Q = 1', color='#5A5E72', fontsize=8.5, ha='right', style='italic')
ax.set_xlabel(r'wavenumber  $k\,/\,k_{\rm crit}$   (long λ  ←   →  short λ)', fontsize=11); ax.set_ylabel(r'$\omega^2/\kappa^2$')
ax.set_ylim(-0.7, 1.95); ax.set_xlim(0, 5)
ax.legend(frameon=False, loc='upper left', bbox_to_anchor=(0.52, 0.64), fontsize=10)
fig.tight_layout(); fig.savefig('fig_dispersion.png')
