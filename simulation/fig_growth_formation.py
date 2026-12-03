import pickle, gzip, numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':13,'axes.spines.top':False,'axes.spines.right':False})
fig, ax = plt.subplots(figsize=(6.4, 4.2), dpi=200)
for Q, c in [(1.0, '#C4561E'), (1.5, '#1B1E33'), (2.5, '#2C6FB0')]:
    d = pickle.load(gzip.open(f'formation_Q{Q}.pkl.gz'))
    A = d['amps'][:, 1:].max(axis=1)
    ax.semilogy(d['times'] * 44, A / A[0], color=c, lw=2.4, label=f'Q = {Q}')
    print(Q, 'final growth', round(float(A[-1] / A[0]), 1), 'dominant m at end', int(np.argmax(d['amps'][-1, 1:]) + 1), 'm_pred', round(d['m_pred'], 2))
ax.set_xlabel('time [Myr]'); ax.set_ylabel('spiral amplitude / seed')
ax.legend(frameon=False, loc='upper left'); ax.set_title('Only the Q ≈ 1 disk grows its own arms', fontsize=12)
fig.tight_layout(); fig.savefig('fig_growth_formation.png')
