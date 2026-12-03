"""The two matching README movies: driven (quasi-static) arms and self-gravitating (transient) arms.
Same size, crop, length and time label, so they sit side by side.
Needs results_spiral.pkl.gz (included) and formation_Q1.0.pkl.gz (python formation_experiments.py 1.0)."""
import pickle, gzip, numpy as np
from movies import panel_movie

ts = np.round(np.arange(0, 15.0001, 0.25), 2)            # 0 to 660 Myr, 61 frames
fid = pickle.load(gzip.open('results_spiral.pkl.gz'))['fid']['frames']
nearest = lambda d, t: d[min(d, key=lambda k: abs(k - t))]
panel_movie([lambda t: nearest(fid, t)], [''], ts, 'movie_readme_driven.gif', size=4.4, crop=12)

d = pickle.load(gzip.open('formation_Q1.0.pkl.gz'))
norm = np.median(d['sig0'][d['sig0'] > 0.5 * d['sig0'].max() * 0.05])
panel_movie([lambda t: d['snaps'][round(float(t), 2)]], [''], ts, 'movie_readme_formation.gif',
            norm=[norm], vmin=-1.6, vmax=0.9, size=4.4, crop=12)
