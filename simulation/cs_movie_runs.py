"""Re-run the sound-speed scan with movie frames (same settings as experiments.py)."""
import sys, pickle, gzip, numpy as np
import spiralarms.galaxy as S
cs = float(sys.argv[1])
g = S.Galaxy(N=256, F=0.05, cs=cs); frames = {}
for t in np.round(np.arange(0, 12.0001, 0.2), 6):
    if t > 0: g.run(t)
    frames[t] = g.primitives()[0].astype(np.float16)
pickle.dump(frames, gzip.open(f'cs_frames_{cs}.pkl.gz', 'wb')); print('done', cs)
