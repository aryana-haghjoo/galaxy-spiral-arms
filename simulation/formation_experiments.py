"""Production runs for spontaneous arm formation: Toomre-Q sweep at N = 256."""
import sys, pickle, gzip, time
import numpy as np
from spiralarms import SelfGravDisk, seed_modes

Q = float(sys.argv[1]); N = int(sys.argv[2]) if len(sys.argv) > 2 else 256
tEnd, dt_out = 15.0, 0.25
g = SelfGravDisk(N=N, cs=0.1, Q=Q); seed_modes(g)
times, amps, snaps = [0.0], [g.mode_amps()], {0.0: g.primitives()[0].astype(np.float32)}
t0 = time.time()
for T in np.arange(dt_out, tEnd + 1e-9, dt_out):
    g.run(T)
    times.append(T); amps.append(g.mode_amps())
    snaps[round(T, 2)] = g.primitives()[0].astype(np.float32)
print(f'Q={Q} done in {time.time()-t0:.0f}s, m_pred={g.m_predicted():.2f}', flush=True)
out = dict(Q=Q, N=N, cs=g.cs, times=np.array(times), amps=np.array(amps), snaps=snaps,
           sig0=g.sig0.astype(np.float32), m_pred=g.m_predicted(), Lbox=1.1)
with gzip.open(f'formation_Q{Q}.pkl.gz', 'wb') as f: pickle.dump(out, f)
