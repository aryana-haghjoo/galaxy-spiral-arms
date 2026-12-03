"""The two matching README movies: driven (quasi-static) arms and self-gravitating (transient) arms.
Same size, crop, length, time label and GIF palette treatment, so they sit side by side.
Needs results_spiral.pkl.gz (included) and formation_Q1.0.pkl.gz (python formation_experiments.py 1.0)."""
import pickle, gzip, numpy as np
from PIL import Image
import movies

LABEL, BG = (0xA9, 0xAD, 0xC2), (0x16, 0x19, 0x2E)

def save_gif(frames, path, fps=12, colors=200):
    """Quantize every frame against one palette that is guaranteed to hold the label and background colors."""
    strip = Image.new('RGB', (frames[0].width, 8), BG)
    strip.paste(Image.new('RGB', (frames[0].width // 2, 8), LABEL), (0, 0))
    sample = Image.new('RGB', (frames[0].width, frames[0].height * 3 + 8))
    for i, f in enumerate([frames[0], frames[len(frames) // 2], frames[-1]]):
        sample.paste(f, (0, i * f.height))
    sample.paste(strip, (0, 3 * frames[0].height))
    pal = sample.quantize(colors=colors, method=Image.Quantize.MEDIANCUT, dither=Image.Dither.NONE)
    q = [f.quantize(palette=pal, dither=Image.Dither.NONE) for f in frames]
    q[0].save(path, save_all=True, append_images=q[1:], duration=int(1000 / fps), loop=0, optimize=True)

movies.save_gif = save_gif                               # panel_movie looks it up at call time
ts = np.round(np.arange(0, 15.0001, 0.25), 2)            # 0 to 660 Myr, 61 frames
fid = pickle.load(gzip.open('results_spiral.pkl.gz'))['fid']['frames']
nearest = lambda d, t: d[min(d, key=lambda k: abs(k - t))]
movies.panel_movie([lambda t: nearest(fid, t)], [''], ts, 'movie_readme_driven.gif', size=4.4, crop=12)

d = pickle.load(gzip.open('formation_Q1.0.pkl.gz'))
norm = np.median(d['sig0'][d['sig0'] > 0.5 * d['sig0'].max() * 0.05])
movies.panel_movie([lambda t: d['snaps'][round(float(t), 2)]], [''], ts, 'movie_readme_formation.gif',
                   norm=[norm], vmin=-1.6, vmax=0.9, size=4.4, crop=12)
