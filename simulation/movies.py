"""Movies for the talk (animated GIFs, dark background)."""
import sys, pickle, gzip, io, numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from PIL import Image
BG, FG = '#16192E', '#E9E6F0'
plt.rcParams.update({'font.family': 'DejaVu Sans', 'text.color': FG})

def to_img(fig):
    buf = io.BytesIO(); fig.savefig(buf, format='png', facecolor=BG, dpi=fig.dpi); plt.close(fig)
    buf.seek(0); return Image.open(buf).convert('RGB')

def save_gif(frames, path, fps=12, colors=160):
    """Write an animated WebP (small, for the web deck) and a GIF (for PowerPoint / Google Slides)."""
    frames[0].save(path.replace('.gif', '.webp'), save_all=True, append_images=frames[1:],
                   duration=int(1000 / fps), loop=0, quality=80, method=4)
    small = [f.resize((int(f.width * 0.8), int(f.height * 0.8)), Image.LANCZOS) for f in frames]
    pal = [f.quantize(colors=colors, method=Image.Quantize.MEDIANCUT, dither=Image.Dither.NONE) for f in small]
    pal[0].save(path, save_all=True, append_images=pal[1:], duration=int(1000 / fps), loop=0, optimize=True)

def panel_movie(series, titles, times, path, norm=None, vmin=-0.7, vmax=1.0, size=3.6, label='t = {:.0f} Myr', tunit=44, crop=None):
    frames = []
    for t in times:
        fig, axs = plt.subplots(1, len(series), figsize=(size * len(series), size + 0.55), dpi=110)
        axs = np.atleast_1d(axs); fig.patch.set_facecolor(BG)
        for ax, s, ttl, nm in zip(axs, series, titles, norm or [None] * len(series)):
            f = s(t).astype(np.float32)
            if nm is not None: f = f / nm
            if crop: f = f[crop:-crop, crop:-crop]
            ax.imshow(np.log10(np.clip(f, 1e-3, None)).T, origin='lower', cmap='inferno', vmin=vmin, vmax=vmax, interpolation='bilinear')
            ax.set_title(ttl, color=FG, fontsize=14); ax.axis('off')
        fig.text(0.5, 0.02, label.format(t * tunit), ha='center', color='#A9ADC2', fontsize=12)
        fig.subplots_adjust(left=0.01, right=0.99, top=0.88 if any(titles) else 0.99, bottom=0.08, wspace=0.03)
        frames.append(to_img(fig))
    save_gif(frames, path)

if __name__ == '__main__':
    which = sys.argv[1]
    if which == 'cs':
        fid = pickle.load(gzip.open('results_spiral.pkl.gz'))['fid']['frames']
        c1 = pickle.load(gzip.open('cs_frames_0.025.pkl.gz')); c3 = pickle.load(gzip.open('cs_frames_0.1.pkl.gz'))
        ts = np.round(np.arange(0, 12.0001, 0.2), 6)
        key = lambda d, t: d[min(d, key=lambda k: abs(k - t))]
        panel_movie([lambda t: key(c1, t), lambda t: key(fid, t), lambda t: key(c3, t)],
                    ['cold gas · 6 km/s', 'fiducial · 11 km/s', 'warm gas · 22 km/s'], ts, 'movie_cs.gif', crop=10)
    if which == 'formation':
        ds = [pickle.load(gzip.open(f'formation_Q{Q}.pkl.gz')) for Q in (1.0, 1.5, 2.5)]
        ts = ds[0]['times'][::2]
        panel_movie([lambda t, d=d: d['snaps'][round(float(t), 2)] for d in ds], ['Q = 1.0', 'Q = 1.5', 'Q = 2.5'], ts,
                    'movie_formation_Q.gif', norm=[np.median(d['sig0'][d['sig0'] > 0.5 * d['sig0'].max() * 0.05]) for d in ds], vmin=-1.6, vmax=0.9, crop=12)
        d = ds[0]
        panel_movie([lambda t: d['snaps'][round(float(t), 2)]], [''], d['times'],
                    'movie_formation_hero.gif', norm=[np.median(d['sig0'][d['sig0'] > 0.5 * d['sig0'].max() * 0.05])], vmin=-1.6, vmax=0.9, size=5.4, crop=12)
