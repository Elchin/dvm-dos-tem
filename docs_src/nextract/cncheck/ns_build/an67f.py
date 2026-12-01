import numpy as np, os
T = os.path.expanduser("~/tem-dev/hg_t2/"); Z = np.load(T + "dataN2/an67b_series.npz")
def per(x):
    x = x - x.mean(); f = np.fft.rfftfreq(len(x)); p = np.abs(np.fft.rfft(x * np.hanning(len(x)))) ** 2; k = 1 + int(np.argmax(p[1:])); return 1 / f[k], float(np.sqrt(p[k] / p.sum()))
for arm, wins in {"B1": [(200, 1000)], "B5": [(60, 260), (300, 1000)], "B6": [(100, 580), (600, 1000)], "B7": [(100, 710), (730, 1000)], "B8": [(100, 860), (960, 1000)]}.items():
    for a, b in wins:
        g = Z[f"{arm}_GPP"][a:b]; l = Z[f"{arm}_LAI"][a:b]
        print(f"{arm} y{a}-{b}: GPP mean {g.mean():6.1f} min {g.min():5.0f} max {g.max():5.0f} sd {g.std():5.1f} | LAI mean {l.mean():.2f} min {l.min():.2f} max {l.max():.2f} | dominant period GPP {per(g)[0]:.1f} yr")
