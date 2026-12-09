"""Figures for the slides. Usage: python3 make_figures.py <project root>

The ideal-map and SLM figures need numpy and matplotlib only. The others read
results/lab_run_2/lab2_analysis.mat (written by scripts/run_lab_analysis_2.m) and the
trajectory files under lab_runs/; those measurement files are not part of this repository.
"""
import glob, os, sys
import numpy as np, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import scipy.io as sio

here = os.path.dirname(os.path.abspath(__file__)); out = os.path.join(here, 'figures')
repo = sys.argv[1] if len(sys.argv) > 1 else None
plt.rcParams.update({'font.size': 8, 'axes.titlesize': 8, 'axes.grid': True, 'grid.alpha': 0.3, 'legend.fontsize': 7,
                     'legend.frameon': False, 'savefig.dpi': 300, 'savefig.bbox': 'tight', 'axes.spines.top': False,
                     'axes.spines.right': False, 'lines.linewidth': 1.2})
BLUE, RED, GREY, GREEN = '#2a6fb0', '#c8502a', '#777777', '#3a8f4a'
G1 = 1.3192
def save(fig, name): fig.savefig(os.path.join(out, name)); plt.close(fig)

# ---- SLM pattern: the same grating on both halves, a phase step theta on the right half
ny, nx = 600, 800
iy = np.arange(-ny // 2, ny - ny // 2); ix = np.arange(-nx // 2, nx - nx // 2)
gx, gy = np.meshgrid(ix / nx, iy / ny)
common = 2 * np.pi * (-168.21265822784812 * gx + -120.15189873417722 * gy)
right = np.meshgrid(ix, iy)[0] >= 0
fig, ax = plt.subplots(1, 3, figsize=(3.0, 1.1))
for a, theta, name in zip(ax, (0, np.pi / 2, np.pi), ('0', r'\pi/2', r'\pi')):
    gray = np.round(np.mod(common + theta * right, 2 * np.pi) / (2 * np.pi) * 196)
    a.imshow(gray[282:318, 376:424], cmap='gray', vmin=0, vmax=196, interpolation='nearest')
    a.axvline(23.5, color=RED, lw=0.8, ls='--'); a.set_xticks([]); a.set_yticks([]); a.grid(False)
    a.set_title(rf'$\theta = {name}$', pad=2)
save(fig, 'slm_pattern.png')

# ---- ideal map: bifurcation diagram and Lyapunov exponent
f = lambda x, g: np.cos(g * x)
gs = np.linspace(0, 3, 1801); x = np.full_like(gs, 0.3)
for _ in range(3000): x = f(x, gs)
keep = np.empty((250, gs.size)); lyap = np.zeros_like(gs)
for k in range(3000):
    lyap += np.log(np.abs(gs * np.sin(gs * x)) + 1e-300); x = f(x, gs)
    if k < 250: keep[k] = x
lyap /= 3000
fig, ax = plt.subplots(2, 1, figsize=(3.3, 2.75), sharex=True, gridspec_kw={'height_ratios': [1.9, 1], 'hspace': 0.12})
ax[0].plot(np.tile(gs, (250, 1)).ravel(), keep.ravel(), ',', color='k', alpha=0.3, rasterized=True)
ax[0].set_ylabel('$x_n$ after a long time'); ax[0].set_ylim(-1.05, 1.05)
ax[0].axvline(G1, color=RED, lw=0.7, ls=':'); ax[0].text(G1 - 0.05, -0.8, 'period\ndoubling\n$g = 1.319$', color=RED, ha='right', fontsize=7)
ax[0].text(0.45, 0.45, 'fixed point', fontsize=7); ax[0].text(2.5, -0.98, 'chaos', fontsize=7, ha='center', color=RED)
ax[1].plot(gs, lyap, color=BLUE, lw=0.7); ax[1].axhline(0, color='k', lw=0.6)
ax[1].fill_between(gs, 0, lyap, where=lyap > 0, color=RED, alpha=0.6)
ax[1].set_ylim(-2, 1); ax[1].set_ylabel(r'Lyapunov exp. $\lambda$'); ax[1].set_xlabel('Feedback gain $g$'); ax[1].set_xlim(0, 3)
save(fig, 'ideal_map.png')

if repo is None: sys.exit('no project root given: measured figures skipped')
load = lambda p: sio.loadmat(p, squeeze_me=True, struct_as_record=False)
R = load(os.path.join(repo, 'results/lab_run_2/lab2_analysis.mat'))['result']

# ---- response: every (applied phase, next measured x) of the four runs on the cosine
q, x = [], []
for run in ('rA', 'eA', 'wA', 'wB'):
    for p in sorted(glob.glob(os.path.join(repo, 'lab_runs', run, 'trajectories_g*.mat'))):
        d = load(p)['data']
        xs = d.x.reshape(d.x.shape[0], -1); first = np.atleast_1d(d.starts)[np.atleast_1d(d.startIndex) - 1]
        q.append(np.vstack([first[None, :], d.b + d.g * xs[:-1]]).ravel()); x.append(xs.ravel())
q, x = np.concatenate(q), np.concatenate(x); ok = ~np.isnan(x); q, x = q[ok], x[ok]
qw = np.mod(q + np.pi, 2 * np.pi) - np.pi
fig, a = plt.subplots(figsize=(3.3, 2.5)); t = np.linspace(-np.pi, np.pi, 300)
a.plot(qw, x, '.', color=BLUE, ms=1.2, alpha=0.35, rasterized=True, label=f'{x.size} measured steps')
a.plot(t, np.cos(t), color='k', lw=1, label=r'$\cos q$')
a.set_xlabel('Phase $q$ put on the SLM (rad)'); a.set_ylabel('$x$ measured next'); a.set_xlim(-np.pi, np.pi)
a.set_xticks([-np.pi, -np.pi / 2, 0, np.pi / 2, np.pi], [r'$-\pi$', r'$-\pi/2$', '0', r'$\pi/2$', r'$\pi$'])
a.legend(loc='lower center', markerscale=5)
save(fig, 'response.png')

# ---- gain sweep: measured and simulated bifurcation diagram, size of the attractor
S = R.sweep; g = np.array([s.g for s in S])
fig, ax = plt.subplots(1, 3, figsize=(6.1, 2.3), gridspec_kw={'wspace': 0.42, 'width_ratios': [1, 1, 1.2]})
for a, field, title in zip(ax[:2], ('tail', 'simTail'), ('Measured, 61 gains', 'Ideal map + measured noise')):
    for s in S: a.plot(np.full(80, s.g), getattr(s, field), '.', color='k', ms=1, alpha=0.6, rasterized=True)
    a.axvline(G1, color=RED, lw=0.7, ls=':'); a.set_title(title); a.set_xlabel('Gain $g$'); a.set_ylim(-1.25, 1.25); a.set_xlim(0.95, 2.85)
ax[0].set_ylabel('$x_n$')
a = ax[2]; band = np.array([s.simStdBand for s in S])
a.fill_between(g, band[:, 0], band[:, 1], color=BLUE, alpha=0.22, lw=0, label='noisy map, 95 % band')
a.plot(g, [s.idealStd for s in S], color=GREY, lw=0.8, ls='--', label='ideal map')
a.plot(g, [s.std for s in S], '.', color=RED, ms=4, label='measured')
a.axvline(G1, color=RED, lw=0.7, ls=':'); a.set_title('Size of the attractor'); a.set_xlabel('Gain $g$'); a.set_ylabel('std of $x_n$')
a.set_xlim(0.95, 2.85); a.set_ylim(0, 1.0); a.legend(loc='upper left')
save(fig, 'sweep.png')

# ---- replicas: 10 repeats of one start at g = 2.5, and the spread between repeats at the three gains
fig, ax = plt.subplots(1, 2, figsize=(6.1, 2.35), gridspec_kw={'wspace': 0.28})
r = R.replicas[2]; n = np.arange(r.x.shape[0])
ax[0].plot(n, r.x[:, r.startIndex == 2], '.-', color=BLUE, lw=0.7, ms=3, alpha=0.6)
ax[0].set_title(f'$g$ = {r.g}: the same start repeated 10 times'); ax[0].set_xlabel('Step $n$'); ax[0].set_ylabel('$x_n$')
for r, c in zip(R.replicas, (GREEN, BLUE, RED)):
    ax[1].fill_between(n, r.simBand[0], r.simBand[1], color=c, alpha=0.2, lw=0)
    ax[1].semilogy(n, r.geo, 'o-', color=c, ms=3, label=f'$g$ = {r.g}')
ax[1].fill_between([], [], [], color=GREY, alpha=0.3, lw=0, label='noisy map, 95 % band')
ax[1].set_title('Spread between the repeats'); ax[1].set_xlabel('Step $n$'); ax[1].set_ylabel('std over 10 repeats')
ax[1].set_ylim(0.02, 4); ax[1].set_yticks([0.03, 0.1, 0.3, 1], ['0.03', '0.1', '0.3', '1']); ax[1].legend(loc='upper left', ncol=2)
save(fig, 'replicas.png')

# ---- fixed point: correlation of the residual, and the multiplier by four estimators
fig, ax = plt.subplots(1, 2, figsize=(6.1, 2.3), gridspec_kw={'wspace': 0.75})
s = R.slow; k = np.linspace(0, 50, 200)
ax[0].errorbar(s.lags, s.acf, s.se, fmt='o', color=RED, ms=3, lw=0.8, label='measured')
ax[0].plot(k, s.fraction * np.exp(-k / s.tau), color=BLUE, label=rf'${s.fraction:.3f}\,e^{{-k/{s.tau:.0f}}}$')
ax[0].axhline(0, color='k', lw=0.6); ax[0].text(25, 0.008, 'white noise', fontsize=7, ha='center')
ax[0].set_ylim(-0.02, 0.2); ax[0].set_xlabel('Lag $k$ (steps)'); ax[0].set_ylabel('Correlation of the residual')
ax[0].set_title('Residual of one step against later ones'); ax[0].legend(loc='upper right')
F = R.fixed; idx = [0, 2, 3, 4]; names = ['straight line', 'line, each trajectory\nabout its mean', 'fitted cosine', 'lags 0, 1, 2\n(ignores slow baseline)']
y = np.arange(len(idx))[::-1]
ax[1].errorbar(F.nullMean[idx], y + 0.16, xerr=F.nullSd[idx], fmt='s', color=GREY, ms=3, lw=0.8, label='simulated, white noise')
ax[1].errorbar(F.measured.values[idx], y - 0.16, xerr=F.bootSd[idx], fmt='o', color=RED, ms=4, lw=1, label='measured')
ax[1].axvline(F.multiplier, color='k', lw=0.8, ls='--', label=f'ideal map, {F.multiplier:.3f}')
ax[1].set_yticks(y, names); ax[1].set_ylim(-2.1, 3.6); ax[1].set_xlim(-0.72, -0.54); ax[1].grid(axis='y', alpha=0)
ax[1].set_xlabel("Multiplier $f'(x^*)$ at $g$ = 1"); ax[1].set_title('Four estimators of the slope'); ax[1].legend(loc='lower right')
save(fig, 'fixed_point.png')

# ---- EDMD: forecast error on held-out trajectories
fig, ax = plt.subplots(1, 2, figsize=(6.1, 2.9), gridspec_kw={'wspace': 0.2})
style = {'EDMD degree 12': (RED, 'o-'), 'linear DMD': (GREY, 's-'), 'ideal map': (BLUE, '^--')}
for a, e in zip(ax, R.edmd[1:]):
    h = np.arange(1, e.rmse.shape[1] + 1)
    for name, row in zip(e.names, e.rmse):
        if name in style: a.plot(h, row, style[name][1], color=style[name][0], ms=3, label=name)
    a.axhline(e.sigma, color='k', lw=0.8, ls=':', label='noise of one step')
    a.axhline(e.climate, color='k', lw=0.8, ls='-.', label='spread of the data')
    a.set_title(f'$g$ = {e.g:.1f}, held-out trajectories'); a.set_xlabel('Steps ahead'); a.set_ylim(0, 1.15)
ax[0].set_ylabel('rms forecast error'); ax[0].legend(loc='upper left')
save(fig, 'edmd.png')

# ---- EDMD, what it learns: the one-step map at g = 2 and the eigenvalues at g = 1
# Left panel: a refit made here (Chebyshev degree 12, x / 1.2, least squares on all measured pairs of the
# seeds run at g = 2), not the train/test fit of run_lab_analysis_2.m. Right panel: eigenvalues from that script.
from numpy.polynomial import chebyshev as C
d = load(os.path.join(repo, 'lab_runs/eA/trajectories_g2p000.mat'))['data']
X, Y = d.x[:-1].ravel() / 1.2, d.x[1:].ravel() / 1.2
K = np.linalg.lstsq(C.chebvander(X, 12), C.chebvander(Y, 12), rcond=None)[0]
xx = np.linspace(X.min(), X.max(), 300)
fig, ax = plt.subplots(2, 1, figsize=(3.3, 3.1), gridspec_kw={'hspace': 0.62, 'height_ratios': [2.6, 1]})
a = ax[0]
a.plot(1.2 * X, 1.2 * Y, '.', color=GREY, ms=2.5, alpha=0.5, label=f'{X.size} measured pairs', rasterized=True)
a.plot(1.2 * xx, np.cos(d.g * 1.2 * xx), color='k', lw=1, label=r'$\cos(2x)$')
a.plot(1.2 * xx, 1.2 * (C.chebvander(xx, 12) @ K)[:, 1], color=RED, ls='--', lw=1.4, label='EDMD, one step')
a.set_xlabel('$x_n$', labelpad=1); a.set_ylabel('$x_{n+1}$'); a.set_title('$g$ = 2: the map EDMD learned'); a.legend(loc='lower center', markerscale=3)
a = ax[1]; e = R.edmd[0]; mu = R.fixed.multiplier; lam = np.real(e.lowEigenvalues[:3])
names = ['1', f'$\\mu = {mu:.3f}$', f'$\\mu^2 = {mu ** 2:.3f}$']
for k in range(3):
    a.plot([mu ** k], [1], 'x', color='k', ms=6, mew=1.2); a.text(mu ** k, 1.45, names[k], ha='center', fontsize=7)
    a.plot([lam[k]], [0], 'o', color=RED, ms=4.5); a.text(lam[k], -0.75, f'${lam[k]:.2f}$', ha='center', fontsize=7, color=RED)
a.text(-1.02, 1, 'ideal', ha='right', va='center', fontsize=7); a.text(-1.02, 0, 'EDMD', ha='right', va='center', fontsize=7, color=RED)
a.set_ylim(-1.1, 2.1); a.set_xlim(-1.0, 1.2); a.set_yticks([]); a.grid(axis='y', alpha=0); a.spines['left'].set_visible(False)
a.set_xlabel('Eigenvalue', labelpad=1); a.set_title('$g$ = 1: leading eigenvalues (degree 4)')
save(fig, 'edmd_map.png')
print('one-step rms of the refit:', 1.2 * np.sqrt(np.mean(((C.chebvander(X, 12) @ K)[:, 1] - Y) ** 2)), 'pairs', X.size)
