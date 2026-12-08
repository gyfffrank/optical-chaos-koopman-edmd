"""Figures for the English report: SLM pattern, measured phase scan, ideal-map pictures."""
import numpy as np, matplotlib, os, sys
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import scipy.io as sio
here = os.path.dirname(os.path.abspath(__file__)); out = os.path.join(here, 'figures'); repo = sys.argv[1]
plt.rcParams.update({'font.size': 11, 'axes.grid': True, 'grid.alpha': 0.3, 'savefig.dpi': 200, 'savefig.bbox': 'tight'})
BLUE, RED, GREY = '#2a6fb0', '#c8502a', '#777777'
f = lambda x, g: np.cos(g * x)
def orbit(x0, g, n):
    x = np.empty(n); x[0] = x0
    for k in range(1, n): x[k] = f(x[k - 1], g)
    return x

# SLM pattern as generateTwoRegionMask builds it with the lab grating
ny, nx = 600, 800
iy = np.arange(-ny // 2, ny - ny // 2); ix = np.arange(-nx // 2, nx - nx // 2)
gx, gy = np.meshgrid(ix / nx, iy / ny)
common = 2 * np.pi * (-168.21265822784812 * gx + -120.15189873417722 * gy)
mask2 = np.meshgrid(ix, iy)[0] >= 0
def gray(theta): return np.round(np.mod(common + theta * mask2, 2 * np.pi) / (2 * np.pi) * 196) % 256
fig = plt.figure(figsize=(13, 4.1)); gsp = fig.add_gridspec(1, 4, width_ratios=[1.25, 1, 1, 1])
a = fig.add_subplot(gsp[0]); a.grid(False)
a.add_patch(plt.Rectangle((0, 0), 400, 600, color='#d9d9d9')); a.add_patch(plt.Rectangle((400, 0), 400, 600, color='#f2c9b8'))
a.add_patch(plt.Circle((400, 300), 150, fill=False, ec=RED, lw=1.5, ls='--'))
a.text(200, 530, 'reference half\ngrating only', ha='center', va='center'); a.text(600, 530, 'controlled half\ngrating + $\\theta$', ha='center', va='center')
a.text(400, 120, 'laser spot (schematic)', ha='center', color=RED); a.add_patch(plt.Rectangle((368, 276), 64, 48, fill=False, ec='k', lw=1.2))
a.set_xlim(0, 800); a.set_ylim(600, 0); a.set_aspect('equal'); a.set_title('Whole panel, 800 x 600 pixels'); a.set_xlabel('column'); a.set_ylabel('row')
for k, theta in enumerate((0, np.pi / 2, np.pi)):
    a = fig.add_subplot(gsp[k + 1]); a.grid(False)
    a.imshow(gray(theta)[276:324, 368:432], cmap='gray', vmin=0, vmax=196, extent=(368, 432, 324, 276), interpolation='nearest')
    a.axvline(400, color=RED, lw=1, ls='--'); a.set_xlabel('column')
    a.set_title(['$\\theta$ = 0', '$\\theta$ = $\\pi$/2 (49 gray levels)', '$\\theta$ = $\\pi$ (98 gray levels)'][k] + '\nblack box, enlarged')
fig.savefig(os.path.join(out, 'slm_pattern.png')); plt.close(fig)

# measured phase scan of run fA
c = sio.loadmat(os.path.join(repo, 'lab_runs/fA/measured_calibration.mat'), squeeze_me=True, struct_as_record=False)['calibration']
fig, a = plt.subplots(figsize=(7.5, 3.8)); th = np.linspace(0, 2 * np.pi, 300)
a.plot(c.theta, c.signalRepeats, '.', color=BLUE, ms=4)
a.plot(th, c.A + c.B * np.cos(th + c.delta), color='k', lw=1.2)
a.axhline(c.A, color=GREY, lw=0.8, ls='--'); a.text(3.2, c.A + 600, f'A = {c.A:.0f} DN', color=GREY)
a.annotate('', xy=(6.1, c.A + c.B), xytext=(6.1, c.A), arrowprops=dict(arrowstyle='<->', color=RED)); a.text(4.55, c.A + c.B / 2 + 2500, f'B = {c.B:.0f} DN', color=RED)
a.set_xlabel('Phase $\\theta$ added to the controlled half (rad)'); a.set_ylabel('ROI sum S (DN)'); a.set_xlim(0, 2 * np.pi)
a.set_title('Measured phase scan before the g = 0.5 loop: 49 phases, 3 frames each')
fig.savefig(os.path.join(out, 'phase_scan.png')); plt.close(fig)

# cobwebs
fig, ax = plt.subplots(1, 4, figsize=(14, 3.8)); names = {0.5: 'fixed point', 1.4: 'period 2', 1.9: 'period 4', 2.5: 'chaos'}
for a, g in zip(ax, names):
    xx = np.linspace(-1, 1, 400); a.plot(xx, f(xx, g), color='k', lw=1.3); a.plot(xx, xx, color=GREY, lw=0.8, ls='--')
    x = orbit(0.2, g, 400)
    for seg, color, alpha in ((range(0, 12), RED, 0.9), (range(300, 399), BLUE, 0.6)):
        for k in seg:
            a.plot([x[k], x[k]], [x[k], x[k + 1]], color=color, lw=0.7, alpha=alpha); a.plot([x[k], x[k + 1]], [x[k + 1], x[k + 1]], color=color, lw=0.7, alpha=alpha)
    a.set_title(f'g = {g}: {names[g]}'); a.set_xlabel('$x_n$'); a.set_aspect('equal'); a.set_xlim(-1, 1); a.set_ylim(-1, 1)
ax[0].set_ylabel('$x_{n+1}$'); fig.savefig(os.path.join(out, 'cobweb.png')); plt.close(fig)

# bifurcation and Lyapunov exponent
gs = np.linspace(0, 3, 2401); x = np.full_like(gs, 0.3)
for _ in range(3000): x = f(x, gs)
keep = np.empty((300, gs.size)); lyap = np.zeros_like(gs)
for k in range(3000):
    lyap += np.log(np.abs(gs * np.sin(gs * x)) + 1e-300); x = f(x, gs)
    if k < 300: keep[k] = x
lyap /= 3000
fig, ax = plt.subplots(2, 1, figsize=(11, 6.6), sharex=True, gridspec_kw={'height_ratios': [2, 1]})
ax[0].plot(np.tile(gs, (300, 1)).ravel(), keep.ravel(), ',', color='k', alpha=0.35); ax[0].set_ylabel('$x_n$ after a long time'); ax[0].set_ylim(-1.05, 1.05)
ax[1].plot(gs, lyap, color=BLUE, lw=0.8); ax[1].axhline(0, color='k', lw=0.8); ax[1].fill_between(gs, 0, lyap, where=lyap > 0, color=RED, alpha=0.5)
ax[1].set_ylim(-2, 1); ax[1].set_ylabel('Lyapunov exponent $\\lambda$'); ax[1].set_xlabel('Feedback gain g'); ax[1].set_xlim(0, 3)
for g in (0.5, 1.0, 1.4, 1.9, 2.0, 2.5, 2.6):
    for a in ax: a.axvline(g, color=RED, lw=0.6, ls=':')
ax[0].set_title('Ideal map: bifurcation diagram and Lyapunov exponent; dotted lines mark the seven measured gains')
fig.savefig(os.path.join(out, 'bifurcation.png')); plt.close(fig)

# sensitivity
fig, ax = plt.subplots(2, 2, figsize=(12, 6), sharex=True)
for col, g in enumerate((1.4, 2.5)):
    a, b = orbit(0.3, g, 61), orbit(0.3 + 1e-6, g, 61); n = np.arange(61)
    ax[0, col].plot(n, a, '.-', color=BLUE, lw=0.8, label='$x_0 = 0.3$'); ax[0, col].plot(n, b, '.--', color=RED, lw=0.8, label='$x_0 = 0.3 + 10^{-6}$')
    ax[0, col].set_title(f'g = {g}: ' + ('periodic, the two orbits stay together' if g < 2 else 'chaotic, the orbits part after about 25 steps'))
    ax[0, col].legend(loc='lower left', ncol=2); ax[0, col].set_ylim(-1.3, 1.1)
    ax[1, col].semilogy(n, np.abs(a - b) + 1e-18, '.-', color='k', lw=0.8); ax[1, col].set_ylim(1e-17, 10); ax[1, col].set_xlabel('Iteration n')
    if g > 2:
        lam = lyap[np.argmin(abs(gs - g))]
        ax[1, col].semilogy(n[:32], 1e-6 * np.exp(lam * n[:32]), color=RED, lw=1.2, label=f'$10^{{-6}}\\,e^{{\\lambda n}}$, $\\lambda$ = {lam:.2f}'); ax[1, col].legend(loc='lower right')
ax[0, 0].set_ylabel('$x_n$'); ax[1, 0].set_ylabel('Difference $|\\Delta x_n|$')
fig.savefig(os.path.join(out, 'sensitivity.png')); plt.close(fig)
