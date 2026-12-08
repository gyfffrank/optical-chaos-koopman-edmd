"""Figures for the chaos tutorial: ideal map x -> cos(g x)."""
import numpy as np, matplotlib, subprocess, os
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import font_manager as fm
here = os.path.dirname(os.path.abspath(__file__)); out = os.path.join(here, 'figures')
fontfile = subprocess.check_output(['fc-match', '-f', '%{file}', 'Noto Sans CJK SC']).decode()
fm.fontManager.addfont(fontfile)
plt.rcParams.update({'font.family': fm.FontProperties(fname=fontfile).get_name(), 'axes.unicode_minus': False,
                     'font.size': 11, 'axes.grid': True, 'grid.alpha': 0.3, 'savefig.dpi': 200, 'savefig.bbox': 'tight'})
BLUE, RED, GREY = '#2a6fb0', '#c8502a', '#777777'
f = lambda x, g: np.cos(g * x)

def orbit(x0, g, n):
    x = np.empty(n); x[0] = x0
    for k in range(1, n): x[k] = f(x[k - 1], g)
    return x

# 1 cobwebs
fig, ax = plt.subplots(1, 4, figsize=(14, 3.8))
names = {0.5: '不动点', 1.4: '周期 2', 1.9: '周期 4', 2.5: '混沌'}
for a, g in zip(ax, names):
    xx = np.linspace(-1, 1, 400)
    a.plot(xx, f(xx, g), color='k', lw=1.3); a.plot(xx, xx, color=GREY, lw=0.8, ls='--')
    x = orbit(0.2, g, 400)
    for seg, color, alpha in ((range(0, 12), RED, 0.9), (range(300, 399), BLUE, 0.6)):
        for k in seg:
            a.plot([x[k], x[k]], [x[k], x[k + 1]], color=color, lw=0.7, alpha=alpha)
            a.plot([x[k], x[k + 1]], [x[k + 1], x[k + 1]], color=color, lw=0.7, alpha=alpha)
    a.set_title(f'g = {g}：{names[g]}'); a.set_xlabel('$x_n$'); a.set_aspect('equal'); a.set_xlim(-1, 1); a.set_ylim(-1, 1)
ax[0].set_ylabel('$x_{n+1}$')
fig.savefig(os.path.join(out, 'cobweb.png')); plt.close(fig)

# 2 bifurcation and Lyapunov
gs = np.linspace(0, 3, 2401); x = np.full_like(gs, 0.3)
for _ in range(3000): x = f(x, gs)
keep = np.empty((300, gs.size)); lyap = np.zeros_like(gs)
for k in range(3000):
    lyap += np.log(np.abs(gs * np.sin(gs * x)) + 1e-300); x = f(x, gs)
    if k < 300: keep[k] = x
lyap /= 3000
fig, ax = plt.subplots(2, 1, figsize=(11, 7), sharex=True, gridspec_kw={'height_ratios': [2, 1]})
ax[0].plot(np.tile(gs, (300, 1)).ravel(), keep.ravel(), ',', color='k', alpha=0.35)
ax[0].set_ylabel('长时间后的 $x_n$'); ax[0].set_ylim(-1.05, 1.05)
ax[1].plot(gs, lyap, color=BLUE, lw=0.8); ax[1].axhline(0, color='k', lw=0.8)
ax[1].fill_between(gs, 0, lyap, where=lyap > 0, color=RED, alpha=0.5)
ax[1].set_ylim(-2, 1); ax[1].set_ylabel('李雅普诺夫指数 $\\lambda$'); ax[1].set_xlabel('反馈增益 $g$'); ax[1].set_xlim(0, 3)
for g in (0.5, 1.0, 1.4, 1.9, 2.0, 2.5, 2.6):
    for a in ax: a.axvline(g, color=RED, lw=0.6, ls=':')
ax[0].set_title('分岔图（上）与李雅普诺夫指数（下）；红色虚线是实验用的七个增益')
fig.savefig(os.path.join(out, 'bifurcation.png')); plt.close(fig)
pos = gs[(lyap > 0.01) & (gs > 1)]
print('first g with lyap>0.01:', pos[0])
for g in (1.4, 1.9, 2.0, 2.5, 2.6): print(g, 'lyap', lyap[np.argmin(abs(gs - g))])

# 3 sensitivity
fig, ax = plt.subplots(2, 2, figsize=(12, 6.2), sharex=True)
for col, g in enumerate((1.4, 2.5)):
    a, b = orbit(0.3, g, 61), orbit(0.3 + 1e-6, g, 61); n = np.arange(61)
    ax[0, col].plot(n, a, '.-', color=BLUE, lw=0.8, label='$x_0 = 0.3$')
    ax[0, col].plot(n, b, '.--', color=RED, lw=0.8, label='$x_0 = 0.3 + 10^{-6}$')
    ax[0, col].set_title(f'g = {g}：' + ('周期运动，两条轨道始终重合' if g < 2 else '混沌，二十多步后分道扬镳'))
    ax[0, col].legend(loc='lower left', ncol=2); ax[0, col].set_ylim(-1.3, 1.1)
    ax[1, col].semilogy(n, np.abs(a - b) + 1e-18, '.-', color='k', lw=0.8)
    ax[1, col].set_ylim(1e-17, 10); ax[1, col].set_xlabel('迭代次数 $n$')
    if g > 2:
        lam = lyap[np.argmin(abs(gs - g))]
        ax[1, col].semilogy(n[:32], 1e-6 * np.exp(lam * n[:32]), color=RED, lw=1.2, label=f'$10^{{-6}}\\,e^{{\\lambda n}}$，$\\lambda$ = {lam:.2f}')
        ax[1, col].legend(loc='lower right')
        print('steps to reach 0.3:', np.argmax(np.abs(a - b) > 0.3), 'predicted', np.log(1e6) / lam)
ax[0, 0].set_ylabel('$x_n$'); ax[1, 0].set_ylabel('两条轨道之差 $|\\Delta x_n|$')
fig.savefig(os.path.join(out, 'sensitivity.png')); plt.close(fig)

# 4 chaos is not randomness
rng = np.random.default_rng(451); c = orbit(0.3, 2.5, 1300)[300:]; r = rng.permutation(c)
fig, ax = plt.subplots(2, 2, figsize=(12, 6.5), gridspec_kw={'width_ratios': [2.2, 1]})
for row, (s, name) in enumerate(((c, '混沌序列（g = 2.5）'), (r, '同一批数值打乱顺序后的随机序列'))):
    ax[row, 0].plot(s[:150], '.-', color=BLUE, lw=0.7); ax[row, 0].set_title(name); ax[row, 0].set_ylabel('$x_n$')
    ax[row, 1].plot(s[:-1], s[1:], '.', color=BLUE, ms=2.5); ax[row, 1].set_ylabel('$x_{n+1}$'); ax[row, 1].set_aspect('equal')
    ax[row, 1].set_title('回归图：' + ('点全落在一条曲线上' if row == 0 else '点散布在整个平面'))
ax[1, 0].set_xlabel('迭代次数 $n$'); ax[1, 1].set_xlabel('$x_n$')
fig.savefig(os.path.join(out, 'chaos_vs_random.png')); plt.close(fig)

# 5 stretch and fold
fig, ax = plt.subplots(1, 3, figsize=(13, 3.9)); g = 2.5; xx = np.linspace(-1, 1, 4000)
for a, k in zip(ax, (1, 2, 4)):
    y = xx.copy()
    for _ in range(k): y = f(y, g)
    a.plot(xx, y, color='k', lw=0.9); a.set_title(f'迭代 {k} 次后的结果 $f^{{({k})}}(x_0)$，g = 2.5'); a.set_xlabel('初始值 $x_0$'); a.set_ylim(-1.05, 1.05)
    a.axvspan(0.30, 0.34, color=RED, alpha=0.3)
ax[0].set_ylabel('$x_n$')
fig.savefig(os.path.join(out, 'stretch_fold.png')); plt.close(fig)
