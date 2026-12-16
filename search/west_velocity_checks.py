"""Sensitivity checks and figure for west_motion.py."""
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.optimize import brentq
from west_motion import ROOT, COLUMNS, K, vectors, difference, np, pd


def check():
    stars = pd.read_csv(ROOT/'west_motion_stars.csv')
    west, hsc = [stars.loc[stars.region == i, COLUMNS].to_numpy()
                 for i in ('west', 'HSC1001')]
    a, b = [vectors(np.median(s, axis=0)) for s in (west, hsc)]
    d = np.array(3.)
    target = brentq(lambda x: difference(a, b, d, np.asarray(x))[2], 3., 5.)
    print('HSC distance for zero residual at west = 3 kpc:', target)
    omissions = []
    for group in (west, hsc):
        for i in range(len(group)):
            reduced = vectors(np.median(np.delete(group, i, axis=0), axis=0))
            pair = (reduced, b) if group is west else (a, reduced)
            omissions.append(difference(*pair, d, d)[2])
    offsets = np.linspace(-.02, .02, 41)
    for name, grid in [
        ('one star removed', omissions),
        ('rotation grid', [difference(a, b, d, d, v, r)[2]
                           for v in (210, 236, 260) for r in (7.8, 8.15, 8.5)]),
        ('parallax grid', [difference(a, b, 1/(a[2]+i), 1/(b[2]+j))[2]
                           for i in offsets for j in offsets])]:
        print(name, np.min(grid), np.max(grid))
    normal = np.cross(a[0], b[0])
    normal /= np.linalg.norm(normal)
    projected = [K*d*(vectors(s)[1] @ normal) for s in (west, hsc)]
    print('project before median, residual:', np.diff([np.median(p) for p in projected])[0]
          - difference(a, b, d, d)[1])
    # Repeat the bootstrap with independent regional offsets in each draw.
    rng = np.random.default_rng(42)
    perturbed = []
    for group in (west, hsc):
        draws = rng.integers(len(group), size=(20000, len(group)))
        centers = np.median(group[draws], axis=1)
        centers[:, 2:] += rng.normal(0, .02, (len(draws), 3))
        perturbed.append(vectors(centers))
    for x, y in [(d, d), (1/perturbed[0][2], 1/perturbed[1][2])]:
        residual = difference(*perturbed, x, y)[2]
        print('regional offsets, central 95%:', np.percentile(residual, [2.5, 97.5]))
    return a, b, target


def plot(a, b, target):
    data = pd.read_csv(ROOT/'west_hsc_shear.csv')
    fig, (left, right) = plt.subplots(1, 2, figsize=(10, 4.4), layout='constrained')
    blue, rust = '#155b80', '#ab431b'
    for ax in (left, right):
        ax.spines[['right','top']].set_visible(False)
        ax.grid(axis='x', color='#e1e8ec')
        ax.set_axisbelow(True)
    for model, offset, color, label in [('shared', .1, blue, 'All at 3 kpc'),
                                         ('individual', -.1, rust, 'Inverse median parallaxes')]:
        t = data[(data.term == 'residual') & (data.distance == model)]
        left.errorbar(t.kms, np.arange(3)+offset, xerr=[t.kms-t.low95, t.high95-t.kms],
                      fmt='o', color=color, capsize=4, label=label)
    left.set_yticks(range(3), ['East → West', 'East → HSC', 'West → HSC'])
    left.set_ylim(-.45, 2.55)
    left.axvline(0, color='grey', ls='--')
    left.set_xlabel('Residual velocity (km/s)')
    left.set_title('After subtracting Galactic rotation', loc='left', weight='bold')
    left.legend(loc='lower left', bbox_to_anchor=(0, -.32), frameon=False)
    x = np.linspace(2.6, 4.15, 200)
    y = difference(a, b, np.array(3.), x)[2]
    right.plot(x, y, color=blue, lw=2)
    right.axhline(0, color='grey', ls='--')
    right.scatter([3, target], [difference(a,b,np.array(3.),np.array(3.))[2], 0], color=rust, zorder=3)
    right.text(3.03, -3.38, 'Equal distance')
    right.text(target-.04, .25, f'Zero at {target:.2f} kpc', ha='right')
    right.set_title('Holding West at 3 kpc', loc='left', weight='bold')
    right.set_xlabel('Assumed HSC 1001 distance (kpc)')
    right.set_ylabel('West → HSC residual (km/s)')
    fig.savefig(ROOT/'west_velocity.png', dpi=170)


if __name__ == '__main__':
    plot(*check())
