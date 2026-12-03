"""Draw the Ouroboros hex-sticker logo.

Run from the package root:  python tools/make_logo.py
Writes man/figures/logo.svg and man/figures/logo.png (517 x 598 px).

Design: the sticker is the aromatic ring symbol of benzene. The hexagonal
border is the ring of six carbons and a snake biting its own tail (Kekule's
dream) is the inner circle. Inside the snake is benzene's lowest pi orbital
(a2u), drawn from a calculation: RHF/6-31G* at an ideal D6h geometry
(C-C 1.39 A, C-H 1.09 A), isosurface +/-0.06, blue positive and yellow
negative, viewed 35 degrees above the ring plane. Colours follow the RPySCF
logo (Python blue and yellow on dark navy).
Needs pyscf, numpy, scikit-image, matplotlib and pillow; the text is drawn
with "Avenir Next" when available. Takes a few seconds.
"""
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon, Ellipse, Circle
from matplotlib.colors import to_rgb
from matplotlib import font_manager as fm
from mpl_toolkits.mplot3d.art3d import Poly3DCollection
from skimage.measure import marching_cubes
from PIL import Image
from pyscf import gto, scf, symm

NAVY, OUTLINE, LIGHT = "#10233A", "#8EBBEA", "#E3E6EA"
ORB_POS, ORB_NEG = "#6FA3DB", "#F7C600"
fonts = {f.name for f in fm.fontManager.ttflist}
FONT = next(f for f in ["Avenir Next", "Ubuntu", "Helvetica Neue", "DejaVu Sans"]
            if f in fonts)
plt.rcParams["svg.fonttype"] = "path"
plt.rcParams["svg.hashsalt"] = "ouroboros-logo"


# --- benzene a2u orbital ----------------------------------------------------

def a2u_orbital():
    """Benzene RHF/6-31G* lowest pi orbital (a2u; B1u in PySCF's D2h) on a
    grid in Bohr, sign chosen so that the lobe above the ring is positive."""
    a = np.arange(6) * np.pi / 3
    atoms = [("C", (1.39 * np.cos(t), 1.39 * np.sin(t), 0)) for t in a] + \
            [("H", (2.48 * np.cos(t), 2.48 * np.sin(t), 0)) for t in a]
    mol = gto.M(atom=atoms, basis="6-31g*", symmetry=True, verbose=0)
    mf = scf.RHF(mol)
    mf.kernel()
    lab = symm.label_orb_symm(mol, mol.irrep_name, mol.symm_orb, mf.mo_coeff)
    nocc = mol.nelectron // 2
    k = next(i for i in range(nocc) if lab[i] == "B1u")     # lowest pi MO
    xs, zs = np.linspace(-8.5, 8.5, 120), np.linspace(-5.0, 5.0, 72)
    X, Y, Z = np.meshgrid(xs, xs, zs, indexing="ij")
    psi = (mol.eval_gto("GTOval", np.c_[X.ravel(), Y.ravel(), Z.ravel()])
           @ mf.mo_coeff[:, k]).reshape(X.shape)
    if psi[60, 80, 62] < 0:
        psi = -psi
    return psi, (xs, zs)


def _render(draw, elev, azim):
    fig = plt.figure(figsize=(6, 6))
    ax = fig.add_axes([0, 0, 1, 1], projection="3d")
    fig.patch.set_alpha(0); ax.patch.set_alpha(0)
    draw(ax)
    for s in (ax.set_xlim, ax.set_ylim, ax.set_zlim):
        s(-4.8, 4.8)
    ax.set_box_aspect((1, 1, 1)); ax.view_init(elev=elev, azim=azim); ax.axis("off")
    fig.canvas.draw()
    im = Image.frombuffer("RGBA", fig.canvas.get_width_height(), fig.canvas.buffer_rgba())
    plt.close(fig)
    return im.copy()


def orbital_image(iso=0.06, elev=35, azim=-60):
    """Shaded isosurfaces, negative (lower) lobe first: seen from above the
    ring plane the upper lobe is always in front of the lower one."""
    psi, (xs, zs) = a2u_orbital()
    spacing = (xs[1] - xs[0], xs[1] - xs[0], zs[1] - zs[0])
    origin = np.array([xs[0], xs[0], zs[0]])
    light = np.array([0.3, -0.5, 0.8]); light /= np.linalg.norm(light)

    def lobe(level, col):
        def draw(ax):
            v, f, _, _ = marching_cubes(psi, level, spacing=spacing)
            t = (v + origin)[f]
            n = np.cross(t[:, 1] - t[:, 0], t[:, 2] - t[:, 0])
            n /= np.linalg.norm(n, axis=1)[:, None] + 1e-12
            shade = 0.40 + 0.60 * np.abs(n @ light)
            ax.add_collection3d(Poly3DCollection(
                t, facecolors=np.clip(np.array(to_rgb(col)) * shade[:, None], 0, 1),
                edgecolor="none"))
        return draw

    im = Image.alpha_composite(_render(lobe(-iso, ORB_NEG), elev, azim),
                               _render(lobe(iso, ORB_POS), elev, azim))
    return np.asarray(im.crop(im.getbbox()))


# --- sticker ----------------------------------------------------------------

def hexagon(r):
    a = np.deg2rad(np.arange(90, 450, 60))
    return np.c_[r * np.cos(a), r * np.sin(a)]


def snake(ax, c, r, th0, width, col, gap=0.30, n=240):
    """Snake along a circle: tail tip at angle th0, body counter-clockwise,
    head just before the tail tip, biting it."""
    s = np.linspace(0, 1, n)
    th = th0 + s * (2 * np.pi - gap)
    x, y = c[0] + r * np.cos(th), c[1] + r * np.sin(th)
    nx, ny = -np.cos(th), -np.sin(th)
    tx, ty = -np.sin(th), np.cos(th)
    w = np.maximum(width * np.clip(s / 0.45, 0, 1) ** 0.7, 0.004)   # tapering tail
    for i in range(n - 1):
        q = [(x[i] + nx[i] * w[i] / 2, y[i] + ny[i] * w[i] / 2),
             (x[i + 1] + nx[i + 1] * w[i + 1] / 2, y[i + 1] + ny[i + 1] * w[i + 1] / 2),
             (x[i + 1] - nx[i + 1] * w[i + 1] / 2, y[i + 1] - ny[i + 1] * w[i + 1] / 2),
             (x[i] - nx[i] * w[i] / 2, y[i] - ny[i] * w[i] / 2)]
        ax.add_patch(Polygon(q, closed=True, fc=col, ec=col, lw=0.6, zorder=4))
    hw, hl = w[-1] * 1.30, w[-1] * 2.3
    ax.add_patch(Ellipse((x[-1] + tx[-1] * hl * 0.30, y[-1] + ty[-1] * hl * 0.30),
                         hl, hw, angle=np.degrees(np.arctan2(ty[-1], tx[-1])),
                         fc=col, ec=NAVY, lw=2.0, zorder=7))
    ax.add_patch(Circle((x[-1] + tx[-1] * hl * 0.45 + nx[-1] * hw * 0.2,
                         y[-1] + ty[-1] * hl * 0.45 + ny[-1] * hw * 0.2),
                        hw * 0.11, fc=NAVY, ec="none", zorder=8))


def draw(orbital):
    fig = plt.figure(figsize=(1.73 * 2.2, 2 * 2.2))
    ax = fig.add_axes([0, 0, 1, 1])
    ax.add_patch(Polygon(hexagon(0.985), closed=True, fc=NAVY, ec=OUTLINE,
                         lw=9, joinstyle="round"))
    snake(ax, (0, 0), 0.635, np.deg2rad(110), 0.105, OUTLINE)
    h, w = orbital.shape[:2]
    cx, cy, ow = 0.0, 0.13, 0.64
    oh = ow * h / w
    ax.imshow(orbital, extent=(cx - ow / 2, cx + ow / 2, cy - oh / 2, cy + oh / 2),
              zorder=9, interpolation="lanczos")
    ax.text(0, -0.33, "ouroboros", fontsize=24, color=LIGHT,
            ha="center", va="center", family=FONT, zorder=10)
    ax.set_xlim(-0.87, 0.87); ax.set_ylim(-1.0, 1.0)
    ax.set_aspect("equal"); ax.axis("off")
    return fig


if __name__ == "__main__":
    os.makedirs(os.path.join("man", "figures"), exist_ok=True)
    fig = draw(orbital_image())
    fig.savefig(os.path.join("man", "figures", "logo.svg"), transparent=True,
                metadata={"Date": None, "Creator": None})
    fig.savefig(os.path.join("man", "figures", "logo.png"), dpi=136, transparent=True)
