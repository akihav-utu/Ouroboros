"""Build man/figures/social-preview.png, the 1280 x 640 social preview card of
the GitHub repository and the pkgdown website: the hex logo, the three
tiles of man/figures/news-banner.png and a tagline, on the logo's navy.

Run from the package root:  python tools/make_social_preview.py
Needs Pillow. Fonts: Arial (bold and regular) if the system has it, else
DejaVu Sans.
"""
from pathlib import Path

from PIL import Image, ImageDraw, ImageFont

NAVY, LIGHT, BLUE = "#10233A", "#E3E6EA", "#8EBBEA"
TAGLINE = "Quantum chemistry in 3-D, from R"
LABELS = ["Small molecules", "Proteins", "Crystals"]
FIG = Path("man") / "figures"


def font(bold, size):
    names = (["Arial Bold.ttf", "Arial_Bold.ttf", "arialbd.ttf", "DejaVuSans-Bold.ttf"] if bold
             else ["Arial.ttf", "arial.ttf", "DejaVuSans.ttf"])
    for name in names:
        try:
            return ImageFont.truetype(name, size)
        except OSError:
            continue
    return ImageFont.load_default()


def rounded(im, r=18):
    mask = Image.new("L", im.size, 0)
    ImageDraw.Draw(mask).rounded_rectangle((0, 0, *im.size), r, fill=255)
    out = Image.new("RGBA", im.size)
    out.paste(im, (0, 0), mask)
    return out


def main():
    banner = Image.open(FIG / "news-banner.png").convert("RGB")
    # the banner holds three 400 x 400 tiles, 12 px apart, above their labels
    tiles = [banner.crop((x, 0, x + 400, 400)) for x in (0, 412, 824)]
    logo = Image.open(FIG / "logo.png").convert("RGBA")

    W, H = 1280, 640
    card = Image.new("RGB", (W, H), NAVY)
    d = ImageDraw.Draw(card)
    lh = 470
    lw = int(logo.width * lh / logo.height)
    small = logo.resize((lw, lh), Image.LANCZOS)
    card.paste(small, (60, (H - lh) // 2 - 30), small)

    x0 = 60 + lw + 50
    avail = W - 50 - x0
    d.text((x0, 52), "Ouroboros", fill=LIGHT, font=font(True, 72))
    d.text((x0 + 4, 140), "R package  \u00b7  version 0.1.0", fill=BLUE, font=font(False, 28))
    gap = 22
    ts = (avail - 2 * gap) // 3
    for k, (tile, label) in enumerate(zip(tiles, LABELS)):
        x, y = x0 + k * (ts + gap), 200
        t = rounded(tile.resize((ts, ts), Image.LANCZOS))
        card.paste(t, (x, y), t)
        f = font(False, 26)
        d.text((x + (ts - d.textlength(label, font=f)) / 2, y + ts + 12), label, fill=LIGHT, font=f)
    f = font(True, 44)
    d.text(((W - d.textlength(TAGLINE, font=f)) / 2, H - 92), TAGLINE, fill=BLUE, font=f)
    card.save(FIG / "social-preview.png", optimize=True)


if __name__ == "__main__":
    main()
