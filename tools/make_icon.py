"""Draws Formula's application icon (azulene drawn in white on a blue tile) and saves it as a
PNG for the window and an ICO for Windows, and writes the Mac app icon as an Icon Composer file
(installer/macos/Formula.icon): a blue gradient background and the azulene as a white vector
layer on a square, unmasked 1024-point canvas. macOS gives it its shape, depth and dark, clear
and tinted looks; build-dmg.sh compiles it with actool.

    python3 app/tools/make_icon.py
"""
import math
import os

from PIL import Image, ImageDraw

HERE = os.path.dirname(os.path.abspath(__file__))
APP = os.path.dirname(HERE)
S = 1024  # drawn large, then scaled down smoothly


def azulene():
    """The bonds of azulene, bond length 1, y up: (start, end, ring centre for an inner line)."""
    def ring(n, cx, start, step):
        r = 1 / (2 * math.sin(math.pi / n))  # circumradius for bonds of length 1
        return [(cx + r * math.cos(start + step * k), r * math.sin(start + step * k)) for k in range(n)]

    a7 = 1 / (2 * math.tan(math.pi / 7))
    a5 = 1 / (2 * math.tan(math.pi / 5))
    seven = ring(7, -a7, math.pi / 7, 2 * math.pi / 7)
    five = ring(5, a5, 4 * math.pi / 5, -2 * math.pi / 5)
    c7, c5 = (-a7, 0.0), (a5, 0.0)
    bonds = []
    for k in range(7):
        bonds.append((seven[k], seven[(k + 1) % 7], c7 if k in (1, 3, 5) else None))
    for k in range(4):
        bonds.append((five[k], five[k + 1], c5 if k in (0, 2) else None))
    return bonds, seven + five


def strokes(width):
    """Azulene as line segments in pixels on an S-pixel canvas, drawing `width` pixels wide,
    and the line width: the ring bonds, then each double bond's shorter inner line."""
    bonds, pts = azulene()
    xs = [p[0] for p in pts]
    ys = [p[1] for p in pts]
    scale = width / (max(xs) - min(xs))
    ox = S / 2 - scale * (max(xs) + min(xs)) / 2
    oy = S / 2 + scale * (max(ys) + min(ys)) / 2

    def px(p):
        return (ox + scale * p[0], oy - scale * p[1])

    out = []
    for a, b, centre in bonds:
        out.append((px(a), px(b)))
        if centre:
            # Inner line: moved towards the ring centre and trimmed at both ends.
            mx, my = (a[0] + b[0]) / 2, (a[1] + b[1]) / 2
            nx, ny = centre[0] - mx, centre[1] - my
            nl = math.hypot(nx, ny)
            off = 0.27
            sx, sy = nx / nl * off, ny / nl * off
            t = 0.20
            ia = (a[0] + (b[0] - a[0]) * t + sx, a[1] + (b[1] - a[1]) * t + sy)
            ib = (b[0] + (a[0] - b[0]) * t + sx, b[1] + (a[1] - b[1]) * t + sy)
            out.append((px(ia), px(ib)))
    return out, 0.145 * scale


def draw(pad=40, radius=200):
    img = Image.new("RGBA", (S, S), (0, 0, 0, 0))
    d = ImageDraw.Draw(img)
    # Blue tile, a little lighter at the top.
    tile = Image.new("RGBA", (S, S))
    for y in range(S):
        f = y / S
        tile.paste((int(56 - 24 * f), int(124 - 30 * f), int(228 - 30 * f), 255), (0, y, S, y + 1))
    mask = Image.new("L", (S, S), 0)
    ImageDraw.Draw(mask).rounded_rectangle([pad, pad, S - pad, S - pad], radius=radius, fill=255)
    img.paste(tile, (0, 0), mask)
    segs, w = strokes(0.80 * (S - 2 * pad))
    for a, b in segs:
        d.line([a, b], fill="white", width=round(w))
        for q in (a, b):
            d.ellipse([q[0] - w / 2, q[1] - w / 2, q[0] + w / 2, q[1] + w / 2], fill="white")
    return img


def main():
    big = draw()
    png = big.resize((256, 256), Image.LANCZOS)
    os.makedirs(os.path.join(APP, "assets"), exist_ok=True)
    png.save(os.path.join(APP, "assets", "icon.png"))
    sizes = [(16, 16), (24, 24), (32, 32), (48, 48), (64, 64), (128, 128), (256, 256)]
    big.resize((256, 256), Image.LANCZOS).save(os.path.join(APP, "installer", "windows", "formula.ico"), sizes=sizes)
    mac_icon(os.path.join(APP, "installer", "macos", "Formula.icon"))
    print("saved assets/icon.png, installer/windows/formula.ico and installer/macos/Formula.icon")


def mac_icon(path):
    """The Icon Composer file. Apple's rules for macOS 26 icons: a square 1024 canvas with no
    mask, margin, shadow or highlight (the system adds those), the background as a fill, and the
    picture as vector layers whose lines are not too thin."""
    segs, w = strokes(0.70 * S)
    lines = "\n".join(
        f'  <line x1="{a[0]:.1f}" y1="{a[1]:.1f}" x2="{b[0]:.1f}" y2="{b[1]:.1f}"/>' for a, b in segs)
    svg = (f'<svg xmlns="http://www.w3.org/2000/svg" width="{S}" height="{S}" viewBox="0 0 {S} {S}">\n'
           f'<g stroke="#ffffff" stroke-width="{w:.1f}" stroke-linecap="round" fill="none">\n'
           f'{lines}\n</g>\n</svg>\n')
    os.makedirs(os.path.join(path, "Assets"), exist_ok=True)
    with open(os.path.join(path, "Assets", "azulene.svg"), "w") as f:
        f.write(svg)

    def srgb(r, g, b):
        return f"srgb:{r / 255:.5f},{g / 255:.5f},{b / 255:.5f},1.00000"

    spec = {
        "fill": {
            "linear-gradient": [srgb(56, 124, 228), srgb(32, 94, 198)],
            "orientation": {"start": {"x": 0.5, "y": 0}, "stop": {"x": 0.5, "y": 1}},
        },
        "groups": [{
            "layers": [{"image-name": "azulene.svg", "name": "azulene", "glass": True}],
            "shadow": {"kind": "neutral", "opacity": 0.5},
            "translucency": {"enabled": True, "value": 0.4},
        }],
        "supported-platforms": {"squares": "shared"},
    }
    import json
    with open(os.path.join(path, "icon.json"), "w") as f:
        json.dump(spec, f, indent=2)
        f.write("\n")


if __name__ == "__main__":
    main()
