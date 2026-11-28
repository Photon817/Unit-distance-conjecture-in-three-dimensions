"""Figure for direction 1: three tiers of constructions.

left : g = r3/sqrt(n) vs ln(y_eff)   -- all collapse onto 6.803 ln(y_eff)
right: y_eff / ln n vs ln n          -- CRT ~1, square trick ~2, records ~3-4
"""
import json
from math import log, pi, e
import numpy as np
from PIL import Image, ImageDraw, ImageFont
from r3tools import primes_upto, r3_sieve
from route1 import chi_minus4n
from square_trick import square_trick

GAMMA = 0.5772156649015329
C = 12 * e ** GAMMA / pi
PS = [int(p) for p in primes_upto(200000) if p > 2]


def yeff(n):
    y = 1
    for p in PS:
        if chi_minus4n(p, n) == 1:
            y = p
        else:
            break
    return y


def collect():
    data = []
    # records
    for n, r3, g in json.load(open("records_1e7.json")):
        if n < 100:
            continue
        data.append(dict(tag="record", n=n, g=g, y=yeff(n), ydes=yeff(n)))
    # CRT
    for r in json.load(open("route1_results.json")):
        n = int(r["n"])
        data.append(dict(tag="crt", n=n, g=r["g"], y=yeff(n), ydes=r["y"]))
    y41 = json.loads(open("y41.log").read().strip().splitlines()[-1])
    data.append(dict(tag="crt", n=int(y41["n"]), g=y41["g"], y=yeff(int(y41["n"])), ydes=41))
    # square trick
    primes = primes_upto(10 ** 7)
    for y in [11, 13, 17, 19, 23, 29, 31, 37, 41, 43]:
        P, best = square_trick(y, primes)
        if best is None:
            continue
        m, n = best
        r3 = r3_sieve(n)
        g = r3 / n ** 0.5
        data.append(dict(tag="sq", n=n, g=g, y=yeff(n), ydes=y))
    return data


SS = 2
W, H = 1600, 700


def make(data, path="direction1_figure.png"):
    img = Image.new("RGB", (W * SS, H * SS), "white")
    d = ImageDraw.Draw(img)
    F = lambda s: ImageFont.truetype(
        "/System/Library/Fonts/Supplemental/Arial.ttf", s * SS)
    f_t, f_l, f_k, f_s = F(19), F(15), F(14), F(13)

    def panel(x0, y0, x1, y1):
        d.rectangle([x0 * SS, y0 * SS, x1 * SS, y1 * SS], outline="black", width=2 * SS)

    def xy(px, py, x0, y0, x1, y1, xmin, xmax, ymin, ymax):
        X = x0 + (px - xmin) / (xmax - xmin) * (x1 - x0)
        Y = y1 - (py - ymin) / (ymax - ymin) * (y1 - y0)
        return X * SS, Y * SS

    def text(x, y, s, f, anchor="la", fill="black"):
        d.text((x * SS, y * SS), s, font=f, fill=fill, anchor=anchor)

    def ticks(x0, y0, x1, y1, xt, yt, xmin, xmax, ymin, ymax, fx, fy):
        for vx in xt:
            X, Y = xy(vx, ymin, x0, y0, x1, y1, xmin, xmax, ymin, ymax)
            d.line([X, Y, X, Y + 8 * SS], fill="black", width=SS)
            text(X / SS, y1 + 14, fx(vx), f_k, "ma")
        for vy in yt:
            X, Y = xy(xmin, vy, x0, y0, x1, y1, xmin, xmax, ymin, ymax)
            d.line([X - 8 * SS, Y, X, Y], fill="black", width=SS)
            text(x0 - 10, Y / SS, fy(vy), f_k, "rm")

    col = dict(record=(40, 90, 200), crt=(210, 60, 50), sq=(20, 150, 90))

    # ------- left: g vs ln y_eff
    x0, y0, x1, y1 = 90, 70, 770, 600
    panel(x0, y0, x1, y1)
    xmin, xmax, ymin, ymax = 0, 4.6, 0, 32
    ticks(x0, y0, x1, y1, [0, 1, 2, 3, 4], [0, 5, 10, 15, 20, 25, 30],
          xmin, xmax, ymin, ymax, lambda v: f"{v:g}", lambda v: f"{v:d}")
    p1 = xy(0, 0, x0, y0, x1, y1, xmin, xmax, ymin, ymax)
    p2 = xy(4.6, C * 4.6, x0, y0, x1, y1, xmin, xmax, ymin, ymax)
    d.line([p1, p2], fill=(0, 0, 0), width=3 * SS)
    for q in data:
        X, Y = xy(log(q["y"]), q["g"], x0, y0, x1, y1, xmin, xmax, ymin, ymax)
        r = (5 if q["tag"] != "crt" else 6) * SS
        d.ellipse([X - r, Y - r, X + r, Y + r], fill=col[q["tag"]],
                  outline="white", width=SS)
    text(x0 + 18, y0 + 10, "all three constructions collapse on", f_t)
    text(x0 + 18, y0 + 34, "g = (12 e^gamma / pi) ln y_eff = 6.803 ln y_eff", f_l)
    text((x0 + x1) / 2, y1 + 46, "ln y_eff", f_l, "ma")
    for i, (tag, lab) in enumerate([("record", "true records, n <= 1e7"),
                                    ("crt", "CRT: n = P - 1  (y ~ ln n)"),
                                    ("sq", "square trick: n = P - m^2  (y ~ 2 ln n)")]):
        yy = y1 - 92 + i * 26
        d.ellipse([(x0 + 24) * SS, yy * SS, (x0 + 34) * SS, (yy + 10) * SS],
                  fill=col[tag])
        text(x0 + 42, yy - 2, lab, f_s)

    # ------- right: y_eff / ln n vs ln n
    x0, y0, x1, y1 = 900, 70, 1560, 600
    panel(x0, y0, x1, y1)
    xmin, xmax, ymin, ymax = 3.0, 20.5, 0.0, 5.4
    ticks(x0, y0, x1, y1, [5, 10, 15, 20], [0, 1, 2, 3, 4, 5],
          xmin, xmax, ymin, ymax, lambda v: f"{v:g}", lambda v: f"{v:d}")
    for val in (1, 2):
        A = xy(xmin, val, x0, y0, x1, y1, xmin, xmax, ymin, ymax)
        B = xy(xmax, val, x0, y0, x1, y1, xmin, xmax, ymin, ymax)
        x = A[0]
        while x < B[0]:
            d.line([x, A[1], min(x + 9 * SS, B[0]), A[1]], fill=(120, 120, 120), width=2 * SS)
            x += 18 * SS
    # heuristic extreme-value guide  1.44 ln ln n
    pts = []
    for xn in np.linspace(5, 20.5, 120):
        pts.append(xy(xn, 1.4427 * log(log(xn)), x0, y0, x1, y1, xmin, xmax, ymin, ymax))
    d.line(pts, fill=(150, 150, 150), width=2 * SS)
    for q in data:
        X, Y = xy(log(q["n"]), q["ydes"] / log(q["n"]), x0, y0, x1, y1,
                  xmin, xmax, ymin, ymax)
        r = (5 if q["tag"] != "crt" else 6) * SS
        d.ellipse([X - r, Y - r, X + r, Y + r], fill=col[q["tag"]],
                  outline="white", width=SS)
    text(x0 + 18, y0 + 10, "effective cutoff / ln n", f_t)
    text((x0 + x1) / 2, y1 + 46, "ln n", f_l, "ma")
    X1, Y1 = xy(3.15, 1.06, x0, y0, x1, y1, xmin, xmax, ymin, ymax)
    text(X1 / SS, Y1 / SS, "1", f_k, fill=(90, 90, 90))
    X2, Y2 = xy(3.15, 2.06, x0, y0, x1, y1, xmin, xmax, ymin, ymax)
    text(X2 / SS, Y2 / SS, "2", f_k, fill=(90, 90, 90))
    Xg, Yg = xy(11.0, 1.62, x0, y0, x1, y1, xmin, xmax, ymin, ymax)
    text(Xg / SS, Yg / SS, "grey: 1.44 ln ln n", f_s, fill=(120, 120, 120))
    text(x0 + 24, y1 - 70, "records: y_eff ~ ln n ln ln n", f_s)
    text(x0 + 24, y1 - 48, "square trick: y_eff = 2 ln n - O(ln ln n)", f_s)
    text(x0 + 24, y1 - 26, "CRT: y_eff = ln n", f_s)

    img = img.resize((W, H), Image.LANCZOS)
    img.save(path)
    print("saved", path)


if __name__ == "__main__":
    data = collect()
    for q in data:
        q["g_over_lnln"] = q["g"] / log(log(q["n"]))
    json.dump(data, open("direction1_data.json", "w"), indent=1)
    make(data)
    print(f"{'tag':>7} {'n':>16} {'g':>8} {'y_eff':>7} {'y/ln n':>7} {'g/lnln':>7}")
    for q in data:
        print(f"{q['tag']:>7} {q['n']:>16} {q['g']:8.3f} {q['y']:>7} "
              f"{q['ydes']/log(q['n']):7.3f} {q['g_over_lnln']:7.3f}")
