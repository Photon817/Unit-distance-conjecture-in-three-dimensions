"""Figure: (left) collapse g = C ln(y_eff), C = 12 e^gamma / pi = 6.803;
(right) the record ratio g/ln ln n vs ln ln n: plateau ~10, asymptote 6.803,
and the naive e^gamma constant 13.6 which is *not* attained (chi(2)=0)."""
import json, csv
from math import log, pi, e
import numpy as np
from PIL import Image, ImageDraw, ImageFont
from r3tools import primes_upto

GAMMA = 0.5772156649015329
C = 12 * e ** GAMMA / pi          # 6.803195...
C_NAIVE = 24 * e ** GAMMA / pi    # 13.606...
PS = [int(p) for p in primes_upto(100000) if p > 2]


def chi(p, n):
    a = (-4 * n) % p
    if a == 0:
        return 0
    return 1 if pow(a, (p - 1) // 2, p) == 1 else -1


def yeff(n):
    y = 1
    for p in PS:
        if chi(p, n) == 1:
            y = p
        else:
            break
    return y


def load():
    rec = json.load(open("records_1e7.json"))
    crt = json.load(open("route1_results.json"))
    y41 = json.loads(open("y41.log").read().strip().splitlines()[-1])
    crt.append(y41)
    R = [(n, r3, g) for n, r3, g in rec if n >= 50]
    K = [(int(r["n"]), r["r3"], r["g"]) for r in crt]
    return R, K


def build_data():
    R, K = load()
    out = []
    for tag, arr in (("record", R), ("crt", K)):
        for n, r3, g in arr:
            y = yeff(n)
            out.append(dict(tag=tag, n=n, r3=r3, g=g, yeff=y,
                            lny=log(y), lln=log(log(n))))
    return out


SS = 2
W, H = 1600, 700


def make(data, path="route1_figure.png"):
    img = Image.new("RGB", (W * SS, H * SS), "white")
    d = ImageDraw.Draw(img)
    F = lambda s, b=False: ImageFont.truetype(
        "/System/Library/Fonts/Supplemental/Arial.ttf", s * SS)
    f_t, f_l, f_k, f_s = F(19, True), F(16), F(14), F(13)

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

    recs = [q for q in data if q["tag"] == "record"]
    crt = [q for q in data if q["tag"] == "crt"]

    # ---------------- left panel: g vs ln(y_eff)
    x0, y0, x1, y1 = 90, 80, 760, 600
    panel(x0, y0, x1, y1)
    xmin, xmax, ymin, ymax = 0.0, 4.6, 0.0, 32.0
    ticks(x0, y0, x1, y1, [0, 1, 2, 3, 4], [0, 5, 10, 15, 20, 25, 30],
          xmin, xmax, ymin, ymax, lambda v: f"{v:d}", lambda v: f"{v:d}")
    p1 = xy(0.0, 0.0, x0, y0, x1, y1, xmin, xmax, ymin, ymax)
    p2 = xy(4.6, C * 4.6, x0, y0, x1, y1, xmin, xmax, ymin, ymax)
    d.line([p1, p2], fill=(20, 20, 20), width=3 * SS)
    for q in recs:
        X, Y = xy(q["lny"], q["g"], x0, y0, x1, y1, xmin, xmax, ymin, ymax)
        r = 5 * SS
        d.ellipse([X - r, Y - r, X + r, Y + r], fill=(40, 90, 200), outline="white", width=SS)
    for q in crt:
        X, Y = xy(q["lny"], q["g"], x0, y0, x1, y1, xmin, xmax, ymin, ymax)
        r = 6 * SS
        d.ellipse([X - r, Y - r, X + r, Y + r], fill=(210, 60, 50), outline="white", width=SS)
    text(x0 + 18, y0 + 12, "g(n) = r3(n)/sqrt(n)  vs  ln y_eff", f_t)
    text((x0 + x1) / 2, y1 + 46, "ln y_eff   (largest y with chi(p) = +1 for all odd p <= y)", f_l, "ma")
    text(x0 + 26, y0 + 48, "g = (12 e^gamma / pi) ln y_eff = 6.803 ln y_eff", f_l)
    d.ellipse([(x0 + 26) * SS, (y1 - 66) * SS, (x0 + 36) * SS, (y1 - 56) * SS], fill=(40, 90, 200))
    text(x0 + 44, y1 - 66, "true records, n <= 1e7", f_s)
    d.ellipse([(x0 + 26) * SS, (y1 - 40) * SS, (x0 + 36) * SS, (y1 - 30) * SS], fill=(210, 60, 50))
    text(x0 + 44, y1 - 40, "CRT construction n = 2P - 1", f_s)

    # ---------------- right panel: g/ln ln n vs ln ln n
    x0, y0, x1, y1 = 900, 80, 1560, 600
    panel(x0, y0, x1, y1)
    xmin, xmax, ymin, ymax = 0.3, 4.0, 5.0, 14.5
    ticks(x0, y0, x1, y1, [0.5, 1, 1.5, 2, 2.5, 3, 3.5, 4],
          [5, 6, 7, 8, 9, 10, 11, 12, 13, 14],
          xmin, xmax, ymin, ymax, lambda v: f"{v:g}", lambda v: f"{v:d}")
    for val, style, col, lab in [
            (C, "solid", (20, 20, 20), "asymptotic constant  6.803"),
            (C_NAIVE, "dot", (150, 40, 40), "naive e^gamma constant  13.61 (not attained)")]:
        A = xy(xmin, val, x0, y0, x1, y1, xmin, xmax, ymin, ymax)
        B = xy(xmax, val, x0, y0, x1, y1, xmin, xmax, ymin, ymax)
        if style == "solid":
            d.line([A, B], fill=col, width=3 * SS)
        else:
            x = A[0]
            while x < B[0]:
                d.line([x, A[1], min(x + 10 * SS, B[0]), A[1]], fill=col, width=2 * SS)
                x += 20 * SS
    for q in recs:
        X, Y = xy(q["lln"], q["g"] / q["lln"], x0, y0, x1, y1, xmin, xmax, ymin, ymax)
        r = 5 * SS
        d.ellipse([X - r, Y - r, X + r, Y + r], fill=(40, 90, 200), outline="white", width=SS)
    for q in crt:
        X, Y = xy(q["lln"], q["g"] / q["lln"], x0, y0, x1, y1, xmin, xmax, ymin, ymax)
        r = 6 * SS
        d.ellipse([X - r, Y - r, X + r, Y + r], fill=(210, 60, 50), outline="white", width=SS)
    text(x0 + 18, y0 + 12, "record ratio  g / ln ln n  vs  ln ln n", f_t)
    text((x0 + x1) / 2, y1 + 46, "ln ln n", f_l, "ma")
    def td(px, py, s, f, fill="black"):
        X, Y = xy(px, py, x0, y0, x1, y1, xmin, xmax, ymin, ymax)
        d.text((X, Y), s, font=f, fill=fill, anchor="lm")
    td(0.42, 7.05, "asymptotic constant  6.803", f_l)
    td(0.42, 8.05, "records sit near 10 over the whole range;", f_s)
    td(0.42, 8.45, "approach is  1 + ln ln ln n / ln ln n", f_s)
    td(0.42, 13.85, "13.61 = 24 e^gamma / pi   (excluded: chi(2)=0)", f_s, fill=(150, 40, 40))

    img = img.resize((W, H), Image.LANCZOS)
    img.save(path)
    print("saved", path)


if __name__ == "__main__":
    data = build_data()
    make(data)
    with open("route1_table.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["tag", "n", "r3", "g", "y_eff", "ln_y_eff", "ln_ln_n",
                    "g_over_lnln", "g_over_C_ln_y"])
        for q in data:
            w.writerow([q["tag"], q["n"], q["r3"], f'{q["g"]:.6f}', q["yeff"],
                        f'{q["lny"]:.6f}', f'{q["lln"]:.6f}',
                        f'{q["g"]/q["lln"]:.6f}', f'{q["g"]/(C*q["lny"]):.6f}'])
    print("saved route1_table.csv")
