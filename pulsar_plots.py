from __future__ import annotations

import argparse
import csv
import io
import math
import re
from pathlib import Path
from urllib.parse import urlencode
from urllib.request import urlopen

from PIL import Image, ImageDraw, ImageFont


SOURCE: Path
OUT: Path

DEFAULT_CATALOGUE_VERSION = "2.8.1"
RECYCLED_FIELD_LIMIT_G = 3.0e10
MSP_PERIOD_LIMIT_S = 0.030

W, H = 2100, 1500
M = dict(left=260, right=110, top=160, bottom=225)
BG = "white"
INK = (24, 30, 42)
GRID = (216, 222, 230)
ORDINARY = (49, 118, 196)
RECYCLED = (223, 83, 83)
REFERENCE = (48, 145, 92)


def font(size, bold=False):
    candidates = [
        r"C:\Windows\Fonts\arialbd.ttf" if bold else r"C:\Windows\Fonts\arial.ttf",
        r"C:\Windows\Fonts\DejaVuSans-Bold.ttf" if bold else r"C:\Windows\Fonts\DejaVuSans.ttf",
        "/usr/share/fonts/truetype/dejavu/DejaVuSans-Bold.ttf" if bold else "/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf",
        "/Library/Fonts/Arial Bold.ttf" if bold else "/Library/Fonts/Arial.ttf",
    ]
    for candidate in candidates:
        if Path(candidate).exists():
            return ImageFont.truetype(candidate, size)
    return ImageFont.load_default()


F_TITLE, F_LABEL, F_TICK, F_SMALL = font(48, True), font(36), font(28), font(25)


def fnum(value):
    try:
        return float(value)
    except (TypeError, ValueError):
        return None


def get_sample_names():
    names = set()
    pat = re.compile(r"^\s*\d+\s+(J\S+)")
    for line in SOURCE.read_text(encoding="utf-8", errors="ignore").splitlines():
        match = pat.match(line)
        if match:
            names.add(match.group(1))
    return names


def fetch_atnf(catalogue_version):
    params = {
        "version": catalogue_version, "Name": "Name", "JName": "JName", "P0": "P0", "P1": "P1",
        "PB": "PB", "ECC": "ECC", "EPS1": "EPS1", "EPS2": "EPS2", "Binary": "Binary",
        "startUserDefined": "true", "c1_val": "", "c2_val": "", "c3_val": "", "c4_val": "",
        "sort_attr": "jname", "sort_order": "asc", "condition": "", "pulsar_names": "",
        "ephemeris": "short", "coords_unit": "raj/decj", "radius": "", "coords_1": "", "coords_2": "",
        "style": "short csv without errors", "nohead": "nohead", "no_value": "*", "fsize": "3",
        "x_axis": "", "x_scale": "linear", "y_axis": "", "y_scale": "linear", "state": "query",
        "table_submit": "",
    }
    url = "https://www.atnf.csiro.au/research/pulsar/psrcat/proc_form.php?" + urlencode(params)
    with urlopen(url, timeout=120) as response:
        html = response.read().decode("latin-1")
    pre = re.search(r"<pre>\s*(.*?)\s*</pre>", html, flags=re.S | re.I)
    if not pre:
        raise RuntimeError("ATNF query did not return a table")
    return list(csv.reader(io.StringIO(pre.group(1)), delimiter=";")), url


def parse_rows(rows, sample_names):
    data = []
    for cols in rows:
        if len(cols) < 10:
            continue
        # serial, displayed name, JName, P0, P1, PB, ECC, EPS1, EPS2, Binary
        display_name, internal_jname = cols[1].strip(), cols[2].strip()
        if internal_jname in sample_names:
            matched_name = internal_jname
        elif display_name in sample_names:
            # Some provisional ATNF entries have a displayed name ending in
            # `_P` but an internal J-name ending in `_`.
            matched_name = display_name
        else:
            continue
        p, pdot, pb, ecc, eps1, eps2 = (fnum(v.strip()) for v in cols[3:9])
        derived_ecc = None
        if ecc is not None and ecc >= 0:
            derived_ecc = ecc
        elif eps1 is not None and eps2 is not None:
            derived_ecc = math.hypot(eps1, eps2)
        bsurf = (
            3.2e19 * math.sqrt(p * pdot)
            if p is not None and pdot is not None and pdot > 0
            else None
        )
        if bsurf is not None and bsurf <= RECYCLED_FIELD_LIMIT_G:
            recycled, basis = True, "Bsurf <= 3e10 G"
        elif p is not None and p <= MSP_PERIOD_LIMIT_S and (pdot is None or pdot <= 0):
            recycled, basis = True, "P <= 30 ms with unusable Pdot"
        else:
            recycled, basis = False, "not classified as recycled/MSP"
        data.append({
            "jname": matched_name, "p_s": p, "pdot": pdot, "pb_d": pb,
            "ecc": derived_ecc, "binary_model": cols[9].strip(), "recycled": recycled,
            "classification_basis": basis,
        })
    return data


def log10(value):
    return math.log10(value)


def padded_domain(values, frac=0.07):
    lo, hi = min(values), max(values)
    pad = max((hi - lo) * frac, 0.15)
    return lo - pad, hi + pad


def tick_values(lo, hi):
    step = 0.5 if hi - lo < 2 else 1.0
    first, last = math.ceil(lo / step), math.floor(hi / step)
    return [i * step for i in range(first, last + 1)]


def format_exponent(value):
    return str(int(value)) if float(value).is_integer() else f"{value:.1f}"


def draw_axes(draw, title, xlabel, ylabel, xdom, ydom):
    left, right, top, bottom = M["left"], W - M["right"], M["top"], H - M["bottom"]
    draw.text((left, 52), title, fill=INK, font=F_TITLE)
    draw.rectangle((left, top, right, bottom), outline=INK, width=3)

    def sx(x): return left + (x - xdom[0]) / (xdom[1] - xdom[0]) * (right - left)
    def sy(y): return bottom - (y - ydom[0]) / (ydom[1] - ydom[0]) * (bottom - top)

    for v in tick_values(*xdom):
        x = sx(v)
        draw.line((x, top, x, bottom), fill=GRID, width=2)
        label = f"10^{format_exponent(v)}"
        box = draw.textbbox((0, 0), label, font=F_TICK)
        draw.text((x - (box[2] - box[0]) / 2, bottom + 18), label, fill=INK, font=F_TICK)
    for v in tick_values(*ydom):
        y = sy(v)
        draw.line((left, y, right, y), fill=GRID, width=2)
        label = f"10^{format_exponent(v)}"
        box = draw.textbbox((0, 0), label, font=F_TICK)
        draw.text((left - 22 - (box[2] - box[0]), y - (box[3] - box[1]) / 2), label, fill=INK, font=F_TICK)
    xb = draw.textbbox((0, 0), xlabel, font=F_LABEL)
    draw.text(((left + right - (xb[2] - xb[0])) / 2, H - 115), xlabel, fill=INK, font=F_LABEL)
    # Rotated y axis label.
    yb = draw.textbbox((0, 0), ylabel, font=F_LABEL)
    label_img = Image.new("RGBA", (yb[2] - yb[0] + 10, yb[3] - yb[1] + 10), (255, 255, 255, 0))
    ImageDraw.Draw(label_img).text((5, 5), ylabel, fill=INK, font=F_LABEL)
    label_img = label_img.rotate(90, expand=True)
    image.paste(label_img, (45, (top + bottom - label_img.height) // 2), label_img)
    return sx, sy, (left, right, top, bottom)


def legend(draw, entries):
    x, y = W - M["right"] - 560, 26
    for color, label, shape in entries:
        if shape == "line":
            draw.line((x, y + 17, x + 44, y + 17), fill=color, width=5)
        else:
            draw.ellipse((x, y, x + 28, y + 28), fill=color)
        draw.text((x + 56, y - 5), label, fill=INK, font=F_SMALL)
        y += 38


def new_image():
    global image
    image = Image.new("RGB", (W, H), BG)
    return image, ImageDraw.Draw(image)


def scatter(draw, points, sx, sy, color, radius=5):
    for x, y in points:
        px, py = sx(x), sy(y)
        draw.ellipse((px - radius, py - radius, px + radius, py + radius), fill=color)


def save(image, name):
    image.save(OUT / name, quality=95)


def plot_ppdot(data):
    valid = [r for r in data if r["p_s"] and r["pdot"] and r["pdot"] > 0]
    xs, ys = [log10(r["p_s"]) for r in valid], [log10(r["pdot"]) for r in valid]
    xdom, ydom = padded_domain(xs), padded_domain(ys)
    # Keep the canonical overview scale, while retaining the data extrema.
    xdom = (min(xdom[0], -3.4), max(xdom[1], 1.4))
    ydom = (min(ydom[0], -22.5), max(ydom[1], -10.5))
    im, draw = new_image()
    sx, sy, _ = draw_axes(draw, "Pulsar period–period-derivative diagram", "Spin period P (s)", "Period derivative dP/dt (s/s)", xdom, ydom)
    ordinary = [(log10(r["p_s"]), log10(r["pdot"])) for r in valid if not r["recycled"]]
    recycled = [(log10(r["p_s"]), log10(r["pdot"])) for r in valid if r["recycled"]]
    scatter(draw, ordinary, sx, sy, ORDINARY, 4)
    scatter(draw, recycled, sx, sy, RECYCLED, 5)
    # Death line B/P^2 = 1.7e11 G s^-2, combined with B=3.2e19 sqrt(P Pdot).
    death = []
    for i in range(300):
        x = xdom[0] + i * (xdom[1] - xdom[0]) / 299
        p = 10 ** x
        pdot = (1.7e11 / 3.2e19) ** 2 * p ** 3
        y = log10(pdot)
        if ydom[0] <= y <= ydom[1]:
            death.append((sx(x), sy(y)))
    if len(death) > 1:
        draw.line(death, fill=REFERENCE, width=5)
    draw.text((sx(0.30), sy(-17.3)), "death line", fill=REFERENCE, font=F_SMALL)
    legend(draw, [(ORDINARY, f"ordinary ({len(ordinary):,})", "dot"), (RECYCLED, f"recycled/MSP ({len(recycled):,})", "dot"), (REFERENCE, "death line", "line")])
    draw.text((M["left"], H - 58), "Only sources with positive measured Ṗ are shown; negative cluster values are omitted.", fill=INK, font=F_SMALL)
    save(im, "01_logp_logpdot_deathline.png")


def plot_logp_logb(data):
    valid = []
    for r in data:
        if not r["recycled"] or not r["p_s"] or not r["pdot"] or r["pdot"] <= 0:
            continue
        b = 3.2e19 * math.sqrt(r["p_s"] * r["pdot"])
        valid.append((log10(r["p_s"]), log10(b)))
    xdom, ydom = padded_domain([p[0] for p in valid]), padded_domain([p[1] for p in valid])
    im, draw = new_image()
    sx, sy, _ = draw_axes(draw, "Recycled/MSPs: spin period vs surface magnetic field", "Spin period P (s)", "Surface dipole field B (G)", xdom, ydom)
    scatter(draw, valid, sx, sy, RECYCLED, 6)
    legend(draw, [(RECYCLED, f"recycled with positive Ṗ ({len(valid):,})", "dot")])
    draw.text((M["left"], H - 58), "B = 3.2 × 10¹⁹ √(PṖ) G; recycled selection uses B ≤ 3 × 10¹⁰ G.", fill=INK, font=F_SMALL)
    save(im, "02_recycled_logp_logb.png")


def plot_all_logp_logb(data):
    valid = []
    for r in data:
        if not r["p_s"] or not r["pdot"] or r["pdot"] <= 0:
            continue
        b = 3.2e19 * math.sqrt(r["p_s"] * r["pdot"])
        valid.append((log10(r["p_s"]), log10(b), r["recycled"]))
    xdom, ydom = padded_domain([p[0] for p in valid]), padded_domain([p[1] for p in valid])
    xdom = (min(xdom[0], -3.4), max(xdom[1], 1.4))
    ydom = (min(ydom[0], 7.0), max(ydom[1], 15.6))
    im, draw = new_image()
    sx, sy, _ = draw_axes(draw, "Pulsar spin period and surface magnetic field", "Spin period P (s)", "Surface dipole field B (G)", xdom, ydom)
    ordinary = [(x, y) for x, y, recycled in valid if not recycled]
    recycled = [(x, y) for x, y, recycled in valid if recycled]
    scatter(draw, ordinary, sx, sy, ORDINARY, 4)
    scatter(draw, recycled, sx, sy, RECYCLED, 5)
    legend(draw, [(ORDINARY, f"ordinary ({len(ordinary):,})", "dot"), (RECYCLED, f"recycled/MSP ({len(recycled):,})", "dot")])
    draw.text((M["left"], H - 58), "B = 3.2 × 10¹⁹ √(PṖ) G; sources with non-positive or unavailable Ṗ are omitted.", fill=INK, font=F_SMALL)
    save(im, "05_all_pulsars_logp_logb.png")


def plot_orbit(data):
    valid = [(log10(r["p_s"]), log10(r["pb_d"])) for r in data if r["recycled"] and r["p_s"] and r["pb_d"] and r["pb_d"] > 0]
    xdom, ydom = padded_domain([p[0] for p in valid]), padded_domain([p[1] for p in valid])
    im, draw = new_image()
    sx, sy, _ = draw_axes(draw, "Recycled/MSPs: orbital period vs spin period", "Spin period P (s)", "Orbital period Pᵦ (days)", xdom, ydom)
    scatter(draw, valid, sx, sy, RECYCLED, 6)
    legend(draw, [(RECYCLED, f"recycled binaries ({len(valid):,})", "dot")])
    draw.text((M["left"], H - 58), "Only systems classified as recycled and with a reported orbital period are shown.", fill=INK, font=F_SMALL)
    save(im, "03_recycled_orbitalperiod_spinperiod.png")


def plot_ecc(data):
    valid = [(log10(r["p_s"]), log10(r["ecc"])) for r in data if r["recycled"] and r["p_s"] and r["ecc"] is not None and r["ecc"] > 0]
    xdom, ydom = padded_domain([p[0] for p in valid]), padded_domain([p[1] for p in valid])
    im, draw = new_image()
    sx, sy, _ = draw_axes(draw, "Recycled/MSPs: spin period vs orbital eccentricity", "Spin period P (s)", "Orbital eccentricity e", xdom, ydom)
    scatter(draw, valid, sx, sy, RECYCLED, 6)
    legend(draw, [(RECYCLED, f"recycled binaries ({len(valid):,})", "dot")])
    draw.text((M["left"], H - 58), "For ELL1 solutions, e = √(EPS1² + EPS2²) when ECC is not tabulated.", fill=INK, font=F_SMALL)
    save(im, "04_recycled_spinperiod_eccentricity.png")


def write_catalogue(data, url):
    columns = [
        "jname", "p_s", "pdot", "pb_d", "ecc", "binary_model",
        "recycled", "classification_basis",
    ]
    with (OUT / "pulsar_classification_and_parameters.csv").open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=columns)
        writer.writeheader()
        writer.writerows(data)
    for filename, wanted in (
        ("ordinary_pulsars.csv", False),
        ("recycled_millisecond_pulsars.csv", True),
    ):
        with (OUT / filename).open("w", newline="", encoding="utf-8") as f:
            writer = csv.DictWriter(f, fieldnames=columns)
            writer.writeheader()
            writer.writerows(row for row in data if row["recycled"] is wanted)
    n_total = len(data)
    n_recycled = sum(r["recycled"] for r in data)
    n_ord = n_total - n_recycled
    n_ppdot = sum(bool(r["p_s"] and r["pdot"] and r["pdot"] > 0) for r in data)
    n_binaries = sum(bool(r["recycled"] and r["pb_d"] and r["pb_d"] > 0) for r in data)
    n_ecc = sum(bool(r["recycled"] and r["ecc"] is not None and r["ecc"] > 0) for r in data)
    (OUT / "README.txt").write_text(
        "ATNF pulsar plot deliverables\n\n"
        f"Source list: {SOURCE.name} ({n_total:,} matched J-names).\n"
        "ATNF fields queried: JName, P0, P1, PB, ECC, EPS1, EPS2, Binary.\n"
        "Classification: recycled/MSP = Bsurf <= 3e10 G when positive Pdot permits a field estimate. "
        "A source with P <= 30 ms and unusable Pdot is also retained as recycled/MSP; "
        "ordinary = all other listed pulsars.\n"
        f"Counts: ordinary {n_ord:,}; recycled/MSP {n_recycled:,}; positive-Pdot points {n_ppdot:,}; "
        f"recycled binaries {n_binaries:,}; finite-eccentricity points {n_ecc:,}.\n\n"
        "Death line: B/P^2 = 1.7e11 G s^-2, with B = 3.2e19 sqrt(P Pdot) G.\n"
        "Negative Pdot values (often dominated by cluster acceleration) are omitted from Pdot- and B-based plots.\n"
        "For ELL1 binaries, eccentricity is recovered as sqrt(EPS1^2 + EPS2^2) when ECC is unavailable.\n\n"
        "Separate classifications: ordinary_pulsars.csv and recycled_millisecond_pulsars.csv.\n\n"
        f"ATNF query: {url}\n",
        encoding="utf-8",
    )


def main():
    global SOURCE, OUT
    parser = argparse.ArgumentParser(
        description="Create pulsar diagnostic plots from an ATNF-style source-list export."
    )
    parser.add_argument("source", type=Path, help="Path to the pasted ATNF-style source-list text file")
    parser.add_argument("--output-dir", type=Path, default=Path("outputs"), help="Directory for plots and CSV output (default: outputs)")
    parser.add_argument(
        "--catalogue-version",
        default=DEFAULT_CATALOGUE_VERSION,
        help=f"ATNF catalogue version to query (default: {DEFAULT_CATALOGUE_VERSION})",
    )
    args = parser.parse_args()
    SOURCE = args.source.expanduser().resolve()
    OUT = args.output_dir.expanduser().resolve()
    if not SOURCE.is_file():
        parser.error(f"source file not found: {SOURCE}")
    OUT.mkdir(exist_ok=True)
    sample_names = get_sample_names()
    rows, url = fetch_atnf(args.catalogue_version)
    data = parse_rows(rows, sample_names)
    matched_names = {row["jname"] for row in data}
    unmatched = sorted(sample_names - matched_names)
    if unmatched:
        examples = ", ".join(unmatched[:10])
        raise RuntimeError(
            f"Only {len(data):,} of {len(sample_names):,} sample pulsars matched the ATNF response. "
            f"First unmatched names: {examples}"
        )
    write_catalogue(data, url)
    plot_ppdot(data)
    plot_logp_logb(data)
    plot_all_logp_logb(data)
    plot_orbit(data)
    plot_ecc(data)
    print(f"Wrote plots and catalogue for {len(data)} pulsars to {OUT}")


if __name__ == "__main__":
    main()
