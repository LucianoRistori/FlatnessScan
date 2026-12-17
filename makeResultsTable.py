#!/usr/bin/env python3
"""
makeResultsTable.py -- collect flatnessScan results into one table.

Scans a results folder for flatnessScan run folders named like
    <Plank><Top|Bottom>Scan_<YYYYMMDDhhmmss>_<N>/
reads the .log in each, and writes one line per plank (top and bottom side
by side) to
    <resultsDir>/FlatnessSummary.csv
    <resultsDir>/FlatnessSummary.pdf
    <resultsDir>/FlatnessSummary.html   (open in a browser; clickable)
If the scans were analyzed with "flatnessScan --modules" (each folder then
has a <name>_modules.csv), it also writes the flatness of every module
region, one line per plank, to
    <resultsDir>/ModuleFlatnessSummary.csv   (points, sigma, flatness)
    <resultsDir>/ModuleFlatnessSummary.pdf
    <resultsDir>/ModuleFlatnessSummary.html  (each value links to its plot)
and a main page <resultsDir>/index.html that explains every file in the
folder and links to the tables, the method note and each scan.

Usage:
    python3 makeResultsTable.py /path/to/_Results ["Title"]

The optional title defaults to the name of the folder holding _Results
(e.g. "BarePlanks").

In the HTML table, each result links to that scan's <name>_summary.png with a
relative link, so it keeps working if the whole results folder is moved.
The PDF is a plain printable table without links (macOS Preview ignores
links to local files anyway).

Re-run it after adding new measurements; both files are regenerated.
If a scan was analyzed more than once (_1, _2, ...), the highest-numbered
run is used. Scans whose log has no result (e.g. a failed run) are listed
as warnings and left blank in the table.

Requires Python 3 and matplotlib.
"""
import csv
import re
import argparse
import sys
from datetime import datetime
from pathlib import Path
from urllib.parse import quote

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

RUN_RE = re.compile(r"^(?P<plank>.+?)(?P<side>Top|Bottom)Scan_(?P<ts>\d{14})_(?P<run>\d+)$")


def parse_log(log):
    text = log.read_text(errors="replace")
    def grab(pattern):
        m = re.search(pattern, text)
        return m.group(1) if m else None
    return {
        "points": grab(r"Read (\d+) valid points"),
        "sigma": grab(r"σ = ([\d.eE+-]+) µm"),
        "flatness": grab(r"Flatness = [\d.eE+-]+ mm\s+\(([\d.eE+-]+) µm\)"),
        "version": grab(r"FlatnessScan (\S+) "),
        "common": grab(r"common:\s+(\S+)"),
    }


def collect(results_dir):
    latest = {}  # (plank, side) -> (ts, run, folder)
    # Plank names are matched case-insensitively (e.g. "Layer1p17" and
    # "Layer1P17" are the same plank); the spelling with the most capital
    # letters is the one shown in the table.
    spellings = {}
    for d in results_dir.iterdir():
        m = RUN_RE.match(d.name) if d.is_dir() else None
        if m:
            spellings.setdefault(m["plank"].lower(), set()).add(m["plank"])
    display = {k: max(v, key=lambda n: (sum(c.isupper() for c in n), n)) for k, v in spellings.items()}
    for d in results_dir.iterdir():
        m = RUN_RE.match(d.name) if d.is_dir() else None
        if not m:
            continue
        key = (display[m["plank"].lower()], m["side"])
        cand = (m["ts"], int(m["run"]), d)
        if key not in latest or cand[:2] > latest[key][:2]:
            latest[key] = cand

    planks, warnings, versions = {}, [], set()
    for v in spellings.values():
        if len(v) > 1:
            warnings.append("plank name spelled differently across scans, merged: " + ", ".join(sorted(v)))
    for (plank, side), (ts, run, d) in latest.items():
        logs = sorted(d.glob("*.log"))
        info = parse_log(logs[0]) if logs else {}
        if not info.get("flatness"):
            warnings.append(f"{d.name}: no flatness result in log")
        if info.get("version"):
            versions.add(f"FlatnessScan {info['version']}, common {info.get('common') or '?'}")
        # The full-scan slide is <log stem>_summary.png; with --modules the
        # folder also holds per-module slides (<stem>_M2_summary.png, ...).
        pngs = [logs[0].with_name(logs[0].stem + "_summary.png")] if logs else []
        pngs = [p for p in pngs if p.exists()] or sorted(d.glob("*_summary.png"))
        when = datetime.strptime(ts, "%Y%m%d%H%M%S").strftime("%Y-%m-%d %H:%M")
        planks.setdefault(plank, {})[side] = {
            "time": when,
            "png": f"{d.name}/{pngs[0].name}" if pngs else None,
            "points": info.get("points") or "",
            "sigma": f"{float(info['sigma']):.1f}" if info.get("sigma") else "",
            "flatness": f"{float(info['flatness']):.1f}" if info.get("flatness") else "",
            "modules": read_modules(d, logs[0].stem) if logs else None,
        }
    return planks, warnings, versions


def read_modules(d, stem):
    """Rows of <stem>_modules.csv (written by flatnessScan --modules) as a
    list of (region, points, sigma, flatness, png), or None if absent."""
    f = d / f"{stem}_modules.csv"
    if not f.exists():
        return None
    out = []
    with open(f, newline="", encoding="utf-8") as fh:
        for r in csv.DictReader(fh):
            reg = r["Region"]
            png = d / (f"{stem}_summary.png" if reg == "Full" else f"{stem}_{reg}_summary.png")
            out.append((reg, r["Points"], r["Sigma_um"], r["Flatness_um"],
                        f"{d.name}/{png.name}" if png.exists() else None))
    return out


def write_index(results_dir, title, planks, versions, generated, have_modules):
    """index.html: main page of the results folder -- what each file is,
    with links to everything (all links relative)."""
    import html as _html
    esc = _html.escape
    exists = lambda name: (results_dir / name).exists()
    def link(name, text=None):
        return f"<a href='{quote(name)}'>{esc(text or name)}</a>" if exists(name) else esc(text or name)
    names = sorted(planks, key=plank_sort_key)
    scan_rows = []
    for pl in names:
        cells = [f"<td class='plank'>{esc(pl)}</td>"]
        for side in ("Top", "Bottom"):
            s_ = planks[pl].get(side)
            if not s_:
                cells.append("<td></td>")
                continue
            parts = []
            if s_.get("png"):
                parts.append(f"<a href='{quote(s_['png'])}'>whole face</a>")
            for reg, n, sg, fl, png in (s_.get("modules") or []):
                if reg != "Full" and png:
                    parts.append(f"<a href='{quote(png)}'>{esc(reg)}</a>")
            folder = s_["png"].split("/")[0] if s_.get("png") else ""
            cells.append(f"<td>{' · '.join(parts)}<br><span class='dim'>{esc(folder)}</span></td>")
        scan_rows.append("<tr>" + "".join(cells) + "</tr>")
    mod_files = ""
    mod_tables = ""
    mod_section = ""
    if have_modules:
        mod_tables = f"""
<tr><td>{link('ModuleFlatnessSummary.html')}</td><td>Flatness of the whole face and of each module region, one line per plank, with mean and maximum. Click any value to open its summary plot; hover to see number of points and σ.</td></tr>
<tr><td>{link('ModuleFlatnessSummary.pdf')}</td><td>The same table, printable (no links).</td></tr>
<tr><td>{link('ModuleFlatnessSummary.csv')}</td><td>The same as data, with points, σ and flatness of every region.</td></tr>"""
        mod_files = """
<tr><td>&lt;name&gt;_M2_summary.png, _M2_flatnessMap.pdf, _M2_deviations.pdf</td><td>The same three plots for each module region of that face (M2, M4, M6 on the top face; M1, M3, M5, M7 on the bottom face), each with its own best-fit plane.</td></tr>
<tr><td>&lt;name&gt;_modules.csv</td><td>One line per region (whole face first): number of points, region limits in scan coordinates (mm), σ and flatness.</td></tr>"""
        mod_section = """
<h2>Module regions</h2>
<p>Besides the whole face, each scan is analyzed separately in the mounting area of each module:
M2, M4, M6 on the top face and M1, M3, M5, M7 on the bottom face. A module region is the rectangle
spanned by the module's four mounting holes (drawing F10052355 rev D, sheet 2), converted to scan
coordinates using the scan origin, a corner of the gold reference pad (known to about 0.5 mm).
On the 20 mm grid each region contains 18 points (3 × 6). Details in section 5 of the method note.</p>"""
        if exists("PlankGeometry_Top.png"):
            mod_section += ("\n<p><a href='PlankGeometry.pdf'><img src='PlankGeometry_Top.png' alt='Top face geometry' style='width:100%;border:1px solid #ccc'></a></p>"
                            "\n<p><a href='PlankGeometry.pdf'><img src='PlankGeometry_Bottom.png' alt='Bottom face geometry' style='width:100%;border:1px solid #ccc'></a></p>")
    geo_rows = ""
    if exists("PlankGeometry.pdf"):
        geo_rows = (f"<tr><td>{link('PlankGeometry.pdf')}</td><td>Color drawing of the plank, one page per face: "
                    f"scan points, module regions and mounting holes, gold reference pad, drawing and scan coordinate "
                    f"systems with the coordinates of the key points. Also as "
                    f"{link('PlankGeometry_Top.png', 'Top')} and {link('PlankGeometry_Bottom.png', 'Bottom')} PNG.</td></tr>\n")
    ver = esc("; ".join(sorted(versions))) if versions else ""
    page = f"""<!DOCTYPE html>
<html lang="en"><head><meta charset="utf-8">
<title>Flatness results — {esc(title)}</title>
<style>
 body {{ font-family: -apple-system, Helvetica, Arial, sans-serif; margin: 2em auto; max-width: 62em; color: #222; line-height: 1.4; }}
 h1 {{ font-size: 1.6em; margin-bottom: 0.1em; }}
 h2 {{ font-size: 1.2em; margin-top: 1.6em; border-bottom: 1px solid #ccc; padding-bottom: 0.2em; }}
 p.sub {{ color: #555; margin-top: 0; }}
 table {{ border-collapse: collapse; font-size: 0.92em; width: 100%; }}
 th, td {{ border: 1px solid #bbb; padding: 4px 10px; text-align: left; vertical-align: top; }}
 th {{ background: #dfe6ee; }}
 td:first-child {{ white-space: nowrap; }}
 table.scans td {{ white-space: normal; }}
 td.plank {{ font-weight: 600; white-space: nowrap; }}
 .dim {{ color: #888; font-size: 0.85em; }}
 a {{ color: #1a4fa0; text-decoration: none; }}
 a:hover {{ text-decoration: underline; }}
 .start {{ background: #f3f6fa; border: 1px solid #c9d6e6; padding: 0.8em 1em; border-radius: 6px; }}
 p.foot {{ color: #777; font-size: 0.75em; margin-top: 2em; }}
</style></head><body>
<h1>Flatness results — {esc(title)}</h1>
<p class="sub">{len(names)} planks · both faces measured on the OGP CMM in Lab C (optical probe), 17 × 7 grid of 119 points, 20 mm pitch</p>

<div class="start"><b>Start here:</b> {link('FlatnessMethodNote.pdf', 'method note (PDF)')} — how the measurements were made and analyzed, followed by the results tables.
Then browse {link('FlatnessSummary.html', 'the whole-face table')}{(' or ' + link('ModuleFlatnessSummary.html', 'the module table')) if have_modules else ''}: every value opens its summary plot.</div>

<h2>Tables and documents</h2>
<table>
<tr><th>File</th><th>What it is</th></tr>
<tr><td>{link('FlatnessMethodNote.pdf')}</td><td>Method note: scope, measurement, analysis, excluded points{', module regions' if have_modules else ''}, then the results tables.</td></tr>
{geo_rows}<tr><td>{link('FlatnessSummary.html')}</td><td>Whole-face results, one line per plank, top and bottom side by side: time, number of points, σ and ASME flatness. Click any value to open the summary plot of that scan.</td></tr>
<tr><td>{link('FlatnessSummary.pdf')}</td><td>The same table, printable (no links).</td></tr>
<tr><td>{link('FlatnessSummary.csv')}</td><td>The same table as data (Excel, Numbers, ...).</td></tr>{mod_tables}
<tr><td>{link('_README.txt')}</td><td>Plain-text description of this folder (the same information as this page).</td></tr>
</table>

<h2>Definitions</h2>
<table>
<tr><td>σ (µm)</td><td>RMS of the perpendicular distances of the points from the least-squares best-fit plane: the typical deviation from a perfect plane.</td></tr>
<tr><td>Flatness (µm)</td><td>ASME Y14.5 flatness: distance between the two closest parallel planes that contain all the points (minimum zone). The number to compare with a drawing tolerance; it depends on the most extreme points.</td></tr>
</table>
{mod_section}

<h2>Scans</h2>
<p>Each scan has its own folder named <code>&lt;Plank&gt;&lt;Top|Bottom&gt;Scan_&lt;YYYYMMDDhhmmss&gt;_&lt;N&gt;</code>
(date and time of the measurement; <code>_N</code> = analysis run, the tables use the highest).
Links open the summary plot of the whole face or of a module.</p>
<table class="scans">
<tr><th>Plank</th><th>Top face</th><th>Bottom face</th></tr>
{chr(10).join(scan_rows)}
</table>

<h2>Files in each scan folder</h2>
<p><code>&lt;name&gt;</code> = folder name without the <code>_N</code>.</p>
<table>
<tr><td>&lt;name&gt;_summary.png</td><td>One-page summary: deviation histogram, color map of the surface, σ and ASME flatness.</td></tr>
<tr><td>&lt;name&gt;_flatnessMap.pdf</td><td>Color map of the deviation of each grid point from the best-fit plane, over the X-Y area (mm). Cells with no point are black.</td></tr>
<tr><td>&lt;name&gt;_deviations.pdf</td><td>Histogram of the deviations from the best-fit plane (mm).</td></tr>
<tr><td>&lt;name&gt;.log</td><td>Text log: program versions, number of points, plane-fit parameters, σ and flatness{', and the module summary' if have_modules else ''}.</td></tr>
<tr><td>&lt;name&gt;.root</td><td>ROOT file (<a href="https://root.cern">root.cern</a>) with all histograms and plots{'; one subfolder per module region' if have_modules else ''}.</td></tr>{mod_files}
</table>

<p class="foot">Generated {esc(generated)} by makeResultsTable.py · {ver}</p>
</body></html>
"""
    path = results_dir / "index.html"
    path.write_text(page, encoding="utf-8")
    return path


def write_module_tables(results_dir, title, planks, versions, generated):
    """ModuleFlatnessSummary.csv/.pdf/.html: one line per plank, flatness of
    the whole face and of each module region, top then bottom."""
    import html as _html
    import statistics
    cols = []  # (side, region) in order of first appearance
    for p in planks.values():
        for side in ("Top", "Bottom"):
            for reg, *_ in (p.get(side, {}).get("modules") or []):
                if (side, reg) not in cols:
                    cols.append((side, reg))
    if not cols:
        return []
    cols.sort(key=lambda c: (c[0] != "Top", c[1] != "Full"))  # stable: keeps module order
    names = sorted(planks, key=plank_sort_key)
    cell = {}  # (plank, side, region) -> (points, sigma, flatness, png)
    for pl in names:
        for side in ("Top", "Bottom"):
            for reg, n, sg, fl, png in (planks[pl].get(side, {}).get("modules") or []):
                cell[(pl, side, reg)] = (n, sg, fl, png)
    # usual number of points per region; others get a '*' and a footnote
    usual = {}
    for side, reg in cols:
        ns = [cell[(pl, side, reg)][0] for pl in names if (pl, side, reg) in cell]
        usual[(side, reg)] = statistics.mode(ns) if ns else ""
    notes = []
    for pl in names:
        for side, reg in cols:
            c = cell.get((pl, side, reg))
            if c and reg != "Full" and c[0] != usual[(side, reg)]:
                notes.append(f"{pl} {side} {reg}: {c[0]} points instead of {usual[(side, reg)]}.")
    label = lambda side, reg: f"{side}\nwhole face" if reg == "Full" else reg

    # CSV: points, sigma, flatness for every region
    csv_path = results_dir / "ModuleFlatnessSummary.csv"
    with open(csv_path, "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(["Plank"] + [f"{s} {r} {q}" for s, r in cols
                                for q in ("points", "σ (µm)", "flatness (µm)")])
        for pl in names:
            row = [pl]
            for s, r in cols:
                c = cell.get((pl, s, r))
                row += [c[0], c[1], c[2]] if c else ["", "", ""]
            w.writerow(row)

    def fl_text(pl, s, r):
        c = cell.get((pl, s, r))
        if not c or not c[2]:
            return ""
        return f"{float(c[2]):.1f}" + ("*" if r != "Full" and c[0] != usual[(s, r)] else "")
    stats = []
    for lab, fn in (("Mean", statistics.mean), ("Max", max)):
        vals = []
        for s, r in cols:
            v = [float(cell[(pl, s, r)][2]) for pl in names
                 if (pl, s, r) in cell and cell[(pl, s, r)][2] not in ("", "nan")]
            vals.append(f"{fn(v):.1f}" if v else "")
        stats.append([lab] + vals)
    header = ["Plank"] + [label(s, r) for s, r in cols]
    rows = [[pl] + [fl_text(pl, s, r) for s, r in cols] for pl in names]
    sub = ("ASME Y14.5 flatness (µm) of the whole face and of each module region "
           "(rectangle spanned by the module's 4 mounting holes), each with its own best-fit plane")
    foot = f"Generated {generated} from {title}/{results_dir.name}"
    if versions:
        foot += "  ·  " + "; ".join(sorted(versions))

    # PDF
    from matplotlib.backends.backend_pdf import PdfPages
    pdf_path = results_dir / "ModuleFlatnessSummary.pdf"
    full_cols = [i + 1 for i, (s, r) in enumerate(cols) if r == "Full"]
    with PdfPages(pdf_path) as pdf:
        fig = plt.figure(figsize=(11, 8.5))
        fig.text(0.05, 0.95, f"Module flatness summary  —  {title}", fontsize=16, weight="bold", va="top")
        fig.text(0.05, 0.91, sub, fontsize=9, va="top", color="#444")
        ax = fig.add_axes([0.05, 0.10, 0.90, 0.78])
        ax.axis("off")
        allrows = rows + stats
        n = len(allrows) + 1
        row_h = min(0.8 / n, 0.06)
        t = ax.table(cellText=allrows, colLabels=header, loc="upper center", cellLoc="center",
                     bbox=[0, 1 - row_h * (n + 0.6), 1, row_h * (n + 0.6)])
        t.auto_set_font_size(False)
        t.set_fontsize(9)
        for (r, c), ce in t.get_celld().items():
            ce.set_edgecolor("#555")
            ce.set_linewidth(0.6)
            if r == 0:
                ce.set_facecolor("#dfe6ee")
                ce.set_text_props(weight="bold")
                ce.set_height(ce.get_height() * 1.6)
            elif r > len(rows):
                ce.set_facecolor("#e9e9e9")
                ce.set_text_props(weight="bold")
            elif r % 2 == 0:
                ce.set_facecolor("#f6f6f6")
            if c in full_cols and r > 0:
                ce.set_text_props(weight="bold")
        y = 0.065
        for note in ["* " + x for x in notes]:
            fig.text(0.05, y, note, fontsize=7.5, color="#444")
            y -= 0.015
        fig.text(0.05, 0.02, foot, fontsize=7, color="#666")
        pdf.savefig(fig)
        plt.close(fig)

    # HTML: every value links to the summary plot of that face or module
    esc = _html.escape
    first_bottom = next((i + 1 for i, (s, r) in enumerate(cols) if s == "Bottom"), None)
    def td(content, c, cls=""):
        classes = ([cls] if cls else []) + (["sep"] if c == first_bottom else []) + \
                  (["full"] if c in full_cols else [])
        return f"<td class='{' '.join(classes)}'>{content}</td>" if classes else f"<td>{content}</td>"
    head = "".join(f"<th{' class=sep' if i == first_bottom else ''}>{esc(h).replace(chr(10), '<br>')}</th>"
                   for i, h in enumerate(header))
    body = []
    for pl, row in zip(names, rows):
        cells = [td(esc(pl), 0, "plank")]
        for i, ((s, r), val) in enumerate(zip(cols, row[1:]), 1):
            c = cell.get((pl, s, r))
            if c and c[3] and val:
                tip = f"{pl} {s} {'whole face' if r == 'Full' else r}: {c[0]} points, σ = {float(c[1]):.1f} µm"
                cells.append(td(f"<a href='{quote(c[3])}' target='_blank' title='{esc(tip)}'>{esc(val)}</a>", i))
            else:
                cells.append(td(esc(val), i))
        body.append("<tr>" + "".join(cells) + "</tr>")
    for srow in stats:
        body.append("<tr class='stat'>" + td(esc(srow[0]), 0, "plank") +
                    "".join(td(esc(v), i) for i, v in enumerate(srow[1:], 1)) + "</tr>")
    note_html = "".join(f"<p class='note'>* {esc(x)}</p>" for x in notes)
    html_path = results_dir / "ModuleFlatnessSummary.html"
    html_path.write_text(f"""<!DOCTYPE html>
<html lang="en"><head><meta charset="utf-8">
<title>Module flatness summary — {esc(title)}</title>
<style>
 body {{ font-family: -apple-system, Helvetica, Arial, sans-serif; margin: 2em; color: #222; }}
 h1 {{ font-size: 1.5em; margin-bottom: 0.2em; }}
 p.sub {{ color: #555; font-size: 0.9em; margin-top: 0; }}
 table {{ border-collapse: collapse; font-size: 0.9em; }}
 th, td {{ border: 1px solid #666; padding: 4px 10px; text-align: center; }}
 th {{ background: #dfe6ee; }}
 tr:nth-child(even) td {{ background: #f6f6f6; }}
 tr.stat td {{ background: #e9e9e9; font-weight: 600; }}
 td.plank, td.full {{ font-weight: 600; }}
 .sep {{ border-left: 2px solid #333; }}
 a {{ color: #1a4fa0; text-decoration: none; display: block; }}
 a:hover {{ text-decoration: underline; }}
 p.note {{ color: #444; font-size: 0.8em; margin: 0.3em 0; }}
 p.foot {{ color: #777; font-size: 0.75em; }}
</style></head><body>
<h1>Module flatness summary — {esc(title)}</h1>
<p class="sub">{esc(sub)} · click a value to open its summary plot</p>
<table><thead><tr>{head}</tr></thead><tbody>
{chr(10).join(body)}
</tbody></table>
{note_html}
<p class="foot">{esc(foot)}</p>
</body></html>
""", encoding="utf-8")
    return [csv_path, pdf_path, html_path]


def plank_sort_key(name):
    # natural sort: Layer1P2 < Layer1P10
    return [int(t) if t.isdigit() else t for t in re.split(r"(\d+)", name)]


def main():
    ap = argparse.ArgumentParser(description="Collect flatnessScan results into a CSV and a PDF table.")
    ap.add_argument("results_dir", help="folder holding the flatnessScan run folders (e.g. _Results)")
    ap.add_argument("title", nargs="?", help="table title (default: name of the folder holding results_dir)")
    args = ap.parse_args()
    results_dir = Path(args.results_dir).expanduser().resolve()
    title = args.title or results_dir.parent.name

    planks, warnings, versions = collect(results_dir)
    if not planks:
        sys.exit(f"No flatnessScan run folders found in {results_dir}")

    fields = ["time", "points", "sigma", "flatness"]
    header = ["Plank",
              "Top date/time", "Top points", "Top σ (µm)", "Top flatness (µm)",
              "Bottom date/time", "Bottom points", "Bottom σ (µm)", "Bottom flatness (µm)"]
    rows, html_links = [], []
    for plank in sorted(planks, key=plank_sort_key):
        row, rel_links = [plank], []
        for side in ("Top", "Bottom"):
            s = planks[plank].get(side, {})
            row += [s.get(f, "") for f in fields]
            png = s.get("png")
            rel_links.append(quote(png) if png else None)
        rows.append(row)
        html_links.append(rel_links)

    csv_path = results_dir / "FlatnessSummary.csv"
    with open(csv_path, "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(header)
        w.writerows(rows)

    # --- PDF: landscape US Letter, full grid ---------------------------------
    pdf_header = ["Plank",
                  "Top\ndate/time", "Top\npoints", "Top\nσ (µm)", "Top ASME\nflatness (µm)",
                  "Bottom\ndate/time", "Bottom\npoints", "Bottom\nσ (µm)", "Bottom ASME\nflatness (µm)"]
    per_page = 28
    pages = [rows[i:i + per_page] for i in range(0, len(rows), per_page)]

    pdf_path = results_dir / "FlatnessSummary.pdf"
    from matplotlib.backends.backend_pdf import PdfPages
    generated = datetime.now().strftime("%Y-%m-%d %H:%M")
    with PdfPages(pdf_path) as pdf:
        for pi, page_rows in enumerate(pages, 1):
            fig = plt.figure(figsize=(11, 8.5))
            fig.text(0.05, 0.95, f"Flatness summary  —  {title}",
                     fontsize=16, weight="bold", va="top")
            sub = (f"{len(rows)} planks · σ = RMS deviation from best-fit plane · flatness = ASME Y14.5 minimum zone")
            fig.text(0.05, 0.91, sub, fontsize=9, va="top", color="#444")
            ax = fig.add_axes([0.05, 0.08, 0.90, 0.80])
            ax.axis("off")
            n = len(page_rows) + 1
            row_h = min(0.8 / n, 0.06)
            table = ax.table(cellText=page_rows, colLabels=pdf_header, loc="upper center",
                             cellLoc="center", colLoc="center",
                             colWidths=[0.08, 0.15, 0.07, 0.08, 0.12, 0.15, 0.07, 0.08, 0.12],
                             bbox=[0, 1 - row_h * (n + 0.6), 1, row_h * (n + 0.6)])
            table.auto_set_font_size(False)
            table.set_fontsize(9)
            for (r, c), cell in table.get_celld().items():
                cell.set_edgecolor("#555")
                cell.set_linewidth(0.6)
                if r == 0:
                    cell.set_facecolor("#dfe6ee")
                    cell.set_text_props(weight="bold")
                    continue
                if r % 2 == 0:
                    cell.set_facecolor("#f6f6f6")
            foot = f"Generated {generated} from {title}/{results_dir.name}"
            if versions:
                foot += "  ·  " + "; ".join(sorted(versions))
            if len(pages) > 1:
                foot += f"  ·  page {pi}/{len(pages)}"
            fig.text(0.05, 0.03, foot, fontsize=7, color="#666")
            pdf.savefig(fig)
            plt.close(fig)

    # --- HTML: same table, relative links to the summary PNGs ---------------
    import html as _html
    html_path = results_dir / "FlatnessSummary.html"
    esc = _html.escape
    head_cells = "".join(f"<th>{esc(h).replace(chr(10), '<br>')}</th>" for h in pdf_header)
    body = []
    for row, rl in zip(rows, html_links):
        cells = [f"<td class='plank'>{esc(row[0])}</td>"]
        for c, val in enumerate(row[1:], 1):
            side = 0 if c <= 4 else 1
            href = rl[side]
            cls = " class='sep'" if c == 5 else ""
            cells.append(f"<td{cls}><a href='{href}' target='_blank'>{esc(val)}</a></td>" if href and val
                         else f"<td{cls}>{esc(val)}</td>")
        body.append("<tr>" + "".join(cells) + "</tr>")
    foot = f"Generated {generated} from {esc(title)}/{esc(results_dir.name)}"
    if versions:
        foot += " · " + esc("; ".join(sorted(versions)))
    html_path.write_text(f"""<!DOCTYPE html>
<html lang="en"><head><meta charset="utf-8">
<title>Flatness summary — {esc(title)}</title>
<style>
 body {{ font-family: -apple-system, Helvetica, Arial, sans-serif; margin: 2em; color: #222; }}
 h1 {{ font-size: 1.5em; margin-bottom: 0.2em; }}
 p.sub {{ color: #555; font-size: 0.9em; margin-top: 0; }}
 table {{ border-collapse: collapse; font-size: 0.9em; }}
 th, td {{ border: 1px solid #666; padding: 4px 10px; text-align: center; }}
 th {{ background: #dfe6ee; }}
 tr:nth-child(even) td {{ background: #f6f6f6; }}
 td.plank {{ font-weight: 600; }}
 td.sep, th:nth-child(6) {{ border-left: 2px solid #333; }}
 a {{ color: #1a4fa0; text-decoration: none; display: block; }}
 a:hover {{ text-decoration: underline; }}
 p.foot {{ color: #777; font-size: 0.75em; }}
</style></head><body>
<h1>Flatness summary — {esc(title)}</h1>
<p class="sub">{len(rows)} planks · σ = RMS deviation from best-fit plane · flatness = ASME Y14.5 minimum zone · click a result to open its summary plot</p>
<table><thead><tr>{head_cells}</tr></thead><tbody>
{chr(10).join(body)}
</tbody></table>
<p class="foot">{foot}</p>
</body></html>
""", encoding="utf-8")

    print(f"{len(rows)} planks written to:\n  {csv_path}\n  {pdf_path}\n  {html_path}")
    module_files = write_module_tables(results_dir, title, planks, versions, generated)
    for f in module_files:
        print(f"  {f}")
    print(f"  {write_index(results_dir, title, planks, versions, generated, bool(module_files))}")
    for w in warnings:
        print("WARNING:", w)


if __name__ == "__main__":
    main()
