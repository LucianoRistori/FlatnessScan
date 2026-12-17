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
        }
    return planks, warnings, versions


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
    for w in warnings:
        print("WARNING:", w)


if __name__ == "__main__":
    main()
