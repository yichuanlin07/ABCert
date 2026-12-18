"""Generate article and supporting tables from the actual screening results."""
import csv
from candidates import HERE, __version__, digest, metadata, timestamp


def read(name):
    with (HERE / name).open(encoding="ascii") as inp:
        return list(csv.DictReader(inp))


def save(name, lines):
    (HERE / (name + ".tex")).write_text("\n".join(lines) + "\n", "ascii")


def table(lines, counts, fields):
    for item in counts:
        pct = f"{int(item['ppm'])/10000:g}" + r"\%"
        row = [pct] + [f"{int(item[f]):,}" for f in fields]
        lines.append(" & ".join(row) + r"\\")
    return lines + [r"\dataend"]


def numeric(n, bold):
    value = f"{float(n):.2f}"
    return (r"\textbf{" + value + "}") if bold else value


rows = read("counts.csv")
save("thresholds", table([
    r"\datahead{QM9 pairs. XYZ matches equal retained plus lost. SDF matches equal retained plus gained. Guaranteed matches hold under all three storage models. Open pairs require review and include both SDF matches and nonmatches.}{lrrrrrrr}",
    r"Tolerance & XYZ & SDF & Gained & Lost & Retained & Guaranteed & Open\\",
    r"\midrule"],
    rows, ["xyz", "sdf", "gained", "lost", "retained", "certified_match", "unresolved"]))
save("union", table([
    r"\datahead{Union test for all eligible QM9 pairs. The two open columns separate stored matches from stored nonmatches. The last column gives the number of observed changes among open pairs.}{lrrrrr}",
    r"Tolerance & Match & Nonmatch & Open, in & Open, out & Changes\\",
    r"\midrule"],
    rows, ["certified_match", "certified_nonmatch", "stored_open", "extra_open", "open_flips"]))
data = read("axes.csv")
lines = [
    r"\begingroup\setlength{\tabcolsep}{2.3pt}",
    r"\datahead{All 14 changes at 100 ppm. The high column names the file with the larger constant in XYZ and SDF, respectively. Bold values give the maximum gap for each representation. All errors and gaps are in ppm.}{llcrrrrrr}",
    r"Pair $i/j$ & Axis & High & $e_i$ & $e_j$ & XYZ & SDF & $\Delta$ axis & $\Delta$ max\\",
    r"\midrule"]
seen = set()
for r in data:
    axis = r["axis"]
    if axis not in [r["xyz_axis"], r["sdf_axis"]]:
        continue
    pair = r["i"] + "/" + r["j"]
    fields = [pair if pair not in seen else "", axis, r["higher_xyz"]+"/"+r["higher_sdf"],
              f"{float(r['e_i_ppm']):+.2f}", f"{float(r['e_j_ppm']):+.2f}",
              numeric(r["xyz_gap_ppm"], axis==r["xyz_axis"]),
              numeric(r["sdf_gap_ppm"], axis==r["sdf_axis"]),
              f"{float(r['axis_change_ppm']):+.2f}",
              f"{float(r['change_ppm']):+.2f}" if pair not in seen else ""]
    seen.add(pair)
    lines.append(" & ".join(fields) + r"\\")
assert len(seen) == 14 and len(lines) == 21
save("shift", lines + [r"\dataend", r"\endgroup"])
metadata("tables.json", dict(executed=timestamp(), seed=None, version=__version__,
         inputs_sha256={k:digest(HERE/k) for k in ("counts.csv","axes.csv","tables.py","candidates.py")},
         outputs_sha256={k:digest(HERE/k) for k in ("thresholds.tex","union.tex","shift.tex")}))
