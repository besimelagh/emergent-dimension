"""make_report3b.py - build report3b.html from phase3b_results.json and notes3b.json."""

import json
from pathlib import Path

HERE = Path(__file__).parent
res = json.loads((HERE / "phase3b_results.json").read_text())
notes = json.loads((HERE / "notes3b.json").read_text(encoding="utf-8"))

# Honest labels. Over sizes 1k-32k a fitted d_H above ~6 cannot be told apart
# from "no finite dimension"; and a 3D run with (nearly) every point still on
# the surface has no interior, so it is not a 3D ball whatever the fit says.
for dim, scan in res["scans"].items():
    for r in scan["rows"]:
        v = r["verdict"]
        if v.startswith("finite") and r["dH"] > 6:
            r["verdict"] = "no finite d"
        elif v.startswith("small world"):
            r["verdict"] = "no finite d"
        if dim == "3D" and not v.startswith(("closes", "star")) and r["boundary_frac"] > 0.95:
            r["verdict"] = "all on surface"

tpl = (HERE.parent / "phase2" / "report_template.html").read_text(encoding="utf-8")
style = tpl[tpl.index("<style>"):tpl.index("</style>") + len("</style>")]
js = tpl[tpl.index("const css ="):tpl.index("const C = DATA.curves")]

html = f"""<!DOCTYPE html>
<html lang="en"><head><meta charset="utf-8">
<title>Phase 3b: growth that closes loops</title>
{style}
<style>
  .kpis {{ display: flex; gap: 12px; flex-wrap: wrap; margin: 14px 0; }}
  .kpi {{ background: var(--surface); border: 1px solid var(--grid); border-radius: 8px;
          padding: 10px 14px; min-width: 200px; flex: 1; }}
  .kpi .v {{ font-size: 22px; font-weight: 650; }}
  .kpi .k {{ font-size: 12.5px; color: var(--ink2); }}
  table.phase td {{ text-align: center; font-size: 12.5px; vertical-align: middle; }}
  table.phase td.rowh, table.phase th:first-child {{ text-align: left; white-space: nowrap; }}
  .tag {{ display: inline-block; padding: 2px 7px; border-radius: 10px; font-weight: 600;
          font-size: 12px; border: 1px solid var(--axis); }}
  .tag.flat {{ border-color: var(--good); color: var(--good); }}
  .sub2 {{ display: block; color: var(--ink2); font-size: 11.5px; margin-top: 2px; }}
</style>
</head><body><main>
<h1>Phase 3b: growth that closes loops</h1>
<p class="sub">Phase 3a's rule could only attach new points, so it grew tree-like graphs. Here a
   step can also <b>close</b> a gap by joining two old points. Two knobs: the target valence
   <b>k</b> (how many triangles, or tetrahedra, close around a point or edge; this sets the
   curvature) and the surface tension <b>β</b> (how strongly growth fills concave gaps before
   sprouting new spikes; ∞ = always the most-filled gap first). Each cell: 3 runs of up to
   32,000 points.</p>
<div class="kpis">{''.join(f'<div class="kpi"><div class="v">{v}</div><div class="k">{k}</div></div>' for v, k in notes["kpis"])}</div>

<h2>2D: triangles (flat = 6 per point)</h2>
<table class="phase" id="t2"></table>
<h2>3D: tetrahedra (flat &asymp; 5.10 per edge)</h2>
<table class="phase" id="t3"></table>

<h2>In 3D the realized valence misses the target</h2>
<p class="sub">Each edge is meant to close with k tetrahedra around it. When a point gets sealed
   inside, its other edges are sealed with whatever count they had, which drags the average
   down. The dashed line is flat space.</p>
<div class="grid2"><div class="card" id="c-val"></div><div class="card" id="c-bnd"></div></div>

<h2>What this shows</h2>
<ul>{''.join(f'<li>{t}</li>' for t in notes["notes"])}</ul>
</main>
<script>
const DATA = {json.dumps(res)};
{js}
function phaseTable(id, scan) {{
  const betas = DATA.config.BETAS;
  const rows = scan.rows;
  const kappas = [...new Set(rows.map(r => r.kappa))];
  let h = `<tr><th>k \\ β</th>${{betas.map(b => `<th>β = ${{b === "inf" ? "∞" : b}}</th>`).join("")}}</tr>`;
  kappas.forEach(k => {{
    h += `<tr><td class="rowh"><b>k = ${{k}}</b></td>`;
    betas.forEach(b => {{
      const r = rows.find(x => x.kappa === k && x.beta === b);
      // a flat ball of 32k points keeps ~2% (2D) / ~15% (3D) of its points on the surface
      const flat = r.verdict.startsWith("finite") && Math.abs(r.dH - (id === "t2" ? 2 : 3)) < 0.35
                   && r.boundary_frac < (id === "t2" ? 0.1 : 0.3);
      let extra = r.verdict.startsWith("closes")
        ? `${{Math.round(r.closed_size)}} points`
        : `edge ${{(100 * r.boundary_frac).toFixed(0)}}% · val ${{r.valence.toFixed(2)}}`;
      if (r.verdict.startsWith("finite")) extra += ` · ±${{(r.dH_sd ?? 0).toFixed(1)}}`;
      h += `<td><span class="tag ${{flat ? "flat" : ""}}">${{r.verdict}}</span><span class="sub2">${{extra}}</span></td>`;
    }});
    h += `</tr>`;
  }});
  document.getElementById(id).innerHTML = h;
}}
phaseTable("t2", DATA.scans["2D"]);
phaseTable("t3", DATA.scans["3D"]);

const r3 = DATA.scans["3D"].rows;
const series = [["inf", "β = ∞", "--s1"], [2.0, "β = 2", "--s2"], [0.0, "β = 0", "--s3"]]
  .map(([b, name, color]) => ({{ name, color, markers: true,
    pts: r3.filter(r => r.beta === b && !isNaN(r.valence)).map(r => [r.kappa, r.valence]) }}));
lineChart(document.getElementById("c-val"), {{
  title: "3D: realized vs target edge valence",
  note: "Mean tetrahedra per interior edge.",
  series, refs: [{{ y: 5.10, label: "flat space ≈ 5.10" }}],
  xlabel: "target k", xshort: "k", xlin: true, xmin: 5, xmax: 7, xstep: 0.5, ymin: 3, ymax: 7, ystep: 1 }});
const series2 = [["inf", "β = ∞", "--s1"], [2.0, "β = 2", "--s2"], [0.0, "β = 0", "--s3"]]
  .map(([b, name, color]) => ({{ name, color, markers: true,
    pts: r3.filter(r => r.beta === b && r.closed_runs < 2).map(r => [r.kappa, r.boundary_frac]) }}));
lineChart(document.getElementById("c-bnd"), {{
  title: "3D: fraction of points left on the boundary",
  note: "Runs that closed into a sphere are left out. A flat 3D ball of 32,000 points would have about 15%.",
  series: series2, xlabel: "target k", xshort: "k", xlin: true, xmin: 5, xmax: 7, xstep: 0.5, ymin: 0, ymax: 1, ystep: 0.25 }});
</script></body></html>"""

(HERE / "report3b.html").write_text(html, encoding="utf-8")
print("wrote report3b.html")
