"""make_report.py - build report.html from rgg_results.json and phase3a_results.json."""

import json
from pathlib import Path

HERE = Path(__file__).parent
rgg = json.loads((HERE / "rgg_results.json").read_text())
p3 = json.loads((HERE / "phase3a_results.json").read_text())

# Phase 2 template supplies the styles and the lineChart() function.
tpl = (HERE.parent / "phase2" / "report_template.html").read_text(encoding="utf-8")
style = tpl[tpl.index("<style>"):tpl.index("</style>") + len("</style>")]
js = tpl[tpl.index("const css ="):tpl.index("const C = DATA.curves")]

data = {"rgg": rgg, "p3": p3}
html = f"""<!DOCTYPE html>
<html lang="en"><head><meta charset="utf-8">
<title>Phase 3a: what dimension does the simplex ladder grow?</title>
{style}
<style>
  .kpis {{ display: flex; gap: 12px; flex-wrap: wrap; margin: 14px 0; }}
  .kpi {{ background: var(--surface); border: 1px solid var(--grid); border-radius: 8px;
          padding: 10px 14px; min-width: 200px; flex: 1; }}
  .kpi .v {{ font-size: 22px; font-weight: 650; }}
  .kpi .k {{ font-size: 12.5px; color: var(--ink2); }}
  code {{ font-size: 13px; }}
</style>
</head><body><main>
<h1>Phase 3a: what dimension does the simplex ladder grow?</h1>
<p class="sub">Rule: start from one point; each new point is glued to an existing simplex
   (point &rarr; edge, edge &rarr; triangle, triangle &rarr; tetrahedron), capped at D.
   Global: the simplex is chosen anywhere. Local: a walker wanders the graph and growth
   happens where it stands. Each rule was grown to 64,000 points, 3 times.</p>
<div class="kpis" id="kpis"></div>

<h2>Step 0: the estimators also work on irregular graphs</h2>
<p class="sub">Random geometric graphs: points scattered at random and joined when close.
   Node degrees vary, as they will in a growth model. The right answer is still 2 or 3.</p>
<table id="rgg"></table>

<h2>How the typical distance grows as the graph grows</h2>
<p class="sub">On log&ndash;log axes, a finite dimension d<sub>H</sub> shows as a straight line
   of slope 1/d<sub>H</sub>. A curve that flattens means small-world: distances grow
   only like log N, so d<sub>H</sub> is infinite.</p>
<div class="grid2">
  <div class="card" id="c-dist"></div>
  <div class="card" id="c-ds"></div>
</div>

<h2>All rules</h2>
<table id="models"></table>

<h2>The staircase schedule: does the measured dimension follow D = 1 &rarr; 2 &rarr; 3?</h2>
<p class="sub">D is raised by hand at 2,000 and 8,000 points. The graph is measured at the
   end of each stage.</p>
<table id="stair"></table>

<h2>What this shows</h2>
<ul id="notes"></ul>
</main>
<script>
const DATA = {json.dumps(data)};
{js}
const R = DATA.rgg, M = DATA.p3.models, S = DATA.p3.staircase;
const fx = (v, n = 2) => (v === null || isNaN(v)) ? "–" : (+v).toFixed(n);

// RGG table
document.getElementById("rgg").innerHTML =
  `<tr><th>Test case</th><th class="num">Measured</th><th class="num">± error</th><th class="num">Exact</th><th>Result</th><th>How</th></tr>` +
  R.checks.map(c => `<tr><td>${{c.name}}</td><td class="num">${{c.measured.toFixed(3)}}</td>
    <td class="num">${{c.uncertainty.toFixed(3)}}</td><td class="num">${{c.exact}}</td>
    <td class="res">${{c.passed ? '<span class="pass">✓ pass</span>' : '<span class="fail">✗ fail</span>'}}</td>
    <td class="method">${{c.method}}</td></tr>`).join("");

// charts: 4 representative rules
const pick = [["global_D3", "Global D=3", "--s1"], ["local64_D3", "Local walk 64", "--s4"],
              ["local16_D3", "Local walk 16", "--s3"], ["local1_D3", "Local walk 1", "--s2"]];
const sizes = DATA.p3.config.SIZES;
lineChart(document.getElementById("c-dist"), {{
  title: "Typical distance vs number of points (D = 3)",
  note: "Mean over 3 runs, log–log axes. A straight line of slope 1/d_H means a finite dimension.",
  series: pick.map(([k, n, c]) => ({{ name: n, color: c,
    pts: sizes.map((s, i) => [s, M[k].summary.mean_distance_mean[i]]) }})),
  xlabel: "points in the graph N (log scale)", xshort: "N",
  ymin: 0, ymax: 4, ystep: 1, ylog: true }});
lineChart(document.getElementById("c-ds"), {{
  title: "Local spectral dimension vs walk length (D = 3)",
  note: "First run of each rule, 64,000 points, s ≤ 300. Beyond that the finite graph dominates. A dimension needs a flat stretch; only the walk-1 curve has one.",
  series: pick.map(([k, n, c]) => ({{ name: n, color: c, pts: M[k].runs[0].ds_curve.filter(p => p[0] >= 2 && p[0] <= 300) }})),
  xlabel: "walk length s (log scale)", xshort: "s", ymin: 0, ymax: 6, ystep: 1 }});

// models table
document.getElementById("models").innerHTML =
  `<tr><th>Rule</th><th>Distance grows like</th><th class="num">d<sub>H</sub> from size scaling</th>
   <th class="num">d<sub>s</sub> (s = 30–300)</th><th class="num">Distance at 64k</th>
   <th class="num">Max degree</th></tr>` +
  Object.values(M).map(m => {{ const s = m.summary;
    const small = s.growth_law.startsWith("log");
    return `<tr><td>${{s.label}}</td><td>${{small ? "log N (small world)" : "power of N"}}
      <span class="method">(${{3 - s.runs_preferring_log}}/3 runs prefer power law)</span></td>
      <td class="num">${{small ? "∞" : fx(s.dH_size_scaling) + " ± " + fx(s.dH_size_scaling_sd)}}</td>
      <td class="num">${{fx(s.ds_window)}} ± ${{fx(s.ds_window_sd)}}</td>
      <td class="num">${{Math.round(s.mean_distance_mean.at(-1)).toLocaleString()}}</td>
      <td class="num">${{s.max_degree.toLocaleString()}}</td></tr>`; }}).join("");

// staircase table
document.getElementById("stair").innerHTML =
  `<tr><th>Rule</th><th>Stage</th><th class="num">Points</th><th class="num">Typical distance</th><th class="num">d<sub>s</sub> (s = 30–300)</th></tr>` +
  Object.entries(S).map(([k, st]) => st.map((x, i) => `<tr><td>${{i ? "" : M[k].summary.label}}</td>
    <td>${{x.stage}}</td><td class="num">${{x.n.toLocaleString()}}</td>
    <td class="num">${{fx(x.mean_distance, 1)}}</td><td class="num">${{fx(x.ds_window)}}</td></tr>`).join("")).join("");

const KPIS = [
  ["∞", "Global growth: dimension (small world), every D"],
  ["≈ 1", "Local growth: dimension (a thick line), every D"],
  ["No", "Does the measured dimension follow the 1 → 2 → 3 staircase?"]];
document.getElementById("kpis").innerHTML = KPIS.map(([v, k]) =>
  `<div class="kpi"><div class="v">${{v}}</div><div class="k">${{k}}</div></div>`).join("");
const NOTES = [
  `<b>Global growth is small-world.</b> Typical distance grows like log N (6 steps across 64,000 points for D=3), so the Hausdorff dimension is infinite. The spectral curves do not level off within the range we can measure: they keep rising, so the averages in the table (about 1.7, 2.1, 3.0 for D = 1, 2, 3) are <i>not</i> converged dimensions. The literature reports finite spectral dimensions for similar models (Bianconi and co-workers); confirming that here needs much larger graphs. The small-world part is a reproduction, not a discovery.`,
  `<b>Local growth (walker takes 1 step) makes a line.</b> Both estimators give about 1 for D = 1, 2 and 3. Raising D thickens the line (shorter distances) but does not add dimensions.`,
  `<b>Between the two there is a crossover.</b> Walk lengths 4–64 look small-world at first and line-like later. For walk 16 the size-scaling estimate is 4 ± 3: inconclusive at 64,000 points. This is the only region not yet settled.`,
  `<b>The staircase fails.</b> Raising D by hand from 1 to 2 to 3 did not raise the measured dimension in either version. Global stays small-world; local stays near 1.`,
  `<b>Probable reason, and a no-go for this whole family of rules.</b> Each new point is joined to one existing simplex, so the graph is always a "partial D-tree": its tree-width is at most D, however large it grows. A structure that looks like a 3D lattice at large scales needs tree-width that grows with size (a 3D grid of n points has tree-width about n<sup>2/3</sup>). If that holds, no choice of D, walk length or schedule can make this rule grow 3D space. Trees can still reach Hausdorff dimension 2 (critical random trees do), but with spectral dimension below 2. This argument is my reasoning from standard graph theory, not a checked proof: it is the first thing to put in front of a mathematician.`,
  `<b>Precision caveats.</b> Spectral dimension on irregular 3D graphs is the weakest estimator here (3D check: 3.29 ± 0.31; it passes only because the error is large). Spectral values for the growth graphs were not yet checked for finite-size drift between 16k and 64k points.`,
  `<b>What Phase 3b must change:</b> growth that closes loops, gluing new simplices onto <i>existing</i> vertices as well as new ones (for example filling in a gap between two neighbouring faces, as in the Pachner moves used in causal dynamical triangulations). That breaks the tree-width ceiling.`];
document.getElementById("notes").innerHTML = NOTES.map(t => `<li>${{t}}</li>`).join("");
</script>
</body></html>"""

(HERE / "report.html").write_text(html, encoding="utf-8")
print("wrote report.html")
