from __future__ import annotations

import argparse
import html
import json
import mimetypes
import traceback
import urllib.parse
from dataclasses import replace
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from typing import Any

from analysis import (
    PeptidePool,
    PlotOptions,
    StatisticalOptions,
    export_backexchange_csv,
    export_backexchange_pdf,
    export_difference_csv,
    export_heatmap_pdf,
    export_sequence_coverage_csv,
    export_sequence_coverage_pdf,
    export_significance_analysis,
    export_uptake_pdf,
    export_volcano_pdf,
    export_woods_pdf,
    read_fasta,
    resolve_significance_cutoff,
    statistical_confidence_limits,
)


NORMALIZATION_SUFFIX = {
    "fulld_percent": "fullD_percent",
    "theoretical_percent": "theoretical_percent",
    "raw": "raw_D_no_fullD_correction",
}


HTML = r"""<!doctype html>
<html lang="ja">
<head>
  <meta charset="utf-8">
  <meta name="viewport" content="width=device-width, initial-scale=1">
  <title>HDX PeptidePOOL Analyzer</title>
  <style>
    :root {
      color-scheme: light;
      --bg: #f6f7f9;
      --panel: #ffffff;
      --line: #d9dde5;
      --text: #17202a;
      --muted: #657386;
      --accent: #176b87;
      --accent-2: #c4483d;
      --focus: #f0f7fa;
    }
    * { box-sizing: border-box; }
    body {
      margin: 0;
      font: 14px/1.45 -apple-system, BlinkMacSystemFont, "Segoe UI", sans-serif;
      background: var(--bg);
      color: var(--text);
    }
    header {
      background: var(--panel);
      border-bottom: 1px solid var(--line);
      padding: 18px 24px;
      position: sticky;
      top: 0;
      z-index: 2;
    }
    h1 { font-size: 22px; margin: 0 0 4px; letter-spacing: 0; }
    main {
      display: grid;
      grid-template-columns: minmax(360px, 520px) minmax(360px, 1fr);
      gap: 16px;
      padding: 16px 24px 24px;
    }
    section {
      background: var(--panel);
      border: 1px solid var(--line);
      border-radius: 8px;
      padding: 16px;
    }
    h2 { font-size: 15px; margin: 0 0 12px; }
    label { display: block; font-weight: 600; margin: 10px 0 5px; }
    input, select, button {
      font: inherit;
    }
    input[type="text"], input[type="number"], select {
      width: 100%;
      min-height: 36px;
      border: 1px solid var(--line);
      border-radius: 6px;
      padding: 7px 9px;
      background: white;
    }
    input[type="color"] {
      width: 42px;
      height: 30px;
      border: 1px solid var(--line);
      border-radius: 6px;
      padding: 2px;
      background: white;
      vertical-align: middle;
    }
    .grid {
      display: grid;
      grid-template-columns: repeat(2, minmax(0, 1fr));
      gap: 10px 12px;
    }
    .grid-3 {
      display: grid;
      grid-template-columns: repeat(3, minmax(0, 1fr));
      gap: 10px 12px;
    }
    .checks {
      display: grid;
      grid-template-columns: repeat(2, minmax(0, 1fr));
      gap: 8px 12px;
      margin-top: 8px;
    }
    .check {
      border: 1px solid var(--line);
      border-radius: 6px;
      padding: 8px 10px;
      background: #fbfcfd;
      font-weight: 500;
    }
    .check input { margin-right: 6px; }
    .actions {
      display: flex;
      gap: 8px;
      align-items: center;
      margin-top: 14px;
      flex-wrap: wrap;
    }
    button {
      border: 1px solid var(--accent);
      background: var(--accent);
      color: white;
      border-radius: 6px;
      padding: 8px 12px;
      cursor: pointer;
      min-height: 36px;
    }
    button.secondary {
      background: white;
      color: var(--accent);
    }
    button:disabled {
      opacity: 0.55;
      cursor: wait;
    }
    .muted { color: var(--muted); }
    .summary {
      background: var(--focus);
      border: 1px solid #c7dfe7;
      border-radius: 6px;
      padding: 10px;
      margin-top: 12px;
      white-space: pre-wrap;
    }
    #log {
      min-height: 500px;
      max-height: calc(100vh - 190px);
      overflow: auto;
      white-space: pre-wrap;
      background: #111820;
      color: #dbe7ef;
      border-radius: 6px;
      padding: 12px;
      font-family: ui-monospace, SFMono-Regular, Menlo, Consolas, monospace;
      font-size: 12px;
    }
    .links a {
      display: block;
      color: var(--accent);
      margin: 4px 0;
      overflow-wrap: anywhere;
    }
    details {
      border-top: 1px solid var(--line);
      margin-top: 14px;
      padding-top: 12px;
    }
    summary {
      cursor: pointer;
      font-weight: 700;
    }
    @media (max-width: 900px) {
      main { grid-template-columns: 1fr; padding: 12px; }
      header { padding: 14px 12px; }
      .grid, .grid-3, .checks { grid-template-columns: 1fr; }
    }
  </style>
</head>
<body>
  <header>
    <h1>HDX PeptidePOOL Analyzer</h1>
    <div class="muted">HTTP版ローカルGUI</div>
  </header>
  <main>
    <section>
      <h2>Input</h2>
      <label for="csvPath">PeptidePOOL CSV path</label>
      <input id="csvPath" type="text" placeholder="/Users/.../PeptidePOOL.csv">
      <div class="actions">
        <button class="secondary" id="inspectButton" type="button">Load CSV</button>
      </div>
      <div id="summary" class="summary muted">CSVを読み込むとStateとTimepointが表示されます。</div>

      <form id="runForm">
        <label for="outputPath">Output folder</label>
        <input id="outputPath" name="output" type="text" placeholder="/Users/.../HDX_HTTP_output">

        <div class="grid">
          <div>
            <label for="stateA">State A</label>
            <select id="stateA" name="state_a"></select>
          </div>
          <div>
            <label for="stateB">State B</label>
            <select id="stateB" name="state_b"></select>
          </div>
        </div>

        <label for="normalization">Value</label>
        <select id="normalization" name="normalization">
          <option value="fulld_percent">% Full-D observed</option>
          <option value="theoretical_percent">% theoretical MaxD</option>
          <option value="raw">Raw #D</option>
        </select>

        <label>Outputs</label>
        <div class="checks">
          <label class="check"><input name="uptake" type="checkbox" checked>Uptake PDF</label>
          <label class="check"><input name="woods" type="checkbox" checked>WOODs PDF</label>
          <label class="check"><input name="heatmap" type="checkbox" checked>Heat map PDF</label>
          <label class="check"><input name="backexchange" type="checkbox">Back Exchange</label>
          <label class="check"><input name="significance_analysis" type="checkbox">Significance CSV</label>
          <label class="check"><input name="volcano" type="checkbox">Volcano PDF</label>
          <label class="check"><input name="coverage" type="checkbox">Sequence coverage</label>
        </div>

        <details>
          <summary>FASTA / Coverage</summary>
          <label for="fastaPath">FASTA path</label>
          <input id="fastaPath" name="fasta_path" type="text" placeholder="/Users/.../protein.fasta">
          <div class="grid">
            <div>
              <label for="coverageHeatmapState">Coverage heat map state</label>
              <select id="coverageHeatmapState" name="coverage_heatmap_state"></select>
            </div>
            <div>
              <label for="coverageHeatmapNormalization">Coverage heat map value</label>
              <select id="coverageHeatmapNormalization" name="coverage_heatmap_normalization">
                <option value="theoretical_percent">% theoretical MaxD</option>
                <option value="fulld_percent">% Full-D</option>
              </select>
            </div>
          </div>
          <label class="check"><input name="coverage_show_heatmap" type="checkbox">Show uptake heat map below sequence</label>
        </details>

        <details>
          <summary>Plot options</summary>
          <div class="grid-3">
            <div><label>DPI</label><input name="dpi" type="number" min="72" value="300"></div>
            <div><label>Figure width</label><input name="figure_width" type="number" step="0.1" min="2" value="9"></div>
            <div><label>Figure height</label><input name="figure_height" type="number" step="0.1" min="2" value="5.5"></div>
          </div>
          <div class="grid">
            <div><label>State A color <input name="uptake_color_a" type="color" value="#222222"></label></div>
            <div><label>State B color <input name="uptake_color_b" type="color" value="#cf4b3e"></label></div>
          </div>
          <div class="grid">
            <div>
              <label for="significanceMethod">Plot significance threshold</label>
              <select id="significanceMethod" name="significance_method">
                <option>Selected statistical method</option>
                <option>Manual threshold</option>
              </select>
            </div>
            <div><label>Manual threshold</label><input name="significance_threshold" type="number" step="0.001" min="0" value="0"></div>
          </div>
          <div class="grid">
            <div>
              <label>Heat map level</label>
              <select name="heatmap_display_level">
                <option value="peptide">Peptide-level</option>
                <option value="residue">Apparent residue-level</option>
              </select>
            </div>
            <div>
              <label>Residue heat map value</label>
              <select name="heatmap_normalization">
                <option value="theoretical_percent">% theoretical MaxD</option>
                <option value="fulld_percent">% Full-D</option>
              </select>
            </div>
          </div>
        </details>

        <details>
          <summary>Statistical tests</summary>
          <label>Statistical method</label>
          <select name="statistical_method">
            <option>Welch T-test</option>
            <option>Students T-test</option>
            <option>F-test</option>
          </select>
          <label>Welch sum rule</label>
          <select name="welch_sum_method">
            <option value="propagated_se">SEsum: sqrt(sum(SE_i^2)); df=sum(df_i)</option>
            <option value="rms_timepoint_se">RMS SE x sqrt(timepoints); df x timepoints</option>
            <option value="linear_se">RMS SE x timepoints (HDX style)</option>
          </select>
          <label>Student sum rule</label>
          <select name="student_sum_method">
            <option value="propagated_sd">SDsum/SEsum: sqrt(sum(SE_i^2)); df=sum(df_i)</option>
            <option value="linear_sd">RMS pooled SE x timepoints (HDX style)</option>
          </select>
          <div class="grid">
            <div><label>Welch/Student alpha</label><input name="t_alpha" type="number" step="0.001" min="0.001" max="0.999" value="0.01"></div>
            <div><label>F-test alpha</label><input name="f_alpha" type="number" step="0.001" min="0.001" max="0.999" value="0.05"></div>
          </div>
          <div class="grid">
            <div>
              <label>Uptake plot test</label>
              <select name="uptake_test_method">
                <option>None</option>
                <option>Welch T-test</option>
                <option>Students T-test</option>
                <option>F-test</option>
              </select>
            </div>
            <div>
              <label>Volcano test</label>
              <select name="volcano_test_method">
                <option>Welch T-test</option>
                <option>Students T-test</option>
                <option>F-test</option>
              </select>
            </div>
          </div>
          <div class="checks">
            <label class="check"><input name="significance_basic_value" type="checkbox" checked>Use selected Value</label>
            <label class="check"><input name="significance_raw_value" type="checkbox">Also use Raw #D</label>
          </div>
        </details>

        <div class="actions">
          <button id="runButton" type="submit">解析を実行</button>
          <span id="status" class="muted"></span>
        </div>
      </form>
    </section>

    <section>
      <h2>Run log</h2>
      <div id="log">Ready.</div>
      <h2 style="margin-top:14px;">Output files</h2>
      <div id="links" class="links muted">解析後に出力ファイルへのリンクが表示されます。</div>
    </section>
  </main>
  <script>
    const csvPath = document.getElementById("csvPath");
    const outputPath = document.getElementById("outputPath");
    const summary = document.getElementById("summary");
    const stateA = document.getElementById("stateA");
    const stateB = document.getElementById("stateB");
    const coverageHeatmapState = document.getElementById("coverageHeatmapState");
    const normalization = document.getElementById("normalization");
    const log = document.getElementById("log");
    const links = document.getElementById("links");
    const status = document.getElementById("status");
    const runButton = document.getElementById("runButton");
    const inspectButton = document.getElementById("inspectButton");

    function appendLog(text) {
      log.textContent = text;
      log.scrollTop = log.scrollHeight;
    }
    function fillSelect(select, values, selectedIndex = 0) {
      select.textContent = "";
      values.forEach((value, index) => {
        const option = document.createElement("option");
        option.value = value;
        option.textContent = value;
        if (index === selectedIndex) option.selected = true;
        select.appendChild(option);
      });
    }
    function formPayload() {
      const form = new FormData(document.getElementById("runForm"));
      const payload = Object.fromEntries(form.entries());
      payload.csv_path = csvPath.value;
      for (const name of [
        "uptake", "woods", "heatmap", "backexchange", "significance_analysis",
        "volcano", "coverage", "coverage_show_heatmap", "welch_test",
        "student_test", "f_guided_test",
        "significance_basic_value", "significance_raw_value"
      ]) {
        payload[name] = form.has(name);
      }
      return payload;
    }
    inspectButton.addEventListener("click", async () => {
      status.textContent = "Loading CSV...";
      inspectButton.disabled = true;
      try {
        const response = await fetch("/api/inspect", {
          method: "POST",
          headers: { "Content-Type": "application/json" },
          body: JSON.stringify({ csv_path: csvPath.value })
        });
        const data = await response.json();
        if (!response.ok) throw new Error(data.error || "Load failed");
        fillSelect(stateA, data.states, 0);
        fillSelect(stateB, data.states, data.states.length > 1 ? 1 : 0);
        fillSelect(coverageHeatmapState, data.states, 0);
        outputPath.value = data.default_output;
        if (!data.has_fulld && normalization.value === "fulld_percent") {
          normalization.value = "raw";
        }
        summary.classList.remove("muted");
        summary.textContent =
          `States: ${data.states.length}\n` +
          `Peptides: ${data.peptides}\n` +
          `Timepoints: ${data.timepoints.join(", ")} s\n` +
          `Full-D: ${data.has_fulld ? "available" : "not found"}`;
        status.textContent = "CSV loaded.";
      } catch (error) {
        status.textContent = "Error";
        summary.textContent = error.message;
        summary.classList.add("muted");
      } finally {
        inspectButton.disabled = false;
      }
    });
    document.getElementById("runForm").addEventListener("submit", async (event) => {
      event.preventDefault();
      status.textContent = "Running...";
      runButton.disabled = true;
      links.textContent = "";
      appendLog("解析中...");
      try {
        const response = await fetch("/api/run", {
          method: "POST",
          headers: { "Content-Type": "application/json" },
          body: JSON.stringify(formPayload())
        });
        const data = await response.json();
        if (!response.ok) throw new Error(data.error || "Run failed");
        appendLog(data.log.join("\n"));
        links.classList.remove("muted");
        for (const file of data.files) {
          const a = document.createElement("a");
          a.href = `/download?path=${encodeURIComponent(file.path)}`;
          a.textContent = file.name;
          a.target = "_blank";
          links.appendChild(a);
        }
        status.textContent = `Done: ${data.output}`;
      } catch (error) {
        appendLog(error.message);
        links.textContent = "出力はありません。";
        links.classList.add("muted");
        status.textContent = "Error";
      } finally {
        runButton.disabled = false;
      }
    });
  </script>
</body>
</html>
"""


def parse_bool(payload: dict[str, Any], name: str, default: bool = False) -> bool:
    value = payload.get(name, default)
    if isinstance(value, bool):
        return value
    if isinstance(value, str):
        return value.lower() in {"1", "true", "yes", "on"}
    return bool(value)


def parse_float(payload: dict[str, Any], name: str, default: float, minimum: float = 0.0) -> float:
    raw = payload.get(name, default)
    try:
        number = float(raw)
    except (TypeError, ValueError) as exc:
        raise ValueError(f"{name} must be numeric") from exc
    if number < minimum:
        raise ValueError(f"{name} must be >= {minimum}")
    return number


def parse_int(payload: dict[str, Any], name: str, default: int, minimum: int = 1) -> int:
    raw = payload.get(name, default)
    try:
        number = int(raw)
    except (TypeError, ValueError) as exc:
        raise ValueError(f"{name} must be an integer") from exc
    if number < minimum:
        raise ValueError(f"{name} must be >= {minimum}")
    return number


def parse_probability(payload: dict[str, Any], name: str, default: float) -> float:
    number = parse_float(payload, name, default, 0.0)
    if number <= 0 or number >= 1:
        raise ValueError(f"{name} must be > 0 and < 1")
    return number


def plot_options_from_payload(payload: dict[str, Any]) -> PlotOptions:
    return PlotOptions(
        dpi=parse_int(payload, "dpi", 300, 72),
        figure_width=parse_float(payload, "figure_width", 9.0, 2.0),
        figure_height=parse_float(payload, "figure_height", 5.5, 2.0),
        font_family=str(payload.get("font_family") or "Arial"),
        uptake_color_a=str(payload.get("uptake_color_a") or "#222222"),
        uptake_color_b=str(payload.get("uptake_color_b") or "#cf4b3e"),
        woods_positive_color=str(payload.get("woods_positive_color") or "#cf4b3e"),
        woods_negative_color=str(payload.get("woods_negative_color") or "#3478b8"),
        woods_nonsignificant_color=str(payload.get("woods_nonsignificant_color") or "#999999"),
        significance_threshold=parse_float(payload, "significance_threshold", 0.0, 0.0),
        heatmap_display_level=str(payload.get("heatmap_display_level") or "peptide"),
        coverage_show_heatmap=parse_bool(payload, "coverage_show_heatmap"),
    )


def statistical_options_from_payload(payload: dict[str, Any]) -> StatisticalOptions:
    return StatisticalOptions(
        statistical_method=str(payload.get("statistical_method") or "Welch T-test"),
        welch_sum_method=str(payload.get("welch_sum_method") or "propagated_se"),
        student_sum_method=str(payload.get("student_sum_method") or "propagated_sd"),
        welch_test=parse_bool(payload, "welch_test", True),
        student_equal_variance_test=parse_bool(payload, "student_test", True),
        f_guided_test=parse_bool(payload, "f_guided_test", True),
        t_alpha=parse_probability(payload, "t_alpha", 0.01),
        f_alpha=parse_probability(payload, "f_alpha", 0.05),
        replicate_n_override=parse_int(payload, "replicate_n_override", 0, 0),
        consecutive_timepoints=parse_int(payload, "consecutive_timepoints", 2, 1),
    )


def resolved_plot_options(
    pool: PeptidePool,
    options: PlotOptions,
    state_a: str,
    state_b: str,
    normalization: str,
    statistical_options: StatisticalOptions,
    method: str,
    log: list[str],
) -> PlotOptions:
    if method == "Manual threshold":
        return options
    single, summed, rule = resolve_significance_cutoff(
        pool, state_a, state_b, normalization, statistical_options, method
    )
    log.append(
        f"Significance ({method}, {normalization}): "
        f"single +/-{single:.6g}, sum +/-{summed:.6g} ({rule})"
    )
    return replace(
        options,
        significance_threshold=single,
        significance_sum_threshold=summed,
    )


def append_statistical_limit_log(
    pool: PeptidePool,
    state_a: str,
    state_b: str,
    normalization: str,
    statistical_options: StatisticalOptions,
    log: list[str],
) -> None:
    limits = statistical_confidence_limits(
        pool, state_a, state_b, normalization, statistical_options
    )
    if limits["method"] == "F-test":
        log.append(
            "F-test limits "
            f"({normalization}): df=({limits['df_a']},{limits['df_b']}), "
            f"F critical={float(limits['f_critical']):.6g}, "
            f"F={float(limits['f_value']):.6g}, "
            f"p={float(limits['f_p_value']):.6g}; "
            f"{limits['recommendation']}"
        )
        return
    log.append(
        f"{limits['method']} confidence limits ({normalization}): "
        f"single CL=+/-{float(limits['single_limit']):.6g}, "
        f"single df={float(limits['single_df']):.6g}, "
        f"single t={float(limits['single_critical']):.6g}; "
        f"sum CL=+/-{float(limits['sum_limit']):.6g}, "
        f"sum df={float(limits['sum_df']):.6g}, "
        f"sum t={float(limits['sum_critical']):.6g}; "
        f"{limits['sum_rule']}"
    )


def inspect_csv(csv_path: str) -> dict[str, Any]:
    path = Path(csv_path).expanduser().resolve()
    if not path.exists():
        raise ValueError(f"CSV not found: {path}")
    pool = PeptidePool(path)
    return {
        "states": pool.states,
        "peptides": len(pool.peptides),
        "timepoints": [f"{value:g}" for value in pool.timepoints],
        "has_fulld": pool.has_fulld,
        "default_output": str(path.parent / "HDX_HTTP_output"),
    }


def run_analysis(payload: dict[str, Any]) -> dict[str, Any]:
    csv_path = Path(str(payload.get("csv_path") or "")).expanduser().resolve()
    if not csv_path.exists():
        raise ValueError(f"CSV not found: {csv_path}")
    pool = PeptidePool(csv_path)
    output = Path(str(payload.get("output") or csv_path.parent / "HDX_HTTP_output")).expanduser().resolve()
    state_a = str(payload.get("state_a") or "")
    state_b = str(payload.get("state_b") or "")
    normalization = str(payload.get("normalization") or "raw")

    if state_a not in pool.states or state_b not in pool.states:
        raise ValueError("State A/B must be selected from the CSV states")
    if normalization == "fulld_percent" and not pool.has_fulld:
        normalization = "raw"

    outputs = {
        "uptake": parse_bool(payload, "uptake", True),
        "woods": parse_bool(payload, "woods", True),
        "heatmap": parse_bool(payload, "heatmap", True),
        "backexchange": parse_bool(payload, "backexchange", False) and pool.has_fulld,
        "significance_analysis": parse_bool(payload, "significance_analysis", False),
        "volcano": parse_bool(payload, "volcano", False),
        "coverage": parse_bool(payload, "coverage", False),
    }
    if not any(outputs.values()):
        raise ValueError("At least one output must be selected")

    comparison_needed = any(
        [
            outputs["woods"],
            outputs["heatmap"],
            outputs["significance_analysis"],
            outputs["volcano"],
            outputs["uptake"] and payload.get("uptake_test_method") != "None",
        ]
    )
    if comparison_needed and state_a == state_b:
        raise ValueError("State A and State B must be different for comparison outputs")

    fasta_records = []
    fasta_path = str(payload.get("fasta_path") or "").strip()
    if outputs["coverage"]:
        if not fasta_path:
            raise ValueError("FASTA path is required for sequence coverage")
        fasta_records = read_fasta(Path(fasta_path).expanduser())

    significance_modes = []
    if parse_bool(payload, "significance_basic_value", True):
        significance_modes.append(normalization)
    if parse_bool(payload, "significance_raw_value", False):
        significance_modes.append("raw")
    significance_modes = list(dict.fromkeys(significance_modes))
    if (outputs["significance_analysis"] or outputs["volcano"]) and not significance_modes:
        raise ValueError("At least one analysis value is required")

    output.mkdir(parents=True, exist_ok=True)
    selected_states = list(dict.fromkeys([state_a, state_b]))
    options = plot_options_from_payload(payload)
    statistical_options = statistical_options_from_payload(payload)
    significance_method = str(
        payload.get("significance_method") or "Selected statistical method"
    )
    uptake_test_method = str(payload.get("uptake_test_method") or "None")
    volcano_test_method = str(payload.get("volcano_test_method") or "Welch T-test")
    uptake_test_alpha = parse_probability(payload, "uptake_test_alpha", statistical_options.t_alpha)
    volcano_test_alpha = parse_probability(payload, "volcano_test_alpha", statistical_options.t_alpha)
    heatmap_normalization = str(payload.get("heatmap_normalization") or "theoretical_percent")
    coverage_heatmap_state = str(payload.get("coverage_heatmap_state") or state_a)
    coverage_heatmap_normalization = str(
        payload.get("coverage_heatmap_normalization") or "theoretical_percent"
    )

    log: list[str] = []
    files: list[Path] = []

    if outputs["significance_analysis"] or outputs["woods"] or outputs["volcano"]:
        append_statistical_limit_log(
            pool,
            state_a,
            state_b,
            normalization,
            statistical_options,
            log,
        )

    if outputs["coverage"]:
        coverage_path = output / "sequence_coverage_map.pdf"
        pages, statistics = export_sequence_coverage_pdf(
            pool,
            fasta_records,
            coverage_path,
            options,
            coverage_heatmap_state,
            coverage_heatmap_normalization,
        )
        coverage_csv = output / "sequence_coverage_statistics.csv"
        export_sequence_coverage_csv(statistics, coverage_csv)
        log.append(f"Sequence coverage map: {pages} pages -> {coverage_path}")
        log.append(f"Sequence coverage statistics -> {coverage_csv}")
        files.extend([coverage_path, coverage_csv])

    if outputs["uptake"]:
        path = output / "all_peptides_uptake.pdf"
        count = export_uptake_pdf(
            pool,
            selected_states,
            normalization,
            path,
            options,
            statistical_options,
            uptake_test_method,
            uptake_test_alpha,
        )
        log.append(f"Uptake PDF: {count} pages -> {path}")
        files.append(path)

    if outputs["woods"]:
        woods_options = resolved_plot_options(
            pool,
            options,
            state_a,
            state_b,
            normalization,
            statistical_options,
            significance_method,
            log,
        )
        path = output / f"woods_{state_b}_minus_{state_a}.pdf"
        count = export_woods_pdf(pool, state_a, state_b, normalization, path, woods_options)
        log.append(f"WOODs PDF: {count} pages -> {path}")
        files.append(path)

    if outputs["heatmap"]:
        path = output / f"heatmap_{state_b}_minus_{state_a}.pdf"
        heatmap_mode = heatmap_normalization if options.heatmap_display_level == "residue" else normalization
        count = export_heatmap_pdf(pool, state_a, state_b, heatmap_mode, path, options)
        unit = "projected residues" if options.heatmap_display_level == "residue" else "peptides"
        log.append(f"Heat map: {count} {unit} -> {path}")
        files.append(path)

    if outputs["backexchange"]:
        path = output / "peptide_level_back_exchange.pdf"
        count = export_backexchange_pdf(pool, selected_states, path, options)
        bx_csv = output / "peptide_level_back_exchange.csv"
        rows = export_backexchange_csv(pool, selected_states, bx_csv)
        log.append(f"Back Exchange PDF: {count} pages -> {path}")
        log.append(f"Back Exchange data: {rows} rows -> {bx_csv}")
        files.extend([path, bx_csv])

    if outputs["significance_analysis"]:
        for significance_mode in significance_modes:
            suffix = NORMALIZATION_SUFFIX[significance_mode]
            analysis_path = output / f"significance_analysis_{suffix}.csv"
            sum_path = output / f"significance_sum_ci_{suffix}.csv"
            region_path = output / f"significant_regions_{suffix}.csv"
            rows, sum_rows = export_significance_analysis(
                pool,
                state_a,
                state_b,
                significance_mode,
                analysis_path,
                sum_path,
                statistical_options,
                region_path,
            )
            log.append(f"Significance tests ({suffix}): {rows} rows -> {analysis_path}")
            log.append(f"Consecutive significant regions ({suffix}) -> {region_path}")
            log.append(f"Sum confidence intervals ({suffix}): {sum_rows} rows -> {sum_path}")
            files.extend([analysis_path, sum_path, region_path])

    if outputs["volcano"]:
        for significance_mode in significance_modes:
            suffix = NORMALIZATION_SUFFIX[significance_mode]
            volcano_path = output / f"volcano_{suffix}.pdf"
            pages = export_volcano_pdf(
                pool,
                state_a,
                state_b,
                significance_mode,
                volcano_path,
                statistical_options,
                resolved_plot_options(
                    pool,
                    options,
                    state_a,
                    state_b,
                    significance_mode,
                    statistical_options,
                    significance_method,
                    log,
                ),
                volcano_test_method,
                volcano_test_alpha,
            )
            log.append(f"Volcano plots ({suffix}): {pages} pages -> {volcano_path}")
            files.append(volcano_path)

    if outputs["woods"] or outputs["heatmap"]:
        csv_path = output / f"difference_{state_b}_minus_{state_a}.csv"
        export_difference_csv(pool, state_a, state_b, normalization, csv_path)
        log.append(f"Difference data -> {csv_path}")
        files.append(csv_path)

    existing_files = [path for path in files if path.exists()]
    return {
        "output": str(output),
        "log": log,
        "files": [{"name": path.name, "path": str(path)} for path in existing_files],
    }


class HDXHTTPHandler(BaseHTTPRequestHandler):
    server_version = "HDXHTTP/1.0"

    def do_GET(self) -> None:
        parsed = urllib.parse.urlparse(self.path)
        if parsed.path == "/":
            self.send_html(HTML)
            return
        if parsed.path == "/download":
            query = urllib.parse.parse_qs(parsed.query)
            path_value = query.get("path", [""])[0]
            self.send_file(Path(path_value).expanduser())
            return
        self.send_error(404)

    def do_HEAD(self) -> None:
        parsed = urllib.parse.urlparse(self.path)
        if parsed.path == "/":
            data = HTML.encode("utf-8")
            self.send_response(200)
            self.send_header("Content-Type", "text/html; charset=utf-8")
            self.send_header("Content-Length", str(len(data)))
            self.end_headers()
            return
        self.send_error(404)

    def do_POST(self) -> None:
        parsed = urllib.parse.urlparse(self.path)
        try:
            payload = self.read_json()
            if parsed.path == "/api/inspect":
                self.send_json(inspect_csv(str(payload.get("csv_path") or "")))
                return
            if parsed.path == "/api/run":
                self.send_json(run_analysis(payload))
                return
            self.send_error(404)
        except Exception as exc:
            self.send_json(
                {
                    "error": str(exc),
                    "traceback": traceback.format_exc(),
                },
                status=400,
            )

    def read_json(self) -> dict[str, Any]:
        length = int(self.headers.get("Content-Length", "0"))
        body = self.rfile.read(length)
        if not body:
            return {}
        return json.loads(body.decode("utf-8"))

    def send_html(self, text: str) -> None:
        data = text.encode("utf-8")
        self.send_response(200)
        self.send_header("Content-Type", "text/html; charset=utf-8")
        self.send_header("Content-Length", str(len(data)))
        self.end_headers()
        self.wfile.write(data)

    def send_json(self, payload: dict[str, Any], status: int = 200) -> None:
        data = json.dumps(payload, ensure_ascii=False).encode("utf-8")
        self.send_response(status)
        self.send_header("Content-Type", "application/json; charset=utf-8")
        self.send_header("Content-Length", str(len(data)))
        self.end_headers()
        self.wfile.write(data)

    def send_file(self, path: Path) -> None:
        if not path.exists() or not path.is_file():
            self.send_error(404, explain=html.escape(str(path)))
            return
        content_type = mimetypes.guess_type(str(path))[0] or "application/octet-stream"
        data = path.read_bytes()
        self.send_response(200)
        self.send_header("Content-Type", content_type)
        self.send_header("Content-Length", str(len(data)))
        self.send_header(
            "Content-Disposition",
            f'inline; filename="{path.name.replace(chr(34), "")}"',
        )
        self.end_headers()
        self.wfile.write(data)

    def log_message(self, format: str, *args: Any) -> None:
        print(f"{self.address_string()} - {format % args}")


def main() -> None:
    parser = argparse.ArgumentParser(description="Run the HDX PeptidePOOL HTTP GUI.")
    parser.add_argument("--host", default="127.0.0.1")
    parser.add_argument("--port", type=int, default=8765)
    args = parser.parse_args()

    server = ThreadingHTTPServer((args.host, args.port), HDXHTTPHandler)
    url = f"http://{args.host}:{args.port}/"
    print(f"HDX PeptidePOOL HTTP GUI: {url}")
    try:
        server.serve_forever()
    except KeyboardInterrupt:
        print("\nStopping server.")
    finally:
        server.server_close()


if __name__ == "__main__":
    main()
