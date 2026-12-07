"""Select an HDExaminer peptide and export numeric Prism XY tables.

Standard library only. This source is also embedded in the companion Notebook,
so that the Notebook runs independently without importing any local scripts.
"""
from __future__ import annotations

import csv
import hashlib
import json
import math
import re
from collections import defaultdict
from pathlib import Path
from statistics import mean, stdev

D_MINUS_H_DA = 1.00627674589
BASE_FIELDS = ["State", "Protein", "Start", "End", "Sequence", "Search RT", "Charge", "Max D"]


def peptide_sequence(value):
    return re.sub(r"[\s*]", "", value).upper()


def exposure_seconds(value):
    match = re.fullmatch(r"(\d+(?:\.\d+)?)\s*(s|sec|m|min|h|d)?", value.strip(), re.I)
    if not match:
        return None
    unit = match[2].lower() if match[2] else "s"
    return float(match[1]) * {"s": 1, "sec": 1, "m": 60, "min": 60, "h": 3600, "d": 86400}[unit]


def finite_value(value):
    try:
        value = float(value)
        return value if math.isfinite(value) else None
    except (TypeError, ValueError):
        return None


def theoretical_max_d(sequence, exclude_nterm=1, d_fraction=1.0):
    """Count non-Pro amides after excluding N-terminal residue positions."""
    if not isinstance(exclude_nterm, int) or isinstance(exclude_nterm, bool) or exclude_nterm < 1:
        raise ValueError("exclude_nterm must be an integer >= 1.")
    if not math.isfinite(d_fraction) or not 0 < d_fraction <= 1:
        raise ValueError("theoretical_d_fraction must be > 0 and <= 1.")
    n_amides = sum(aa != "P" for aa in sequence[exclude_nterm:])
    return n_amides, n_amides * d_fraction


def read_selected_peptide(path, sequence, start=None, end=None, protein=None,
                          charge=None, include_zero=True):
    path = Path(path).expanduser().resolve()
    with path.open(encoding="utf-8-sig", newline="") as handle:
        table = list(csv.reader(handle))
    header_index = next((i for i, row in enumerate(table)
                         if [v.strip() for v in row[:8]] == BASE_FIELDS), None)
    if header_index is None:
        raise ValueError(f"HDExaminer field header not found: {path}")
    fields = table[header_index]
    top = next((row for row in reversed(table[:header_index])
                if any(exposure_seconds(v) is not None or v.strip().lower() == "full-d" for v in row[8:])), None)
    if top is None:
        raise ValueError(f"Exposure header not found: {path}")
    columns, full_columns = [], []
    group, replicate_count = "", defaultdict(int)
    for col, field in enumerate(fields):
        if col < len(top) and top[col].strip():
            group = top[col].strip()
        if col < 8 or field.strip() != "#D":
            continue
        if group.lower() == "full-d":
            full_columns.append(col)
            continue
        seconds = exposure_seconds(group)
        if seconds is not None:
            replicate_count[seconds] += 1
            if include_zero or seconds != 0:
                columns.append((seconds, replicate_count[seconds], col))
    if not columns:
        raise ValueError(f"No usable #D exposure columns: {path}")
    observations, controls = [], []
    matched_rows = 0
    for row_number, row in enumerate(table[header_index + 1:], header_index + 2):
        if len(row) < 8 or peptide_sequence(row[4]) != sequence:
            continue
        begin, stop = int(float(row[2])), int(float(row[3]))
        row_charge = row[6].strip()
        if ((start is not None and begin != start) or (end is not None and stop != end)
                or (protein is not None and row[1].strip() != protein)
                or (charge is not None and float(row_charge) != float(charge))):
            continue
        state = row[0].strip()
        if not state:
            continue
        matched_rows += 1
        info = dict(source=str(path), source_row=row_number, state=state,
                    protein=row[1].strip(), start=begin, end=stop, sequence=sequence,
                    charge=row_charge, search_rt=row[5].strip())
        for seconds, replicate, col in columns:
            value = finite_value(row[col]) if col < len(row) else None
            if value is not None:
                observations.append(dict(info, time_s=seconds, replicate=replicate, raw_d=value))
        for replicate, col in enumerate(full_columns, 1):
            value = finite_value(row[col]) if col < len(row) else None
            if value is not None:
                controls.append(dict(info, replicate=replicate, raw_d=value))
    return observations, controls, matched_rows


def save_table(path, fields, rows):
    with Path(path).open("w", encoding="utf-8-sig", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        for row in rows:
            writer.writerow({k: f"{v:.12g}" if isinstance(v, float) else v for k, v in row.items()})


def export_peptide_da(input_files, sequence, output_dir, *, start=None, end=None,
                       protein=None, charge=None, include_zero=True,
                       charge_handling="mean", output_unit="Da",
                       exclude_nterm=1, theoretical_d_fraction=1.0):
    """Export raw Da/#D, or raw #D / sequence-based theoretical maxD * 100.

    charge_handling='mean' averages features within each charge, then averages
    charges within each corresponding exposure-replicate column. 'separate'
    keeps charge states as separate Prism Y datasets. No observations overwrite
    one another when several files or charges are supplied.
    """
    sequence = peptide_sequence(sequence)
    if not sequence or any(aa not in "ACDEFGHIKLMNPQRSTVWY" for aa in sequence):
        raise ValueError("Specify an actual peptide sequence using the 20 amino acids; spaces and '*' are ignored.")
    if charge_handling not in ("mean", "separate") or output_unit not in ("Da", "#D", "percent-theoretical"):
        raise ValueError("charge_handling must be mean/separate; output_unit must be Da/#D/percent-theoretical.")
    n_amides, max_d = theoretical_max_d(sequence, exclude_nterm, theoretical_d_fraction)
    if output_unit == "percent-theoretical" and max_d <= 0:
        raise ValueError("Theoretical maxD is zero after N-terminal/Pro exclusions.")
    files = [Path(f).expanduser().resolve() for f in input_files]
    if not files or len(set(files)) != len(files):
        raise ValueError("Supply at least one input CSV; duplicate paths are not allowed.")
    observations, controls, input_info = [], [], []
    for file in files:
        selected, full_d, matches = read_selected_peptide(file, sequence, start, end, protein, charge, include_zero)
        observations.extend(selected)
        controls.extend(full_d)
        input_info.append(dict(path=str(file), matched_rows=matches, observations=len(selected),
                               sha256=hashlib.sha256(file.read_bytes()).hexdigest()))
    if not observations:
        raise ValueError(f"No measured #D values match {sequence}. Check sequence, Start/End, Protein and Charge.")
    mass_factor = (100.0 / max_d if output_unit == "percent-theoretical"
                   else D_MINUS_H_DA if output_unit == "Da" else 1.0)
    unit_label = "% theoretical maxD" if output_unit == "percent-theoretical" else output_unit
    for record in observations + controls:
        record["uptake"] = record["raw_d"] * mass_factor

    # Keep row/feature information in the raw table; do not mistake additional
    # charge states for independent replicate measurements.
    groups = defaultdict(lambda: defaultdict(lambda: defaultdict(list)))
    for record in observations:
        key = tuple(record[k] for k in ("source", "protein", "start", "end", "sequence", "state"))
        if charge_handling == "separate":
            key += (record["charge"],)
        groups[key][(record["time_s"], record["replicate"])][record["charge"]].append(record["uptake"])
    multiple_sources = len({k[0] for k in groups}) > 1
    multiple_proteins = len({k[1] for k in groups}) > 1
    multiple_ranges = len({k[2:4] for k in groups}) > 1
    labels, series, mapping = {}, {}, []
    for key in sorted(groups):
        source, protein_name, begin, stop, seq, state = key[:6]
        parts = ([Path(source).stem] if multiple_sources else []) + [state]
        if multiple_proteins:
            parts.append(protein_name)
        if multiple_ranges:
            parts.append(f"{begin}-{stop}")
        if charge_handling == "separate":
            parts.append(f"z={key[6]}")
        label = " | ".join(parts)
        if label in labels.values():
            label += f" | dataset {len(labels) + 1}"
        labels[key] = label
        series[label] = {tr: mean(mean(v) for v in by_charge.values())
                         for tr, by_charge in groups[key].items()}
        mapping.append(dict(series=label, source=source, protein=protein_name, start=begin,
                            end=stop, sequence=seq, state=state,
                            charge=key[6] if charge_handling == "separate" else "mean across available charges"))
    times = sorted({t for values in series.values() for t, _ in values})
    n_replicates = max(r for values in series.values() for _, r in values)
    replicate_fields = ["Time (sec)"] + [f"{label} N{r}" for label in series for r in range(1, n_replicates + 1)]
    replicate_rows, summary_rows, mean_sd_rows, processed = [], [], [], []
    for time_s in times:
        row, mean_row = {"Time (sec)": time_s}, {"Time (sec)": time_s}
        for label, values in series.items():
            available = [value for (t, r), value in sorted(values.items()) if t == time_s]
            for r in range(1, n_replicates + 1):
                value = values.get((time_s, r), "")
                row[f"{label} N{r}"] = value
                if value != "":
                    processed.append(dict(series=label, time_s=time_s, replicate=r, uptake=value, unit=unit_label))
            avg = mean(available) if available else ""
            sd = stdev(available) if len(available) > 1 else ""
            count = len(available)
            mean_row.update({f"{label} Mean": avg, f"{label} SD": sd, f"{label} N": count or ""})
            if available:
                summary_rows.append(dict(series=label, time_s=time_s, mean=avg, sd=sd, n=count, unit=unit_label))
        replicate_rows.append(row)
        mean_sd_rows.append(mean_row)
    ranges = "_".join(f"{a}-{b}" for a, b in sorted({k[2:4] for k in groups}))
    suffix = (f"percent_theoretical_maxD_Nterm{exclude_nterm}_Dfrac{theoretical_d_fraction:g}"
              if output_unit == "percent-theoretical" else "Da" if output_unit == "Da" else "Dcount")
    output = Path(output_dir).expanduser() / f"{sequence}_{ranges}_{suffix}"
    output.mkdir(parents=True, exist_ok=True)
    files_out = {name: output / filename for name, filename in {
        "replicates": "prism_replicates.csv", "mean_sd": "prism_mean_sd_n.csv",
        "summary": "uptake_summary.csv", "raw": "raw_observations.csv",
        "processed": "processed_replicates.csv", "full_d": "fulld_reference.csv",
        "series": "series_mapping.csv", "settings": "export_settings.json"}.items()}
    save_table(files_out["replicates"], replicate_fields, replicate_rows)
    save_table(files_out["mean_sd"], ["Time (sec)"] + [f"{label} {suffix}" for label in series for suffix in ("Mean", "SD", "N")], mean_sd_rows)
    save_table(files_out["summary"], ["series", "time_s", "mean", "sd", "n", "unit"], summary_rows)
    raw_fields = ["source", "source_row", "state", "protein", "start", "end", "sequence", "charge", "search_rt", "time_s", "replicate", "raw_d", "uptake"]
    save_table(files_out["raw"], raw_fields, observations)
    save_table(files_out["full_d"], [f for f in raw_fields if f != "time_s"], controls)
    save_table(files_out["processed"], ["series", "time_s", "replicate", "uptake", "unit"], processed)
    save_table(files_out["series"], ["series", "source", "protein", "start", "end", "sequence", "state", "charge"], mapping)
    settings = dict(sequence=sequence, start=start, end=end, protein=protein, charge=charge,
                    include_zero=include_zero, charge_handling=charge_handling, output_unit=output_unit,
                    input_field="#D", d_minus_h_da=D_MINUS_H_DA, conversion_factor=mass_factor,
                    correction="raw #D / theoretical maxD * 100" if output_unit == "percent-theoretical" else "none; raw uptake only",
                    exclude_nterm=exclude_nterm, n_observable_amides=n_amides,
                    theoretical_d_fraction=theoretical_d_fraction, theoretical_max_d=max_d,
                    theoretical_max_mass_da=max_d * D_MINUS_H_DA,
                    maxd_source="sequence, not CSV Max D, Full-D or observed peak",
                    clipping="none; negative values and values above 100% are preserved", inputs=input_info,
                    n_subcolumns_per_prism_dataset=n_replicates,
                    replicate_policy="replicate ordinal within each exposure header; files remain separate datasets",
                    charge_mean_policy="equal-weight mean across charges after feature mean within each charge",
                    uncertainty="sample SD across available exposure-column replicates; charges are not biological replicates",
                    note="Da is neutral mass uptake, not m/z. Full-D is a separate reference table, not an exposure time.")
    files_out["settings"].write_text(json.dumps(settings, indent=2, ensure_ascii=False), encoding="utf-8")
    return dict(paths=files_out, summary=summary_rows, series=mapping, n_replicates=n_replicates,
                n_observations=len(observations), unit=unit_label,
                theoretical_max_d=max_d, n_observable_amides=n_amides)
