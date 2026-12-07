from __future__ import annotations

import csv
import math
import os
import re
import tempfile
from collections import Counter, defaultdict
from dataclasses import dataclass
from pathlib import Path

os.environ.setdefault("MPLCONFIGDIR", str(Path(tempfile.gettempdir()) / "matplotlib-cache"))

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.colors import LinearSegmentedColormap, Normalize, TwoSlopeNorm
from scipy import stats


@dataclass(frozen=True, order=True)
class Peptide:
    protein: str
    start: int
    end: int
    sequence: str

    @property
    def label(self) -> str:
        return f"{self.start}-{self.end} {self.sequence}"

    @property
    def theoretical_max_d(self) -> int:
        residues = [char for char in self.sequence.upper() if "A" <= char <= "Z"]
        exchangeable_region = residues[2:]
        return max(1, len(exchangeable_region) - exchangeable_region.count("P"))


@dataclass(frozen=True)
class FastaRecord:
    identifier: str
    description: str
    sequence: str


@dataclass(frozen=True)
class CoverageStatistics:
    protein: str
    fasta_id: str
    sequence_length: int
    peptide_number: int
    sequence_coverage_percent: float
    redundancy: float
    average_peptide_length: float


@dataclass
class PlotOptions:
    dpi: int = 300
    figure_width: float = 7.2
    figure_height: float = 5.0
    font_family: str = "Arial"
    title_size: int = 12
    axis_label_size: int = 10
    tick_size: int = 9
    legend_size: int = 9
    show_title: bool = True
    show_x_label: bool = True
    show_y_label: bool = True
    show_legend: bool = True
    show_grid: bool = True
    uptake_color_a: str = "#222222"
    uptake_color_b: str = "#cf4b3e"
    uptake_marker_a: str = "o"
    uptake_marker_b: str = "s"
    uptake_log_x: bool = True
    uptake_line_width: float = 1.5
    uptake_show_errorbars: bool = True
    uptake_y_axis_mode: str = "matplotlib"
    uptake_raw_minimum_range: float = 1.0
    uptake_percent_minimum_range: float = 20.0
    uptake_lower_padding_percent: float = 5.0
    uptake_upper_padding_percent: float = 10.0
    woods_positive_color: str = "#cf4b3e"
    woods_negative_color: str = "#3478b8"
    woods_nonsignificant_color: str = "#999999"
    woods_error_color: str = "#555555"
    woods_line_width: float = 2.0
    woods_show_errorbars: bool = True
    significance_threshold: float = 0.0
    significance_sum_threshold: float = 0.0
    woods_sum_threshold_mode: str = "sqrt"
    woods_y_limit: float = 0.0
    heatmap_cmap: str = "RdBu_r"
    heatmap_limit: float = 0.0
    heatmap_white_threshold: float = 0.0
    heatmap_rows_per_page: int = 50
    heatmap_y_label_format: str = "range"
    heatmap_display_level: str = "peptide"
    backexchange_color: str = "#3478b8"
    backexchange_hist_color: str = "#4e9b67"
    backexchange_bin_width: float = 5.0
    backexchange_show_errorbars: bool = True
    volcano_positive_color: str = "#cf4b3e"
    volcano_negative_color: str = "#3478b8"
    volcano_nonsignificant_color: str = "#999999"
    volcano_boundary_color: str = "#555555"
    volcano_shade_significant_regions: bool = False
    volcano_region_alpha: float = 0.10
    coverage_peptide_color: str = "#3478b8"
    coverage_residue_color: str = "#cf4b3e"
    coverage_residues_per_row: int = 90
    coverage_blocks_per_page: int = 2
    coverage_show_sequence: bool = True
    coverage_show_heatmap: bool = False
    coverage_heatmap_cmap: str = "turbo"


@dataclass
class StatisticalOptions:
    statistical_method: str = "Welch T-test"
    welch_sum_method: str = "propagated_se"
    student_sum_method: str = "propagated_sd"
    welch_test: bool = True
    student_equal_variance_test: bool = True
    f_guided_test: bool = True
    t_alpha: float = 0.01
    f_alpha: float = 0.05
    replicate_n_override: int = 0
    consecutive_timepoints: int = 2


def _selected_statistical_methods(options: StatisticalOptions) -> list[str]:
    method = options.statistical_method
    if method in {"Welch T-test", "Welch t-test"}:
        return ["welch"]
    if method in {"Students T-test", "Student T-test", "Student t-test"}:
        return ["student"]
    if method == "F-test":
        return ["f_test"]

    methods: list[str] = []
    if options.welch_test:
        methods.append("welch")
    if options.student_equal_variance_test:
        methods.append("student")
    if options.f_guided_test:
        methods.append("f_test")
    return methods


def mean(values: list[float]) -> float:
    return sum(values) / len(values)


def sample_sd(values: list[float]) -> float:
    if len(values) < 2:
        return 0.0
    center = mean(values)
    return math.sqrt(sum((value - center) ** 2 for value in values) / (len(values) - 1))


class PeptidePool:
    def __init__(self, path: Path):
        self.path = Path(path)
        with self.path.open(newline="", encoding="utf-8-sig") as handle:
            self.rows = list(csv.reader(handle))
        if len(self.rows) < 3:
            raise ValueError("PeptidePOOL CSV must contain headers and data.")

        header_index = self._find_header_index()
        top_header_index = self._find_top_header_index(header_index)
        self.top_header = self.rows[top_header_index]
        self.header = self.rows[header_index]
        self.data_rows = self.rows[header_index + 1 :]
        self.timepoint_starts: dict[float, list[int]] = defaultdict(list)
        self.fulld_starts: list[int] = []
        for index, label in enumerate(self.top_header):
            match = re.fullmatch(r"([0-9.]+)s", label.strip())
            if match:
                self.timepoint_starts[float(match.group(1))].append(index)
            elif label.strip() == "Full-D":
                self.fulld_starts.append(index)

        if not self.timepoint_starts:
            raise ValueError("No timepoint columns were found.")

        self.states: list[str] = []
        self.peptides: list[Peptide] = []
        self.values: dict[
            tuple[str, Peptide, float], list[tuple[float, float | None]]
        ] = defaultdict(list)
        self.fulld_values: dict[tuple[str, Peptide], list[float]] = defaultdict(list)
        self._parse()

    def _find_header_index(self) -> int:
        for index, row in enumerate(self.rows):
            if len(row) >= 5 and row[0] == "State" and row[2] == "Start":
                return index
        raise ValueError("PeptidePOOL header row was not found.")

    def _find_top_header_index(self, header_index: int) -> int:
        for index in range(header_index - 1, -1, -1):
            row = self.rows[index]
            labels = [cell.strip() for cell in row]
            if any(re.fullmatch(r"([0-9.]+)s", label) for label in labels):
                return index
            if "Full-D" in labels:
                return index
        return max(0, header_index - 1)

    def _parse(self) -> None:
        states = set()
        peptides = set()
        for row in self.data_rows:
            if len(row) < 8 or not row[4]:
                continue
            state = row[0]
            peptide = Peptide(row[1], int(row[2]), int(row[3]), row[4])
            states.add(state)
            peptides.add(peptide)

            full_d = [
                float(row[start + 2])
                for start in self.fulld_starts
                if start + 2 < len(row) and row[start + 2] != ""
            ]
            denominator = mean(full_d) if full_d else None
            if full_d:
                self.fulld_values[(state, peptide)].extend(full_d)

            for timepoint, starts in self.timepoint_starts.items():
                observed = [
                    float(row[start + 2])
                    for start in starts
                    if start + 2 < len(row) and row[start + 2] != ""
                ]
                self.values[(state, peptide, timepoint)].extend(
                    (value, denominator) for value in observed
                )

        self.states = sorted(states)
        self.peptides = sorted(peptides)

    @property
    def timepoints(self) -> list[float]:
        return sorted(self.timepoint_starts)

    @property
    def has_fulld(self) -> bool:
        return bool(self.fulld_values)

    def measurements(
        self,
        state: str,
        peptide: Peptide,
        timepoint: float,
        normalization: str,
    ) -> list[float]:
        pairs = self.values.get((state, peptide, timepoint), [])
        if normalization == "fulld_percent":
            return [
                value / denominator * 100.0
                for value, denominator in pairs
                if denominator is not None and denominator > 0
            ]
        if normalization == "theoretical_percent":
            return [value / peptide.theoretical_max_d * 100.0 for value, _ in pairs]
        return [value for value, _ in pairs]

    def summary(
        self,
        state: str,
        peptide: Peptide,
        timepoint: float,
        normalization: str,
    ) -> tuple[float, float, int] | None:
        values = self.measurements(state, peptide, timepoint, normalization)
        if not values:
            return None
        return mean(values), sample_sd(values), len(values)

    def backexchange_summary(
        self,
        state: str,
        peptide: Peptide,
    ) -> tuple[float, float, int] | None:
        full_d = self.fulld_values.get((state, peptide), [])
        if not full_d:
            return None
        theoretical_max_d = peptide.theoretical_max_d
        values = [100.0 - value / theoretical_max_d * 100.0 for value in full_d]
        return mean(values), sample_sd(values), len(values)


def read_fasta(path: Path) -> list[FastaRecord]:
    records: list[FastaRecord] = []
    description: str | None = None
    sequence_parts: list[str] = []

    def add_record() -> None:
        if description is None:
            return
        sequence = "".join(sequence_parts).replace(" ", "").upper()
        sequence = "".join(char for char in sequence if char.isalpha())
        if not sequence:
            raise ValueError(f"FASTA record '{description}' has no sequence.")
        records.append(
            FastaRecord(
                identifier=description.split()[0],
                description=description,
                sequence=sequence,
            )
        )

    with Path(path).open(encoding="utf-8-sig") as handle:
        for raw_line in handle:
            line = raw_line.strip()
            if not line:
                continue
            if line.startswith(">"):
                add_record()
                description = line[1:].strip()
                if not description:
                    raise ValueError("FASTA header must contain an identifier.")
                sequence_parts = []
            else:
                if description is None:
                    raise ValueError("FASTA sequence was found before the first header.")
                sequence_parts.append(line)
    add_record()
    if not records:
        raise ValueError("No FASTA records were found.")
    return records


def _match_fasta_records(
    pool: PeptidePool,
    records: list[FastaRecord],
) -> dict[str, FastaRecord]:
    proteins = sorted({peptide.protein for peptide in pool.peptides})
    if len(records) == 1 and len(proteins) == 1:
        return {proteins[0]: records[0]}

    mapping: dict[str, FastaRecord] = {}
    for protein in proteins:
        exact = [
            record
            for record in records
            if protein in {record.identifier, record.description}
        ]
        if not exact:
            exact = [
                record
                for record in records
                if protein in re.split(r"[|\s]+", record.description)
            ]
        if len(exact) != 1:
            raise ValueError(
                f"Could not uniquely match PeptidePOOL protein '{protein}' "
                "to a FASTA record. Use matching Protein and FASTA IDs."
            )
        mapping[protein] = exact[0]
    return mapping


def sequence_coverage_statistics(
    pool: PeptidePool,
    records: list[FastaRecord],
) -> tuple[list[CoverageStatistics], dict[str, FastaRecord]]:
    mapping = _match_fasta_records(pool, records)
    statistics: list[CoverageStatistics] = []
    for protein, record in mapping.items():
        peptides = sorted(
            {peptide for peptide in pool.peptides if peptide.protein == protein},
            key=lambda peptide: (peptide.start, peptide.end, peptide.sequence),
        )
        sequence_length = len(record.sequence)
        valid_intervals = [
            (max(1, peptide.start), min(sequence_length, peptide.end))
            for peptide in peptides
            if peptide.end >= 1 and peptide.start <= sequence_length
        ]
        valid_intervals = [
            (start, end) for start, end in valid_intervals if start <= end
        ]
        coverage_depth = np.zeros(sequence_length, dtype=int)
        peptide_lengths = []
        for start, end in valid_intervals:
            coverage_depth[start - 1 : end] += 1
            peptide_lengths.append(end - start + 1)
        covered = int(np.count_nonzero(coverage_depth))
        statistics.append(
            CoverageStatistics(
                protein=protein,
                fasta_id=record.identifier,
                sequence_length=sequence_length,
                peptide_number=len(valid_intervals),
                sequence_coverage_percent=covered / sequence_length * 100.0,
                redundancy=(
                    float(np.sum(coverage_depth)) / sequence_length
                    if sequence_length
                    else 0.0
                ),
                average_peptide_length=(
                    mean(peptide_lengths) if peptide_lengths else 0.0
                ),
            )
        )
    return statistics, mapping


def export_sequence_coverage_csv(
    statistics: list[CoverageStatistics],
    output_path: Path,
) -> int:
    with Path(output_path).open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(
            [
                "Protein",
                "FASTA ID",
                "Sequence length",
                "Peptide number",
                "Sequence coverage (%)",
                "Redundancy",
                "Average peptide length",
            ]
        )
        for item in statistics:
            writer.writerow(
                [
                    item.protein,
                    item.fasta_id,
                    item.sequence_length,
                    item.peptide_number,
                    f"{item.sequence_coverage_percent:.4f}",
                    f"{item.redundancy:.4f}",
                    f"{item.average_peptide_length:.4f}",
                ]
            )
    return len(statistics)


def _unit(normalization: str) -> str:
    return "#D" if normalization == "raw" else "%"


def _ylabel(normalization: str) -> str:
    if normalization == "fulld_percent":
        return "Deuterium uptake (% Full-D)"
    if normalization == "theoretical_percent":
        return "Deuterium uptake (% theoretical MaxD)"
    return "Deuterium uptake (#D)"


def _normalization_label(normalization: str) -> str:
    if normalization == "fulld_percent":
        return "% Full-D observed"
    if normalization == "theoretical_percent":
        return "% theoretical MaxD"
    return "Raw #D (no Full-D correction)"


def heatmap_peptide_label(peptide: Peptide, label_format: str) -> str:
    if label_format == "range_sequence":
        return f"{peptide.start}_{peptide.end} {peptide.sequence}"
    if label_format == "terminal":
        sequence = peptide.sequence.upper()
        first = next((char for char in sequence if "A" <= char <= "Z"), "?")
        last = next(
            (char for char in reversed(sequence) if "A" <= char <= "Z"),
            "?",
        )
        return f"{peptide.start}{first}_{peptide.end}{last}"
    return f"{peptide.start}_{peptide.end}"


class DeadZoneNorm(Normalize):
    def __init__(self, limit: float, threshold: float):
        super().__init__(vmin=-limit, vmax=limit, clip=True)
        self.limit = limit
        self.threshold = min(max(0.0, threshold), limit * 0.999)

    def __call__(self, value, clip=None):
        values, is_scalar = self.process_value(value)
        clipped = np.clip(values.data, -self.limit, self.limit)
        result = np.interp(
            clipped,
            [-self.limit, -self.threshold, self.threshold, self.limit],
            [0.0, 0.45, 0.55, 1.0],
        )
        masked = np.ma.array(result, mask=values.mask, copy=False)
        return masked[0] if is_scalar else masked

    def inverse(self, value):
        values = np.asarray(value)
        return np.interp(
            values,
            [0.0, 0.45, 0.55, 1.0],
            [-self.limit, -self.threshold, self.threshold, self.limit],
        )


def heatmap_deadzone_cmap(cmap_name: str):
    source = plt.get_cmap(cmap_name)
    return LinearSegmentedColormap.from_list(
        f"{cmap_name}_white_deadzone",
        [
            (0.0, source(0.0)),
            (0.45, (1.0, 1.0, 1.0, 1.0)),
            (0.55, (1.0, 1.0, 1.0, 1.0)),
            (1.0, source(1.0)),
        ],
    )


def _apply_rc(options: PlotOptions) -> None:
    plt.rcParams.update(
        {
            "font.family": options.font_family,
            "font.size": options.tick_size,
            "axes.labelsize": options.axis_label_size,
            "axes.titlesize": options.title_size,
            "xtick.labelsize": options.tick_size,
            "ytick.labelsize": options.tick_size,
            "legend.fontsize": options.legend_size,
            "savefig.dpi": options.dpi,
        }
    )


def _decorate_axes(
    ax,
    options: PlotOptions,
    title: str,
    x_label: str,
    y_label: str,
    legend: bool = False,
) -> None:
    if options.show_title:
        ax.set_title(title)
    if options.show_x_label:
        ax.set_xlabel(x_label)
    if options.show_y_label:
        ax.set_ylabel(y_label)
    if options.show_grid:
        ax.grid(True, color="#dddddd", linewidth=0.7)
    ax.spines[["top", "right"]].set_visible(False)
    if legend and options.show_legend:
        ax.legend(frameon=False)


def _coverage_block_lanes(
    peptides: list[Peptide],
    block_start: int,
    block_end: int,
) -> list[tuple[Peptide, int, int, int]]:
    segments = []
    for peptide in peptides:
        start = max(block_start, peptide.start)
        end = min(block_end, peptide.end)
        if start <= end:
            segments.append((peptide, start, end))
    segments.sort(key=lambda item: (item[1], item[2], item[0].sequence))

    lane_ends: list[int] = []
    placed = []
    for peptide, start, end in segments:
        lane = next(
            (
                index
                for index, previous_end in enumerate(lane_ends)
                if start > previous_end
            ),
            len(lane_ends),
        )
        if lane == len(lane_ends):
            lane_ends.append(end)
        else:
            lane_ends[lane] = end
        placed.append((peptide, start, end, lane))
    return placed


def _coverage_residue_heatmap(
    pool: PeptidePool,
    protein: str,
    sequence_length: int,
    state: str,
    normalization: str,
) -> np.ndarray:
    matrix = np.full((len(pool.timepoints), sequence_length), np.nan)
    peptides = [
        peptide for peptide in pool.peptides if peptide.protein == protein
    ]
    for timepoint_index, timepoint in enumerate(pool.timepoints):
        residue_values: list[list[float]] = [
            [] for _ in range(sequence_length)
        ]
        for peptide in peptides:
            result = pool.summary(state, peptide, timepoint, normalization)
            if result is None:
                continue
            start = max(1, peptide.start)
            end = min(sequence_length, peptide.end)
            for residue_index in range(start - 1, end):
                residue_values[residue_index].append(result[0])
        for residue_index, values in enumerate(residue_values):
            if values:
                matrix[timepoint_index, residue_index] = mean(values)
    return matrix


def apparent_residue_difference_matrices(
    pool: PeptidePool,
    state_a: str,
    state_b: str,
    normalization: str,
) -> dict[str, np.ndarray]:
    proteins = sorted({peptide.protein for peptide in pool.peptides})
    matrices: dict[str, np.ndarray] = {}
    for protein in proteins:
        peptides = [
            peptide for peptide in pool.peptides if peptide.protein == protein
        ]
        sequence_length = max((peptide.end for peptide in peptides), default=0)
        if sequence_length <= 0:
            continue
        matrix = np.full((len(pool.timepoints), sequence_length), np.nan)
        for timepoint_index, timepoint in enumerate(pool.timepoints):
            residue_values: list[list[float]] = [
                [] for _ in range(sequence_length)
            ]
            for peptide in peptides:
                result_a = pool.summary(
                    state_a, peptide, timepoint, normalization
                )
                result_b = pool.summary(
                    state_b, peptide, timepoint, normalization
                )
                if result_a is None or result_b is None:
                    continue
                difference = result_b[0] - result_a[0]
                start = max(1, peptide.start)
                end = min(sequence_length, peptide.end)
                for residue_index in range(start - 1, end):
                    residue_values[residue_index].append(difference)
            for residue_index, values in enumerate(residue_values):
                if values:
                    matrix[timepoint_index, residue_index] = mean(values)
        if np.isfinite(matrix).any():
            matrices[protein] = matrix
    return matrices


def export_sequence_coverage_pdf(
    pool: PeptidePool,
    records: list[FastaRecord],
    output_path: Path,
    options: PlotOptions,
    heatmap_state: str | None = None,
    heatmap_normalization: str = "raw",
) -> tuple[int, list[CoverageStatistics]]:
    _apply_rc(options)
    statistics, mapping = sequence_coverage_statistics(pool, records)
    pages = 0
    with PdfPages(output_path) as pdf:
        fig, ax = plt.subplots(
            figsize=(options.figure_width, options.figure_height),
            constrained_layout=True,
        )
        ax.axis("off")
        columns = [
            "Protein",
            "Peptides",
            "Coverage (%)",
            "Redundancy",
            "Average length",
        ]
        rows = [
            [
                item.protein,
                str(item.peptide_number),
                f"{item.sequence_coverage_percent:.2f}",
                f"{item.redundancy:.2f}",
                f"{item.average_peptide_length:.2f}",
            ]
            for item in statistics
        ]
        table = ax.table(
            cellText=rows,
            colLabels=columns,
            cellLoc="center",
            colLoc="center",
            loc="center",
        )
        table.auto_set_font_size(False)
        table.set_fontsize(options.tick_size)
        table.scale(1.0, 1.45)
        if options.show_title:
            ax.set_title("Sequence coverage summary", pad=12)
        pdf.savefig(fig, dpi=options.dpi)
        plt.close(fig)
        pages += 1

        for item in statistics:
            record = mapping[item.protein]
            peptides = sorted(
                {
                    peptide
                    for peptide in pool.peptides
                    if peptide.protein == item.protein
                    and peptide.end >= 1
                    and peptide.start <= item.sequence_length
                },
                key=lambda peptide: (
                    peptide.start,
                    peptide.end,
                    peptide.sequence,
                ),
            )
            block_size = options.coverage_residues_per_row
            blocks = [
                (start, min(item.sequence_length, start + block_size - 1))
                for start in range(1, item.sequence_length + 1, block_size)
            ]
            heatmap = None
            if options.coverage_show_heatmap and heatmap_state:
                heatmap = _coverage_residue_heatmap(
                    pool,
                    item.protein,
                    item.sequence_length,
                    heatmap_state,
                    heatmap_normalization,
                )
            finite_heatmap = (
                heatmap[np.isfinite(heatmap)]
                if heatmap is not None
                else np.array([])
            )
            if heatmap_normalization.endswith("percent"):
                heatmap_min, heatmap_max = 0.0, 100.0
            elif finite_heatmap.size:
                heatmap_min = min(0.0, float(np.min(finite_heatmap)))
                heatmap_max = float(np.max(finite_heatmap))
                if heatmap_max <= heatmap_min:
                    heatmap_max = heatmap_min + 1.0
            else:
                heatmap_min, heatmap_max = 0.0, 1.0
            cmap = plt.get_cmap(options.coverage_heatmap_cmap).copy()
            cmap.set_bad("white")

            blocks_per_page = options.coverage_blocks_per_page
            total_pages = math.ceil(len(blocks) / blocks_per_page)
            for page_offset in range(0, len(blocks), blocks_per_page):
                page_blocks = blocks[page_offset : page_offset + blocks_per_page]
                placed_blocks = [
                    _coverage_block_lanes(peptides, start, end)
                    for start, end in page_blocks
                ]
                height_ratios = []
                for placed in placed_blocks:
                    lane_count = max(
                        (lane for _, _, _, lane in placed), default=-1
                    ) + 1
                    heatmap_rows = (
                        len(pool.timepoints) if heatmap is not None else 0
                    )
                    height_ratios.append(
                        max(2.0, 1.0 + lane_count * 0.13 + heatmap_rows * 0.22)
                    )
                figure_height = max(
                    options.figure_height,
                    min(20.0, sum(height_ratios) + 0.8),
                )
                fig, axes = plt.subplots(
                    len(page_blocks),
                    1,
                    figsize=(options.figure_width, figure_height),
                    gridspec_kw={"height_ratios": height_ratios},
                    constrained_layout=True,
                    squeeze=False,
                )
                axes = axes[:, 0]
                image = None
                for ax, (block_start, block_end), placed in zip(
                    axes, page_blocks, placed_blocks
                ):
                    lane_count = max(
                        (lane for _, _, _, lane in placed), default=-1
                    ) + 1
                    for peptide, start, end, lane in placed:
                        y = 1 + lane
                        ax.plot(
                            [start - 0.45, end + 0.45],
                            [y, y],
                            color=options.coverage_peptide_color,
                            linewidth=2.0,
                            solid_capstyle="butt",
                            zorder=3,
                        )
                        ax.scatter(
                            [start, end],
                            [y, y],
                            color=options.coverage_residue_color,
                            s=4,
                            zorder=4,
                        )
                    if options.coverage_show_sequence:
                        for position in range(block_start, block_end + 1):
                            ax.text(
                                position,
                                0,
                                record.sequence[position - 1],
                                ha="center",
                                va="center",
                                fontsize=max(4, options.tick_size - 2),
                                family="monospace",
                                zorder=5,
                            )

                    heatmap_y_start = 1 + lane_count + 0.6
                    if heatmap is not None:
                        block_values = heatmap[
                            :, block_start - 1 : block_end
                        ]
                        image = ax.imshow(
                            block_values,
                            aspect="auto",
                            interpolation="nearest",
                            cmap=cmap,
                            vmin=heatmap_min,
                            vmax=heatmap_max,
                            extent=(
                                block_start - 0.5,
                                block_end + 0.5,
                                heatmap_y_start + len(pool.timepoints),
                                heatmap_y_start,
                            ),
                            zorder=1,
                        )
                        for index, timepoint in enumerate(pool.timepoints):
                            ax.text(
                                block_start - 1.0,
                                heatmap_y_start + index + 0.5,
                                f"{timepoint:g}s",
                                ha="right",
                                va="center",
                                fontsize=max(5, options.tick_size - 1),
                            )

                    tick_start = int(math.ceil(block_start / 5) * 5)
                    ticks = list(range(tick_start, block_end + 1, 5))
                    if block_start not in ticks:
                        ticks.insert(0, block_start)
                    ax.set_xticks(ticks)
                    ax.xaxis.tick_top()
                    ax.tick_params(axis="x", length=0, pad=2)
                    ax.set_xlim(block_start - 0.5, block_end + 0.5)
                    y_max = (
                        heatmap_y_start + len(pool.timepoints)
                        if heatmap is not None
                        else 1 + lane_count
                    )
                    ax.set_ylim(y_max + 0.2, -0.8)
                    ax.set_yticks([])
                    ax.grid(False)
                    ax.spines[["left", "right", "bottom", "top"]].set_visible(
                        False
                    )
                    ax.text(
                        block_start - 1.0,
                        0,
                        str(block_start),
                        ha="right",
                        va="center",
                        fontsize=max(5, options.tick_size - 1),
                    )

                page_number = page_offset // blocks_per_page + 1
                if options.show_title:
                    fig.suptitle(
                        f"{item.protein} sequence coverage "
                        f"({page_number}/{total_pages})"
                    )
                if image is not None:
                    colorbar = fig.colorbar(
                        image, ax=list(axes), fraction=0.018, pad=0.015
                    )
                    colorbar.set_label(_ylabel(heatmap_normalization))
                pdf.savefig(fig, dpi=options.dpi)
                plt.close(fig)
                pages += 1
    return pages, statistics


def export_uptake_pdf(
    pool: PeptidePool,
    states: list[str],
    normalization: str,
    output_path: Path,
    options: PlotOptions,
    statistical_options: StatisticalOptions | None = None,
    test_method: str = "None",
    test_alpha: float = 0.01,
) -> int:
    _apply_rc(options)
    statistical_options = statistical_options or StatisticalOptions()
    count = 0
    colors = [options.uptake_color_a, options.uptake_color_b]
    markers = [options.uptake_marker_a, options.uptake_marker_b]
    with PdfPages(output_path) as pdf:
        for peptide in pool.peptides:
            available = any(
                pool.summary(state, peptide, timepoint, normalization)
                for state in states
                for timepoint in pool.timepoints
            )
            if not available:
                continue
            fig, ax = plt.subplots(
                figsize=(options.figure_width, options.figure_height),
                constrained_layout=True,
            )
            error_minima = []
            error_maxima = []
            for index, state in enumerate(states):
                xs, ys, errors = [], [], []
                for timepoint in pool.timepoints:
                    result = pool.summary(state, peptide, timepoint, normalization)
                    if result is None:
                        continue
                    center, sd, _ = result
                    xs.append(timepoint)
                    ys.append(center)
                    errors.append(sd)
                    error_minima.append(center - sd)
                    error_maxima.append(center + sd)
                if xs:
                    plot_kwargs = {
                        "label": state,
                        "color": colors[index % len(colors)],
                        "marker": markers[index % len(markers)],
                        "linewidth": options.uptake_line_width,
                    }
                    if options.uptake_show_errorbars:
                        ax.errorbar(xs, ys, yerr=errors, capsize=3, **plot_kwargs)
                    else:
                        ax.plot(xs, ys, **plot_kwargs)

            significant_points = []
            if len(states) >= 2 and test_method != "None":
                for timepoint in pool.timepoints:
                    values_a = pool.measurements(
                        states[0], peptide, timepoint, normalization
                    )
                    values_b = pool.measurements(
                        states[1], peptide, timepoint, normalization
                    )
                    result = _selected_t_test_result(
                        values_a,
                        values_b,
                        test_method,
                        test_alpha,
                        statistical_options.f_alpha,
                    )
                    if result is None or not bool(result["significant"]):
                        continue
                    summaries = [
                        pool.summary(state, peptide, timepoint, normalization)
                        for state in states[:2]
                    ]
                    upper = max(
                        summary[0] + summary[1]
                        for summary in summaries
                        if summary is not None
                    )
                    significant_points.append((timepoint, upper))

            if options.uptake_log_x:
                ax.set_xscale("log")
            ax.set_xticks(pool.timepoints)
            ax.set_xticklabels([f"{value:g}" for value in pool.timepoints])

            if (
                options.uptake_y_axis_mode == "minimum_range"
                and error_minima
                and error_maxima
            ):
                error_min = min(error_minima)
                error_max = max(error_maxima)
                lower = error_min - (
                    abs(error_min) * options.uptake_lower_padding_percent / 100.0
                )
                minimum_range = (
                    options.uptake_raw_minimum_range
                    if normalization == "raw"
                    else options.uptake_percent_minimum_range
                )
                if error_max - lower >= minimum_range:
                    upper_padding = (
                        abs(error_max)
                        * options.uptake_upper_padding_percent
                        / 100.0
                    )
                    upper = error_max + max(
                        upper_padding,
                        minimum_range
                        * options.uptake_upper_padding_percent
                        / 100.0,
                    )
                else:
                    upper = error_max + minimum_range
                if significant_points:
                    upper += max((upper - lower) * 0.08, minimum_range * 0.08)
                ax.set_ylim(lower, upper)
            elif significant_points:
                lower, upper = ax.get_ylim()
                ax.set_ylim(lower, upper + (upper - lower) * 0.10)

            if significant_points:
                lower, upper = ax.get_ylim()
                star_offset = (upper - lower) * 0.025
                for timepoint, point_upper in significant_points:
                    ax.text(
                        timepoint,
                        point_upper + star_offset,
                        "*",
                        ha="center",
                        va="bottom",
                        fontsize=options.title_size,
                        fontweight="bold",
                        clip_on=False,
                        zorder=6,
                    )
            _decorate_axes(
                ax,
                options,
                peptide.label,
                "Labeling time (sec)",
                _ylabel(normalization),
                legend=True,
            )
            pdf.savefig(fig, dpi=options.dpi)
            plt.close(fig)
            count += 1
    return count


def difference_matrices(
    pool: PeptidePool,
    state_a: str,
    state_b: str,
    normalization: str,
) -> tuple[list[Peptide], np.ndarray, np.ndarray]:
    peptides = []
    differences = []
    propagated_sds = []
    for peptide in pool.peptides:
        peptide_diff = []
        peptide_sd = []
        has_value = False
        for timepoint in pool.timepoints:
            a = pool.summary(state_a, peptide, timepoint, normalization)
            b = pool.summary(state_b, peptide, timepoint, normalization)
            if a is None or b is None:
                peptide_diff.append(np.nan)
                peptide_sd.append(np.nan)
            else:
                peptide_diff.append(b[0] - a[0])
                peptide_sd.append(math.sqrt(a[1] ** 2 + b[1] ** 2))
                has_value = True
        if has_value:
            peptides.append(peptide)
            differences.append(peptide_diff)
            propagated_sds.append(peptide_sd)
    return (
        peptides,
        np.asarray(differences, dtype=float),
        np.asarray(propagated_sds, dtype=float),
    )


def _woods_color(value: float, options: PlotOptions) -> str:
    threshold = options.significance_threshold
    if threshold > 0 and abs(value) < threshold:
        return options.woods_nonsignificant_color
    return options.woods_positive_color if value >= 0 else options.woods_negative_color


def _draw_woods_page(
    pdf: PdfPages,
    peptides: list[Peptide],
    values: np.ndarray,
    errors: np.ndarray,
    title: str,
    y_label: str,
    options: PlotOptions,
    common_limit: float,
    page_threshold: float,
) -> None:
    fig, ax = plt.subplots(
        figsize=(options.figure_width, options.figure_height),
        constrained_layout=True,
    )
    for peptide, value, error in zip(peptides, values, errors):
        if not np.isfinite(value):
            continue
        if page_threshold > 0 and abs(value) < page_threshold:
            color = options.woods_nonsignificant_color
        else:
            color = (
                options.woods_positive_color
                if value >= 0
                else options.woods_negative_color
            )
        midpoint = (peptide.start + peptide.end) / 2
        ax.plot(
            [peptide.start, peptide.end],
            [value, value],
            color=color,
            linewidth=options.woods_line_width,
            alpha=0.8,
        )
        if options.woods_show_errorbars and np.isfinite(error):
            ax.errorbar(
                midpoint,
                value,
                yerr=error,
                fmt="o",
                color=color,
                ecolor=options.woods_error_color,
                markersize=3,
                elinewidth=0.8,
                capsize=2,
            )
    ax.axhline(0, color="#444444", linewidth=1, linestyle="--")
    if page_threshold > 0:
        ax.axhline(
            page_threshold,
            color="#777777",
            linewidth=0.8,
            linestyle=":",
        )
        ax.axhline(
            -page_threshold,
            color="#777777",
            linewidth=0.8,
            linestyle=":",
        )
        ax.axhspan(
            -page_threshold,
            page_threshold,
            color=options.woods_nonsignificant_color,
            alpha=0.08,
        )
    limit = options.woods_y_limit if options.woods_y_limit > 0 else common_limit
    if page_threshold > 0:
        limit = max(limit, page_threshold * 1.1)
    ax.set_ylim(-limit, limit)
    _decorate_axes(ax, options, title, "Residue position", y_label)
    pdf.savefig(fig, dpi=options.dpi)
    plt.close(fig)


def export_woods_pdf(
    pool: PeptidePool,
    state_a: str,
    state_b: str,
    normalization: str,
    output_path: Path,
    options: PlotOptions,
) -> int:
    _apply_rc(options)
    peptides, matrix, sd_matrix = difference_matrices(
        pool, state_a, state_b, normalization
    )
    if not peptides:
        raise ValueError("No matched peptides were found for the selected States.")

    cumulative_values = np.nansum(matrix, axis=1)
    cumulative_errors = np.sqrt(np.nansum(np.square(sd_matrix), axis=1))
    regular_extent = np.abs(matrix) + sd_matrix
    regular_finite = regular_extent[np.isfinite(regular_extent)]
    cumulative_extent = np.abs(cumulative_values) + cumulative_errors
    cumulative_finite = cumulative_extent[np.isfinite(cumulative_extent)]
    if options.significance_sum_threshold > 0:
        cumulative_threshold = options.significance_sum_threshold
    elif options.woods_sum_threshold_mode == "linear":
        cumulative_threshold = (
            options.significance_threshold * len(pool.timepoints)
        )
    else:
        cumulative_threshold = (
            options.significance_threshold * math.sqrt(len(pool.timepoints))
        )
    regular_limit = max(
        float(np.max(regular_finite)) * 1.12
        if regular_finite.size
        else 1.0,
        options.significance_threshold * 1.2,
        0.1,
    )
    cumulative_limit = max(
        float(np.max(cumulative_finite)) * 1.12
        if cumulative_finite.size
        else 1.0,
        cumulative_threshold * 1.2,
        0.1,
    )
    y_label = f"{state_b} - {state_a} ({_unit(normalization)})"
    with PdfPages(output_path) as pdf:
        for column, timepoint in enumerate(pool.timepoints):
            _draw_woods_page(
                pdf,
                peptides,
                matrix[:, column],
                sd_matrix[:, column],
                f"WOODs plot | {timepoint:g} sec",
                y_label,
                options,
                regular_limit,
                options.significance_threshold,
            )
        _draw_woods_page(
            pdf,
            peptides,
            cumulative_values,
            cumulative_errors,
            "WOODs plot | Sum of all timepoints",
            f"Σ({state_b} - {state_a}) ({_unit(normalization)})",
            options,
            cumulative_limit,
            cumulative_threshold,
        )
    return len(pool.timepoints) + 1


def export_heatmap_pdf(
    pool: PeptidePool,
    state_a: str,
    state_b: str,
    normalization: str,
    output_path: Path,
    options: PlotOptions,
) -> int:
    _apply_rc(options)
    if options.heatmap_display_level == "residue":
        matrices = apparent_residue_difference_matrices(
            pool, state_a, state_b, normalization
        )
        if not matrices:
            raise ValueError(
                "No matched residue-projected values were found for the selected States."
            )
        all_finite = np.concatenate(
            [
                np.abs(matrix[np.isfinite(matrix)])
                for matrix in matrices.values()
                if np.isfinite(matrix).any()
            ]
        )
        limit = (
            options.heatmap_limit
            if options.heatmap_limit > 0
            else max(float(all_finite.max()) if all_finite.size else 1.0, 0.1)
        )
        threshold = max(0.0, options.heatmap_white_threshold)
        if threshold >= limit:
            limit = threshold * 1.05 if threshold > 0 else limit
        if threshold > 0:
            norm = DeadZoneNorm(limit=limit, threshold=threshold)
            cmap = heatmap_deadzone_cmap(options.heatmap_cmap)
        else:
            norm = TwoSlopeNorm(vmin=-limit, vcenter=0, vmax=limit)
            cmap = plt.get_cmap(options.heatmap_cmap).copy()
        cmap.set_bad("white")
        with PdfPages(output_path) as pdf:
            for protein, matrix in matrices.items():
                fig, ax = plt.subplots(
                    figsize=(options.figure_width, options.figure_height),
                    constrained_layout=True,
                )
                image = ax.imshow(
                    np.ma.masked_invalid(matrix),
                    aspect="auto",
                    interpolation="nearest",
                    cmap=cmap,
                    norm=norm,
                    extent=(0.5, matrix.shape[1] + 0.5, len(pool.timepoints), 0),
                )
                ax.set_yticks(np.arange(len(pool.timepoints)) + 0.5)
                ax.set_yticklabels(
                    [f"{value:g}s" for value in pool.timepoints]
                )
                if options.show_x_label:
                    ax.set_xlabel("Residue position")
                if options.show_y_label:
                    ax.set_ylabel("Labeling time")
                if options.show_title:
                    ax.set_title(
                        f"Apparent residue-level heat map | {protein} | "
                        f"{state_b} - {state_a}"
                    )
                colorbar = fig.colorbar(image, ax=ax, shrink=0.8)
                colorbar.set_label(f"Projected Δ uptake ({_unit(normalization)})")
                pdf.savefig(fig, dpi=options.dpi)
                plt.close(fig)
        return sum(matrix.shape[1] for matrix in matrices.values())

    peptides, matrix, _ = difference_matrices(pool, state_a, state_b, normalization)
    if not peptides:
        raise ValueError("No matched peptides were found for the selected States.")

    finite = np.abs(matrix[np.isfinite(matrix)])
    limit = (
        options.heatmap_limit
        if options.heatmap_limit > 0
        else max(float(finite.max()) if finite.size else 1.0, 0.1)
    )
    threshold = max(0.0, options.heatmap_white_threshold)
    if threshold >= limit:
        limit = threshold * 1.05 if threshold > 0 else limit
    page_size = max(5, options.heatmap_rows_per_page)
    if threshold > 0:
        norm = DeadZoneNorm(limit=limit, threshold=threshold)
        cmap = heatmap_deadzone_cmap(options.heatmap_cmap)
    else:
        norm = TwoSlopeNorm(vmin=-limit, vcenter=0, vmax=limit)
        cmap = plt.get_cmap(options.heatmap_cmap)
    with PdfPages(output_path) as pdf:
        for page_start in range(0, len(peptides), page_size):
            page_end = min(page_start + page_size, len(peptides))
            page_peptides = peptides[page_start:page_end]
            page_matrix = matrix[page_start:page_end]
            height = max(
                options.figure_height,
                len(page_peptides) * 0.25,
            )
            fig, ax = plt.subplots(
                figsize=(options.figure_width, height),
                constrained_layout=True,
            )
            image = ax.imshow(
                np.ma.masked_invalid(page_matrix),
                aspect="auto",
                interpolation="nearest",
                cmap=cmap,
                norm=norm,
            )
            ax.set_xticks(range(len(pool.timepoints)))
            ax.set_xticklabels([f"{value:g}s" for value in pool.timepoints])
            ax.set_yticks(range(len(page_peptides)))
            ax.set_yticklabels(
                [
                    heatmap_peptide_label(
                        peptide, options.heatmap_y_label_format
                    )
                    for peptide in page_peptides
                ]
            )
            if options.show_x_label:
                ax.set_xlabel("Labeling time")
            if options.show_y_label:
                ax.set_ylabel("Peptide")
            if options.show_title:
                ax.set_title(
                    f"Peptide heat map | {state_b} - {state_a} | "
                    f"{page_start + 1}-{page_end} / {len(peptides)}"
                )
            colorbar = fig.colorbar(image, ax=ax, shrink=0.7)
            colorbar.set_label(f"Δ uptake ({_unit(normalization)})")
            pdf.savefig(fig, dpi=options.dpi)
            plt.close(fig)
    return len(peptides)


def export_backexchange_pdf(
    pool: PeptidePool,
    states: list[str],
    output_path: Path,
    options: PlotOptions,
) -> int:
    _apply_rc(options)
    pages = 0
    with PdfPages(output_path) as pdf:
        for state in states:
            records = []
            for peptide in pool.peptides:
                result = pool.backexchange_summary(state, peptide)
                if result is None:
                    continue
                center, sd, count = result
                records.append((peptide, center, sd, count))
            if not records:
                continue

            records.sort(
                key=lambda item: (
                    item[1],
                    item[0].protein,
                    item[0].start,
                    item[0].end,
                )
            )
            x = np.arange(1, len(records) + 1)
            values = np.asarray([record[1] for record in records], dtype=float)
            errors = np.asarray([record[2] for record in records], dtype=float)

            fig, (ax_rank, ax_hist) = plt.subplots(
                2,
                1,
                figsize=(options.figure_width, options.figure_height),
                gridspec_kw={"height_ratios": [2.2, 1.0]},
                constrained_layout=True,
            )
            if options.backexchange_show_errorbars:
                ax_rank.errorbar(
                    x,
                    values,
                    yerr=errors,
                    fmt="o",
                    markersize=3,
                    linewidth=0,
                    elinewidth=0.7,
                    capsize=1.5,
                    color=options.backexchange_color,
                    ecolor=options.backexchange_color,
                    alpha=0.8,
                )
            else:
                ax_rank.plot(
                    x,
                    values,
                    linestyle="none",
                    marker="o",
                    markersize=3,
                    color=options.backexchange_color,
                    alpha=0.8,
                )
            if options.show_title:
                ax_rank.set_title(
                    f"Peptide-level Back Exchange | {state}"
                )
            if options.show_x_label:
                ax_rank.set_xlabel(
                    "Peptide number (sorted by back exchange)"
                )
            if options.show_y_label:
                ax_rank.set_ylabel("Back exchange (%)")
            if options.show_grid:
                ax_rank.grid(True, axis="y", color="#dddddd", linewidth=0.7)
            ax_rank.spines[["top", "right"]].set_visible(False)

            bin_width = max(0.1, options.backexchange_bin_width)
            lower = math.floor(float(np.nanmin(values)) / bin_width) * bin_width
            upper = math.ceil(float(np.nanmax(values)) / bin_width) * bin_width
            if upper <= lower:
                upper = lower + bin_width
            bins = np.arange(lower, upper + bin_width * 1.01, bin_width)
            ax_hist.hist(
                values,
                bins=bins,
                color=options.backexchange_hist_color,
                edgecolor="white",
                linewidth=0.7,
            )
            if options.show_title:
                ax_hist.set_title(
                    f"Distribution | bin width {bin_width:g}%"
                )
            if options.show_x_label:
                ax_hist.set_xlabel("Back exchange (%)")
            if options.show_y_label:
                ax_hist.set_ylabel("Peptides")
            if options.show_grid:
                ax_hist.grid(True, axis="y", color="#dddddd", linewidth=0.7)
            ax_hist.spines[["top", "right"]].set_visible(False)

            pdf.savefig(fig, dpi=options.dpi)
            plt.close(fig)
            pages += 1
    if pages == 0:
        raise ValueError("No Full-D values were found for the selected States.")
    return pages


def export_backexchange_csv(
    pool: PeptidePool,
    states: list[str],
    output_path: Path,
) -> int:
    rows = []
    for state in states:
        state_records = []
        for peptide in pool.peptides:
            result = pool.backexchange_summary(state, peptide)
            if result is None:
                continue
            center, sd, count = result
            state_records.append((peptide, center, sd, count))
        state_records.sort(key=lambda item: item[1])
        for rank, (peptide, center, sd, count) in enumerate(
            state_records, start=1
        ):
            rows.append(
                [
                    state,
                    rank,
                    peptide.protein,
                    peptide.start,
                    peptide.end,
                    peptide.sequence,
                    peptide.theoretical_max_d,
                    count,
                    f"{center:.5f}",
                    f"{sd:.5f}",
                ]
            )
    with output_path.open("w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(
            [
                "State",
                "BX rank",
                "Protein",
                "Start",
                "End",
                "Sequence",
                "Theoretical MaxD",
                "Full-D N",
                "Back exchange mean (%)",
                "Back exchange SD (%)",
            ]
        )
        writer.writerows(rows)
    return len(rows)


def export_difference_csv(
    pool: PeptidePool,
    state_a: str,
    state_b: str,
    normalization: str,
    output_path: Path,
) -> int:
    peptides, matrix, sd_matrix = difference_matrices(
        pool, state_a, state_b, normalization
    )
    with output_path.open("w", newline="") as handle:
        writer = csv.writer(handle)
        header = ["Protein", "Start", "End", "Sequence", "Theoretical MaxD"]
        for timepoint in pool.timepoints:
            header.extend(
                [
                    f"{timepoint:g}s Δ({state_b}-{state_a})",
                    f"{timepoint:g}s propagated SD",
                ]
            )
        header.extend(["All-timepoint sum", "All-timepoint propagated SD"])
        writer.writerow(header)
        for peptide, values, errors in zip(peptides, matrix, sd_matrix):
            row = [
                peptide.protein,
                peptide.start,
                peptide.end,
                peptide.sequence,
                peptide.theoretical_max_d,
            ]
            for value, error in zip(values, errors):
                row.extend(
                    [
                        "" if not np.isfinite(value) else f"{value:.5f}",
                        "" if not np.isfinite(error) else f"{error:.5f}",
                    ]
                )
            row.extend(
                [
                    f"{np.nansum(values):.5f}",
                    f"{math.sqrt(np.nansum(np.square(errors))):.5f}",
                ]
            )
            writer.writerow(row)
    return len(peptides)


def _rms(values: list[float]) -> float:
    return math.sqrt(sum(value**2 for value in values) / len(values))


def _state_rms_sd(
    pool: PeptidePool,
    state: str,
    normalization: str,
) -> tuple[float, int, int]:
    sds: list[float] = []
    replicate_counts: list[int] = []
    for peptide in pool.peptides:
        for timepoint in pool.timepoints:
            result = pool.summary(state, peptide, timepoint, normalization)
            if result is None or result[2] < 2:
                continue
            sds.append(result[1])
            replicate_counts.append(result[2])
    if not sds:
        raise ValueError(f"RMS SD could not be calculated for {state}.")
    replicate_n = Counter(replicate_counts).most_common(1)[0][0]
    return _rms(sds), len(sds), replicate_n


def _timepoint_state_rms_sd(
    pool: PeptidePool,
    state: str,
    normalization: str,
) -> dict[float, tuple[float, int]]:
    by_timepoint: dict[float, list[float]] = defaultdict(list)
    for peptide in pool.peptides:
        for timepoint in pool.timepoints:
            result = pool.summary(state, peptide, timepoint, normalization)
            if result is None or result[2] < 2:
                continue
            by_timepoint[timepoint].append(result[1])
    return {
        timepoint: (_rms(sds), len(sds))
        for timepoint, sds in by_timepoint.items()
        if sds
    }


def _welch_degrees_of_freedom(
    sd_a: float,
    n_a: int,
    sd_b: float,
    n_b: int,
) -> float:
    term_a = sd_a**2 / n_a
    term_b = sd_b**2 / n_b
    denominator = 0.0
    if n_a > 1:
        denominator += term_a**2 / (n_a - 1)
    if n_b > 1:
        denominator += term_b**2 / (n_b - 1)
    if denominator == 0:
        return math.inf
    return (term_a + term_b) ** 2 / denominator


def _welch_satterthwaite_from_components(
    standard_errors_squared: list[float],
    component_dfs: list[float],
) -> float:
    numerator = sum(standard_errors_squared) ** 2
    denominator = sum(
        (u2**2) / df
        for u2, df in zip(standard_errors_squared, component_dfs)
        if df > 0
    )
    if denominator == 0:
        return math.inf
    return numerator / denominator


def _t_margin(alpha: float, df: float, standard_error: float) -> tuple[float, float]:
    if standard_error == 0:
        return 0.0, 0.0
    critical = float(stats.t.ppf(1 - alpha / 2, df))
    return critical, critical * standard_error


def _confidence_result(
    method: str,
    alpha: float,
    standard_error: float,
    df: float,
    delta: float,
) -> dict[str, float | bool]:
    critical, margin = _t_margin(alpha, df, standard_error)
    if standard_error == 0:
        p_value = 0.0 if delta != 0 else 1.0
    else:
        p_value = float(2 * stats.t.sf(abs(delta / standard_error), df))
    return {
        "method": method,
        "delta": delta,
        "df": df,
        "standard_error": standard_error,
        "critical_value": critical,
        "p_value": p_value,
        "margin": margin,
        "ci_lower": delta - margin,
        "ci_upper": delta + margin,
        "significant": abs(delta) > margin,
    }


def statistical_confidence_limits(
    pool: PeptidePool,
    state_a: str,
    state_b: str,
    normalization: str,
    options: StatisticalOptions,
) -> dict[str, object]:
    rms_a, n_sd_a, auto_n_a = _state_rms_sd(pool, state_a, normalization)
    rms_b, n_sd_b, auto_n_b = _state_rms_sd(pool, state_b, normalization)
    n_a = options.replicate_n_override or auto_n_a
    n_b = options.replicate_n_override or auto_n_b
    if n_a < 2 or n_b < 2:
        raise ValueError("Replicate N must be at least 2.")
    nu_a = n_a - 1
    nu_b = n_b - 1
    method = _selected_statistical_methods(options)[0]
    alpha = options.f_alpha if method == "f_test" else options.t_alpha

    if method == "student":
        df = nu_a + nu_b
        pooled_sd = math.sqrt((nu_a * rms_a**2 + nu_b * rms_b**2) / df)
        single_se = pooled_sd * math.sqrt(1 / n_a + 1 / n_b)
        single_critical, single_limit = _t_margin(options.t_alpha, df, single_se)
        n_timepoints = len(pool.timepoints)
        if options.student_sum_method == "linear_sd":
            sum_se = single_se * n_timepoints
            sum_df = df
            sum_rule = "single-timepoint pooled SE x number of timepoints"
        else:
            sum_sd = math.sqrt(n_timepoints * pooled_sd**2)
            sum_se = sum_sd * math.sqrt(1 / n_a + 1 / n_b)
            sum_df = df
            sum_rule = "SDsum = sqrt(timepoints x pooled SD^2)"
        sum_critical, sum_limit = _t_margin(options.t_alpha, sum_df, sum_se)
        method_label = "Students T-test"
    elif method == "f_test":
        smaller_sd = min(rms_a, rms_b)
        larger_sd = max(rms_a, rms_b)
        f_value = 1.0 if larger_sd == 0 else smaller_sd**2 / larger_sd**2
        f_p = float(stats.f.cdf(f_value, nu_a, nu_b))
        f_critical = float(stats.f.ppf(options.f_alpha, nu_a, nu_b))
        equal_variance = f_value >= f_critical
        return {
            "method": "F-test",
            "rms_sd_a": rms_a,
            "rms_sd_b": rms_b,
            "n_sd_a": n_sd_a,
            "n_sd_b": n_sd_b,
            "n_a": n_a,
            "n_b": n_b,
            "df_a": nu_a,
            "df_b": nu_b,
            "alpha": options.f_alpha,
            "f_value": f_value,
            "f_critical": f_critical,
            "f_p_value": f_p,
            "equal_variance": equal_variance,
            "single_limit": 0.0,
            "sum_limit": 0.0,
            "single_df": "",
            "sum_df": "",
            "single_se": "",
            "sum_se": "",
            "single_critical": "",
            "sum_critical": "",
            "sum_rule": "F-test evaluates variance equality only; no delta CI threshold is applied.",
            "recommendation": (
                "Variance difference was not detected; Student and Welch are both acceptable."
                if equal_variance
                else "Variance difference was detected; Welch T-test is recommended."
            ),
        }
    else:
        u_a_squared = rms_a**2 / n_a
        u_b_squared = rms_b**2 / n_b
        single_se = math.sqrt(u_a_squared + u_b_squared)
        df = _welch_satterthwaite_from_components(
            [u_a_squared, u_b_squared], [nu_a, nu_b]
        )
        single_critical, single_limit = _t_margin(options.t_alpha, df, single_se)

        if options.welch_sum_method == "linear_se":
            n_timepoints = len(pool.timepoints)
            sum_se = single_se * n_timepoints
            sum_df = df
            sum_rule = "single-timepoint Welch SE x number of timepoints"
        elif options.welch_sum_method == "rms_timepoint_se":
            tp_a = _timepoint_state_rms_sd(pool, state_a, normalization)
            tp_b = _timepoint_state_rms_sd(pool, state_b, normalization)
            shared = sorted(set(tp_a) & set(tp_b))
            components: list[float] = []
            dfs: list[float] = []
            for timepoint in shared:
                tp_rms_a = tp_a[timepoint][0]
                tp_rms_b = tp_b[timepoint][0]
                components.extend([tp_rms_a**2 / n_a, tp_rms_b**2 / n_b])
                dfs.extend([nu_a, nu_b])
            sum_se = math.sqrt(sum(components))
            sum_df = _welch_satterthwaite_from_components(components, dfs)
            sum_rule = "SEsum from timepoint RMS SE_diff"
        else:
            n_timepoints = len(pool.timepoints)
            components = []
            dfs = []
            for _ in pool.timepoints:
                components.extend([u_a_squared, u_b_squared])
                dfs.extend([nu_a, nu_b])
            sum_se = math.sqrt(sum(components))
            sum_df = _welch_satterthwaite_from_components(components, dfs)
            sum_rule = "SEsum = sqrt(sum repeated state SE components)"
        sum_critical, sum_limit = _t_margin(options.t_alpha, sum_df, sum_se)
        method_label = "Welch T-test"

    return {
        "method": method_label,
        "rms_sd_a": rms_a,
        "rms_sd_b": rms_b,
        "n_sd_a": n_sd_a,
        "n_sd_b": n_sd_b,
        "n_a": n_a,
        "n_b": n_b,
        "df_a": nu_a,
        "df_b": nu_b,
        "alpha": alpha,
        "single_limit": single_limit,
        "sum_limit": sum_limit,
        "single_df": df,
        "sum_df": sum_df,
        "single_se": single_se,
        "sum_se": sum_se,
        "single_critical": single_critical,
        "sum_critical": sum_critical,
        "sum_rule": sum_rule,
    }


def _t_test_result(
    values_a: list[float],
    values_b: list[float],
    alpha: float,
    equal_variance: bool,
) -> dict[str, float | int | bool]:
    n_a = len(values_a)
    n_b = len(values_b)
    mean_a = mean(values_a)
    mean_b = mean(values_b)
    sd_a = sample_sd(values_a)
    sd_b = sample_sd(values_b)
    delta = mean_b - mean_a

    if equal_variance:
        df = n_a + n_b - 2
        pooled_variance = (
            (n_a - 1) * sd_a**2 + (n_b - 1) * sd_b**2
        ) / df
        standard_error = math.sqrt(pooled_variance * (1 / n_a + 1 / n_b))
    else:
        df = _welch_degrees_of_freedom(sd_a, n_a, sd_b, n_b)
        standard_error = math.sqrt(sd_a**2 / n_a + sd_b**2 / n_b)

    if standard_error == 0:
        p_value = 0.0 if delta != 0 else 1.0
        margin = 0.0
    else:
        statistic = delta / standard_error
        p_value = float(2 * stats.t.sf(abs(statistic), df))
        margin = float(stats.t.ppf(1 - alpha / 2, df) * standard_error)

    return {
        "mean_a": mean_a,
        "sd_a": sd_a,
        "n_a": n_a,
        "mean_b": mean_b,
        "sd_b": sd_b,
        "n_b": n_b,
        "delta": delta,
        "df": df,
        "standard_error": standard_error,
        "p_value": p_value,
        "margin": margin,
        "ci_lower": delta - margin,
        "ci_upper": delta + margin,
        "significant": p_value < alpha,
    }


def _two_sided_f_p_value(sd_a: float, n_a: int, sd_b: float, n_b: int) -> float:
    variance_a = sd_a**2
    variance_b = sd_b**2
    if variance_a == 0 and variance_b == 0:
        return 1.0
    if variance_a == 0 or variance_b == 0:
        return 0.0
    ratio = variance_a / variance_b
    cdf = float(stats.f.cdf(ratio, n_a - 1, n_b - 1))
    return min(1.0, 2 * min(cdf, 1 - cdf))


def _f_test_recommendation(
    values_a: list[float],
    values_b: list[float],
    alpha: float,
) -> dict[str, float | int | str | bool]:
    n_a = len(values_a)
    n_b = len(values_b)
    mean_a = mean(values_a)
    mean_b = mean(values_b)
    sd_a = sample_sd(values_a)
    sd_b = sample_sd(values_b)
    f_p = _two_sided_f_p_value(sd_a, n_a, sd_b, n_b)
    equal_variance = f_p >= alpha
    return {
        "mean_a": mean_a,
        "sd_a": sd_a,
        "n_a": n_a,
        "mean_b": mean_b,
        "sd_b": sd_b,
        "n_b": n_b,
        "delta": mean_b - mean_a,
        "df": "",
        "standard_error": "",
        "p_value": "",
        "margin": 0.0,
        "ci_lower": "",
        "ci_upper": "",
        "significant": False,
        "variance_test_p": f_p,
        "variance_assumption": "equal" if equal_variance else "unequal",
        "recommendation": (
            "Variance difference was not detected; Student and Welch are both acceptable."
            if equal_variance
            else "Variance difference was detected; Welch T-test is recommended."
        ),
    }


def _finite_mean(values: list[float]) -> float:
    return mean(values) if values else math.nan


def _welch_sum_result(
    timepoint_rows: list[dict[str, float | int]],
    alpha: float,
    method: str,
    limits: dict[str, object] | None = None,
) -> dict[str, float | str | bool]:
    deltas = [float(row["delta"]) for row in timepoint_rows]
    sum_delta = sum(deltas)
    if limits is None:
        ses = [float(row["standard_error"]) for row in timepoint_rows]
        dfs = [
            float(row["df"])
            for row in timepoint_rows
            if np.isfinite(float(row["df"]))
        ]
        standard_error = math.sqrt(sum(value**2 for value in ses))
        degrees_of_freedom = sum(dfs) if dfs else math.nan
        critical, margin = _t_margin(alpha, degrees_of_freedom, standard_error)
        rule = "SEsum = sqrt(sum(SE_i^2)); df = sum(df_i)"
    else:
        standard_error = float(limits["sum_se"])
        degrees_of_freedom = float(limits["sum_df"])
        critical = float(limits["sum_critical"])
        margin = float(limits["sum_limit"])
        rule = str(limits["sum_rule"])
    p_value = (
        0.0 if sum_delta != 0 else 1.0
    ) if standard_error == 0 else float(
        2 * stats.t.sf(abs(sum_delta / standard_error), degrees_of_freedom)
    )
    return {
        "method": "Welch T-test sum CI",
        "sum_delta": sum_delta,
        "df": degrees_of_freedom,
        "standard_error": standard_error,
        "critical_value": critical,
        "p_value": p_value,
        "margin": margin,
        "ci_lower": sum_delta - margin,
        "ci_upper": sum_delta + margin,
        "significant": p_value < alpha,
        "sum_rule": rule,
    }


def _student_sum_result(
    timepoint_rows: list[dict[str, float | int]],
    alpha: float,
    method: str,
    limits: dict[str, object] | None = None,
) -> dict[str, float | str | bool]:
    deltas = [float(row["delta"]) for row in timepoint_rows]
    sum_delta = sum(deltas)
    if limits is None:
        ses = [float(row["standard_error"]) for row in timepoint_rows]
        dfs = [float(row["df"]) for row in timepoint_rows]
        standard_error = math.sqrt(sum(value**2 for value in ses))
        degrees_of_freedom = sum(dfs)
        critical, margin = _t_margin(alpha, degrees_of_freedom, standard_error)
        rule = "SDsum/SEsum = sqrt(sum(SE_i^2)); df = sum(df_i)"
    else:
        standard_error = float(limits["sum_se"])
        degrees_of_freedom = float(limits["sum_df"])
        critical = float(limits["sum_critical"])
        margin = float(limits["sum_limit"])
        rule = str(limits["sum_rule"])
    p_value = (
        0.0 if sum_delta != 0 else 1.0
    ) if standard_error == 0 else float(
        2 * stats.t.sf(abs(sum_delta / standard_error), degrees_of_freedom)
    )
    return {
        "method": "Student T-test sum CI",
        "sum_delta": sum_delta,
        "df": degrees_of_freedom,
        "standard_error": standard_error,
        "critical_value": critical,
        "p_value": p_value,
        "margin": margin,
        "ci_lower": sum_delta - margin,
        "ci_upper": sum_delta + margin,
        "significant": p_value < alpha,
        "sum_rule": rule,
    }


def _selected_t_test_result(
    values_a: list[float],
    values_b: list[float],
    method: str,
    alpha: float,
    f_alpha: float,
) -> dict[str, float | int | bool] | None:
    if len(values_a) < 2 or len(values_b) < 2 or method == "None":
        return None
    if method in {"Students T-test", "Student T-test", "Student t-test", "Student t-test (equal variances)"}:
        equal_variance = True
    elif method == "F-test":
        result = _f_test_recommendation(values_a, values_b, f_alpha)
        result["p_value"] = result["variance_test_p"]
        result["significant"] = float(result["variance_test_p"]) < f_alpha
        return result
    else:
        equal_variance = False
    return _t_test_result(values_a, values_b, alpha, equal_variance)


def resolve_significance_cutoff(
    pool: PeptidePool,
    state_a: str,
    state_b: str,
    normalization: str,
    options: StatisticalOptions,
    method: str,
) -> tuple[float, float, str]:
    if method == "Manual threshold":
        return (0.0, 0.0, "manual threshold")
    limits = statistical_confidence_limits(
        pool, state_a, state_b, normalization, options
    )
    if limits["method"] == "F-test":
        return (
            0.0,
            0.0,
            (
                "F-test evaluates variance equality only; "
                f"df=({limits['df_a']},{limits['df_b']}), "
                f"F critical={float(limits['f_critical']):.6g}, "
                f"p={float(limits['f_p_value']):.6g}. "
                f"{limits['recommendation']}"
            ),
        )
    return (
        float(limits["single_limit"]),
        float(limits["sum_limit"]),
        (
            f"{limits['method']}: single CL={float(limits['single_limit']):.6g}, "
            f"single df={float(limits['single_df']):.6g}, "
            f"single t={float(limits['single_critical']):.6g}; "
            f"sum CL={float(limits['sum_limit']):.6g}, "
            f"sum df={float(limits['sum_df']):.6g}, "
            f"sum t={float(limits['sum_critical']):.6g}; "
            f"{limits['sum_rule']}"
        ),
    )


def export_significance_analysis(
    pool: PeptidePool,
    state_a: str,
    state_b: str,
    normalization: str,
    output_path: Path,
    cutoff_output_path: Path,
    options: StatisticalOptions,
    region_output_path: Path | None = None,
) -> tuple[int, int]:
    selected_methods = _selected_statistical_methods(options)
    limits = statistical_confidence_limits(
        pool, state_a, state_b, normalization, options
    )
    records: list[dict[str, object]] = []
    sum_groups: dict[tuple[str, int, int, str], list[dict[str, float | int]]] = (
        defaultdict(list)
    )
    for peptide in pool.peptides:
        for timepoint in pool.timepoints:
            values_a = pool.measurements(
                state_a, peptide, timepoint, normalization
            )
            values_b = pool.measurements(
                state_b, peptide, timepoint, normalization
            )
            if not values_a or not values_b:
                continue

            base = {
                "protein": peptide.protein,
                "start": peptide.start,
                "end": peptide.end,
                "sequence": peptide.sequence,
                "timepoint": timepoint,
            }
            if "welch" in selected_methods and len(values_a) >= 2 and len(values_b) >= 2:
                delta = mean(values_b) - mean(values_a)
                result = _confidence_result(
                    "Welch T-test",
                    options.t_alpha,
                    float(limits["single_se"]),
                    float(limits["single_df"]),
                    delta,
                )
                sum_groups[
                    (peptide.protein, peptide.start, peptide.end, peptide.sequence)
                ].append(result)
                records.append(
                    {
                        **base,
                        **result,
                        "mean_a": mean(values_a),
                        "sd_a": sample_sd(values_a),
                        "n_a": len(values_a),
                        "mean_b": mean(values_b),
                        "sd_b": sample_sd(values_b),
                        "n_b": len(values_b),
                        "method": "Welch T-test",
                        "variance_test_p": "",
                        "variance_assumption": "unequal",
                        "recommendation": "",
                    }
                )
            if (
                "student" in selected_methods
                and len(values_a) >= 2
                and len(values_b) >= 2
            ):
                delta = mean(values_b) - mean(values_a)
                result = _confidence_result(
                    "Students T-test",
                    options.t_alpha,
                    float(limits["single_se"]),
                    float(limits["single_df"]),
                    delta,
                )
                sum_groups[
                    (peptide.protein, peptide.start, peptide.end, peptide.sequence)
                ].append(result)
                records.append(
                    {
                        **base,
                        **result,
                        "mean_a": mean(values_a),
                        "sd_a": sample_sd(values_a),
                        "n_a": len(values_a),
                        "mean_b": mean(values_b),
                        "sd_b": sample_sd(values_b),
                        "n_b": len(values_b),
                        "method": "Student T-test",
                        "variance_test_p": "",
                        "variance_assumption": "equal",
                        "recommendation": "",
                    }
                )
            if (
                "f_test" in selected_methods
                and len(values_a) >= 2
                and len(values_b) >= 2
            ):
                result = _f_test_recommendation(values_a, values_b, options.f_alpha)
                result["variance_test_p"] = limits["f_p_value"]
                result["variance_assumption"] = (
                    "equal" if bool(limits["equal_variance"]) else "unequal"
                )
                result["recommendation"] = limits["recommendation"]
                records.append(
                    {
                        **base,
                        **result,
                        "method": "F-test",
                    }
                )

    grouped: dict[tuple[str, int, int, str, str], list[dict[str, object]]] = (
        defaultdict(list)
    )
    for record in records:
        key = (
            str(record["protein"]),
            int(record["start"]),
            int(record["end"]),
            str(record["sequence"]),
            str(record["method"]),
        )
        grouped[key].append(record)
    minimum_run = options.consecutive_timepoints
    for group in grouped.values():
        group.sort(key=lambda item: float(item["timepoint"]))
        supported: set[int] = set()
        run: list[int] = []
        run_direction = 0
        for index in range(len(group) + 1):
            if index < len(group) and bool(group[index]["significant"]):
                direction = 1 if float(group[index]["delta"]) > 0 else -1
                if run and direction != run_direction:
                    if len(run) >= minimum_run:
                        supported.update(run)
                    run = []
                run.append(index)
                run_direction = direction
            else:
                if len(run) >= minimum_run:
                    supported.update(run)
                run = []
                run_direction = 0
        for index, item in enumerate(group):
            item["consecutive_supported"] = index in supported

    sum_records: list[dict[str, object]] = []
    if selected_methods == ["welch"]:
        for key, timepoint_rows in sum_groups.items():
            if timepoint_rows:
                protein, start, end, sequence = key
                sum_records.append(
                    {
                        "protein": protein,
                        "start": start,
                        "end": end,
                        "sequence": sequence,
                        "timepoint_count": len(timepoint_rows),
                        **_welch_sum_result(
                            timepoint_rows,
                            options.t_alpha,
                            options.welch_sum_method,
                            limits,
                        ),
                    }
                )
    elif selected_methods == ["student"]:
        for key, timepoint_rows in sum_groups.items():
            if timepoint_rows:
                protein, start, end, sequence = key
                sum_records.append(
                    {
                        "protein": protein,
                        "start": start,
                        "end": end,
                        "sequence": sequence,
                        "timepoint_count": len(timepoint_rows),
                        **_student_sum_result(
                            timepoint_rows,
                            options.t_alpha,
                            options.student_sum_method,
                            limits,
                        ),
                    }
                )

    fields = [
        "Analysis value",
        "Protein",
        "Start",
        "End",
        "Sequence",
        "Timepoint (sec)",
        "Method",
        f"{state_a} mean",
        f"{state_a} SD",
        f"{state_a} N",
        f"{state_b} mean",
        f"{state_b} SD",
        f"{state_b} N",
        f"Delta ({state_b}-{state_a})",
        "Non-significant lower",
        "Non-significant upper",
        "Difference CI lower",
        "Difference CI upper",
        "Degrees of freedom",
        "Standard error",
        "Critical value",
        "p value",
        "F-test p value",
        "Variance assumption",
        "Recommendation",
        "Single-point significant",
        f"Supported by >= {minimum_run} consecutive timepoints",
    ]
    with output_path.open("w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(fields)
        for record in records:
            margin = float(record["margin"])
            writer.writerow(
                [
                    _normalization_label(normalization),
                    record["protein"],
                    record["start"],
                    record["end"],
                    record["sequence"],
                    f"{float(record['timepoint']):g}",
                    record["method"],
                    f"{float(record['mean_a']):.6g}",
                    f"{float(record['sd_a']):.6g}",
                    record["n_a"],
                    f"{float(record['mean_b']):.6g}",
                    f"{float(record['sd_b']):.6g}",
                    record["n_b"],
                    f"{float(record['delta']):.6g}",
                    f"{-margin:.6g}",
                    f"{margin:.6g}",
                    (
                        ""
                        if record["ci_lower"] == ""
                        else f"{float(record['ci_lower']):.6g}"
                    ),
                    (
                        ""
                        if record["ci_upper"] == ""
                        else f"{float(record['ci_upper']):.6g}"
                    ),
                    (
                        ""
                        if record["df"] == ""
                        else f"{float(record['df']):.6g}"
                    ),
                    (
                        ""
                        if record["standard_error"] == ""
                        else f"{float(record['standard_error']):.6g}"
                    ),
                    (
                        ""
                        if record.get("critical_value", "") == ""
                        else f"{float(record['critical_value']):.6g}"
                    ),
                    (
                        ""
                        if record["p_value"] == ""
                        else f"{float(record['p_value']):.6g}"
                    ),
                    (
                        ""
                        if record["variance_test_p"] == ""
                        else f"{float(record['variance_test_p']):.6g}"
                    ),
                    record["variance_assumption"],
                    record.get("recommendation", ""),
                    record["significant"],
                    record["consecutive_supported"],
                ]
            )

    if region_output_path is not None:
        with region_output_path.open("w", newline="") as handle:
            writer = csv.writer(handle)
            writer.writerow(
                [
                    "Analysis value",
                    "Method",
                    "Protein",
                    "Start",
                    "End",
                    "Sequence",
                    "Direction",
                    "Supported timepoints (sec)",
                    "Number of supported timepoints",
                    f"Mean delta ({state_b}-{state_a})",
                    "Minimum delta",
                    "Maximum delta",
                ]
            )
            for group in grouped.values():
                run: list[dict[str, object]] = []
                run_direction = 0
                for index in range(len(group) + 1):
                    item = group[index] if index < len(group) else None
                    if item is not None and bool(item["significant"]):
                        direction = 1 if float(item["delta"]) > 0 else -1
                        if run and direction != run_direction:
                            if len(run) >= minimum_run:
                                _write_significant_region(
                                    writer,
                                    run,
                                    normalization,
                                    state_a,
                                    state_b,
                                )
                            run = []
                        run.append(item)
                        run_direction = direction
                    else:
                        if len(run) >= minimum_run:
                            _write_significant_region(
                                writer,
                                run,
                                normalization,
                                state_a,
                                state_b,
                            )
                        run = []
                        run_direction = 0

    with cutoff_output_path.open("w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(
            [
                "Analysis value",
                "Method",
                "Protein",
                "Start",
                "End",
                "Sequence",
                "Timepoint count",
                f"Sum delta ({state_b}-{state_a})",
                "Non-significant lower",
                "Non-significant upper",
                "Sum CI lower",
                "Sum CI upper",
                "Degrees of freedom",
                "Standard error",
                "Critical value",
                "p value",
                "Significant",
                "Sum rule",
            ]
        )
        for row in sum_records:
            margin = float(row["margin"])
            writer.writerow(
                [
                    _normalization_label(normalization),
                    row["method"],
                    row["protein"],
                    row["start"],
                    row["end"],
                    row["sequence"],
                    row["timepoint_count"],
                    f"{float(row['sum_delta']):.6g}",
                    f"{-margin:.6g}",
                    f"{margin:.6g}",
                    f"{float(row['ci_lower']):.6g}",
                    f"{float(row['ci_upper']):.6g}",
                    f"{float(row['df']):.6g}",
                    f"{float(row['standard_error']):.6g}",
                    f"{float(row['critical_value']):.6g}",
                    f"{float(row['p_value']):.6g}",
                    row["significant"],
                    row["sum_rule"],
                ]
            )
    return len(records), len(sum_records)


def _write_significant_region(
    writer,
    run: list[dict[str, object]],
    normalization: str,
    state_a: str,
    state_b: str,
) -> None:
    deltas = [float(item["delta"]) for item in run]
    first = run[0]
    direction = (
        f"{state_b} > {state_a}"
        if mean(deltas) > 0
        else f"{state_b} < {state_a}"
    )
    writer.writerow(
        [
            _normalization_label(normalization),
            first["method"],
            first["protein"],
            first["start"],
            first["end"],
            first["sequence"],
            direction,
            ";".join(f"{float(item['timepoint']):g}" for item in run),
            len(run),
            f"{mean(deltas):.6g}",
            f"{min(deltas):.6g}",
            f"{max(deltas):.6g}",
        ]
    )


def export_volcano_pdf(
    pool: PeptidePool,
    state_a: str,
    state_b: str,
    normalization: str,
    output_path: Path,
    statistical_options: StatisticalOptions,
    plot_options: PlotOptions,
    test_method: str = "Welch T-test",
    test_alpha: float = 0.01,
) -> int:
    _apply_rc(plot_options)
    pages = 0
    with PdfPages(output_path) as pdf:
        for timepoint in pool.timepoints:
                points = []
                for peptide in pool.peptides:
                    values_a = pool.measurements(
                        state_a, peptide, timepoint, normalization
                    )
                    values_b = pool.measurements(
                        state_b, peptide, timepoint, normalization
                    )
                    if len(values_a) < 2 or len(values_b) < 2:
                        continue
                    result = _selected_t_test_result(
                        values_a,
                        values_b,
                        test_method,
                        test_alpha,
                        statistical_options.f_alpha,
                    )
                    if result is None:
                        continue
                    points.append(
                        (
                            float(result["delta"]),
                            max(float(result["p_value"]), 1e-300),
                            bool(result["significant"]),
                        )
                    )
                if not points:
                    continue
                fig, ax = plt.subplots(
                    figsize=(
                        plot_options.figure_width,
                        plot_options.figure_height,
                    ),
                    constrained_layout=True,
                )
                x = np.asarray([item[0] for item in points])
                y = -np.log10(np.asarray([item[1] for item in points]))
                p_threshold = test_alpha
                significant = (
                    np.asarray([item[1] for item in points]) < p_threshold
                ) & (np.abs(x) > plot_options.significance_threshold)
                ax.scatter(
                    x[~significant],
                    y[~significant],
                    color=plot_options.volcano_nonsignificant_color,
                    s=14,
                    alpha=0.65,
                    label="Not significant",
                    zorder=4,
                )
                ax.scatter(
                    x[significant],
                    y[significant],
                    c=np.where(
                        x[significant] > 0,
                        plot_options.volcano_positive_color,
                        plot_options.volcano_negative_color,
                    ),
                    s=18,
                    alpha=0.8,
                    label=(
                        f"p < {p_threshold:g} and "
                        f"|Δ| > {plot_options.significance_threshold:.4g}"
                    ),
                    zorder=4,
                )
                delta_threshold = plot_options.significance_threshold
                confidence_limit = -math.log10(p_threshold)
                current_x_min, current_x_max = ax.get_xlim()
                symmetric_x_limit = max(
                    abs(current_x_min),
                    abs(current_x_max),
                    delta_threshold * 1.05,
                )
                x_min, x_max = -symmetric_x_limit, symmetric_x_limit
                y_min, y_max = ax.get_ylim()
                y_max = max(y_max, confidence_limit * 1.05)
                ax.set_xlim(x_min, x_max)
                ax.set_ylim(y_min, y_max)

                if plot_options.volcano_shade_significant_regions:
                    ax.fill_between(
                        [x_min, -delta_threshold],
                        confidence_limit,
                        y_max,
                        color=plot_options.volcano_negative_color,
                        alpha=plot_options.volcano_region_alpha,
                        linewidth=0,
                        zorder=0,
                    )
                    ax.fill_between(
                        [delta_threshold, x_max],
                        confidence_limit,
                        y_max,
                        color=plot_options.volcano_positive_color,
                        alpha=plot_options.volcano_region_alpha,
                        linewidth=0,
                        zorder=0,
                    )

                boundary_kwargs = {
                    "color": plot_options.volcano_boundary_color,
                    "linestyle": ":",
                    "linewidth": 1,
                    "zorder": 2,
                }
                ax.plot(
                    [x_min, -delta_threshold],
                    [confidence_limit, confidence_limit],
                    **boundary_kwargs,
                )
                ax.plot(
                    [delta_threshold, x_max],
                    [confidence_limit, confidence_limit],
                    **boundary_kwargs,
                )
                if delta_threshold > 0:
                    ax.plot(
                        [-delta_threshold, -delta_threshold],
                        [confidence_limit, y_max],
                        **boundary_kwargs,
                    )
                    ax.plot(
                        [delta_threshold, delta_threshold],
                        [confidence_limit, y_max],
                        **boundary_kwargs,
                    )
                _decorate_axes(
                    ax,
                    plot_options,
                    f"Volcano plot | {test_method} | {timepoint:g} sec",
                    f"Δ uptake ({state_b} - {state_a}) ({_unit(normalization)})",
                    "-log10(p value)",
                    legend=True,
                )
                pdf.savefig(fig, dpi=plot_options.dpi)
                plt.close(fig)
                pages += 1
    if pages == 0:
        raise ValueError("No replicate data were available for Volcano plots.")
    return pages
