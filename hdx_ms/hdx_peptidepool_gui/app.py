from __future__ import annotations

import queue
import threading
import traceback
import tkinter as tk
from dataclasses import replace
from pathlib import Path
from tkinter import colorchooser, filedialog, messagebox, ttk

from analysis import (
    FastaRecord,
    PeptidePool,
    PlotOptions,
    StatisticalOptions,
    export_difference_csv,
    export_backexchange_csv,
    export_backexchange_pdf,
    export_heatmap_pdf,
    export_sequence_coverage_csv,
    export_sequence_coverage_pdf,
    resolve_significance_cutoff,
    export_significance_analysis,
    export_uptake_pdf,
    export_volcano_pdf,
    export_woods_pdf,
    read_fasta,
    sequence_coverage_statistics,
    statistical_confidence_limits,
)


class HDXApp(tk.Tk):
    def __init__(self) -> None:
        super().__init__()
        self.title("HDX PeptidePOOL Analyzer")
        self.geometry("1100x900")
        self.minsize(980, 780)
        self.pool: PeptidePool | None = None
        self.fasta_records: list[FastaRecord] = []
        self.events: queue.Queue = queue.Queue()
        self._create_variables()
        self._build()
        self.after(150, self._poll_events)

    def _create_variables(self) -> None:
        self.file_var = tk.StringVar()
        self.output_var = tk.StringVar()
        self.state_a_var = tk.StringVar()
        self.state_b_var = tk.StringVar()
        self.normalization_var = tk.StringVar(value="fulld_percent")
        self.uptake_var = tk.BooleanVar(value=True)
        self.woods_var = tk.BooleanVar(value=True)
        self.heatmap_var = tk.BooleanVar(value=True)
        self.backexchange_var = tk.BooleanVar(value=False)
        self.significance_analysis_var = tk.BooleanVar(value=False)
        self.volcano_var = tk.BooleanVar(value=False)
        self.coverage_var = tk.BooleanVar(value=False)
        self.status_var = tk.StringVar(value="PeptidePOOL CSVを選択してください")
        self.fasta_path_var = tk.StringVar()
        self.coverage_status_var = tk.StringVar(
            value="PeptidePOOL CSVとFASTAを選択してください"
        )

        self.dpi_var = tk.StringVar(value="300")
        self.figure_width_var = tk.StringVar(value="9")
        self.figure_height_var = tk.StringVar(value="5.5")
        self.font_family_var = tk.StringVar(value="Arial")
        self.title_size_var = tk.StringVar(value="12")
        self.axis_size_var = tk.StringVar(value="10")
        self.tick_size_var = tk.StringVar(value="9")
        self.legend_size_var = tk.StringVar(value="9")
        self.show_title_var = tk.BooleanVar(value=True)
        self.show_x_label_var = tk.BooleanVar(value=True)
        self.show_y_label_var = tk.BooleanVar(value=True)
        self.show_legend_var = tk.BooleanVar(value=True)
        self.show_grid_var = tk.BooleanVar(value=True)

        self.uptake_color_a_var = tk.StringVar(value="#222222")
        self.uptake_color_b_var = tk.StringVar(value="#cf4b3e")
        self.uptake_marker_a_var = tk.StringVar(value="o")
        self.uptake_marker_b_var = tk.StringVar(value="s")
        self.uptake_log_x_var = tk.BooleanVar(value=True)
        self.uptake_line_width_var = tk.StringVar(value="1.5")
        self.uptake_show_errorbars_var = tk.BooleanVar(value=True)
        self.uptake_y_axis_mode_var = tk.StringVar(
            value="Matplotlib automatic (current)"
        )
        self.uptake_raw_minimum_range_var = tk.StringVar(value="1.0")
        self.uptake_percent_minimum_range_var = tk.StringVar(value="20")
        self.uptake_lower_padding_var = tk.StringVar(value="5")
        self.uptake_upper_padding_var = tk.StringVar(value="10")
        self.uptake_test_method_var = tk.StringVar(value="None")
        self.uptake_test_alpha_var = tk.StringVar(value="0.01")
        self.volcano_test_method_var = tk.StringVar(value="Welch T-test")
        self.volcano_test_alpha_var = tk.StringVar(value="0.01")

        self.woods_positive_var = tk.StringVar(value="#cf4b3e")
        self.woods_negative_var = tk.StringVar(value="#3478b8")
        self.woods_nonsig_var = tk.StringVar(value="#999999")
        self.woods_error_var = tk.StringVar(value="#555555")
        self.woods_line_width_var = tk.StringVar(value="2.0")
        self.woods_show_errorbars_var = tk.BooleanVar(value=True)
        self.significance_var = tk.StringVar(value="0")
        self.significance_method_var = tk.StringVar(
            value="Selected statistical method"
        )
        self.woods_sum_threshold_mode_var = tk.StringVar(
            value="sqrt(timepoints) - propagated error"
        )
        self.woods_y_limit_var = tk.StringVar(value="0")

        self.heatmap_cmap_var = tk.StringVar(value="RdBu_r")
        self.heatmap_limit_var = tk.StringVar(value="0")
        self.heatmap_white_threshold_var = tk.StringVar(value="0")
        self.heatmap_rows_var = tk.StringVar(value="50")
        self.heatmap_y_label_var = tk.StringVar(value="Start_End")
        self.heatmap_display_level_var = tk.StringVar(value="Peptide-level")
        self.heatmap_projection_normalization_var = tk.StringVar(
            value="% theoretical MaxD"
        )
        self.backexchange_color_var = tk.StringVar(value="#3478b8")
        self.backexchange_hist_color_var = tk.StringVar(value="#4e9b67")
        self.backexchange_bin_width_var = tk.StringVar(value="5")
        self.backexchange_show_errorbars_var = tk.BooleanVar(value=True)
        self.volcano_positive_color_var = tk.StringVar(value="#cf4b3e")
        self.volcano_negative_color_var = tk.StringVar(value="#3478b8")
        self.volcano_nonsignificant_color_var = tk.StringVar(value="#999999")
        self.volcano_boundary_color_var = tk.StringVar(value="#555555")
        self.volcano_shade_regions_var = tk.BooleanVar(value=False)
        self.volcano_region_alpha_var = tk.StringVar(value="0.10")
        self.coverage_peptide_color_var = tk.StringVar(value="#3478b8")
        self.coverage_residue_color_var = tk.StringVar(value="#cf4b3e")
        self.coverage_residues_per_row_var = tk.StringVar(value="90")
        self.coverage_blocks_per_page_var = tk.StringVar(value="2")
        self.coverage_show_sequence_var = tk.BooleanVar(value=True)
        self.coverage_show_heatmap_var = tk.BooleanVar(value=False)
        self.coverage_heatmap_state_var = tk.StringVar()
        self.coverage_heatmap_cmap_var = tk.StringVar(value="turbo")
        self.coverage_heatmap_normalization_var = tk.StringVar(
            value="% theoretical MaxD"
        )

        self.welch_test_var = tk.BooleanVar(value=True)
        self.student_test_var = tk.BooleanVar(value=True)
        self.f_guided_test_var = tk.BooleanVar(value=True)
        self.statistical_method_var = tk.StringVar(value="Welch T-test")
        self.welch_sum_method_var = tk.StringVar(
            value="SEsum: sqrt(sum(SE_i^2)); df=sum(df_i)"
        )
        self.student_sum_method_var = tk.StringVar(
            value="SDsum/SEsum: sqrt(sum(SE_i^2)); df=sum(df_i)"
        )
        self.t_alpha_var = tk.StringVar(value="0.01")
        self.f_alpha_var = tk.StringVar(value="0.05")
        self.replicate_n_var = tk.StringVar(value="0")
        self.consecutive_var = tk.StringVar(value="2")
        self.significance_basic_value_var = tk.BooleanVar(value=True)
        self.significance_raw_value_var = tk.BooleanVar(value=False)

    def _build(self) -> None:
        style = ttk.Style(self)
        style.configure("Title.TLabel", font=("Arial", 18, "bold"))

        scroll_host = ttk.Frame(self)
        scroll_host.pack(fill="both", expand=True)
        scroll_host.rowconfigure(0, weight=1)
        scroll_host.columnconfigure(0, weight=1)

        self.scroll_canvas = tk.Canvas(scroll_host, highlightthickness=0)
        scrollbar = ttk.Scrollbar(
            scroll_host, orient="vertical", command=self.scroll_canvas.yview
        )
        self.scroll_canvas.configure(yscrollcommand=scrollbar.set)
        self.scroll_canvas.grid(row=0, column=0, sticky="nsew")
        scrollbar.grid(row=0, column=1, sticky="ns")

        root = ttk.Frame(self.scroll_canvas, padding=18)
        self.scroll_window = self.scroll_canvas.create_window(
            (0, 0), window=root, anchor="nw"
        )
        root.bind("<Configure>", self._update_scroll_region)
        self.scroll_canvas.bind("<Configure>", self._resize_scroll_content)
        self.bind_all("<MouseWheel>", self._scroll_with_mousewheel)
        self.bind_all("<Button-4>", self._scroll_with_mousewheel)
        self.bind_all("<Button-5>", self._scroll_with_mousewheel)

        ttk.Label(root, text="HDX PeptidePOOL Analyzer", style="Title.TLabel").pack(anchor="w")
        ttk.Label(
            root,
            text="PeptidePOOLからUptake、WOODs、peptide heat mapを一括出力",
        ).pack(anchor="w", pady=(3, 12))

        notebook = ttk.Notebook(root)
        notebook.pack(fill="both", expand=True)
        basic = ttk.Frame(notebook, padding=16)
        advanced = ttk.Frame(notebook, padding=16)
        statistics = ttk.Frame(notebook, padding=16)
        plot_statistics = ttk.Frame(notebook, padding=16)
        coverage = ttk.Frame(notebook, padding=16)
        notebook.add(basic, text="Basic")
        notebook.add(advanced, text="Advanced options")
        notebook.add(statistics, text="Significance tests")
        notebook.add(plot_statistics, text="Plot statistical tests")
        notebook.add(coverage, text="Sequence coverage map")
        self._build_basic_tab(basic)
        self._build_advanced_tab(advanced)
        self._build_statistics_tab(statistics)
        self._build_plot_statistics_tab(plot_statistics)
        self._build_coverage_tab(coverage)

        action = ttk.Frame(root)
        action.pack(fill="x", pady=(12, 0))
        self.run_button = ttk.Button(action, text="解析を実行", command=self._run)
        self.run_button.pack(side="right")
        ttk.Label(action, textvariable=self.status_var).pack(side="left")

    def _update_scroll_region(self, _event=None) -> None:
        self.scroll_canvas.configure(scrollregion=self.scroll_canvas.bbox("all"))

    def _resize_scroll_content(self, event: tk.Event) -> None:
        self.scroll_canvas.itemconfigure(self.scroll_window, width=event.width)

    def _scroll_with_mousewheel(self, event: tk.Event) -> None:
        if getattr(event, "num", None) == 4:
            units = -1
        elif getattr(event, "num", None) == 5:
            units = 1
        else:
            delta = getattr(event, "delta", 0)
            if not delta:
                return
            units = -1 if delta > 0 else 1
            if abs(delta) >= 120:
                units *= max(1, abs(int(delta / 120)))
        self.scroll_canvas.yview_scroll(units, "units")

    def _build_basic_tab(self, parent: ttk.Frame) -> None:
        file_box = ttk.LabelFrame(parent, text="1. Input", padding=12)
        file_box.pack(fill="x")
        ttk.Entry(file_box, textvariable=self.file_var).grid(row=0, column=0, sticky="ew")
        ttk.Button(file_box, text="CSVを選択", command=self._choose_file).grid(
            row=0, column=1, padx=(10, 0)
        )
        ttk.Entry(file_box, textvariable=self.output_var).grid(
            row=1, column=0, sticky="ew", pady=(10, 0)
        )
        ttk.Button(file_box, text="出力先を選択", command=self._choose_output).grid(
            row=1, column=1, padx=(10, 0), pady=(10, 0)
        )
        file_box.columnconfigure(0, weight=1)

        self.summary_label = ttk.Label(parent, text="未読込")
        self.summary_label.pack(anchor="w", pady=10)

        options = ttk.LabelFrame(parent, text="2. Analysis settings", padding=12)
        options.pack(fill="x")
        ttk.Label(options, text="State A").grid(row=0, column=0, sticky="w")
        self.state_a = ttk.Combobox(
            options, textvariable=self.state_a_var, state="readonly", width=30
        )
        self.state_a.grid(row=1, column=0, sticky="w", padx=(0, 18))
        ttk.Label(options, text="State B").grid(row=0, column=1, sticky="w")
        self.state_b = ttk.Combobox(
            options, textvariable=self.state_b_var, state="readonly", width=30
        )
        self.state_b.grid(row=1, column=1, sticky="w")

        ttk.Label(options, text="Value").grid(row=2, column=0, sticky="w", pady=(15, 4))
        value_row = ttk.Frame(options)
        value_row.grid(row=3, column=0, columnspan=3, sticky="w")
        self.fulld_value_radio = ttk.Radiobutton(
            value_row,
            text="% Full-D observed",
            variable=self.normalization_var,
            value="fulld_percent",
        )
        self.fulld_value_radio.pack(side="left")
        ttk.Radiobutton(
            value_row,
            text="% theoretical MaxD",
            variable=self.normalization_var,
            value="theoretical_percent",
        ).pack(side="left", padx=(18, 0))
        ttk.Radiobutton(
            value_row,
            text="Raw #D",
            variable=self.normalization_var,
            value="raw",
        ).pack(side="left", padx=(18, 0))
        ttk.Label(
            options,
            text=(
                "Theoretical MaxD = residues after the first 2 amino acids "
                "- number of P in that remaining region"
            ),
            foreground="#666666",
        ).grid(row=4, column=0, columnspan=3, sticky="w", pady=(5, 0))

        analyses = ttk.LabelFrame(parent, text="3. Outputs", padding=12)
        analyses.pack(fill="x", pady=(12, 0))
        ttk.Checkbutton(
            analyses, text="All-peptide Uptake PDF", variable=self.uptake_var
        ).pack(anchor="w")
        ttk.Checkbutton(
            analyses,
            text="WOODs difference PDF (SD error bars + cumulative page)",
            variable=self.woods_var,
        ).pack(anchor="w", pady=5)
        ttk.Checkbutton(
            analyses,
            text="Peptide difference heat map PDF",
            variable=self.heatmap_var,
        ).pack(anchor="w")
        self.backexchange_check = ttk.Checkbutton(
            analyses,
            text="Peptide level Back Exchange evaluation",
            variable=self.backexchange_var,
        )
        self.backexchange_check.pack(anchor="w", pady=(5, 0))
        ttk.Checkbutton(
            analyses,
            text="Significance test analysis (CSV)",
            variable=self.significance_analysis_var,
        ).pack(anchor="w", pady=(5, 0))
        ttk.Checkbutton(
            analyses,
            text="Volcano plot PDF",
            variable=self.volcano_var,
        ).pack(anchor="w", pady=(5, 0))

        log_box = ttk.LabelFrame(parent, text="Log", padding=8)
        log_box.pack(fill="both", expand=True, pady=(12, 0))
        self.log = tk.Text(
            log_box, height=9, wrap="word", state="disabled", font=("Menlo", 10)
        )
        self.log.pack(fill="both", expand=True)

    def _entry_row(
        self,
        parent: ttk.Frame,
        row: int,
        label: str,
        variable: tk.Variable,
        width: int = 10,
    ) -> None:
        ttk.Label(parent, text=label).grid(row=row, column=0, sticky="w", pady=3)
        ttk.Entry(parent, textvariable=variable, width=width).grid(
            row=row, column=1, sticky="w", padx=(8, 0), pady=3
        )

    def _color_row(
        self,
        parent: ttk.Frame,
        row: int,
        label: str,
        variable: tk.StringVar,
    ) -> None:
        ttk.Label(parent, text=label).grid(row=row, column=0, sticky="w", pady=3)
        ttk.Entry(parent, textvariable=variable, width=11).grid(
            row=row, column=1, sticky="w", padx=(8, 4), pady=3
        )
        ttk.Button(
            parent,
            text="Color",
            command=lambda: self._choose_color(variable),
            width=7,
        ).grid(row=row, column=2, sticky="w", pady=3)

    def _build_advanced_tab(self, parent: ttk.Frame) -> None:
        common = ttk.LabelFrame(parent, text="Common setting", padding=12)
        common.grid(row=0, column=0, sticky="nsew", padx=(0, 8), pady=(0, 8))
        self._entry_row(common, 0, "DPI", self.dpi_var)
        self._entry_row(common, 1, "Figure width (inch)", self.figure_width_var)
        self._entry_row(common, 2, "Figure height (inch)", self.figure_height_var)
        ttk.Label(common, text="Plot significance threshold").grid(
            row=3, column=0, sticky="w", pady=3
        )
        self.significance_method_combo = ttk.Combobox(
            common,
            textvariable=self.significance_method_var,
            values=(
                "Selected statistical method",
                "Manual threshold",
            ),
            state="readonly",
            width=24,
        )
        self.significance_method_combo.grid(
            row=3, column=1, columnspan=2, sticky="w", padx=(8, 0), pady=3
        )
        self.significance_method_combo.bind(
            "<<ComboboxSelected>>", self._update_significance_entry
        )
        ttk.Label(common, text="Manual threshold ±").grid(
            row=4, column=0, sticky="w", pady=3
        )
        self.significance_entry = ttk.Entry(
            common, textvariable=self.significance_var, width=10
        )
        self.significance_entry.grid(
            row=4, column=1, sticky="w", padx=(8, 0), pady=3
        )
        self.significance_help_label = ttk.Label(
            common,
            text="Auto-calculated from the selected test",
            foreground="#666666",
        )
        self.significance_help_label.grid(
            row=4, column=2, sticky="w", padx=(6, 0), pady=3
        )
        self._entry_row(common, 5, "Font family", self.font_family_var, 18)
        self._entry_row(common, 6, "Title size", self.title_size_var)
        self._entry_row(common, 7, "Axis label size", self.axis_size_var)
        self._entry_row(common, 8, "Tick size", self.tick_size_var)
        self._entry_row(common, 9, "Legend size", self.legend_size_var)
        ttk.Checkbutton(common, text="Title", variable=self.show_title_var).grid(
            row=10, column=0, sticky="w", pady=(8, 0)
        )
        ttk.Checkbutton(common, text="X label", variable=self.show_x_label_var).grid(
            row=10, column=1, sticky="w", pady=(8, 0)
        )
        ttk.Checkbutton(common, text="Y label", variable=self.show_y_label_var).grid(
            row=11, column=0, sticky="w"
        )
        ttk.Checkbutton(common, text="Legend", variable=self.show_legend_var).grid(
            row=11, column=1, sticky="w"
        )
        ttk.Checkbutton(common, text="Grid", variable=self.show_grid_var).grid(
            row=12, column=0, sticky="w"
        )
        ttk.Label(
            common,
            text="WOODs sum threshold rule is selected in the WOODs plot section",
            foreground="#666666",
        ).grid(row=13, column=0, columnspan=3, sticky="w", pady=(5, 0))
        self._update_significance_entry()

        uptake = ttk.LabelFrame(parent, text="Uptake plot", padding=12)
        uptake.grid(row=0, column=1, sticky="nsew", padx=8, pady=(0, 8))
        self._color_row(uptake, 0, "State A color", self.uptake_color_a_var)
        self._color_row(uptake, 1, "State B color", self.uptake_color_b_var)
        ttk.Label(uptake, text="State A marker").grid(row=2, column=0, sticky="w")
        ttk.Combobox(
            uptake,
            textvariable=self.uptake_marker_a_var,
            values=("o", "s", "^", "D", "v", "P", "X"),
            state="readonly",
            width=8,
        ).grid(row=2, column=1, sticky="w", padx=(8, 0))
        ttk.Label(uptake, text="State B marker").grid(row=3, column=0, sticky="w")
        ttk.Combobox(
            uptake,
            textvariable=self.uptake_marker_b_var,
            values=("o", "s", "^", "D", "v", "P", "X"),
            state="readonly",
            width=8,
        ).grid(row=3, column=1, sticky="w", padx=(8, 0))
        self._entry_row(uptake, 4, "Line width", self.uptake_line_width_var)
        ttk.Checkbutton(
            uptake, text="Logarithmic time axis", variable=self.uptake_log_x_var
        ).grid(row=5, column=0, columnspan=2, sticky="w", pady=(8, 0))
        ttk.Checkbutton(
            uptake,
            text="Show SD error bars",
            variable=self.uptake_show_errorbars_var,
        ).grid(row=6, column=0, columnspan=2, sticky="w", pady=(5, 0))
        ttk.Label(uptake, text="Y-axis range").grid(
            row=7, column=0, sticky="w", pady=(8, 3)
        )
        ttk.Combobox(
            uptake,
            textvariable=self.uptake_y_axis_mode_var,
            values=(
                "Matplotlib automatic (current)",
                "Minimum visual range",
            ),
            state="readonly",
            width=28,
        ).grid(row=7, column=1, columnspan=2, sticky="w", padx=(8, 0), pady=(8, 3))
        self._entry_row(
            uptake, 8, "Raw #D minimum range", self.uptake_raw_minimum_range_var
        )
        self._entry_row(
            uptake,
            9,
            "Percent minimum range",
            self.uptake_percent_minimum_range_var,
        )
        self._entry_row(
            uptake,
            10,
            "Lower padding (%)",
            self.uptake_lower_padding_var,
        )
        self._entry_row(
            uptake,
            11,
            "Upper padding (%)",
            self.uptake_upper_padding_var,
        )

        woods = ttk.LabelFrame(parent, text="WOODs plot", padding=12)
        woods.grid(row=1, column=0, sticky="nsew", padx=(0, 8), pady=8)
        self._color_row(woods, 0, "Positive color", self.woods_positive_var)
        self._color_row(woods, 1, "Negative color", self.woods_negative_var)
        self._color_row(woods, 2, "Non-significant", self.woods_nonsig_var)
        self._color_row(woods, 3, "SD error color", self.woods_error_var)
        self._entry_row(woods, 4, "Line width", self.woods_line_width_var)
        self._entry_row(woods, 5, "Fixed Y limit (0=auto)", self.woods_y_limit_var)
        ttk.Label(woods, text="Sum threshold rule").grid(
            row=6, column=0, sticky="w", pady=3
        )
        ttk.Combobox(
            woods,
            textvariable=self.woods_sum_threshold_mode_var,
            values=(
                "sqrt(timepoints) - propagated error",
                "timepoints - HDX style",
            ),
            state="readonly",
            width=32,
        ).grid(row=6, column=1, columnspan=2, sticky="w", padx=(8, 0), pady=3)
        ttk.Label(
            woods,
            text="Threshold内はgray、±thresholdを点線表示",
            foreground="#666666",
        ).grid(row=7, column=0, columnspan=3, sticky="w", pady=(5, 0))
        ttk.Checkbutton(
            woods,
            text="Show propagated SD error bars",
            variable=self.woods_show_errorbars_var,
        ).grid(row=8, column=0, columnspan=3, sticky="w", pady=(5, 0))

        heatmap = ttk.LabelFrame(parent, text="Heat map", padding=12)
        heatmap.grid(row=1, column=1, sticky="nsew", padx=8, pady=8)
        ttk.Label(heatmap, text="Color map").grid(row=0, column=0, sticky="w")
        ttk.Combobox(
            heatmap,
            textvariable=self.heatmap_cmap_var,
            values=("RdBu_r", "coolwarm", "seismic", "bwr", "PuOr_r", "BrBG"),
            state="readonly",
            width=14,
        ).grid(row=0, column=1, sticky="w", padx=(8, 0))
        self._entry_row(heatmap, 1, "Color limit (0=auto)", self.heatmap_limit_var)
        self._entry_row(
            heatmap,
            2,
            "White threshold ±",
            self.heatmap_white_threshold_var,
        )
        self._entry_row(heatmap, 3, "Peptides / page", self.heatmap_rows_var)
        ttk.Label(heatmap, text="Y-axis peptide label").grid(
            row=4, column=0, sticky="w", pady=3
        )
        ttk.Combobox(
            heatmap,
            textvariable=self.heatmap_y_label_var,
            values=(
                "Start_End",
                "Start_End + sequence",
                "StartAA_EndAA",
            ),
            state="readonly",
            width=18,
        ).grid(row=4, column=1, sticky="w", padx=(8, 0), pady=3)
        ttk.Label(
            heatmap,
            text=(
                "StartAA_EndAA means Start+first amino acid and End+last amino acid"
            ),
            foreground="#666666",
        ).grid(row=5, column=0, columnspan=3, sticky="w", pady=(5, 0))
        ttk.Label(
            heatmap,
            text="−threshold〜＋thresholdは白、外側からgradient開始",
            foreground="#666666",
        ).grid(row=6, column=0, columnspan=3, sticky="w", pady=(2, 0))
        ttk.Label(heatmap, text="Display level").grid(
            row=7, column=0, sticky="w", pady=3
        )
        ttk.Combobox(
            heatmap,
            textvariable=self.heatmap_display_level_var,
            values=("Peptide-level", "Apparent residue-level"),
            state="readonly",
            width=22,
        ).grid(row=7, column=1, columnspan=2, sticky="w", padx=(8, 0), pady=3)
        ttk.Label(heatmap, text="Residue projection value").grid(
            row=8, column=0, sticky="w", pady=3
        )
        self.heatmap_projection_normalization = ttk.Combobox(
            heatmap,
            textvariable=self.heatmap_projection_normalization_var,
            values=("% theoretical MaxD", "% Full-D"),
            state="readonly",
            width=22,
        )
        self.heatmap_projection_normalization.grid(
            row=8, column=1, columnspan=2, sticky="w", padx=(8, 0), pady=3
        )
        ttk.Label(
            heatmap,
            text=(
                "Apparent residue-level averages normalized overlapping "
                "peptide values at each residue."
            ),
            foreground="#666666",
        ).grid(row=9, column=0, columnspan=3, sticky="w", pady=(5, 0))

        backexchange = ttk.LabelFrame(
            parent, text="Back Exchange", padding=12
        )
        backexchange.grid(
            row=2, column=0, columnspan=2, sticky="nsew", pady=(8, 0)
        )
        self._color_row(
            backexchange, 0, "Rank plot color", self.backexchange_color_var
        )
        self._color_row(
            backexchange,
            1,
            "Histogram color",
            self.backexchange_hist_color_var,
        )
        self._entry_row(
            backexchange,
            2,
            "Histogram bin width (%)",
            self.backexchange_bin_width_var,
        )
        ttk.Checkbutton(
            backexchange,
            text="Show SD error bars",
            variable=self.backexchange_show_errorbars_var,
        ).grid(row=3, column=0, columnspan=3, sticky="w", pady=(5, 0))
        ttk.Label(
            backexchange,
            text=(
                "Back exchange = 100 - "
                "(observed Full-D / theoretical MaxD × 100)"
            ),
            foreground="#666666",
        ).grid(row=4, column=0, columnspan=3, sticky="w", pady=(5, 0))

        volcano = ttk.LabelFrame(parent, text="Volcano plot", padding=12)
        volcano.grid(
            row=3, column=0, columnspan=2, sticky="nsew", pady=(8, 0)
        )
        self._color_row(
            volcano, 0, "Positive significant", self.volcano_positive_color_var
        )
        self._color_row(
            volcano, 1, "Negative significant", self.volcano_negative_color_var
        )
        self._color_row(
            volcano, 2, "Non-significant", self.volcano_nonsignificant_color_var
        )
        self._color_row(
            volcano, 3, "Boundary lines", self.volcano_boundary_color_var
        )
        ttk.Checkbutton(
            volcano,
            text="Shade significant regions",
            variable=self.volcano_shade_regions_var,
        ).grid(row=4, column=0, columnspan=2, sticky="w", pady=(5, 0))
        self._entry_row(
            volcano, 5, "Region opacity (0-1)", self.volcano_region_alpha_var
        )
        ttk.Label(
            volcano,
            text=(
                "Boundary lines are drawn only around the upper-left "
                "and upper-right significant regions"
            ),
            foreground="#666666",
        ).grid(row=6, column=0, columnspan=3, sticky="w", pady=(5, 0))

        parent.columnconfigure(0, weight=1)
        parent.columnconfigure(1, weight=1)
        parent.rowconfigure(0, weight=1)
        parent.rowconfigure(1, weight=1)
        parent.rowconfigure(2, weight=1)
        parent.rowconfigure(3, weight=1)

    def _build_statistics_tab(self, parent: ttk.Frame) -> None:
        value = ttk.LabelFrame(parent, text="Analysis value", padding=14)
        value.pack(fill="x")
        ttk.Checkbutton(
            value,
            text="Use the Value selected on the Basic tab",
            variable=self.significance_basic_value_var,
        ).pack(anchor="w")
        ttk.Checkbutton(
            value,
            text="Raw #D (no Full-D correction)",
            variable=self.significance_raw_value_var,
        ).pack(anchor="w", pady=(5, 0))
        ttk.Label(
            value,
            text=(
                "Both can be selected. Raw #D tests the observed uptake directly "
                "without propagating Full-D normalization variability."
            ),
            foreground="#666666",
        ).pack(anchor="w", pady=(6, 0))

        methods = ttk.LabelFrame(parent, text="Test methods", padding=14)
        methods.pack(fill="x", pady=(12, 0))
        ttk.Label(methods, text="Statistical method").grid(
            row=0, column=0, sticky="w", pady=3
        )
        ttk.Combobox(
            methods,
            textvariable=self.statistical_method_var,
            values=("Welch T-test", "Students T-test", "F-test"),
            state="readonly",
            width=24,
        ).grid(row=0, column=1, sticky="w", padx=(8, 0), pady=3)
        ttk.Label(methods, text="Welch sum rule").grid(
            row=1, column=0, sticky="w", pady=3
        )
        ttk.Combobox(
            methods,
            textvariable=self.welch_sum_method_var,
            values=(
                "SEsum: sqrt(sum(SE_i^2)); df=sum(df_i)",
                "RMS SE x sqrt(timepoints); df x timepoints",
                "RMS SE x timepoints (HDX style)",
            ),
            state="readonly",
            width=46,
        ).grid(row=1, column=1, sticky="w", padx=(8, 0), pady=3)
        ttk.Label(methods, text="Student sum rule").grid(
            row=2, column=0, sticky="w", pady=3
        )
        ttk.Combobox(
            methods,
            textvariable=self.student_sum_method_var,
            values=(
                "SDsum/SEsum: sqrt(sum(SE_i^2)); df=sum(df_i)",
                "RMS pooled SE x timepoints (HDX style)",
            ),
            state="readonly",
            width=46,
        ).grid(row=2, column=1, sticky="w", padx=(8, 0), pady=3)
        ttk.Label(
            methods,
            text=(
                "F-test reports whether variances differ. If variance difference is "
                "detected, Welch T-test is recommended."
            ),
            foreground="#666666",
        ).grid(row=3, column=0, columnspan=3, sticky="w", pady=(8, 0))

        settings = ttk.LabelFrame(parent, text="Statistical settings", padding=14)
        settings.pack(fill="x", pady=(12, 0))
        self._entry_row(settings, 0, "Welch/Student alpha", self.t_alpha_var)
        self._entry_row(settings, 1, "F-test alpha", self.f_alpha_var)
        self._entry_row(
            settings, 2, "Replicate N override (0=auto)", self.replicate_n_var
        )
        self._entry_row(
            settings, 3, "Required consecutive timepoints", self.consecutive_var
        )
        ttk.Label(
            settings,
            text=(
                "Student uses df = N(A) + N(B) - 2. Welch uses the "
                "Welch-Satterthwaite degrees of freedom."
            ),
            foreground="#666666",
        ).grid(row=4, column=0, columnspan=3, sticky="w", pady=(8, 0))
        ttk.Label(
            settings,
            text=(
                "Output includes the method-specific non-significant range, "
                "confidence interval, p value, sum CI, and consecutive-timepoint support."
            ),
            foreground="#666666",
        ).grid(row=5, column=0, columnspan=3, sticky="w", pady=(4, 0))

        output = ttk.LabelFrame(parent, text="Output files", padding=14)
        output.pack(fill="x", pady=(12, 0))
        ttk.Label(
            output,
            text="significance_analysis.csv: peptide/timepoint-level results",
        ).pack(anchor="w")
        ttk.Label(
            output,
            text="significance_sum_ci.csv: peptide-level sum delta confidence intervals",
        ).pack(anchor="w", pady=(5, 0))

    def _build_plot_statistics_tab(self, parent: ttk.Frame) -> None:
        methods = (
            "Welch T-test",
            "Students T-test",
            "F-test",
        )

        uptake = ttk.LabelFrame(parent, text="Uptake plot", padding=14)
        uptake.pack(fill="x")
        ttk.Label(uptake, text="Statistical test").grid(
            row=0, column=0, sticky="w", pady=3
        )
        ttk.Combobox(
            uptake,
            textvariable=self.uptake_test_method_var,
            values=("None",) + methods,
            state="readonly",
            width=34,
        ).grid(row=0, column=1, sticky="w", padx=(8, 0), pady=3)
        self._entry_row(
            uptake, 1, "Significance alpha", self.uptake_test_alpha_var
        )
        ttk.Label(
            uptake,
            text=(
                "A significant State A/B difference is marked with * "
                "beside that timepoint."
            ),
            foreground="#666666",
        ).grid(row=2, column=0, columnspan=3, sticky="w", pady=(6, 0))

        volcano = ttk.LabelFrame(parent, text="Volcano plot", padding=14)
        volcano.pack(fill="x", pady=(12, 0))
        ttk.Label(volcano, text="Statistical test").grid(
            row=0, column=0, sticky="w", pady=3
        )
        ttk.Combobox(
            volcano,
            textvariable=self.volcano_test_method_var,
            values=methods,
            state="readonly",
            width=34,
        ).grid(row=0, column=1, sticky="w", padx=(8, 0), pady=3)
        self._entry_row(
            volcano, 1, "Significance alpha", self.volcano_test_alpha_var
        )
        ttk.Label(
            volcano,
            text=(
                "Only the selected test is plotted. F-test uses the F-test alpha "
                "from the Significance tests tab and reports variance differences."
            ),
            foreground="#666666",
        ).grid(row=2, column=0, columnspan=3, sticky="w", pady=(6, 0))

    def _build_coverage_tab(self, parent: ttk.Frame) -> None:
        source = ttk.LabelFrame(parent, text="FASTA input", padding=14)
        source.pack(fill="x")
        ttk.Entry(source, textvariable=self.fasta_path_var).grid(
            row=0, column=0, sticky="ew"
        )
        ttk.Button(
            source, text="FASTAを選択", command=self._choose_fasta
        ).grid(row=0, column=1, padx=(10, 0))
        ttk.Checkbutton(
            source,
            text="Generate sequence coverage map PDF and statistics CSV",
            variable=self.coverage_var,
        ).grid(row=1, column=0, columnspan=2, sticky="w", pady=(10, 0))
        ttk.Label(
            source,
            textvariable=self.coverage_status_var,
            foreground="#666666",
        ).grid(row=2, column=0, columnspan=2, sticky="w", pady=(6, 0))
        source.columnconfigure(0, weight=1)

        appearance = ttk.LabelFrame(parent, text="Map appearance", padding=14)
        appearance.pack(fill="x", pady=(12, 0))
        self._color_row(
            appearance, 0, "Peptide line", self.coverage_peptide_color_var
        )
        self._color_row(
            appearance, 1, "Peptide termini", self.coverage_residue_color_var
        )
        self._entry_row(
            appearance,
            2,
            "Residues / row",
            self.coverage_residues_per_row_var,
        )
        self._entry_row(
            appearance,
            3,
            "Sequence blocks / page",
            self.coverage_blocks_per_page_var,
        )
        ttk.Checkbutton(
            appearance,
            text="Show amino-acid sequence",
            variable=self.coverage_show_sequence_var,
        ).grid(row=4, column=0, columnspan=2, sticky="w", pady=(5, 0))
        ttk.Checkbutton(
            appearance,
            text="Show uptake heat map below each sequence block",
            variable=self.coverage_show_heatmap_var,
        ).grid(row=5, column=0, columnspan=3, sticky="w", pady=(5, 0))
        ttk.Label(appearance, text="Heat map State").grid(
            row=6, column=0, sticky="w", pady=3
        )
        self.coverage_heatmap_state = ttk.Combobox(
            appearance,
            textvariable=self.coverage_heatmap_state_var,
            state="readonly",
            width=24,
        )
        self.coverage_heatmap_state.grid(
            row=6, column=1, columnspan=2, sticky="w", padx=(8, 0), pady=3
        )
        ttk.Label(appearance, text="Heat map color map").grid(
            row=7, column=0, sticky="w", pady=3
        )
        ttk.Combobox(
            appearance,
            textvariable=self.coverage_heatmap_cmap_var,
            values=("turbo", "viridis", "plasma", "inferno", "YlOrRd", "RdYlBu_r"),
            state="readonly",
            width=14,
        ).grid(row=7, column=1, sticky="w", padx=(8, 0), pady=3)
        ttk.Label(appearance, text="Heat map projection value").grid(
            row=8, column=0, sticky="w", pady=3
        )
        self.coverage_heatmap_normalization = ttk.Combobox(
            appearance,
            textvariable=self.coverage_heatmap_normalization_var,
            values=("% theoretical MaxD", "% Full-D"),
            state="readonly",
            width=22,
        )
        self.coverage_heatmap_normalization.grid(
            row=8, column=1, columnspan=2, sticky="w", padx=(8, 0), pady=3
        )
        ttk.Label(
            appearance,
            text="The selected percentage is projected onto covered residues.",
            foreground="#666666",
        ).grid(row=9, column=0, columnspan=3, sticky="w", pady=(5, 0))
        ttk.Label(
            appearance,
            text=(
                "Overlapping peptide means are averaged and projected "
                "onto each covered residue."
            ),
            foreground="#666666",
        ).grid(row=10, column=0, columnspan=3, sticky="w", pady=(3, 0))
        ttk.Label(
            appearance,
            text=(
                "Each peptide is placed in a non-overlapping lane. "
                "Redundancy = sum of peptide lengths / FASTA sequence length."
            ),
            foreground="#666666",
        ).grid(row=11, column=0, columnspan=3, sticky="w", pady=(6, 0))

        summary = ttk.LabelFrame(parent, text="Coverage statistics", padding=10)
        summary.pack(fill="both", expand=True, pady=(12, 0))
        columns = (
            "protein",
            "peptides",
            "coverage",
            "redundancy",
            "average_length",
        )
        self.coverage_table = ttk.Treeview(
            summary, columns=columns, show="headings", height=8
        )
        headings = {
            "protein": ("Protein", 180),
            "peptides": ("Peptide number", 120),
            "coverage": ("Sequence coverage (%)", 155),
            "redundancy": ("Redundancy", 110),
            "average_length": ("Average peptide length", 165),
        }
        for column, (heading, width) in headings.items():
            self.coverage_table.heading(column, text=heading)
            self.coverage_table.column(column, width=width, anchor="center")
        table_scroll = ttk.Scrollbar(
            summary, orient="vertical", command=self.coverage_table.yview
        )
        self.coverage_table.configure(yscrollcommand=table_scroll.set)
        self.coverage_table.grid(row=0, column=0, sticky="nsew")
        table_scroll.grid(row=0, column=1, sticky="ns")
        summary.rowconfigure(0, weight=1)
        summary.columnconfigure(0, weight=1)

    def _choose_color(self, variable: tk.StringVar) -> None:
        _, color = colorchooser.askcolor(color=variable.get(), parent=self)
        if color:
            variable.set(color)

    def _update_significance_entry(self, _event=None) -> None:
        state = (
            "normal"
            if self.significance_method_var.get() == "Manual threshold"
            else "disabled"
        )
        if hasattr(self, "significance_entry"):
            self.significance_entry.config(state=state)
            self.significance_help_label.config(
                text=(
                    "Manual value is used"
                    if state == "normal"
                    else "Calculated from the selected statistical method"
                )
            )

    def _choose_fasta(self) -> None:
        path = filedialog.askopenfilename(
            filetypes=[
                ("FASTA files", "*.fasta *.fa *.faa *.fas"),
                ("All files", "*.*"),
            ]
        )
        if not path:
            return
        try:
            records = read_fasta(Path(path))
        except Exception as exc:
            messagebox.showerror("FASTA読込エラー", str(exc))
            return
        self.fasta_path_var.set(path)
        self.fasta_records = records
        self.coverage_var.set(True)
        self._refresh_coverage_table()

    def _refresh_coverage_table(self) -> None:
        for item in self.coverage_table.get_children():
            self.coverage_table.delete(item)
        if self.pool is None or not self.fasta_records:
            self.coverage_status_var.set(
                "PeptidePOOL CSVとFASTAを選択してください"
            )
            return
        try:
            statistics, _ = sequence_coverage_statistics(
                self.pool, self.fasta_records
            )
        except Exception as exc:
            self.coverage_status_var.set(str(exc))
            return
        for item in statistics:
            self.coverage_table.insert(
                "",
                "end",
                values=(
                    item.protein,
                    item.peptide_number,
                    f"{item.sequence_coverage_percent:.2f}",
                    f"{item.redundancy:.2f}",
                    f"{item.average_peptide_length:.2f}",
                ),
            )
        self.coverage_status_var.set(
            f"FASTA: {len(self.fasta_records)} record(s) | "
            f"Matched proteins: {len(statistics)}"
        )

    def _choose_file(self) -> None:
        path = filedialog.askopenfilename(
            filetypes=[("CSV files", "*.csv"), ("All files", "*.*")]
        )
        if not path:
            return
        self.file_var.set(path)
        self.output_var.set(str(Path(path).parent / "HDX_GUI_output"))
        try:
            self.pool = PeptidePool(Path(path))
        except Exception as exc:
            messagebox.showerror("読込エラー", str(exc))
            return
        self._update_fulld_availability()
        states = self.pool.states
        self.state_a["values"] = states
        self.state_b["values"] = states
        self.coverage_heatmap_state["values"] = states
        if states:
            self.state_a_var.set(states[0])
            self.state_b_var.set(states[1] if len(states) > 1 else states[0])
            self.coverage_heatmap_state_var.set(states[0])
        self.summary_label.config(
            text=f"States: {len(states)} | Peptides: {len(self.pool.peptides)} | "
            f"Timepoints: {', '.join(f'{value:g}s' for value in self.pool.timepoints)} | "
            f"Full-D: {'available' if self.pool.has_fulld else 'not found'}"
        )
        self._refresh_coverage_table()
        self.status_var.set("解析条件を選択してください")

    def _update_fulld_availability(self) -> None:
        if self.pool is None:
            return
        if self.pool.has_fulld:
            self.fulld_value_radio.config(state="normal")
            self.backexchange_check.config(state="normal")
            projection_values = ("% theoretical MaxD", "% Full-D")
            self.heatmap_projection_normalization["values"] = projection_values
            self.coverage_heatmap_normalization["values"] = projection_values
            return

        self.fulld_value_radio.config(state="disabled")
        self.backexchange_check.config(state="disabled")
        projection_values = ("% theoretical MaxD",)
        self.heatmap_projection_normalization["values"] = projection_values
        self.coverage_heatmap_normalization["values"] = projection_values
        if self.heatmap_projection_normalization_var.get() == "% Full-D":
            self.heatmap_projection_normalization_var.set("% theoretical MaxD")
        if self.coverage_heatmap_normalization_var.get() == "% Full-D":
            self.coverage_heatmap_normalization_var.set("% theoretical MaxD")
        if self.normalization_var.get() == "fulld_percent":
            self.normalization_var.set("raw")
        self.backexchange_var.set(False)
        self._append_log(
            "Full-Dデータが見つかりません。ValueをRaw #Dに切り替え、"
            "% Full-D observedとBack Exchangeを無効化しました。"
        )

    def _choose_output(self) -> None:
        path = filedialog.askdirectory()
        if path:
            self.output_var.set(path)

    def _append_log(self, text: str) -> None:
        self.log.config(state="normal")
        self.log.insert("end", text + "\n")
        self.log.see("end")
        self.log.config(state="disabled")

    def _float(self, value: str, label: str, minimum: float = 0.0) -> float:
        try:
            number = float(value)
        except ValueError as exc:
            raise ValueError(f"{label} must be numeric") from exc
        if number < minimum:
            raise ValueError(f"{label} must be >= {minimum}")
        return number

    def _int(self, value: str, label: str, minimum: int = 1) -> int:
        try:
            number = int(value)
        except ValueError as exc:
            raise ValueError(f"{label} must be an integer") from exc
        if number < minimum:
            raise ValueError(f"{label} must be >= {minimum}")
        return number

    def _plot_options(self) -> PlotOptions:
        return PlotOptions(
            dpi=self._int(self.dpi_var.get(), "DPI", 72),
            figure_width=self._float(
                self.figure_width_var.get(), "Figure width", 2.0
            ),
            figure_height=self._float(
                self.figure_height_var.get(), "Figure height", 2.0
            ),
            font_family=self.font_family_var.get().strip() or "Arial",
            title_size=self._int(self.title_size_var.get(), "Title size", 1),
            axis_label_size=self._int(self.axis_size_var.get(), "Axis label size", 1),
            tick_size=self._int(self.tick_size_var.get(), "Tick size", 1),
            legend_size=self._int(self.legend_size_var.get(), "Legend size", 1),
            show_title=self.show_title_var.get(),
            show_x_label=self.show_x_label_var.get(),
            show_y_label=self.show_y_label_var.get(),
            show_legend=self.show_legend_var.get(),
            show_grid=self.show_grid_var.get(),
            uptake_color_a=self.uptake_color_a_var.get(),
            uptake_color_b=self.uptake_color_b_var.get(),
            uptake_marker_a=self.uptake_marker_a_var.get(),
            uptake_marker_b=self.uptake_marker_b_var.get(),
            uptake_log_x=self.uptake_log_x_var.get(),
            uptake_line_width=self._float(
                self.uptake_line_width_var.get(), "Uptake line width", 0.1
            ),
            uptake_show_errorbars=self.uptake_show_errorbars_var.get(),
            uptake_y_axis_mode=(
                "minimum_range"
                if self.uptake_y_axis_mode_var.get() == "Minimum visual range"
                else "matplotlib"
            ),
            uptake_raw_minimum_range=self._float(
                self.uptake_raw_minimum_range_var.get(),
                "Raw #D minimum range",
                0.01,
            ),
            uptake_percent_minimum_range=self._float(
                self.uptake_percent_minimum_range_var.get(),
                "Percent minimum range",
                0.01,
            ),
            uptake_lower_padding_percent=self._float(
                self.uptake_lower_padding_var.get(),
                "Uptake lower padding",
                0.0,
            ),
            uptake_upper_padding_percent=self._float(
                self.uptake_upper_padding_var.get(),
                "Uptake upper padding",
                0.0,
            ),
            woods_positive_color=self.woods_positive_var.get(),
            woods_negative_color=self.woods_negative_var.get(),
            woods_nonsignificant_color=self.woods_nonsig_var.get(),
            woods_error_color=self.woods_error_var.get(),
            woods_line_width=self._float(
                self.woods_line_width_var.get(), "WOODs line width", 0.1
            ),
            woods_show_errorbars=self.woods_show_errorbars_var.get(),
            significance_threshold=self._float(
                self.significance_var.get(), "Significance threshold", 0.0
            ),
            woods_sum_threshold_mode=(
                "linear"
                if self.woods_sum_threshold_mode_var.get().startswith("timepoints")
                else "sqrt"
            ),
            woods_y_limit=self._float(
                self.woods_y_limit_var.get(), "WOODs Y limit", 0.0
            ),
            heatmap_cmap=self.heatmap_cmap_var.get(),
            heatmap_limit=self._float(
                self.heatmap_limit_var.get(), "Heat map color limit", 0.0
            ),
            heatmap_white_threshold=self._float(
                self.heatmap_white_threshold_var.get(),
                "Heat map white threshold",
                0.0,
            ),
            heatmap_rows_per_page=self._int(
                self.heatmap_rows_var.get(), "Heat map rows per page", 5
            ),
            heatmap_y_label_format={
                "Start_End": "range",
                "Start_End + sequence": "range_sequence",
                "StartAA_EndAA": "terminal",
            }[self.heatmap_y_label_var.get()],
            heatmap_display_level=(
                "residue"
                if self.heatmap_display_level_var.get()
                == "Apparent residue-level"
                else "peptide"
            ),
            backexchange_color=self.backexchange_color_var.get(),
            backexchange_hist_color=self.backexchange_hist_color_var.get(),
            backexchange_bin_width=self._float(
                self.backexchange_bin_width_var.get(),
                "Back Exchange histogram bin width",
                0.1,
            ),
            backexchange_show_errorbars=(
                self.backexchange_show_errorbars_var.get()
            ),
            volcano_positive_color=self.volcano_positive_color_var.get(),
            volcano_negative_color=self.volcano_negative_color_var.get(),
            volcano_nonsignificant_color=(
                self.volcano_nonsignificant_color_var.get()
            ),
            volcano_boundary_color=self.volcano_boundary_color_var.get(),
            volcano_shade_significant_regions=(
                self.volcano_shade_regions_var.get()
            ),
            volcano_region_alpha=self._probability(
                self.volcano_region_alpha_var.get(),
                "Volcano region opacity",
            ),
            coverage_peptide_color=self.coverage_peptide_color_var.get(),
            coverage_residue_color=self.coverage_residue_color_var.get(),
            coverage_residues_per_row=self._int(
                self.coverage_residues_per_row_var.get(),
                "Coverage residues per row",
                10,
            ),
            coverage_blocks_per_page=self._int(
                self.coverage_blocks_per_page_var.get(),
                "Coverage blocks per page",
                1,
            ),
            coverage_show_sequence=self.coverage_show_sequence_var.get(),
            coverage_show_heatmap=self.coverage_show_heatmap_var.get(),
            coverage_heatmap_cmap=self.coverage_heatmap_cmap_var.get(),
        )

    @staticmethod
    def _projection_normalization(selection: str) -> str:
        return (
            "fulld_percent"
            if selection == "% Full-D"
            else "theoretical_percent"
        )

    def _probability(self, value: str, label: str) -> float:
        number = self._float(value, label, 0.0)
        if number <= 0 or number >= 1:
            raise ValueError(f"{label} must be > 0 and < 1")
        return number

    def _statistical_options(self) -> StatisticalOptions:
        replicate_n = self._int(
            self.replicate_n_var.get(), "Replicate N override", 0
        )
        welch_sum_method = {
            "SEsum: sqrt(sum(SE_i^2)); df=sum(df_i)": "propagated_se",
            "RMS SE x sqrt(timepoints); df x timepoints": "rms_timepoint_se",
            "RMS SE x timepoints (HDX style)": "linear_se",
        }[self.welch_sum_method_var.get()]
        student_sum_method = {
            "SDsum/SEsum: sqrt(sum(SE_i^2)); df=sum(df_i)": "propagated_sd",
            "RMS pooled SE x timepoints (HDX style)": "linear_sd",
        }[self.student_sum_method_var.get()]
        return StatisticalOptions(
            statistical_method=self.statistical_method_var.get(),
            welch_sum_method=welch_sum_method,
            student_sum_method=student_sum_method,
            welch_test=self.welch_test_var.get(),
            student_equal_variance_test=self.student_test_var.get(),
            f_guided_test=self.f_guided_test_var.get(),
            t_alpha=self._probability(self.t_alpha_var.get(), "t-test alpha"),
            f_alpha=self._probability(self.f_alpha_var.get(), "F-test alpha"),
            replicate_n_override=replicate_n,
            consecutive_timepoints=self._int(
                self.consecutive_var.get(),
                "Required consecutive timepoints",
                1,
            ),
        )

    def _run(self) -> None:
        if self.pool is None:
            messagebox.showwarning("Input", "PeptidePOOL CSVを選択してください")
            return
        if not self.pool.has_fulld:
            if self.normalization_var.get() == "fulld_percent":
                self.normalization_var.set("raw")
            self.backexchange_var.set(False)
        state_a = self.state_a_var.get()
        state_b = self.state_b_var.get()
        if (
            self.woods_var.get()
            or self.heatmap_var.get()
            or self.significance_analysis_var.get()
            or self.volcano_var.get()
            or (
                self.uptake_var.get()
                and self.uptake_test_method_var.get() != "None"
            )
        ) and state_a == state_b:
            messagebox.showwarning("States", "比較解析では異なるState A/Bを選択してください")
            return
        if not any(
            (
                self.uptake_var.get(),
                self.woods_var.get(),
                self.heatmap_var.get(),
                self.backexchange_var.get(),
                self.significance_analysis_var.get(),
                self.volcano_var.get(),
                self.coverage_var.get(),
            )
        ):
            messagebox.showwarning("Outputs", "少なくとも1つの解析を選択してください")
            return
        if self.coverage_var.get() and not self.fasta_records:
            messagebox.showwarning(
                "Sequence coverage map",
                "Sequence coverage mapタブでFASTAを選択してください",
            )
            return
        if (
            self.coverage_var.get()
            and self.coverage_show_heatmap_var.get()
            and not self.coverage_heatmap_state_var.get()
        ):
            messagebox.showwarning(
                "Sequence coverage map",
                "Coverage Heat mapに使用するStateを選択してください",
            )
            return
        try:
            options = self._plot_options()
            statistical_options = (
                self._statistical_options()
                if (
                    self.significance_analysis_var.get()
                    or self.volcano_var.get()
                    or (
                        self.uptake_var.get()
                        and self.uptake_test_method_var.get() != "None"
                    )
                    or (
                        self.woods_var.get()
                        and self.significance_method_var.get()
                        != "Manual threshold"
                    )
                )
                else StatisticalOptions()
            )
        except ValueError as exc:
            messagebox.showerror("Advanced options", str(exc))
            return
        if self.significance_analysis_var.get() and not any(
            (
                statistical_options.statistical_method
                in ("Welch T-test", "Students T-test", "F-test"),
            )
        ):
            messagebox.showwarning(
                "Significance tests", "少なくとも1つの検定方法を選択してください"
            )
            return
        try:
            uptake_test_alpha = self._probability(
                self.uptake_test_alpha_var.get(), "Uptake test alpha"
            )
            volcano_test_alpha = self._probability(
                self.volcano_test_alpha_var.get(), "Volcano test alpha"
            )
        except ValueError as exc:
            messagebox.showerror("Plot statistical tests", str(exc))
            return
        significance_modes = []
        if self.significance_basic_value_var.get():
            significance_modes.append(self.normalization_var.get())
        if self.significance_raw_value_var.get():
            significance_modes.append("raw")
        significance_modes = list(dict.fromkeys(significance_modes))
        if (
            self.significance_analysis_var.get() or self.volcano_var.get()
        ) and not significance_modes:
            messagebox.showwarning(
                "Significance tests", "少なくとも1つのAnalysis valueを選択してください"
            )
            return

        config = {
            "output": Path(self.output_var.get()),
            "state_a": state_a,
            "state_b": state_b,
            "normalization": self.normalization_var.get(),
            "uptake": self.uptake_var.get(),
            "woods": self.woods_var.get(),
            "heatmap": self.heatmap_var.get(),
            "backexchange": self.backexchange_var.get(),
            "significance_analysis": self.significance_analysis_var.get(),
            "volcano": self.volcano_var.get(),
            "coverage": self.coverage_var.get(),
            "fasta_records": list(self.fasta_records),
            "coverage_heatmap_state": self.coverage_heatmap_state_var.get(),
            "coverage_heatmap_normalization": self._projection_normalization(
                self.coverage_heatmap_normalization_var.get()
            ),
            "heatmap_normalization": self._projection_normalization(
                self.heatmap_projection_normalization_var.get()
            ),
            "significance_modes": significance_modes,
            "options": options,
            "statistical_options": statistical_options,
            "significance_method": self.significance_method_var.get(),
            "uptake_test_method": self.uptake_test_method_var.get(),
            "uptake_test_alpha": uptake_test_alpha,
            "volcano_test_method": self.volcano_test_method_var.get(),
            "volcano_test_alpha": volcano_test_alpha,
        }
        self.run_button.config(state="disabled")
        self.status_var.set("解析中...")
        threading.Thread(target=self._worker, args=(config,), daemon=True).start()

    def _worker(self, config: dict) -> None:
        try:
            output = config["output"]
            output.mkdir(parents=True, exist_ok=True)
            selected_states = list(
                dict.fromkeys([config["state_a"], config["state_b"]])
            )
            mode = config["normalization"]
            options = config["options"]
            if (
                config["significance_analysis"]
                or config["woods"]
                or config["volcano"]
            ):
                self._log_statistical_limits(
                    config["state_a"],
                    config["state_b"],
                    mode,
                    config["statistical_options"],
                )
            if config["coverage"]:
                coverage_path = output / "sequence_coverage_map.pdf"
                pages, statistics = export_sequence_coverage_pdf(
                    self.pool,
                    config["fasta_records"],
                    coverage_path,
                    options,
                    config["coverage_heatmap_state"],
                    config["coverage_heatmap_normalization"],
                )
                coverage_csv = output / "sequence_coverage_statistics.csv"
                export_sequence_coverage_csv(statistics, coverage_csv)
                self.events.put(
                    (
                        "log",
                        f"Sequence coverage map: {pages} pages -> {coverage_path}",
                    )
                )
                self.events.put(
                    (
                        "log",
                        f"Sequence coverage statistics -> {coverage_csv}",
                    )
                )
            if config["uptake"]:
                path = output / "all_peptides_uptake.pdf"
                count = export_uptake_pdf(
                    self.pool,
                    selected_states,
                    mode,
                    path,
                    options,
                    config["statistical_options"],
                    config["uptake_test_method"],
                    config["uptake_test_alpha"],
                )
                self.events.put(("log", f"Uptake PDF: {count} pages -> {path}"))
            if config["woods"]:
                woods_options = self._resolved_plot_options(
                    options,
                    config["state_a"],
                    config["state_b"],
                    mode,
                    config["statistical_options"],
                    config["significance_method"],
                )
                path = output / f"woods_{config['state_b']}_minus_{config['state_a']}.pdf"
                count = export_woods_pdf(
                    self.pool,
                    config["state_a"],
                    config["state_b"],
                    mode,
                    path,
                    woods_options,
                )
                self.events.put(("log", f"WOODs PDF: {count} pages -> {path}"))
            if config["heatmap"]:
                path = output / f"heatmap_{config['state_b']}_minus_{config['state_a']}.pdf"
                heatmap_mode = (
                    config["heatmap_normalization"]
                    if options.heatmap_display_level == "residue"
                    else mode
                )
                count = export_heatmap_pdf(
                    self.pool,
                    config["state_a"],
                    config["state_b"],
                    heatmap_mode,
                    path,
                    options,
                )
                heatmap_unit = (
                    "projected residues"
                    if options.heatmap_display_level == "residue"
                    else "peptides"
                )
                self.events.put(
                    ("log", f"Heat map: {count} {heatmap_unit} -> {path}")
                )
            if config["backexchange"]:
                path = output / "peptide_level_back_exchange.pdf"
                count = export_backexchange_pdf(
                    self.pool, selected_states, path, options
                )
                self.events.put(
                    ("log", f"Back Exchange PDF: {count} pages -> {path}")
                )
                bx_csv = output / "peptide_level_back_exchange.csv"
                rows = export_backexchange_csv(
                    self.pool, selected_states, bx_csv
                )
                self.events.put(
                    ("log", f"Back Exchange data: {rows} rows -> {bx_csv}")
                )
            if config["significance_analysis"]:
                for significance_mode in config["significance_modes"]:
                    suffix = {
                        "fulld_percent": "fullD_percent",
                        "theoretical_percent": "theoretical_percent",
                        "raw": "raw_D_no_fullD_correction",
                    }[significance_mode]
                    analysis_path = output / f"significance_analysis_{suffix}.csv"
                    sum_path = output / f"significance_sum_ci_{suffix}.csv"
                    region_path = (
                        output / f"significant_regions_{suffix}.csv"
                    )
                    rows, sum_rows = export_significance_analysis(
                        self.pool,
                        config["state_a"],
                        config["state_b"],
                        significance_mode,
                        analysis_path,
                        sum_path,
                        config["statistical_options"],
                        region_path,
                    )
                    self.events.put(
                        (
                            "log",
                            f"Significance tests ({suffix}): "
                            f"{rows} rows -> {analysis_path}",
                        )
                    )
                    self.events.put(
                        (
                            "log",
                            f"Consecutive significant regions ({suffix}) "
                            f"-> {region_path}",
                        )
                    )
                    self.events.put(
                        (
                            "log",
                            f"Sum confidence intervals ({suffix}): "
                            f"{sum_rows} rows -> {sum_path}",
                        )
                    )
            if config["volcano"]:
                for significance_mode in config["significance_modes"]:
                    suffix = {
                        "fulld_percent": "fullD_percent",
                        "theoretical_percent": "theoretical_percent",
                        "raw": "raw_D_no_fullD_correction",
                    }[significance_mode]
                    volcano_path = output / f"volcano_{suffix}.pdf"
                    pages = export_volcano_pdf(
                        self.pool,
                        config["state_a"],
                        config["state_b"],
                        significance_mode,
                        volcano_path,
                        config["statistical_options"],
                        self._resolved_plot_options(
                            options,
                            config["state_a"],
                            config["state_b"],
                            significance_mode,
                            config["statistical_options"],
                            config["significance_method"],
                        ),
                        config["volcano_test_method"],
                        config["volcano_test_alpha"],
                    )
                    self.events.put(
                        (
                            "log",
                            f"Volcano plots ({suffix}): "
                            f"{pages} pages -> {volcano_path}",
                        )
                    )
            if config["woods"] or config["heatmap"]:
                csv_path = (
                    output
                    / f"difference_{config['state_b']}_minus_{config['state_a']}.csv"
                )
                export_difference_csv(
                    self.pool,
                    config["state_a"],
                    config["state_b"],
                    mode,
                    csv_path,
                )
                self.events.put(("log", f"Difference data -> {csv_path}"))
            self.events.put(("done", str(output)))
        except Exception:
            self.events.put(("error", traceback.format_exc()))

    def _resolved_plot_options(
        self,
        options: PlotOptions,
        state_a: str,
        state_b: str,
        normalization: str,
        statistical_options: StatisticalOptions,
        method: str,
    ) -> PlotOptions:
        if method == "Manual threshold":
            return options
        single, summed, rule = resolve_significance_cutoff(
            self.pool,
            state_a,
            state_b,
            normalization,
            statistical_options,
            method,
        )
        self.events.put(
            (
                "log",
                f"Significance ({method}, {normalization}): "
                f"single ±{single:.6g}, sum ±{summed:.6g} ({rule})",
            )
        )
        return replace(
            options,
            significance_threshold=single,
            significance_sum_threshold=summed,
        )

    def _log_statistical_limits(
        self,
        state_a: str,
        state_b: str,
        normalization: str,
        statistical_options: StatisticalOptions,
    ) -> None:
        limits = statistical_confidence_limits(
            self.pool,
            state_a,
            state_b,
            normalization,
            statistical_options,
        )
        if limits["method"] == "F-test":
            self.events.put(
                (
                    "log",
                    "F-test limits "
                    f"({normalization}): df=({limits['df_a']},{limits['df_b']}), "
                    f"F critical={float(limits['f_critical']):.6g}, "
                    f"F={float(limits['f_value']):.6g}, "
                    f"p={float(limits['f_p_value']):.6g}; "
                    f"{limits['recommendation']}",
                )
            )
            return
        self.events.put(
            (
                "log",
                f"{limits['method']} confidence limits ({normalization}): "
                f"single CL=±{float(limits['single_limit']):.6g}, "
                f"single df={float(limits['single_df']):.6g}, "
                f"single t={float(limits['single_critical']):.6g}; "
                f"sum CL=±{float(limits['sum_limit']):.6g}, "
                f"sum df={float(limits['sum_df']):.6g}, "
                f"sum t={float(limits['sum_critical']):.6g}; "
                f"{limits['sum_rule']}",
            )
        )

    def _poll_events(self) -> None:
        try:
            while True:
                kind, payload = self.events.get_nowait()
                if kind == "log":
                    self._append_log(payload)
                elif kind == "done":
                    self.status_var.set("完了")
                    self.run_button.config(state="normal")
                    messagebox.showinfo("完了", f"解析結果を保存しました\n{payload}")
                elif kind == "error":
                    self.status_var.set("エラー")
                    self.run_button.config(state="normal")
                    self._append_log(payload)
                    messagebox.showerror("解析エラー", payload.splitlines()[-1])
        except queue.Empty:
            pass
        self.after(150, self._poll_events)


if __name__ == "__main__":
    HDXApp().mainloop()
