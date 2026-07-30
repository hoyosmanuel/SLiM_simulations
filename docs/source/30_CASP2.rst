
=====================================================
1) Crear una visualizacion
----------------------------

.. code-block:: bash

    nano 02_compare_synchrony_DIV-COAL_S1_S2_with_GAM.py

.. code-block:: SLIM

    #!/usr/bin/env python3
    
    """
    02_compare_synchrony_DIV-COAL_S1_S2_with_GAM.py
    
    Combined observed + GAM figure for Simulation 1 and Simulation 2.
    
    IMPORTANT CHANGE
    ----------------
    This version fits the GAM curves directly inside this script with:
    
        N_SPLINES_SHANNON = 6
        N_SPLINES_COALESCENCE = 6

    12 es la mejor configuaración

    Therefore, it no longer depends on prediction tables or diagnostics generated
    by 03_fit_gam_synchrony_curves.py.
    
    Run from:
        /lustre/scratch/mhoyosro/project1/SLIM/
    
    Required package:
        conda install -c conda-forge pygam
    
    Temporal orientation:
        generation 5000 at the left and generation 0 at the right.
    """
    
    from pathlib import Path
    import sys
    import warnings
    
    import numpy as np
    import pandas as pd
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D
    from matplotlib.patches import Patch
    
    try:
        from pygam import LinearGAM, s
    except ImportError as exc:
        raise SystemExit(
            "\nERROR: pygam is not installed in the active environment.\n\n"
            "Install it with:\n"
            "    conda install -c conda-forge pygam\n"
        ) from exc
    
    
    # ============================================================
    # CONFIGURATION
    # ============================================================
    
    SCRIPT_DIR = Path(__file__).resolve().parent
    
    SIMULATIONS = {
        "S1": {
            "label": "Simulation 1",
            "summary_dir": (
                SCRIPT_DIR
                / "tesis1_output"
                / "figures_combined_complete"
                / "summary_tables"
            ),
        },
        "S2": {
            "label": "Simulation 2",
            "summary_dir": (
                SCRIPT_DIR
                / "tesis2_output"
                / "figures_combined_complete"
                / "summary_tables"
            ),
        },
    }
    
    POPULATIONS = ["p2", "p3", "p4"]
    
    FINAL_GENERATION = 5000
    SPLIT_GENERATION = 1046
    MIN_SUPPORTED_REPLICATES = 10
    
    COALESCENCE_Y_MIN = 0
    COALESCENCE_Y_MAX = 600
    
    SHANNON_Y_MIN = 0
    SHANNON_Y_MAX = 1.45
    
    SHANNON_CENTRAL_STATISTIC = "median"
    
    # Change only these two values to run a different GAM configuration.
    N_SPLINES_SHANNON = 12
    N_SPLINES_COALESCENCE = 12
    SPLINE_ORDER = 3
    LAMBDA_GRID = np.logspace(-3, 3, 25)
    N_GAM_GRID = 1000
    
    DPI = 400
    
    # Automatically propagated to folders, filenames, titles and diagnostics.
    GAM_CONFIG_TAG = (
        f"kShannon{N_SPLINES_SHANNON}_"
        f"kCoalescence{N_SPLINES_COALESCENCE}"
    )
    
    OUTPUT_DIR = (
        SCRIPT_DIR
        / "figures_synchrony_DIV-COAL_S1_S2_with_GAM"
        / GAM_CONFIG_TAG
    )
    
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    
    
    # ============================================================
    # INPUT VALIDATION
    # ============================================================
    
    def require_columns(
        dataframe: pd.DataFrame,
        required_columns: list[str],
        filename: Path,
    ) -> None:
        """Check that all required columns are present."""
    
        missing = [
            column
            for column in required_columns
            if column not in dataframe.columns
        ]
    
        if missing:
            raise ValueError(
                f"\nMissing required columns:\n"
                f"  File: {filename}\n"
                f"  Missing: {missing}\n"
                f"  Found: {list(dataframe.columns)}"
            )
    
    
    def read_shannon_summary(
        simulation: str,
        population: str,
    ) -> pd.DataFrame:
        """Read one Shannon summary table."""
    
        summary_dir = SIMULATIONS[simulation]["summary_dir"]
    
        filename = summary_dir / (
            f"{simulation}_{population}_shannon_summary.csv"
        )
    
        if not filename.exists():
            raise FileNotFoundError(
                f"\nShannon summary not found:\n{filename}"
            )
    
        dataframe = pd.read_csv(filename)
    
        required = [
            "Generation_bin",
            "median",
            "mean",
            "lo",
            "hi",
            "n",
        ]
    
        require_columns(dataframe, required, filename)
    
        for column in required:
            dataframe[column] = pd.to_numeric(
                dataframe[column],
                errors="coerce",
            )
    
        dataframe = dataframe.dropna(
            subset=[
                "Generation_bin",
                SHANNON_CENTRAL_STATISTIC,
                "lo",
                "hi",
                "n",
            ]
        ).copy()
    
        dataframe = (
            dataframe.sort_values("Generation_bin")
            .drop_duplicates("Generation_bin")
            .reset_index(drop=True)
        )
    
        return dataframe
    
    
    def read_coalescence_summary(
        simulation: str,
        population: str,
    ) -> pd.DataFrame:
        """Read one supported pair-coalescence summary table."""
    
        summary_dir = SIMULATIONS[simulation]["summary_dir"]
    
        filename = summary_dir / (
            f"{simulation}_{population}_"
            "coalescence_summary_supported.csv"
        )
    
        if not filename.exists():
            raise FileNotFoundError(
                f"\nSupported coalescence summary not found:\n{filename}"
            )
    
        dataframe = pd.read_csv(filename)
    
        required = [
            "generation_slim",
            "median",
            "lo",
            "hi",
            "n",
        ]
    
        require_columns(dataframe, required, filename)
    
        for column in required:
            dataframe[column] = pd.to_numeric(
                dataframe[column],
                errors="coerce",
            )
    
        dataframe = dataframe.dropna(
            subset=[
                "generation_slim",
                "median",
                "lo",
                "hi",
                "n",
            ]
        ).copy()
    
        dataframe = dataframe.loc[
            (dataframe["n"] >= MIN_SUPPORTED_REPLICATES)
            & (dataframe["median"] > 0)
        ].copy()
    
        dataframe = (
            dataframe.sort_values("generation_slim")
            .drop_duplicates("generation_slim")
            .reset_index(drop=True)
        )
    
        return dataframe
    
    
    def validate_directories() -> None:
        """Stop early if an expected summary directory is missing."""
    
        missing = []
    
        for simulation, config in SIMULATIONS.items():
            summary_dir = config["summary_dir"]
    
            if not summary_dir.exists():
                missing.append(f"{simulation}: {summary_dir}")
    
        if missing:
            formatted = "\n".join(f"  {item}" for item in missing)
    
            sys.exit(
                "\nERROR: one or more required directories "
                f"do not exist:\n{formatted}\n"
            )
    
    
    # ============================================================
    # GAM FITTING
    # ============================================================
    
    def extract_lambda(gam: LinearGAM) -> float:
        """Return the selected smoothing parameter as a scalar."""
    
        return float(
            np.asarray(gam.lam, dtype=float).ravel()[0]
        )
    
    
    def fit_gam(
        dataframe: pd.DataFrame,
        trajectory: str,
    ) -> tuple[pd.DataFrame, float, float]:
        """
        Fit one penalized GAM.
    
        Shannon:
            median Shannon is fitted on its original scale.
    
        Coalescence:
            log(median Ne) is fitted and predictions are back-transformed.
    
        Returns:
            prediction dataframe
            selected lambda
            effective degrees of freedom
        """
    
        if trajectory == "shannon":
            x = dataframe["Generation_bin"].to_numpy(dtype=float)
            y_original = dataframe[
                SHANNON_CENTRAL_STATISTIC
            ].to_numpy(dtype=float)
            y_model = y_original
            n_splines = N_SPLINES_SHANNON
    
        elif trajectory == "coalescence":
            x = dataframe["generation_slim"].to_numpy(dtype=float)
            y_original = dataframe["median"].to_numpy(dtype=float)
            y_model = np.log(y_original)
            n_splines = N_SPLINES_COALESCENCE
    
        else:
            raise ValueError(
                f"Unknown trajectory: {trajectory}"
            )
    
        if len(x) < n_splines:
            raise ValueError(
                f"Not enough observations for {trajectory}: "
                f"{len(x)} points for {n_splines} splines."
            )
    
        X = x.reshape(-1, 1)
    
        gam = LinearGAM(
            s(
                0,
                n_splines=n_splines,
                spline_order=SPLINE_ORDER,
            ),
            fit_intercept=True,
        )
    
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
    
            gam.gridsearch(
                X,
                y_model,
                lam=LAMBDA_GRID,
                progress=False,
            )
    
        generation_grid = np.linspace(
            float(np.min(x)),
            float(np.max(x)),
            N_GAM_GRID,
        )
    
        X_grid = generation_grid.reshape(-1, 1)
    
        fit_model_scale = gam.predict(X_grid)
    
        if trajectory == "coalescence":
            fit = np.exp(fit_model_scale)
        else:
            fit = fit_model_scale
    
        prediction = pd.DataFrame(
            {
                "generation": generation_grid,
                "fit": fit,
            }
        )
    
        selected_lambda = extract_lambda(gam)
        edf = float(gam.statistics_["edof"])
    
        return prediction, selected_lambda, edf
    
    
    # ============================================================
    # AXIS FORMATTING
    # ============================================================
    
    def configure_common_axis(axis: plt.Axes) -> None:
        """Apply shared axis formatting."""
    
        axis.set_xlim(FINAL_GENERATION, 0)
    
        axis.axvline(
            SPLIT_GENERATION,
            color="0.35",
            linestyle="--",
            linewidth=1.0,
            zorder=5,
        )
    
        axis.grid(
            axis="y",
            linewidth=0.5,
            alpha=0.22,
        )
    
        axis.spines["top"].set_visible(False)
        axis.spines["right"].set_visible(False)
    
        axis.tick_params(
            axis="both",
            direction="out",
            labelsize=8,
            length=3.5,
        )
    
    
    def plot_coalescence(
        axis: plt.Axes,
        dataframe: pd.DataFrame,
        gam_dataframe: pd.DataFrame,
        gam_lambda: float,
        gam_edf: float,
    ) -> None:
        """Plot observed coalescence, empirical interval and k=6 GAM."""
    
        if dataframe.empty:
            axis.text(
                0.5,
                0.5,
                "No supported coalescence bins",
                transform=axis.transAxes,
                ha="center",
                va="center",
                fontsize=9,
            )
    
            axis.set_ylim(
                COALESCENCE_Y_MIN,
                COALESCENCE_Y_MAX,
            )
    
            configure_common_axis(axis)
            return
    
        x = dataframe["generation_slim"].to_numpy(dtype=float)
        median = dataframe["median"].to_numpy(dtype=float)
        lo = dataframe["lo"].to_numpy(dtype=float)
        hi = dataframe["hi"].to_numpy(dtype=float)
    
        lo_display = np.clip(
            lo,
            COALESCENCE_Y_MIN,
            COALESCENCE_Y_MAX,
        )
    
        hi_display = np.clip(
            hi,
            COALESCENCE_Y_MIN,
            COALESCENCE_Y_MAX,
        )
    
        axis.fill_between(
            x,
            lo_display,
            hi_display,
            step="mid",
            color="0.85",
            alpha=0.55,
            linewidth=0,
            zorder=1,
        )
    
        axis.step(
            x,
            median,
            where="mid",
            color="0.15",
            linewidth=1.05,
            alpha=0.80,
            zorder=3,
        )
    
        gam_x = gam_dataframe["generation"].to_numpy(dtype=float)
    
        gam_fit_display = np.clip(
            gam_dataframe["fit"].to_numpy(dtype=float),
            COALESCENCE_Y_MIN,
            COALESCENCE_Y_MAX,
        )
    
        # Soft green halo.
        axis.plot(
            gam_x,
            gam_fit_display,
            color="#A8D5A2",
            linewidth=5.2,
            alpha=0.70,
            solid_capstyle="round",
            zorder=3.7,
        )
    
        axis.plot(
            gam_x,
            gam_fit_display,
            color="C0",
            linewidth=2.2,
            solid_capstyle="round",
            zorder=4,
        )
    
        axis.text(
            0.02,
            0.78,
            (
                f"k={N_SPLINES_COALESCENCE} | "
                f"λ={gam_lambda:.3g} | edf={gam_edf:.2f}"
            ),
            transform=axis.transAxes,
            ha="left",
            va="top",
            fontsize=8.5,
        )
    
        axis.set_ylim(
            COALESCENCE_Y_MIN,
            COALESCENCE_Y_MAX,
        )
    
        configure_common_axis(axis)
    
    
    def plot_shannon(
        axis: plt.Axes,
        dataframe: pd.DataFrame,
        gam_dataframe: pd.DataFrame,
        gam_lambda: float,
        gam_edf: float,
    ) -> None:
        """Plot observed Shannon, empirical interval and k=6 GAM."""
    
        x = dataframe["Generation_bin"].to_numpy(dtype=float)
    
        center = dataframe[
            SHANNON_CENTRAL_STATISTIC
        ].to_numpy(dtype=float)
    
        lo = dataframe["lo"].to_numpy(dtype=float)
        hi = dataframe["hi"].to_numpy(dtype=float)
    
        axis.fill_between(
            x,
            lo,
            hi,
            color="0.85",
            alpha=0.55,
            linewidth=0,
            zorder=1,
        )
    
        axis.plot(
            x,
            center,
            color="0.15",
            linewidth=0.80,
            marker="o",
            markersize=2.3,
            markeredgewidth=0,
            alpha=0.80,
            zorder=3,
        )
    
        gam_x = gam_dataframe["generation"].to_numpy(dtype=float)
        gam_fit = gam_dataframe["fit"].to_numpy(dtype=float)
    
        # Soft green halo.
        axis.plot(
            gam_x,
            gam_fit,
            color="#A8D5A2",
            linewidth=5.2,
            alpha=0.70,
            solid_capstyle="round",
            zorder=3.7,
        )
    
        axis.plot(
            gam_x,
            gam_fit,
            color="C0",
            linewidth=2.2,
            solid_capstyle="round",
            zorder=4,
        )
    
        axis.text(
            0.02,
            0.90,
            (
                f"k={N_SPLINES_SHANNON} | "
                f"λ={gam_lambda:.3g} | edf={gam_edf:.2f}"
            ),
            transform=axis.transAxes,
            ha="left",
            va="top",
            fontsize=8.5,
        )
    
        axis.set_ylim(
            SHANNON_Y_MIN,
            SHANNON_Y_MAX,
        )
    
        configure_common_axis(axis)
    
    
    # ============================================================
    # LOAD DATA AND FIT GAMs
    # ============================================================
    
    validate_directories()
    
    datasets = {}
    
    diagnostic_rows = []
    
    for simulation in SIMULATIONS:
        datasets[simulation] = {}
    
        for population in POPULATIONS:
            print(
                f"\nReading and fitting {simulation} {population}"
            )
    
            shannon = read_shannon_summary(
                simulation,
                population,
            )
    
            coalescence = read_coalescence_summary(
                simulation,
                population,
            )
    
            shannon_gam, shannon_lambda, shannon_edf = fit_gam(
                shannon,
                "shannon",
            )
    
            coalescence_gam, coalescence_lambda, coalescence_edf = fit_gam(
                coalescence,
                "coalescence",
            )
    
            datasets[simulation][population] = {
                "shannon": shannon,
                "coalescence": coalescence,
                "shannon_gam": shannon_gam,
                "coalescence_gam": coalescence_gam,
                "shannon_lambda": shannon_lambda,
                "shannon_edf": shannon_edf,
                "coalescence_lambda": coalescence_lambda,
                "coalescence_edf": coalescence_edf,
            }
    
            diagnostic_rows.extend(
                [
                    {
                        "simulation": simulation,
                        "population": population,
                        "trajectory": "shannon",
                        "n_splines": N_SPLINES_SHANNON,
                        "lambda": shannon_lambda,
                        "effective_degrees_of_freedom": shannon_edf,
                        "n_observations": len(shannon),
                    },
                    {
                        "simulation": simulation,
                        "population": population,
                        "trajectory": "coalescence",
                        "n_splines": N_SPLINES_COALESCENCE,
                        "lambda": coalescence_lambda,
                        "effective_degrees_of_freedom": coalescence_edf,
                        "n_observations": len(coalescence),
                    },
                ]
            )
    
            print(
                f"  Shannon:     n={len(shannon)}, "
                f"lambda={shannon_lambda:.6g}, edf={shannon_edf:.3f}"
            )
    
            print(
                f"  Coalescence: n={len(coalescence)}, "
                f"lambda={coalescence_lambda:.6g}, "
                f"edf={coalescence_edf:.3f}"
            )
    
    
    diagnostics_file = (
        OUTPUT_DIR
        / f"S1_S2_GAM_{GAM_CONFIG_TAG}_diagnostics.csv"
    )
    
    pd.DataFrame(diagnostic_rows).to_csv(
        diagnostics_file,
        index=False,
    )
    
    
    # ============================================================
    # CREATE COMBINED FIGURE
    # ============================================================
    
    figure, axes = plt.subplots(
        nrows=6,
        ncols=2,
        figsize=(15.5, 16.5),
        sharex=True,
        sharey="row",
        gridspec_kw={
            "height_ratios": [
                1.0,
                0.72,
                1.0,
                0.72,
                1.0,
                0.72,
            ],
            "hspace": 0.10,
            "wspace": 0.08,
        },
    )
    
    figure.suptitle(
        "GAM-smoothed temporal comparison of prevalent mobilome diversity "
        "and pair-coalescence history "
        f"(k Shannon = {N_SPLINES_SHANNON}; "
        f"k coalescence = {N_SPLINES_COALESCENCE})",
        fontsize=16,
        fontweight="bold",
        y=0.985,
    )
    
    simulation_order = ["S1", "S2"]
    
    for column_index, simulation in enumerate(simulation_order):
        axes[0, column_index].set_title(
            SIMULATIONS[simulation]["label"],
            fontsize=13,
            fontweight="bold",
            pad=12,
        )
    
    
    for population_index, population in enumerate(POPULATIONS):
    
        coalescence_row = population_index * 2
        shannon_row = coalescence_row + 1
    
        for column_index, simulation in enumerate(simulation_order):
    
            coalescence_axis = axes[
                coalescence_row,
                column_index,
            ]
    
            shannon_axis = axes[
                shannon_row,
                column_index,
            ]
    
            result = datasets[simulation][population]
    
            plot_coalescence(
                coalescence_axis,
                result["coalescence"],
                result["coalescence_gam"],
                result["coalescence_lambda"],
                result["coalescence_edf"],
            )
    
            plot_shannon(
                shannon_axis,
                result["shannon"],
                result["shannon_gam"],
                result["shannon_lambda"],
                result["shannon_edf"],
            )
    
            coalescence_axis.text(
                0.02,
                0.90,
                f"Population {population}",
                transform=coalescence_axis.transAxes,
                ha="left",
                va="top",
                fontsize=10.5,
                fontweight="bold",
            )
    
            if shannon_row != 5:
                coalescence_axis.tick_params(
                    axis="x",
                    labelbottom=False,
                )
    
                shannon_axis.tick_params(
                    axis="x",
                    labelbottom=False,
                )
    
    
    # ============================================================
    # LABELS
    # ============================================================
    
    for population_index in range(len(POPULATIONS)):
    
        coalescence_row = population_index * 2
        shannon_row = coalescence_row + 1
    
        axes[coalescence_row, 0].set_ylabel(
            r"$N_e$ from pair coalescence",
            fontsize=9.5,
        )
    
        axes[shannon_row, 0].set_ylabel(
            "Shannon diversity",
            fontsize=9.5,
        )
    
    
    for column_index in range(2):
    
        axes[-1, column_index].set_xlabel(
            "SLiM generation",
            fontsize=10,
        )
    
        axes[-1, column_index].set_xticks(
            np.arange(
                FINAL_GENERATION,
                -1,
                -1000,
            )
        )
    
    
    # ============================================================
    # LEGEND
    # ============================================================
    
    legend_handles = [
        Line2D(
            [0],
            [0],
            color="0.15",
            linewidth=1.05,
            drawstyle="steps-mid",
            label="Observed coalescence median",
        ),
        Line2D(
            [0],
            [0],
            color="0.15",
            linewidth=0.80,
            marker="o",
            markersize=4,
            label="Observed Shannon median",
        ),
        Line2D(
            [0],
            [0],
            color="C0",
            linewidth=2.2,
            label="GAM smooth",
        ),
        Patch(
            facecolor="0.85",
            edgecolor="none",
            alpha=0.55,
            label="95% empirical interval",
        ),
        Line2D(
            [0],
            [0],
            color="0.35",
            linewidth=1.0,
            linestyle="--",
            label=(
                f"Population split: generation "
                f"{SPLIT_GENERATION}"
            ),
        ),
    ]
    
    figure.legend(
        handles=legend_handles,
        loc="upper center",
        bbox_to_anchor=(0.5, 0.958),
        ncol=5,
        frameon=False,
        fontsize=9,
    )
    
    figure.subplots_adjust(
        top=0.925,
        bottom=0.050,
        left=0.075,
        right=0.985,
    )
    
    
    # ============================================================
    # EXPORT
    # ============================================================
    
    output_stem = (
        OUTPUT_DIR
        / f"S1_S2_synchrony_DIV-COAL_with_GAM_{GAM_CONFIG_TAG}"
    )
    
    png_file = output_stem.with_suffix(".png")
    pdf_file = output_stem.with_suffix(".pdf")
    svg_file = output_stem.with_suffix(".svg")
    
    figure.savefig(
        png_file,
        dpi=DPI,
        bbox_inches="tight",
    )
    
    figure.savefig(
        pdf_file,
        bbox_inches="tight",
    )
    
    figure.savefig(
        svg_file,
        bbox_inches="tight",
    )
    
    plt.close(figure)
    
    print("\n" + "=" * 76)
    print("Combined GAM figure created successfully:")
    print(png_file)
    print(pdf_file)
    print(svg_file)
    print(f"Diagnostics: {diagnostics_file}")
    print("=" * 76)

