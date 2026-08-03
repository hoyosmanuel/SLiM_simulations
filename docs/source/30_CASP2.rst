ESTE CóDIGO ES REIMPORTANTE MAL!!
=====================================================
1) Crear una visualizacion GAM y hacer los analisis de correlacion tempral
----------------------------------------------------------------------------

.. code-block:: bash

    cd /lustre/scratch/mhoyosro/project1/SLIM
    nano 02_compare_synchrony_PREVALENT_ORIGINS_COAL_S1_S2_with_GAM_clean.py

.. code-block:: SLIM

    #!/usr/bin/env python3
    
    """
    02_compare_synchrony_DIV-COAL_S1_S2_with_GAM.py
    
    Combined observed + GAM figure and split-local event extraction for Simulation 1 and Simulation 2.
    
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
                / "figures_combined_prevalent_origins"
                / "summary_tables"
            ),
        },
        "S2": {
            "label": "Simulation 2",
            "summary_dir": (
                SCRIPT_DIR
                / "tesis2_output"
                / "figures_combined_prevalent_origins"
                / "summary_tables"
            ),
        },
    }
    
    POPULATIONS = ["p2", "p3", "p4"]
    
    FINAL_GENERATION = 5000
    SPLIT_GENERATION = 1046
    MIN_SUPPORTED_REPLICATES = 10
    
    # Local window centred on the known population split.
    # Extrema are searched only within +/- 500 generations of the split,
    # so the analysis targets the split-associated feature rather than
    # plateaus, trajectory endpoints, or the later demographic event at 2500.
    EVENT_HALF_WIDTH = 500
    EVENT_WINDOW_MIN = SPLIT_GENERATION - EVENT_HALF_WIDTH
    EVENT_WINDOW_MAX = SPLIT_GENERATION + EVENT_HALF_WIDTH
    
    COALESCENCE_Y_MIN = 0
    COALESCENCE_Y_MAX = 600
    
    SHANNON_Y_MIN = 0
    SHANNON_Y_MAX = 1.45
    
    SHANNON_CENTRAL_STATISTIC = "mean"
    
    # Exclude the initialization bin (Generation_bin = 26) from the
    # Shannon GAM and split-local event analysis.
    EXCLUDE_FIRST_SHANNON_BIN = True
    
    # Change only these two values to run a different GAM configuration.
    N_SPLINES_SHANNON = 12
    N_SPLINES_COALESCENCE = 12
    SPLINE_ORDER = 3
    LAMBDA_GRID = np.logspace(-3, 3, 25)
    N_GAM_GRID = 1000
    
    DPI = 400
    
    # Separate colors make the two GAM trajectories easier to distinguish.
    COALESCENCE_GAM_COLOR = "#ff008d"
    COALESCENCE_GAM_HALO = "#ff9bd2"
    SHANNON_GAM_COLOR = "C0"
    SHANNON_GAM_HALO = "#A8D5A2"
    
    # Automatically propagated to folders, filenames, titles and diagnostics.
    SHANNON_STAT_TAG = SHANNON_CENTRAL_STATISTIC
    FIRST_BIN_TAG = (
        "withoutFirstShannonBin"
        if EXCLUDE_FIRST_SHANNON_BIN
        else "withFirstShannonBin"
    )
    
    GAM_CONFIG_TAG = (
        f"kShannon{N_SPLINES_SHANNON}_"
        f"kCoalescence{N_SPLINES_COALESCENCE}_"
        f"Shannon{SHANNON_STAT_TAG}_"
        f"{FIRST_BIN_TAG}"
    )
    
    OUTPUT_DIR = (
        SCRIPT_DIR
        / "figures_synchrony_PREVALENT_ORIGINS_COAL_S1_S2_with_GAM"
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
    
        if EXCLUDE_FIRST_SHANNON_BIN and not dataframe.empty:
            first_bin = float(dataframe["Generation_bin"].min())
            dataframe = dataframe.loc[
                dataframe["Generation_bin"] > first_bin
            ].reset_index(drop=True)
    
            print(
                f"  Excluded first Shannon bin "
                f"(Generation_bin={first_bin:g})"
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
            mean Shannon is fitted on its original scale.
    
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
    
    
    
    def extract_split_local_extreme(
        prediction: pd.DataFrame,
        trajectory: str,
    ) -> dict:
        """
        Extract the split-associated local extreme from a fitted GAM curve.
    
        The search is restricted to a fixed window centred on the known split:
            [SPLIT_GENERATION - EVENT_HALF_WIDTH,
             SPLIT_GENERATION + EVENT_HALF_WIDTH]
    
        Shannon:
            maximum fitted diversity within the local window.
    
        Coalescence:
            minimum fitted apparent coalescent Ne within the local window.
    
        This deliberately avoids global extrema and maximum-slope criteria,
        which can be dominated by plateaus, curve endpoints, or the later
        demographic event around generation 2500.
        """
        data = (
            prediction[["generation", "fit"]]
            .replace([np.inf, -np.inf], np.nan)
            .dropna()
            .sort_values("generation")
            .reset_index(drop=True)
        )
    
        local = data.loc[
            data["generation"].between(
                EVENT_WINDOW_MIN,
                EVENT_WINDOW_MAX,
            )
        ].copy()
    
        if local.empty:
            # No supported GAM predictions overlap the split window.
            # Keep the analysis running and record the event as non-estimable.
            return {
                f"{trajectory}_event_type": "not_estimable",
                f"{trajectory}_event_generation": np.nan,
                f"{trajectory}_event_fit": np.nan,
                f"{trajectory}_event_minus_split": np.nan,
                f"{trajectory}_absolute_distance_from_split": np.nan,
                f"{trajectory}_event_at_window_boundary": False,
                f"{trajectory}_event_estimable": False,
                f"{trajectory}_window_n_predictions": 0,
            }
    
        if trajectory == "shannon":
            event_row = local.loc[local["fit"].idxmax()]
            event_type = "local_maximum"
    
        elif trajectory == "coalescence":
            event_row = local.loc[local["fit"].idxmin()]
            event_type = "local_minimum"
    
        else:
            raise ValueError(
                f"Unknown trajectory: {trajectory}"
            )
    
        event_generation = float(event_row["generation"])
        event_fit = float(event_row["fit"])
    
        # A selected point at the search-window boundary is flagged because
        # it may indicate that no internal split-associated extremum was resolved.
        grid_step = float(
            np.nanmedian(
                np.diff(local["generation"].to_numpy(dtype=float))
            )
        )
    
        boundary_tolerance = max(2.0 * grid_step, 5.0)
    
        event_at_window_boundary = bool(
            event_generation <= EVENT_WINDOW_MIN + boundary_tolerance
            or event_generation >= EVENT_WINDOW_MAX - boundary_tolerance
        )
    
        return {
            f"{trajectory}_event_type": event_type,
            f"{trajectory}_event_generation": event_generation,
            f"{trajectory}_event_fit": event_fit,
            f"{trajectory}_event_minus_split":
                event_generation - SPLIT_GENERATION,
            f"{trajectory}_absolute_distance_from_split":
                abs(event_generation - SPLIT_GENERATION),
            f"{trajectory}_event_at_window_boundary":
                event_at_window_boundary,
            f"{trajectory}_event_estimable": True,
            f"{trajectory}_window_n_predictions": int(len(local)),
        }
    
    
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
    
        # Soft pink halo around the coalescence GAM.
        axis.plot(
            gam_x,
            gam_fit_display,
            color=COALESCENCE_GAM_HALO,
            linewidth=5.2,
            alpha=0.70,
            solid_capstyle="round",
            zorder=3.7,
        )
    
        axis.plot(
            gam_x,
            gam_fit_display,
            color=COALESCENCE_GAM_COLOR,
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
    
        # Soft halo around the Shannon GAM.
        axis.plot(
            gam_x,
            gam_fit,
            color=SHANNON_GAM_HALO,
            linewidth=5.2,
            alpha=0.70,
            solid_capstyle="round",
            zorder=3.7,
        )
    
        axis.plot(
            gam_x,
            gam_fit,
            color=SHANNON_GAM_COLOR,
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
    temporal_event_rows = []
    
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
    
            shannon_features = extract_split_local_extreme(
                shannon_gam,
                "shannon",
            )
    
            coalescence_features = extract_split_local_extreme(
                coalescence_gam,
                "coalescence",
            )
    
            shannon_estimable = bool(
                shannon_features["shannon_event_estimable"]
            )
            coalescence_estimable = bool(
                coalescence_features["coalescence_event_estimable"]
            )
            both_events_estimable = (
                shannon_estimable and coalescence_estimable
            )
            both_events_internal = (
                both_events_estimable
                and not shannon_features[
                    "shannon_event_at_window_boundary"
                ]
                and not coalescence_features[
                    "coalescence_event_at_window_boundary"
                ]
            )
    
            temporal_event_rows.append(
                {
                    "simulation": simulation,
                    "population": population,
                    **shannon_features,
                    **coalescence_features,
                    "split_generation": SPLIT_GENERATION,
                    "event_half_width": EVENT_HALF_WIDTH,
                    "event_window_min": EVENT_WINDOW_MIN,
                    "event_window_max": EVENT_WINDOW_MAX,
                    "coalescence_event_minus_shannon_event":
                        coalescence_features[
                            "coalescence_event_generation"
                        ] - shannon_features[
                            "shannon_event_generation"
                        ],
                    "absolute_coalescence_shannon_difference":
                        abs(
                            coalescence_features[
                                "coalescence_event_generation"
                            ] - shannon_features[
                                "shannon_event_generation"
                            ]
                        ),
                    "both_events_estimable": both_events_estimable,
                    "both_events_internal": both_events_internal,
                }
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
    
    
    temporal_events_file = (
        OUTPUT_DIR
        / f"S1_S2_GAM_{GAM_CONFIG_TAG}_temporal_events.csv"
    )
    
    temporal_events = pd.DataFrame(temporal_event_rows)
    
    temporal_events.to_csv(
        temporal_events_file,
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
        "GAM-smoothed temporal comparison of mean prevalent-TE origin diversity "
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
            "Shannon diversity of prevalent-TE origins",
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
            label="Observed Shannon mean",
        ),
        Line2D(
            [0],
            [0],
            color=COALESCENCE_GAM_COLOR,
            linewidth=2.2,
            label="Coalescence GAM smooth",
        ),
        Line2D(
            [0],
            [0],
            color=SHANNON_GAM_COLOR,
            linewidth=2.2,
            label="Shannon GAM smooth",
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
        ncol=6,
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
        / f"S1_S2_synchrony_PREVALENT_ORIGINS_COAL_with_GAM_{GAM_CONFIG_TAG}"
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
    print(f"Temporal events: {temporal_events_file}")
    
    print("\nTemporal event summary:")
    print(temporal_events.to_string(index=False))
