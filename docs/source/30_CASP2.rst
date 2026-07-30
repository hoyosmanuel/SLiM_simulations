
=====================================================
1) Crear una visualizacion
----------------------------

.. code-block:: bash

    nano 01_visualize_synchrony.py

.. code-block:: SLIM

  #!/usr/bin/env python3
  
  """
  01_visualize_synchrony_S1.py
  
  Exploratory comparison of Shannon diversity and pair-coalescence history
  for Simulation 1 only.
  
  Layout:
      Rows 1-2: population p2
      Rows 3-4: population p3
      Rows 5-6: population p4
  
  Within each population block:
      Top:    Ne from pair coalescence
      Bottom: Shannon diversity
  
  The script:
  1. Reads only summary CSV files already exported by the superplotter.
  2. Uses only supported pair-coalescence bins (n >= 10).
  3. Draws pair-coalescence trajectories as step functions.
  4. Does not smooth, interpolate, detect maxima, detect breakpoints,
     or perform statistical tests.
  5. Preserves the temporal orientation requested:
     generation 5000 at the left and generation 0 at the right.
  """
  
  from pathlib import Path
  import sys
  
  import numpy as np
  import pandas as pd
  import matplotlib.pyplot as plt
  from matplotlib.lines import Line2D
  from matplotlib.patches import Patch
  
  
  # ============================================================
  # CONFIGURATION
  # ============================================================
  
  SIMULATION = "S1"
  SIMULATION_LABEL = "Simulation 1"
  
  POPULATIONS = ["p2", "p3", "p4"]
  
  FINAL_GENERATION = 5000
  SPLIT_GENERATION = 1046
  MIN_SUPPORTED_REPLICATES = 10
  
  COALESCENCE_Y_MIN = 0
  COALESCENCE_Y_MAX = 600
  
  SHANNON_Y_MIN = 0
  SHANNON_Y_MAX = 1.45
  
  # Options: "mean" or "median"
  SHANNON_CENTRAL_STATISTIC = "mean"
  
  DPI = 300
  
  BASE_DIR = Path(__file__).resolve().parent
  
  SUMMARY_DIR = (
      BASE_DIR
      / "figures_combined_complete"
      / "summary_tables"
  )
  
  OUTPUT_DIR = (
      BASE_DIR
      / "figures_combined_complete"
      / "synchrony_visualization"
  )
  
  OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
  
  
  # ============================================================
  # VALIDATION AND READING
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
  
  
  def read_shannon_summary(population: str) -> pd.DataFrame:
      """Read and clean one Shannon summary table."""
  
      filename = SUMMARY_DIR / (
          f"{SIMULATION}_{population}_shannon_summary.csv"
      )
  
      if not filename.exists():
          raise FileNotFoundError(
              f"Shannon summary not found:\n{filename}"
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
  
      dataframe = dataframe.sort_values(
          "Generation_bin"
      ).reset_index(drop=True)
  
      return dataframe
  
  
  def read_coalescence_summary(population: str) -> pd.DataFrame:
      """Read and clean one supported pair-coalescence summary table."""
  
      filename = SUMMARY_DIR / (
          f"{SIMULATION}_{population}_"
          "coalescence_summary_supported.csv"
      )
  
      if not filename.exists():
          raise FileNotFoundError(
              f"Supported coalescence summary not found:\n{filename}"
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
          dataframe["n"] >= MIN_SUPPORTED_REPLICATES
      ].copy()
  
      dataframe = dataframe.sort_values(
          "generation_slim"
      ).reset_index(drop=True)
  
      return dataframe
  
  
  def validate_generation_ranges(
      population: str,
      shannon: pd.DataFrame,
      coalescence: pd.DataFrame,
  ) -> None:
      """Warn if temporal coordinates fall outside 0-5000."""
  
      shannon_outside = shannon.loc[
          (shannon["Generation_bin"] < 0)
          | (shannon["Generation_bin"] > FINAL_GENERATION)
      ]
  
      coalescence_outside = coalescence.loc[
          (coalescence["generation_slim"] < 0)
          | (coalescence["generation_slim"] > FINAL_GENERATION)
      ]
  
      if not shannon_outside.empty:
          print(
              f"WARNING [{population}]: "
              f"{len(shannon_outside)} Shannon bins outside "
              f"0-{FINAL_GENERATION}."
          )
  
      if not coalescence_outside.empty:
          print(
              f"WARNING [{population}]: "
              f"{len(coalescence_outside)} coalescence bins outside "
              f"0-{FINAL_GENERATION}."
          )
  
  
  def print_diagnostics(
      population: str,
      shannon: pd.DataFrame,
      coalescence: pd.DataFrame,
  ) -> None:
      """Print concise diagnostics."""
  
      print("\n" + "=" * 76)
      print(f"{SIMULATION_LABEL} | Population {population}")
      print("=" * 76)
  
      print(
          f"Shannon bins: {len(shannon)} | "
          f"generation range: "
          f"{shannon['Generation_bin'].min():.1f}-"
          f"{shannon['Generation_bin'].max():.1f}"
      )
  
      if coalescence.empty:
          print("Supported coalescence bins: 0")
          return
  
      print(
          f"Supported coalescence bins: {len(coalescence)} | "
          f"generation range: "
          f"{coalescence['generation_slim'].min():.1f}-"
          f"{coalescence['generation_slim'].max():.1f}"
      )
  
      print(
          f"Coalescence median range: "
          f"{coalescence['median'].min():.3f}-"
          f"{coalescence['median'].max():.3f}"
      )
  
      print(
          f"Bins with upper interval > {COALESCENCE_Y_MAX}: "
          f"{int((coalescence['hi'] > COALESCENCE_Y_MAX).sum())}"
      )
  
  
  # ============================================================
  # AXIS FORMATTING
  # ============================================================
  
  def configure_common_axis(axis: plt.Axes) -> None:
      """
      Apply common formatting while preserving:
      5000 on the left and 0 on the right.
      """
  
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
          alpha=0.25,
      )
  
      axis.spines["top"].set_visible(False)
      axis.spines["right"].set_visible(False)
  
      axis.tick_params(
          axis="both",
          labelsize=8,
      )
  
  
  def plot_coalescence(
      axis: plt.Axes,
      dataframe: pd.DataFrame,
  ) -> None:
      """Draw supported coalescence as a step function."""
  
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
          axis.set_ylim(COALESCENCE_Y_MIN, COALESCENCE_Y_MAX)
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
          color="0.08",
          linewidth=1.25,
          zorder=3,
      )
  
      axis.set_ylim(
          COALESCENCE_Y_MIN,
          COALESCENCE_Y_MAX,
      )
  
      configure_common_axis(axis)
  
  
  def plot_shannon(
      axis: plt.Axes,
      dataframe: pd.DataFrame,
  ) -> None:
      """Draw Shannon diversity with points and a connecting line."""
  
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
          alpha=0.65,
          linewidth=0,
          zorder=1,
      )
  
      axis.plot(
          x,
          center,
          color="0.10",
          linewidth=0.85,
          marker="o",
          markersize=2.5,
          markeredgewidth=0,
          zorder=3,
      )
  
      axis.set_ylim(
          SHANNON_Y_MIN,
          SHANNON_Y_MAX,
      )
  
      configure_common_axis(axis)
  
  
  # ============================================================
  # LOAD DATA
  # ============================================================
  
  if not SUMMARY_DIR.exists():
      sys.exit(
          "\nERROR: summary-table directory does not exist:\n"
          f"{SUMMARY_DIR}\n"
      )
  
  datasets: dict[str, dict[str, pd.DataFrame]] = {}
  
  for population in POPULATIONS:
      print(f"\nReading summaries for {SIMULATION} {population}")
  
      shannon_dataframe = read_shannon_summary(population)
      coalescence_dataframe = read_coalescence_summary(population)
  
      validate_generation_ranges(
          population,
          shannon_dataframe,
          coalescence_dataframe,
      )
  
      print_diagnostics(
          population,
          shannon_dataframe,
          coalescence_dataframe,
      )
  
      datasets[population] = {
          "shannon": shannon_dataframe,
          "coalescence": coalescence_dataframe,
      }
  
  
  # ============================================================
  # CREATE FIGURE
  # ============================================================
  
  figure, axes = plt.subplots(
      nrows=6,
      ncols=1,
      figsize=(10.5, 16.0),
      sharex=True,
      gridspec_kw={
          "height_ratios": [
              1.0, 0.72,
              1.0, 0.72,
              1.0, 0.72,
          ],
          "hspace": 0.10,
      },
  )
  
  figure.suptitle(
      "Simulation 1: exploratory temporal comparison of "
      "Shannon diversity and pair-coalescence history",
      fontsize=15,
      fontweight="bold",
      y=0.985,
  )
  
  for population_index, population in enumerate(POPULATIONS):
  
      coalescence_row = population_index * 2
      shannon_row = coalescence_row + 1
  
      coalescence_axis = axes[coalescence_row]
      shannon_axis = axes[shannon_row]
  
      coalescence = datasets[population]["coalescence"]
      shannon = datasets[population]["shannon"]
  
      plot_coalescence(
          coalescence_axis,
          coalescence,
      )
  
      plot_shannon(
          shannon_axis,
          shannon,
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
  
      coalescence_axis.set_ylabel(
          r"$N_e$ from pair coalescence",
          fontsize=9.5,
      )
  
      shannon_axis.set_ylabel(
          "Shannon diversity",
          fontsize=9.5,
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
  
  axes[-1].set_xlabel(
      "SLiM generation",
      fontsize=10,
  )
  
  axes[-1].set_xticks(
      np.arange(
          FINAL_GENERATION,
          -1,
          -1000,
      )
  )
  
  
  # ============================================================
  # LEGEND
  # ============================================================
  
  shannon_label = (
      "Shannon mean"
      if SHANNON_CENTRAL_STATISTIC == "mean"
      else "Shannon median"
  )
  
  legend_handles = [
      Line2D(
          [0],
          [0],
          color="0.08",
          linewidth=1.25,
          drawstyle="steps-mid",
          label="Coalescence median",
      ),
      Line2D(
          [0],
          [0],
          color="0.10",
          linewidth=0.85,
          marker="o",
          markersize=4,
          label=shannon_label,
      ),
      Patch(
          facecolor="0.85",
          edgecolor="none",
          alpha=0.60,
          label="95% empirical interval",
      ),
      Line2D(
          [0],
          [0],
          color="0.35",
          linewidth=1.0,
          linestyle="--",
          label=f"Population split: generation {SPLIT_GENERATION}",
      ),
  ]
  
  figure.legend(
      handles=legend_handles,
      loc="upper center",
      bbox_to_anchor=(0.5, 0.958),
      ncol=4,
      frameon=False,
      fontsize=9,
  )
  
  
  # ============================================================
  # METHODOLOGICAL NOTE
  # ============================================================
  
  figure.text(
      0.065,
      0.018,
      (
          "Pair-coalescence trajectories include only temporal bins "
          f"supported by at least {MIN_SUPPORTED_REPLICATES} independent "
          "replicates and are displayed as step functions. "
          "Coalescence intervals are visually truncated at "
          f"Ne = {COALESCENCE_Y_MAX}. No smoothing, interpolation, "
          "breakpoint detection, maximum detection, or statistical "
          "testing was applied."
      ),
      ha="left",
      va="bottom",
      fontsize=8,
  )
  
  figure.subplots_adjust(
      top=0.925,
      bottom=0.065,
      left=0.10,
      right=0.985,
  )
  
  
  # ============================================================
  # EXPORT
  # ============================================================
  
  output_stem = (
      OUTPUT_DIR
      / "S1_visualize_synchrony_step"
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
  print("Figure created successfully:")
  print(png_file)
  print(pdf_file)
  print(svg_file)
  print("=" * 76)
