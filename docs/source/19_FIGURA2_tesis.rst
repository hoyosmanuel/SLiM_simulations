1) GRAFICO de Demografia, Heterocigosidad y Coalescencia
----------------------------------------------------------

.. code-block:: bash

    nano figure1.py

.. code-block:: bash

  #!/usr/bin/env python3
  
  from pathlib import Path
  import re
  
  import numpy as np
  import pandas as pd
  import matplotlib.pyplot as plt
  from matplotlib.lines import Line2D
  from matplotlib.patches import Patch
  
  
  # ============================================================
  # GENERAL CONFIGURATION
  # ============================================================
  
  BASE = Path(
      "/lustre/scratch/mhoyosro/project1/SLIM/tesis1_output"
  )
  
  COALESCENCE_FILE = (
      BASE / "pair_coalescence_Ne_50gen_allreps.csv"
  )
  
  OUTPUT_DIR = BASE / "figures_combined_Ne"
  OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
  
  OUTPUT_STEM = (
      OUTPUT_DIR
      / "tesis1_census_heterozygosity_coalescence_3x3"
  )
  
  GEN_FINAL = 5000
  SPLIT_GEN = 1046
  
  # Generation 1046 contains the founding census immediately
  # after subdivision. The imposed descendant demographic
  # trajectory begins at generation 1047.
  DESCENDANT_START_GEN = 1047
  
  EXPECTED_REPLICATES = 100
  
  POPULATIONS = ["p2", "p3", "p4"]
  
  
  # ============================================================
  # COLORS
  # ============================================================
  
  ANCESTRAL_COLOR = "#D62728"
  DESCENDANT_COLOR = "black"
  REPLICATE_COLOR = "gray"
  INTERVAL_COLOR = "lightgray"
  SPLIT_COLOR = "#666666"
  
  
  # ============================================================
  # COLUMN NAMES IN tesis1_rep*.txt
  # ============================================================
  
  # Ne_BOTH combines neutral mutation classes m1 and m6:
  #
  # Ne_BOTH = H_neutral / (8 * MU)
  
  COLUMN_MAP = {
      "p1": {
          "census": "Census_p1",
          "neh": "Ne_BOTH_p1",
      },
      "p2": {
          "census": "Census_p2",
          "neh": "Ne_BOTH_p2",
      },
      "p3": {
          "census": "Census_p3",
          "neh": "Ne_BOTH_p3",
      },
      "p4": {
          "census": "Census_p4",
          "neh": "Ne_BOTH_p4",
      },
  }
  
  
  # ============================================================
  # AUXILIARY FUNCTIONS
  # ============================================================
  
  def extract_rep(path: Path) -> int:
      """
      Extract the replicate number from filenames such as:
  
      tesis1_rep1.txt
      tesis1_rep25.txt
      tesis1_rep100.txt
      """
  
      match = re.search(r"rep(\d+)", path.name)
  
      if match is None:
          raise ValueError(
              f"Could not extract replicate number from {path.name}"
          )
  
      return int(match.group(1))
  
  
  def safe_quantile(
      values: pd.Series,
      probability: float,
  ) -> float:
      """
      Calculate a quantile while ignoring NaN and infinite values.
      """
  
      array = pd.to_numeric(
          values,
          errors="coerce",
      ).to_numpy(dtype=float)
  
      array = array[np.isfinite(array)]
  
      if array.size == 0:
          return np.nan
  
      return float(
          np.quantile(array, probability)
      )
  
  
  def summarize_replicates(
      dataframe: pd.DataFrame,
      x_column: str,
      y_column: str,
  ) -> pd.DataFrame:
      """
      Summarize replicate values at each time point.
  
      The output contains:
  
      - median;
      - 2.5th and 97.5th percentiles;
      - 25th and 75th percentiles;
      - number of valid observations.
      """
  
      summary = (
          dataframe
          .groupby(
              x_column,
              as_index=False,
          )
          .agg(
              median=(
                  y_column,
                  "median",
              ),
              lower_95=(
                  y_column,
                  lambda x: safe_quantile(x, 0.025),
              ),
              upper_95=(
                  y_column,
                  lambda x: safe_quantile(x, 0.975),
              ),
              lower_50=(
                  y_column,
                  lambda x: safe_quantile(x, 0.25),
              ),
              upper_50=(
                  y_column,
                  lambda x: safe_quantile(x, 0.75),
              ),
              n_valid=(
                  y_column,
                  "count",
              ),
          )
          .sort_values(x_column)
          .reset_index(drop=True)
      )
  
      return summary
  
  
  def prepare_ancestral_phase(
      demography: pd.DataFrame,
  ) -> pd.DataFrame:
      """
      Extract the ancestral p1 phase:
  
      generations 1–1045.
      """
  
      ancestral = demography.loc[
          demography["Generation"] < SPLIT_GEN,
          [
              "rep",
              "Generation",
              COLUMN_MAP["p1"]["census"],
              COLUMN_MAP["p1"]["neh"],
          ],
      ].copy()
  
      ancestral = ancestral.rename(
          columns={
              COLUMN_MAP["p1"]["census"]: "census",
              COLUMN_MAP["p1"]["neh"]: "Ne_H",
          }
      )
  
      ancestral["population"] = "p1"
  
      return ancestral
  
  
  def prepare_descendant_phase(
      demography: pd.DataFrame,
      descendant: str,
  ) -> pd.DataFrame:
      """
      Extract the descendant trajectory beginning at generation
      1047.
  
      The generation-1046 founding census is kept separate to
      avoid drawing an artificial vertical segment between the
      founding census and the imposed demographic trajectory.
      """
  
      descendant_data = demography.loc[
          demography["Generation"] >= DESCENDANT_START_GEN,
          [
              "rep",
              "Generation",
              COLUMN_MAP[descendant]["census"],
              COLUMN_MAP[descendant]["neh"],
          ],
      ].copy()
  
      descendant_data = descendant_data.rename(
          columns={
              COLUMN_MAP[descendant]["census"]: "census",
              COLUMN_MAP[descendant]["neh"]: "Ne_H",
          }
      )
  
      descendant_data["population"] = descendant
  
      return descendant_data
  
  
  def prepare_founder_values(
      demography: pd.DataFrame,
      descendant: str,
  ) -> pd.DataFrame:
      """
      Extract the founding census and heterozygosity-based Ne
      recorded at generation 1046.
      """
  
      founder = demography.loc[
          demography["Generation"] == SPLIT_GEN,
          [
              "rep",
              "Generation",
              COLUMN_MAP[descendant]["census"],
              COLUMN_MAP[descendant]["neh"],
          ],
      ].copy()
  
      founder = founder.rename(
          columns={
              COLUMN_MAP[descendant]["census"]: "census",
              COLUMN_MAP[descendant]["neh"]: "Ne_H",
          }
      )
  
      founder["population"] = descendant
  
      return founder
  
  
  def add_common_axis_style(
      axis: plt.Axes,
  ) -> None:
      """
      Apply a common style to all nine panels.
      """
  
      axis.spines["top"].set_visible(False)
      axis.spines["right"].set_visible(False)
  
      axis.tick_params(
          axis="both",
          direction="out",
          length=4,
          width=0.8,
          labelsize=9,
      )
  
      axis.grid(
          axis="y",
          linewidth=0.5,
          alpha=0.22,
      )
  
      axis.axvline(
          SPLIT_GEN,
          linestyle="--",
          linewidth=1.15,
          color=SPLIT_COLOR,
          alpha=0.9,
          zorder=7,
      )
  
      # Reverse the x-axis to match the previous figures:
      # generation 5000 on the left and generation 0 on the right.
      axis.set_xlim(
          GEN_FINAL,
          0,
      )
  
  
  # ============================================================
  # LOCATE DEMOGRAPHIC FILES
  # ============================================================
  
  demography_files = sorted(
      BASE.glob("tesis1_rep*.txt"),
      key=extract_rep,
  )
  
  print(
      f"Demographic files found: "
      f"{len(demography_files)}"
  )
  
  if len(demography_files) != EXPECTED_REPLICATES:
      raise RuntimeError(
          f"Expected {EXPECTED_REPLICATES} demographic files, "
          f"but found {len(demography_files)}."
      )
  
  
  # ============================================================
  # CHECK REPLICATES 1–100
  # ============================================================
  
  observed_reps = [
      extract_rep(path)
      for path in demography_files
  ]
  
  expected_reps = list(
      range(1, EXPECTED_REPLICATES + 1)
  )
  
  missing_reps = sorted(
      set(expected_reps)
      - set(observed_reps)
  )
  
  duplicated_reps = sorted(
      rep
      for rep in set(observed_reps)
      if observed_reps.count(rep) > 1
  )
  
  if missing_reps:
      raise RuntimeError(
          "Missing demographic files for replicates: "
          + ", ".join(map(str, missing_reps))
      )
  
  if duplicated_reps:
      raise RuntimeError(
          "Duplicated demographic replicates: "
          + ", ".join(map(str, duplicated_reps))
      )
  
  
  # ============================================================
  # READ DEMOGRAPHIC FILES
  # ============================================================
  
  demography_tables = []
  
  for path in demography_files:
  
      rep = extract_rep(path)
  
      if path.stat().st_size == 0:
          raise RuntimeError(
              f"Empty file: {path}"
          )
  
      table = pd.read_csv(
          path,
          sep="\t",
      )
  
      if table.empty:
          raise RuntimeError(
              f"No data found in: {path}"
          )
  
      table["rep"] = rep
  
      demography_tables.append(table)
  
  
  demography = pd.concat(
      demography_tables,
      ignore_index=True,
  )
  
  print(
      f"Combined demographic rows: "
      f"{len(demography)}"
  )
  
  
  # ============================================================
  # CHECK DEMOGRAPHIC COLUMNS
  # ============================================================
  
  required_demography_columns = {
      "Generation",
      "Census_p1",
      "Census_p2",
      "Census_p3",
      "Census_p4",
      "Ne_BOTH_p1",
      "Ne_BOTH_p2",
      "Ne_BOTH_p3",
      "Ne_BOTH_p4",
  }
  
  missing_demography_columns = (
      required_demography_columns
      - set(demography.columns)
  )
  
  if missing_demography_columns:
      raise RuntimeError(
          "Missing demographic columns:\n"
          + "\n".join(
              sorted(missing_demography_columns)
          )
      )
  
  
  # ============================================================
  # CLEAN DEMOGRAPHIC DATA
  # ============================================================
  
  numeric_demography_columns = [
      "Generation",
      "Census_p1",
      "Census_p2",
      "Census_p3",
      "Census_p4",
      "Ne_BOTH_p1",
      "Ne_BOTH_p2",
      "Ne_BOTH_p3",
      "Ne_BOTH_p4",
  ]
  
  for column in numeric_demography_columns:
      demography[column] = pd.to_numeric(
          demography[column],
          errors="coerce",
      )
  
  demography = demography.dropna(
      subset=["Generation"]
  )
  
  demography["Generation"] = (
      demography["Generation"]
      .astype(int)
  )
  
  demography = demography.sort_values(
      [
          "rep",
          "Generation",
      ]
  ).reset_index(drop=True)
  
  if demography["Generation"].min() != 1:
      raise RuntimeError(
          "Minimum generation is not 1. "
          f"Found {demography['Generation'].min()}."
      )
  
  if demography["Generation"].max() != GEN_FINAL:
      raise RuntimeError(
          f"Maximum generation is not {GEN_FINAL}. "
          f"Found {demography['Generation'].max()}."
      )
  
  
  # ============================================================
  # READ COALESCENCE DATA
  # ============================================================
  
  if not COALESCENCE_FILE.is_file():
      raise FileNotFoundError(
          "Combined coalescence file does not exist:\n"
          f"{COALESCENCE_FILE}"
      )
  
  if COALESCENCE_FILE.stat().st_size == 0:
      raise RuntimeError(
          "Combined coalescence file is empty:\n"
          f"{COALESCENCE_FILE}"
      )
  
  coalescence = pd.read_csv(
      COALESCENCE_FILE
  )
  
  required_coalescence_columns = {
      "rep",
      "population",
      "generation_slim",
      "Ne_coal",
  }
  
  missing_coalescence_columns = (
      required_coalescence_columns
      - set(coalescence.columns)
  )
  
  if missing_coalescence_columns:
      raise RuntimeError(
          "Missing coalescence columns:\n"
          + "\n".join(
              sorted(missing_coalescence_columns)
          )
      )
  
  
  # ============================================================
  # CHECK SIMULATION IDENTITY
  # ============================================================
  
  if "simulation" in coalescence.columns:
  
      simulations = set(
          coalescence["simulation"]
          .dropna()
          .astype(str)
          .unique()
      )
  
      if simulations != {"tesis1"}:
          raise RuntimeError(
              "The coalescence table does not contain "
              "exclusively tesis1 data.\n"
              f"Values found: {sorted(simulations)}"
          )
  
  
  # ============================================================
  # CLEAN COALESCENCE DATA
  # ============================================================
  
  for column in [
      "rep",
      "generation_slim",
      "Ne_coal",
  ]:
      coalescence[column] = pd.to_numeric(
          coalescence[column],
          errors="coerce",
      )
  
  coalescence = coalescence.replace(
      [np.inf, -np.inf],
      np.nan,
  )
  
  n_total_coalescence = len(coalescence)
  
  n_undefined_coalescence = int(
      coalescence["Ne_coal"]
      .isna()
      .sum()
  )
  
  coalescence = coalescence.dropna(
      subset=[
          "rep",
          "population",
          "generation_slim",
          "Ne_coal",
      ]
  )
  
  coalescence = coalescence[
      coalescence["population"].isin(POPULATIONS)
      & (coalescence["generation_slim"] >= 0)
      & (coalescence["generation_slim"] <= GEN_FINAL)
      & (coalescence["Ne_coal"] > 0)
  ].copy()
  
  coalescence["rep"] = (
      coalescence["rep"]
      .astype(int)
  )
  
  print(
      f"Original coalescence rows: "
      f"{n_total_coalescence}"
  )
  
  print(
      f"Undefined coalescence rows: "
      f"{n_undefined_coalescence}"
  )
  
  print(
      f"Valid coalescence rows: "
      f"{len(coalescence)}"
  )
  
  
  # ============================================================
  # CHECK COALESCENT POPULATIONS AND REPLICATES
  # ============================================================
  
  observed_populations = set(
      coalescence["population"]
      .unique()
  )
  
  if observed_populations != set(POPULATIONS):
      raise RuntimeError(
          "Coalescent populations are not exactly "
          "p2, p3, and p4.\n"
          f"Found: {sorted(observed_populations)}"
      )
  
  for population in POPULATIONS:
  
      population_reps = set(
          coalescence.loc[
              coalescence["population"] == population,
              "rep",
          ]
      )
  
      missing = sorted(
          set(expected_reps)
          - population_reps
      )
  
      if missing:
          raise RuntimeError(
              f"Missing coalescence replicates for "
              f"{population}: {missing}"
          )
  
  
  # ============================================================
  # PREPARE THE ANCESTRAL PHASE
  # ============================================================
  
  ancestral = prepare_ancestral_phase(
      demography
  )
  
  ancestral_census_summary = summarize_replicates(
      ancestral,
      "Generation",
      "census",
  )
  
  ancestral_neh_summary = summarize_replicates(
      ancestral,
      "Generation",
      "Ne_H",
  )
  
  
  # ============================================================
  # PREPARE DESCENDANTS AND COALESCENCE
  # ============================================================
  
  descendant_tables = {}
  founder_tables = {}
  
  descendant_census_summaries = {}
  descendant_neh_summaries = {}
  
  coalescence_tables = {}
  coalescence_summaries = {}
  
  for population in POPULATIONS:
  
      descendant = prepare_descendant_phase(
          demography,
          population,
      )
  
      founder = prepare_founder_values(
          demography,
          population,
      )
  
      coal_population = coalescence[
          coalescence["population"] == population
      ].copy()
  
      descendant_tables[population] = descendant
      founder_tables[population] = founder
      coalescence_tables[population] = coal_population
  
      descendant_census_summaries[population] = (
          summarize_replicates(
              descendant,
              "Generation",
              "census",
          )
      )
  
      descendant_neh_summaries[population] = (
          summarize_replicates(
              descendant,
              "Generation",
              "Ne_H",
          )
      )
  
      coalescence_summaries[population] = (
          summarize_replicates(
              coal_population,
              "generation_slim",
              "Ne_coal",
          )
      )
  
  
  # ============================================================
  # DEFINE SHARED Y-AXIS LIMITS
  # ============================================================
  
  all_census_values = pd.concat(
      [
          ancestral["census"],
          *[
              descendant_tables[population]["census"]
              for population in POPULATIONS
          ],
      ],
      ignore_index=True,
  )
  
  all_heterozygosity_values = pd.concat(
      [
          ancestral["Ne_H"],
          *[
              descendant_tables[population]["Ne_H"]
              for population in POPULATIONS
          ],
      ],
      ignore_index=True,
  )
  
  all_coalescence_values = pd.concat(
      [
          coalescence_tables[population]["Ne_coal"]
          for population in POPULATIONS
      ],
      ignore_index=True,
  )
  
  census_upper_limit = max(
      1000.0,
      safe_quantile(
          all_census_values,
          0.995,
      ) * 1.08,
  )
  
  heterozygosity_upper_limit = max(
      500.0,
      safe_quantile(
          all_heterozygosity_values,
          0.995,
      ) * 1.08,
  )
  
  # This affects only the visual range of the coalescence panels.
  # Extreme values remain included in all summaries.
  
  coalescence_upper_limit = 600
  
  #coalescence_upper_limit = max(
  #    500.0,
  #    safe_quantile(
  #        all_coalescence_values,
  #        0.99,
  #    ) * 1.08,
  #)
  
  print(
      f"Census upper limit: "
      f"{census_upper_limit:.2f}"
  )
  
  print(
      f"Heterozygosity-based Ne upper limit: "
      f"{heterozygosity_upper_limit:.2f}"
  )
  
  print(
      f"Coalescence-based Ne upper limit: "
      f"{coalescence_upper_limit:.2f}"
  )
  
  
  # ============================================================
  # CREATE THE 3 × 3 FIGURE
  # ============================================================
  
  fig, axes = plt.subplots(
      nrows=3,
      ncols=3,
      figsize=(16, 8.5),
      sharex=True,
      sharey="row",
      gridspec_kw={
          "height_ratios": [
              1.0,
              1.05,
              1.15,
          ],
          "hspace": 0.08,
          "wspace": 0.10,
      },
  )
  
  
  # ============================================================
  # PLOT EACH DESCENDANT POPULATION
  # ============================================================
  
  for column_index, population in enumerate(
      POPULATIONS
  ):
  
      census_axis = axes[0, column_index]
      heterozygosity_axis = axes[1, column_index]
      coalescence_axis = axes[2, column_index]
  
      descendant = descendant_tables[population]
      founder = founder_tables[population]
  
      descendant_census_summary = (
          descendant_census_summaries[population]
      )
  
      descendant_neh_summary = (
          descendant_neh_summaries[population]
      )
  
      coal_population = (
          coalescence_tables[population]
      )
  
      coal_summary = (
          coalescence_summaries[population]
      )
  
  
      # ========================================================
      # ROW 1: CENSUS SIZE
      # ========================================================
  
      # Ancestral p1 trajectory.
      census_axis.plot(
          ancestral_census_summary["Generation"],
          ancestral_census_summary["median"],
          linewidth=2.2,
          color=ANCESTRAL_COLOR,
          zorder=5,
      )
  
      # Descendant trajectory.
      census_axis.plot(
          descendant_census_summary["Generation"],
          descendant_census_summary["median"],
          linewidth=2.2,
          color=DESCENDANT_COLOR,
          zorder=5,
      )
  
      # Founding census at generation 1046.
      if not founder.empty:
  
          founder_census_median = (
              founder["census"].median()
          )
  
          if np.isfinite(founder_census_median):
              census_axis.scatter(
                  [SPLIT_GEN],
                  [founder_census_median],
                  s=28,
                  facecolor="white",
                  edgecolor=DESCENDANT_COLOR,
                  linewidth=1.1,
                  zorder=8,
              )
  
      census_axis.set_ylim(
          0,
          census_upper_limit,
      )
  
      census_axis.set_title(
          f"Simulation 1 – {population}",
          fontsize=12,
          fontweight="bold",
          pad=10,
      )
  
      census_axis.text(
          0.16,
          0.90,
          population,
          transform=census_axis.transAxes,
          ha="center",
          va="top",
          fontsize=9,
          color=DESCENDANT_COLOR,
      )
  
      census_axis.text(
          0.90,
          0.90,
          "p1",
          transform=census_axis.transAxes,
          ha="center",
          va="top",
          fontsize=9,
          color=ANCESTRAL_COLOR,
          fontweight="bold",
      )
  
  
      # ========================================================
      # ROW 2: Ne FROM NEUTRAL HETEROZYGOSITY
      # ========================================================
  
      for _, replicate_data in ancestral.groupby(
          "rep"
      ):
  
          replicate_data = replicate_data.sort_values(
              "Generation"
          )
  
          heterozygosity_axis.plot(
              replicate_data["Generation"],
              replicate_data["Ne_H"],
              linewidth=0.32,
              alpha=0.035,
              color=REPLICATE_COLOR,
              zorder=1,
          )
  
      for _, replicate_data in descendant.groupby(
          "rep"
      ):
  
          replicate_data = replicate_data.sort_values(
              "Generation"
          )
  
          heterozygosity_axis.plot(
              replicate_data["Generation"],
              replicate_data["Ne_H"],
              linewidth=0.32,
              alpha=0.035,
              color=REPLICATE_COLOR,
              zorder=1,
          )
  
      heterozygosity_axis.fill_between(
          ancestral_neh_summary["Generation"],
          ancestral_neh_summary["lower_95"],
          ancestral_neh_summary["upper_95"],
          color=INTERVAL_COLOR,
          alpha=0.55,
          linewidth=0,
          zorder=2,
      )
  
      heterozygosity_axis.fill_between(
          descendant_neh_summary["Generation"],
          descendant_neh_summary["lower_95"],
          descendant_neh_summary["upper_95"],
          color=INTERVAL_COLOR,
          alpha=0.55,
          linewidth=0,
          zorder=2,
      )
  
      heterozygosity_axis.plot(
          ancestral_neh_summary["Generation"],
          ancestral_neh_summary["median"],
          linewidth=1.8,
          color=ANCESTRAL_COLOR,
          zorder=5,
      )
  
      heterozygosity_axis.plot(
          descendant_neh_summary["Generation"],
          descendant_neh_summary["median"],
          linewidth=1.8,
          color=DESCENDANT_COLOR,
          zorder=5,
      )
  
      heterozygosity_axis.set_ylim(
          0,
          heterozygosity_upper_limit,
      )
  
  
      # ========================================================
      # ROW 3: Ne FROM PAIR COALESCENCE
      # ========================================================
  
      for _, replicate_data in coal_population.groupby(
          "rep"
      ):
  
          replicate_data = replicate_data.sort_values(
              "generation_slim"
          )
  
          coalescence_axis.step(
              replicate_data["generation_slim"],
              replicate_data["Ne_coal"],
              where="mid",
              linewidth=0.35,
              alpha=0.055,
              color=REPLICATE_COLOR,
              zorder=1,
          )
  
      coalescence_axis.fill_between(
          coal_summary["generation_slim"],
          coal_summary["lower_95"],
          coal_summary["upper_95"],
          step="mid",
          color=INTERVAL_COLOR,
          alpha=0.50,
          linewidth=0,
          zorder=2,
      )
  
      coalescence_axis.step(
          coal_summary["generation_slim"],
          coal_summary["median"],
          where="mid",
          linewidth=1.8,
          color=DESCENDANT_COLOR,
          zorder=5,
      )
  
      coalescence_axis.set_ylim(
          0,
          coalescence_upper_limit,
      )
  
  
      # ========================================================
      # COMMON AXIS STYLE
      # ========================================================
  
      for axis in [
          census_axis,
          heterozygosity_axis,
          coalescence_axis,
      ]:
          add_common_axis_style(axis)
  
  
  # ============================================================
  # AXIS LABELS
  # ============================================================
  
  axes[0, 0].set_ylabel(
      "Census size",
      fontsize=11,
  )
  
  axes[1, 0].set_ylabel(
      r"$N_e$ from neutral heterozygosity",
      fontsize=11,
  )
  
  axes[2, 0].set_ylabel(
      r"$N_e$ from pair coalescence",
      fontsize=11,
  )
  
  for axis in axes[2, :]:
      axis.set_xlabel(
          "SLiM generation",
          fontsize=11,
      )
  
  
  # ============================================================
  # X-AXIS TICKS
  # ============================================================
  
  x_ticks = [
      5000,
      4000,
      3000,
      2000,
      1000,
      0,
  ]
  
  for axis in axes[2, :]:
      axis.set_xticks(x_ticks)
  
  
  # ============================================================
  # GENERAL LEGEND
  # ============================================================
  
  legend_elements = [
      Line2D(
          [0],
          [0],
          color=ANCESTRAL_COLOR,
          linewidth=2.2,
          label="Ancestral population p1",
      ),
      Line2D(
          [0],
          [0],
          color=DESCENDANT_COLOR,
          linewidth=2.2,
          label="Descendant population",
      ),
      Line2D(
          [0],
          [0],
          marker="o",
          linestyle="None",
          markerfacecolor="white",
          markeredgecolor=DESCENDANT_COLOR,
          markeredgewidth=1.1,
          markersize=6,
          label="Founding census of descendant population",
      ),
      Patch(
          facecolor=INTERVAL_COLOR,
          edgecolor="none",
          alpha=0.55,
          label="95% interval",
      ),
      Line2D(
          [0],
          [0],
          color=SPLIT_COLOR,
          linestyle="--",
          linewidth=1.15,
          label="Split at generation 1046",
      ),
  ]
  
  fig.legend(
      handles=legend_elements,
      loc="upper center",
      bbox_to_anchor=(0.5, 0.985),
      ncol=5,
      frameon=False,
      fontsize=9,
  )
  
  
  # ============================================================
  # GENERAL TITLE
  # ============================================================
  
  fig.suptitle(
      (
          "Simulation 1: census size, "
          r"$N_e$ from heterozygosity, and "
          r"$N_e$ from pair coalescence"
      ),
      fontsize=15,
      fontweight="bold",
      y=1.03,
  )
  
  fig.align_ylabels(
      axes[:, 0]
  )
  
  fig.subplots_adjust(
      top=0.88,
      bottom=0.09,
      left=0.08,
      right=0.985,
      hspace=0.08,
      wspace=0.10,
  )
  
  
  # ============================================================
  # SAVE PNG, PDF, AND SVG
  # ============================================================
  
  output_png = OUTPUT_STEM.with_suffix(".png")
  output_pdf = OUTPUT_STEM.with_suffix(".pdf")
  output_svg = OUTPUT_STEM.with_suffix(".svg")
  
  fig.savefig(
      output_png,
      dpi=400,
      bbox_inches="tight",
  )
  
  fig.savefig(
      output_pdf,
      bbox_inches="tight",
  )
  
  fig.savefig(
      output_svg,
      format="svg",
      bbox_inches="tight",
  )
  
  plt.close(fig)
  
  
  # ============================================================
  # FINAL REPORT
  # ============================================================
  
  print("\nFigure created successfully.")
  
  print(f"PNG: {output_png}")
  print(f"PDF: {output_pdf}")
  print(f"SVG: {output_svg}")
