1. Extraer el Ne final de las 100 réplicas (BOX PLOT 1)
--------------------------------------------------------

.. code-block:: bash

  nano analyse_final_Ne.py

.. code-block:: bash

  #!/usr/bin/env python3
  
  from pathlib import Path
  import re
  import math
  
  import numpy as np
  import pandas as pd
  import matplotlib.pyplot as plt
  
  from scipy import stats
  from statsmodels.stats.anova import AnovaRM
  from statsmodels.stats.multitest import multipletests
  
  
  # ============================================================
  # CONFIGURATION
  # ============================================================
  
  BASE = Path(
      "/lustre/scratch/mhoyosro/project1/SLIM/tesis1_output"
  )
  
  OUTPUT_DIR = BASE / "final_Ne_statistics"
  OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
  
  FINAL_GENERATION = 5000
  EXPECTED_REPLICATES = 100
  
  POPULATION_COLUMNS = {
      "p2": "Ne_BOTH_p2",
      "p3": "Ne_BOTH_p3",
      "p4": "Ne_BOTH_p4",
  }
  
  LONG_TABLE_FILE = (
      OUTPUT_DIR / "tesis1_final_Ne_by_rep.csv"
  )
  
  SUMMARY_FILE = (
      OUTPUT_DIR / "final_Ne_descriptive_statistics.csv"
  )
  
  ANOVA_FILE = (
      OUTPUT_DIR / "repeated_measures_ANOVA.txt"
  )
  
  PAIRWISE_T_FILE = (
      OUTPUT_DIR / "paired_t_tests_Holm.csv"
  )
  
  FRIEDMAN_FILE = (
      OUTPUT_DIR / "Friedman_test.txt"
  )
  
  PAIRWISE_WILCOX_FILE = (
      OUTPUT_DIR / "paired_Wilcoxon_Holm.csv"
  )
  
  BOXPLOT_PNG = (
      OUTPUT_DIR / "tesis1_final_Ne_boxplot.png"
  )
  
  BOXPLOT_PDF = (
      OUTPUT_DIR / "tesis1_final_Ne_boxplot.pdf"
  )
  
  BOXPLOT_SVG = (
      OUTPUT_DIR / "tesis1_final_Ne_boxplot.svg"
  )
  
  
  # ============================================================
  # AUXILIARY FUNCTIONS
  # ============================================================
  
  def extract_rep(path: Path) -> int:
      """
      Extract replicate number from names such as:
  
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
  
  
  def holm_adjust(p_values):
      """
      Apply Holm correction to a sequence of p-values.
      """
  
      reject, p_adjusted, _, _ = multipletests(
          p_values,
          alpha=0.05,
          method="holm",
      )
  
      return reject, p_adjusted
  
  
  def paired_cohens_d(x, y):
      """
      Cohen's dz for paired observations.
  
      dz = mean(x - y) / SD(x - y)
      """
  
      differences = np.asarray(x) - np.asarray(y)
  
      sd_difference = np.std(
          differences,
          ddof=1,
      )
  
      if sd_difference == 0:
          return np.nan
  
      return float(
          np.mean(differences)
          / sd_difference
      )
  
  
  # ============================================================
  # LOCATE DEMOGRAPHIC FILES
  # ============================================================
  
  files = sorted(
      BASE.glob("tesis1_rep*.txt"),
      key=extract_rep,
  )
  
  print(f"Files found: {len(files)}")
  
  if len(files) != EXPECTED_REPLICATES:
      raise RuntimeError(
          f"Expected {EXPECTED_REPLICATES} files, "
          f"but found {len(files)}."
      )
  
  
  # ============================================================
  # VERIFY REPLICATES 1–100
  # ============================================================
  
  observed_reps = [
      extract_rep(path)
      for path in files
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
          "Missing replicate files: "
          + ", ".join(map(str, missing_reps))
      )
  
  if duplicated_reps:
      raise RuntimeError(
          "Duplicated replicate files: "
          + ", ".join(map(str, duplicated_reps))
      )
  
  
  # ============================================================
  # EXTRACT FINAL Ne VALUES
  # ============================================================
  
  rows = []
  
  for path in files:
  
      rep = extract_rep(path)
  
      table = pd.read_csv(
          path,
          sep="\t",
      )
  
      required_columns = {
          "Generation",
          *POPULATION_COLUMNS.values(),
      }
  
      missing_columns = (
          required_columns
          - set(table.columns)
      )
  
      if missing_columns:
          raise RuntimeError(
              f"{path.name} is missing columns: "
              f"{sorted(missing_columns)}"
          )
  
      table["Generation"] = pd.to_numeric(
          table["Generation"],
          errors="coerce",
      )
  
      final_row = table.loc[
          table["Generation"] == FINAL_GENERATION
      ]
  
      if len(final_row) != 1:
          raise RuntimeError(
              f"{path.name} contains {len(final_row)} rows "
              f"for generation {FINAL_GENERATION}; expected one."
          )
  
      final_row = final_row.iloc[0]
  
      for population, column in POPULATION_COLUMNS.items():
  
          ne_value = pd.to_numeric(
              final_row[column],
              errors="coerce",
          )
  
          if pd.isna(ne_value):
              raise RuntimeError(
                  f"Invalid {column} value in {path.name}."
              )
  
          rows.append(
              {
                  "rep": rep,
                  "population": population,
                  "Ne_final": float(ne_value),
              }
          )
  
  
  data = pd.DataFrame(rows)
  
  expected_rows = (
      EXPECTED_REPLICATES
      * len(POPULATION_COLUMNS)
  )
  
  if len(data) != expected_rows:
      raise RuntimeError(
          f"Expected {expected_rows} rows, "
          f"but generated {len(data)}."
      )
  
  data["population"] = pd.Categorical(
      data["population"],
      categories=["p2", "p3", "p4"],
      ordered=True,
  )
  
  data = data.sort_values(
      ["rep", "population"]
  ).reset_index(drop=True)
  
  data.to_csv(
      LONG_TABLE_FILE,
      index=False,
  )
  
  print(f"Wrote: {LONG_TABLE_FILE}")
  
  
  # ============================================================
  # DESCRIPTIVE STATISTICS
  # ============================================================
  
  summary = (
      data
      .groupby(
          "population",
          observed=False,
      )
      .agg(
          n=("Ne_final", "size"),
          mean_Ne=("Ne_final", "mean"),
          sd_Ne=("Ne_final", "std"),
          se_Ne=(
              "Ne_final",
              lambda x: x.std(ddof=1) / math.sqrt(len(x)),
          ),
          median_Ne=("Ne_final", "median"),
          minimum=("Ne_final", "min"),
          maximum=("Ne_final", "max"),
          proportion_between_200_300=(
              "Ne_final",
              lambda x: x.between(200, 300).mean(),
          ),
      )
      .reset_index()
  )
  
  summary["ci95_lower"] = (
      summary["mean_Ne"]
      - 1.96 * summary["se_Ne"]
  )
  
  summary["ci95_upper"] = (
      summary["mean_Ne"]
      + 1.96 * summary["se_Ne"]
  )
  
  summary.to_csv(
      SUMMARY_FILE,
      index=False,
  )
  
  print("\nDescriptive statistics:")
  print(summary.to_string(index=False))
  
  
  # ============================================================
  # REPEATED-MEASURES ANOVA
  # ============================================================
  
  anova = AnovaRM(
      data=data,
      depvar="Ne_final",
      subject="rep",
      within=["population"],
  ).fit()
  
  print("\nRepeated-measures ANOVA:")
  print(anova)
  
  with ANOVA_FILE.open("w") as handle:
      handle.write(str(anova))
      handle.write("\n")
  
  
  # ============================================================
  # PREPARE WIDE TABLE FOR PAIRED TESTS
  # ============================================================
  
  wide = data.pivot(
      index="rep",
      columns="population",
      values="Ne_final",
  )
  
  expected_wide_columns = ["p2", "p3", "p4"]
  
  if list(wide.columns) != expected_wide_columns:
      wide = wide.reindex(
          columns=expected_wide_columns
      )
  
  if wide.isna().any().any():
      raise RuntimeError(
          "The wide table contains missing values."
      )
  
  
  # ============================================================
  # PAIRED POST-HOC T-TESTS
  # ============================================================
  
  pairs = [
      ("p2", "p3"),
      ("p2", "p4"),
      ("p3", "p4"),
  ]
  
  paired_t_results = []
  
  raw_p_values = []
  
  for population_a, population_b in pairs:
  
      x = wide[population_a].to_numpy()
      y = wide[population_b].to_numpy()
  
      test = stats.ttest_rel(
          x,
          y,
          nan_policy="raise",
      )
  
      mean_difference = float(
          np.mean(x - y)
      )
  
      effect_size = paired_cohens_d(
          x,
          y,
      )
  
      paired_t_results.append(
          {
              "comparison": f"{population_a} vs {population_b}",
              "mean_difference": mean_difference,
              "t_statistic": float(test.statistic),
              "p_raw": float(test.pvalue),
              "cohens_dz": effect_size,
          }
      )
  
      raw_p_values.append(
          float(test.pvalue)
      )
  
  
  reject, adjusted_p_values = holm_adjust(
      raw_p_values
  )
  
  for result, p_adjusted, rejected in zip(
      paired_t_results,
      adjusted_p_values,
      reject,
  ):
      result["p_Holm"] = float(p_adjusted)
      result["significant_0.05"] = bool(rejected)
  
  
  paired_t_table = pd.DataFrame(
      paired_t_results
  )
  
  paired_t_table.to_csv(
      PAIRWISE_T_FILE,
      index=False,
  )
  
  print("\nPaired t-tests with Holm correction:")
  print(
      paired_t_table.to_string(
          index=False
      )
  )
  
  
  # ============================================================
  # FRIEDMAN TEST
  # ============================================================
  
  friedman = stats.friedmanchisquare(
      wide["p2"],
      wide["p3"],
      wide["p4"],
  )
  
  print("\nFriedman test:")
  print(
      f"chi-square = {friedman.statistic:.8g}"
  )
  print(
      f"p-value = {friedman.pvalue:.8g}"
  )
  
  with FRIEDMAN_FILE.open("w") as handle:
      handle.write(
          f"Friedman chi-square = {friedman.statistic}\n"
      )
      handle.write(
          f"p-value = {friedman.pvalue}\n"
      )
  
  
  # ============================================================
  # PAIRED WILCOXON POST-HOC TESTS
  # ============================================================
  
  wilcoxon_results = []
  wilcoxon_raw_p_values = []
  
  for population_a, population_b in pairs:
  
      x = wide[population_a].to_numpy()
      y = wide[population_b].to_numpy()
  
      differences = x - y
  
      if np.allclose(differences, 0):
          statistic = 0.0
          p_value = 1.0
      else:
          test = stats.wilcoxon(
              x,
              y,
              zero_method="wilcox",
              correction=False,
              alternative="two-sided",
              method="auto",
          )
  
          statistic = float(test.statistic)
          p_value = float(test.pvalue)
  
      wilcoxon_results.append(
          {
              "comparison": f"{population_a} vs {population_b}",
              "median_difference": float(
                  np.median(differences)
              ),
              "W_statistic": statistic,
              "p_raw": p_value,
          }
      )
  
      wilcoxon_raw_p_values.append(
          p_value
      )
  
  
  wilcoxon_reject, wilcoxon_adjusted = holm_adjust(
      wilcoxon_raw_p_values
  )
  
  for result, p_adjusted, rejected in zip(
      wilcoxon_results,
      wilcoxon_adjusted,
      wilcoxon_reject,
  ):
      result["p_Holm"] = float(p_adjusted)
      result["significant_0.05"] = bool(rejected)
  
  
  wilcoxon_table = pd.DataFrame(
      wilcoxon_results
  )
  
  wilcoxon_table.to_csv(
      PAIRWISE_WILCOX_FILE,
      index=False,
  )
  
  print("\nPaired Wilcoxon tests with Holm correction:")
  print(
      wilcoxon_table.to_string(
          index=False
      )
  )
  
  
  # ============================================================
  # BOXPLOT
  # ============================================================
  
  plot_groups = [
      wide["p2"].to_numpy(),
      wide["p3"].to_numpy(),
      wide["p4"].to_numpy(),
  ]
  
  fig, ax = plt.subplots(
      figsize=(7.2, 5.4)
  )
  
  boxplot = ax.boxplot(
      plot_groups,
      labels=["p2", "p3", "p4"],
      patch_artist=True,
      widths=0.55,
      medianprops={
          "linewidth": 2.0,
          "color": "black",
      },
      boxprops={
          "linewidth": 1.0,
          "edgecolor": "black",
      },
      whiskerprops={
          "linewidth": 1.0,
      },
      capprops={
          "linewidth": 1.0,
      },
      flierprops={
          "marker": "o",
          "markerfacecolor": "white",
          "markeredgecolor": "black",
          "markersize": 4,
      },
  )
  
  gray_levels = [
      "0.80",
      "0.62",
      "0.42",
  ]
  
  for box, gray_level in zip(
      boxplot["boxes"],
      gray_levels,
  ):
      box.set_facecolor(gray_level)
  
  
  # Add paired replicate values as lightly jittered points.
  rng = np.random.default_rng(12345)
  
  for position, population in enumerate(
      ["p2", "p3", "p4"],
      start=1,
  ):
  
      values = wide[population].to_numpy()
  
      jitter = rng.normal(
          loc=0.0,
          scale=0.035,
          size=len(values),
      )
  
      ax.scatter(
          np.full(len(values), position) + jitter,
          values,
          s=9,
          alpha=0.20,
          color="black",
          linewidths=0,
          zorder=3,
      )
  
  
  ax.set_title(
      "Final effective population size in Simulation 1"
  )
  
  ax.set_xlabel(
      "Population"
  )
  
  ax.set_ylabel(
      r"$N_e$ at generation 5000"
  )
  
  ax.spines["top"].set_visible(False)
  ax.spines["right"].set_visible(False)
  
  ax.grid(
      axis="y",
      linewidth=0.5,
      alpha=0.22,
  )
  
  fig.tight_layout()
  
  fig.savefig(
      BOXPLOT_PNG,
      dpi=400,
      bbox_inches="tight",
  )
  
  fig.savefig(
      BOXPLOT_PDF,
      bbox_inches="tight",
  )
  
  fig.savefig(
      BOXPLOT_SVG,
      format="svg",
      bbox_inches="tight",
  )
  
  plt.close(fig)
  
  
  # ============================================================
  # FINAL REPORT
  # ============================================================
  
  print("\nAnalysis completed successfully.")
  
  print(f"Long table: {LONG_TABLE_FILE}")
  print(f"Summary: {SUMMARY_FILE}")
  print(f"ANOVA: {ANOVA_FILE}")
  print(f"Paired t-tests: {PAIRWISE_T_FILE}")
  print(f"Friedman test: {FRIEDMAN_FILE}")
  print(f"Wilcoxon tests: {PAIRWISE_WILCOX_FILE}")
  print(f"Boxplot PNG: {BOXPLOT_PNG}")
  print(f"Boxplot PDF: {BOXPLOT_PDF}")
  print(f"Boxplot SVG: {BOXPLOT_SVG}")
