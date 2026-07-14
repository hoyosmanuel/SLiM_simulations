1.) Pruebas de permutación
---------------------------

.. code-block:: bash

  nano permutation_test_functional_TE_diversity_tesis1.py

.. code-block:: bash

  #!/usr/bin/env python3
  
  from __future__ import annotations
  
  from itertools import combinations, permutations
  from pathlib import Path
  
  import numpy as np
  import pandas as pd
  import matplotlib.pyplot as plt
  
  
  # ============================================================
  # CONFIGURACIÓN
  # ============================================================
  
  BASE = Path(
      "/lustre/scratch/mhoyosro/project1/SLIM/tesis1_output"
  )
  
  INPUT_FILE = (
      BASE
      / "functional_TE_diversity"
      / "tesis1_functional_TE_diversity_metrics.csv"
  )
  
  OUT_DIR = (
      BASE
      / "functional_TE_diversity"
      / "permutation_results"
  )
  
  OUT_DIR.mkdir(
      parents=True,
      exist_ok=True,
  )
  
  POPULATIONS = [
      "p2",
      "p3",
      "p4",
  ]
  
  GENERATIONS = [
      1046,
      5000,
  ]
  
  METRICS = {
      "functional_richness": (
          "Functional TE richness"
      ),
      "functional_shannon": (
          "Functional TE Shannon diversity"
      ),
  }
  
  # Número de permutaciones Monte Carlo.
  N_PERMUTATIONS = 99_999
  
  # Procesar las permutaciones por bloques para evitar usar
  # demasiada memoria.
  BATCH_SIZE = 2_000
  
  RANDOM_SEED = 20260714
  ALPHA = 0.05
  
  
  # ============================================================
  # FUNCIONES
  # ============================================================
  
  def global_statistic(values: np.ndarray) -> float:
      """
      Variación entre las medias de p2, p3 y p4.
  
      values tiene forma:
          número de réplicas × 3 poblaciones
      """
  
      group_means = np.mean(
          values,
          axis=0,
      )
  
      grand_mean = np.mean(
          group_means
      )
  
      return float(
          np.sum(
              (
                  group_means
                  - grand_mean
              ) ** 2
          )
      )
  
  
  def blocked_global_permutation_test(
      values: np.ndarray,
      n_permutations: int,
      rng: np.random.Generator,
  ) -> tuple[float, float]:
      """
      Permuta p2, p3 y p4 DENTRO de cada réplica.
  
      De esta manera se conserva el emparejamiento producido
      por la historia ancestral compartida.
      """
  
      observed = global_statistic(
          values
      )
  
      possible_permutations = np.array(
          list(permutations([0, 1, 2])),
          dtype=int,
      )
  
      n_blocks = values.shape[0]
  
      n_extreme = 0
      completed = 0
  
      while completed < n_permutations:
  
          current_batch = min(
              BATCH_SIZE,
              n_permutations - completed,
          )
  
          # Para cada permutación y réplica seleccionamos una
          # de las seis formas posibles de reordenar p2/p3/p4.
          permutation_choices = rng.integers(
              0,
              len(possible_permutations),
              size=(
                  current_batch,
                  n_blocks,
              ),
          )
  
          column_indexes = (
              possible_permutations[
                  permutation_choices
              ]
          )
  
          permuted_values = np.take_along_axis(
              values[None, :, :],
              column_indexes,
              axis=2,
          )
  
          group_means = np.mean(
              permuted_values,
              axis=1,
          )
  
          grand_means = np.mean(
              group_means,
              axis=1,
              keepdims=True,
          )
  
          permutation_statistics = np.sum(
              (
                  group_means
                  - grand_means
              ) ** 2,
              axis=1,
          )
  
          n_extreme += int(
              np.sum(
                  permutation_statistics
                  >= observed
              )
          )
  
          completed += current_batch
  
      # Corrección +1 para que el valor p nunca sea exactamente 0.
      p_value = (
          n_extreme + 1
      ) / (
          n_permutations + 1
      )
  
      return observed, float(p_value)
  
  
  def paired_sign_flip_test(
      values_a: np.ndarray,
      values_b: np.ndarray,
      n_permutations: int,
      rng: np.random.Generator,
  ) -> tuple[float, float]:
      """
      Prueba pareada de permutación para dos poblaciones.
  
      Bajo la hipótesis nula, intercambiar A y B dentro de una
      réplica equivale a multiplicar la diferencia por +1 o -1.
  
      Estadístico:
          valor absoluto de la diferencia media.
      """
  
      differences = (
          values_a - values_b
      ).astype(float)
  
      observed = abs(
          float(np.mean(differences))
      )
  
      n_blocks = len(differences)
  
      n_extreme = 0
      completed = 0
  
      while completed < n_permutations:
  
          current_batch = min(
              BATCH_SIZE,
              n_permutations - completed,
          )
  
          signs = rng.choice(
              np.array([-1.0, 1.0]),
              size=(
                  current_batch,
                  n_blocks,
              ),
          )
  
          permuted_statistics = np.abs(
              np.mean(
                  signs
                  * differences[None, :],
                  axis=1,
              )
          )
  
          n_extreme += int(
              np.sum(
                  permuted_statistics
                  >= observed
              )
          )
  
          completed += current_batch
  
      p_value = (
          n_extreme + 1
      ) / (
          n_permutations + 1
      )
  
      return observed, float(p_value)
  
  
  def holm_adjust(
      p_values: list[float],
  ) -> list[float]:
      """
      Corrección secuencial de Holm.
      """
  
      p_array = np.asarray(
          p_values,
          dtype=float,
      )
  
      n = len(p_array)
      order = np.argsort(p_array)
  
      adjusted_sorted = np.empty(
          n,
          dtype=float,
      )
  
      running_maximum = 0.0
  
      for rank, original_index in enumerate(order):
  
          adjusted_value = min(
              1.0,
              (
                  n - rank
              )
              * p_array[original_index],
          )
  
          running_maximum = max(
              running_maximum,
              adjusted_value,
          )
  
          adjusted_sorted[rank] = (
              running_maximum
          )
  
      adjusted = np.empty(
          n,
          dtype=float,
      )
  
      for rank, original_index in enumerate(order):
          adjusted[original_index] = (
              adjusted_sorted[rank]
          )
  
      return adjusted.tolist()
  
  
  # ============================================================
  # LEER LOS DATOS
  # ============================================================
  
  if not INPUT_FILE.is_file():
      raise FileNotFoundError(
          f"No existe:\n{INPUT_FILE}"
      )
  
  data = pd.read_csv(
      INPUT_FILE
  )
  
  required_columns = {
      "rep",
      "generation",
      "population",
      "functional_richness",
      "functional_shannon",
  }
  
  missing_columns = (
      required_columns
      - set(data.columns)
  )
  
  if missing_columns:
      raise ValueError(
          "Faltan columnas:\n"
          + "\n".join(
              sorted(missing_columns)
          )
      )
  
  data = data[
      data["generation"].isin(
          GENERATIONS
      )
      & data["population"].isin(
          POPULATIONS
      )
  ].copy()
  
  
  # ============================================================
  # ESTADÍSTICA DESCRIPTIVA
  # ============================================================
  
  descriptive_rows = []
  
  for metric, label in METRICS.items():
  
      for generation in GENERATIONS:
  
          for population in POPULATIONS:
  
              values = data.loc[
                  (
                      data["generation"]
                      == generation
                  )
                  & (
                      data["population"]
                      == population
                  ),
                  metric,
              ].dropna()
  
              descriptive_rows.append(
                  {
                      "metric": metric,
                      "metric_label": label,
                      "generation": generation,
                      "population": population,
                      "n": len(values),
                      "mean": values.mean(),
                      "sd": values.std(ddof=1),
                      "median": values.median(),
                      "q25": values.quantile(0.25),
                      "q75": values.quantile(0.75),
                      "minimum": values.min(),
                      "maximum": values.max(),
                  }
              )
  
  descriptive = pd.DataFrame(
      descriptive_rows
  )
  
  descriptive_file = (
      OUT_DIR
      / "functional_TE_diversity_descriptive.csv"
  )
  
  descriptive.to_csv(
      descriptive_file,
      index=False,
  )
  
  
  # ============================================================
  # PRUEBAS GLOBALES Y PAREADAS
  # ============================================================
  
  rng = np.random.default_rng(
      RANDOM_SEED
  )
  
  global_rows = []
  pairwise_rows = []
  
  for metric, metric_label in METRICS.items():
  
      for generation in GENERATIONS:
  
          subset = data[
              data["generation"]
              == generation
          ]
  
          wide = subset.pivot(
              index="rep",
              columns="population",
              values=metric,
          )
  
          wide = wide.dropna(
              subset=POPULATIONS
          )
  
          wide = wide[
              POPULATIONS
          ]
  
          if len(wide) < 2:
              raise RuntimeError(
                  f"No hay suficientes réplicas completas para "
                  f"{metric}, generación {generation}."
              )
  
          matrix = wide.to_numpy(
              dtype=float
          )
  
          observed_statistic, global_p = (
              blocked_global_permutation_test(
                  values=matrix,
                  n_permutations=N_PERMUTATIONS,
                  rng=rng,
              )
          )
  
          population_means = {
              population: float(
                  wide[population].mean()
              )
              for population in POPULATIONS
          }
  
          population_medians = {
              population: float(
                  wide[population].median()
              )
              for population in POPULATIONS
          }
  
          global_rows.append(
              {
                  "metric": metric,
                  "metric_label": metric_label,
                  "generation": generation,
                  "n_complete_replicates": len(wide),
                  "n_permutations": N_PERMUTATIONS,
                  "observed_global_statistic": (
                      observed_statistic
                  ),
                  "permutation_p_value": global_p,
                  "significant_at_0.05": (
                      global_p < ALPHA
                  ),
                  "mean_p2": population_means["p2"],
                  "mean_p3": population_means["p3"],
                  "mean_p4": population_means["p4"],
                  "median_p2": population_medians["p2"],
                  "median_p3": population_medians["p3"],
                  "median_p4": population_medians["p4"],
              }
          )
  
          temporary_pairwise = []
  
          for pop_a, pop_b in combinations(
              POPULATIONS,
              2,
          ):
  
              values_a = wide[
                  pop_a
              ].to_numpy(dtype=float)
  
              values_b = wide[
                  pop_b
              ].to_numpy(dtype=float)
  
              observed_difference, raw_p = (
                  paired_sign_flip_test(
                      values_a=values_a,
                      values_b=values_b,
                      n_permutations=N_PERMUTATIONS,
                      rng=rng,
                  )
              )
  
              differences = (
                  values_a - values_b
              )
  
              difference_sd = np.std(
                  differences,
                  ddof=1,
              )
  
              if difference_sd > 0:
                  paired_dz = (
                      np.mean(differences)
                      / difference_sd
                  )
              else:
                  paired_dz = 0.0
  
              temporary_pairwise.append(
                  {
                      "metric": metric,
                      "metric_label": metric_label,
                      "generation": generation,
                      "population_A": pop_a,
                      "population_B": pop_b,
                      "comparison": (
                          f"{pop_a} vs {pop_b}"
                      ),
                      "n_pairs": len(wide),
                      "n_permutations": N_PERMUTATIONS,
                      "mean_A": float(
                          np.mean(values_a)
                      ),
                      "mean_B": float(
                          np.mean(values_b)
                      ),
                      "median_A": float(
                          np.median(values_a)
                      ),
                      "median_B": float(
                          np.median(values_b)
                      ),
                      "mean_difference_A_minus_B": float(
                          np.mean(differences)
                      ),
                      "median_difference_A_minus_B": float(
                          np.median(differences)
                      ),
                      "absolute_observed_mean_difference": (
                          observed_difference
                      ),
                      "paired_dz": float(paired_dz),
                      "raw_permutation_p": raw_p,
                      "global_test_significant": (
                          global_p < ALPHA
                      ),
                  }
              )
  
          corrected_p_values = holm_adjust(
              [
                  row["raw_permutation_p"]
                  for row in temporary_pairwise
              ]
          )
  
          for row, corrected_p in zip(
              temporary_pairwise,
              corrected_p_values,
          ):
  
              row["holm_adjusted_p"] = (
                  corrected_p
              )
  
              row["significant_after_holm"] = (
                  corrected_p < ALPHA
              )
  
              pairwise_rows.append(row)
  
  
  global_results = pd.DataFrame(
      global_rows
  )
  
  pairwise_results = pd.DataFrame(
      pairwise_rows
  )
  
  global_file = (
      OUT_DIR
      / "functional_TE_diversity_global_permutation_tests.csv"
  )
  
  pairwise_file = (
      OUT_DIR
      / "functional_TE_diversity_pairwise_permutation_holm.csv"
  )
  
  global_results.to_csv(
      global_file,
      index=False,
  )
  
  pairwise_results.to_csv(
      pairwise_file,
      index=False,
  )
  
  
  # ============================================================
  # FIGURA
  # ============================================================
  
  fig, axes = plt.subplots(
      nrows=1,
      ncols=2,
      figsize=(14, 6),
  )
  
  generation_offsets = {
      1046: -0.18,
      5000: 0.18,
  }
  
  population_positions = {
      "p2": 1.0,
      "p3": 2.0,
      "p4": 3.0,
  }
  
  plot_rng = np.random.default_rng(
      RANDOM_SEED
  )
  
  for axis, (
      metric,
      metric_label,
  ) in zip(
      axes,
      METRICS.items(),
  ):
  
      legend_handles = []
      legend_labels = []
  
      for generation in GENERATIONS:
  
          values_for_boxes = []
          positions = []
  
          for population in POPULATIONS:
  
              values = data.loc[
                  (
                      data["generation"]
                      == generation
                  )
                  & (
                      data["population"]
                      == population
                  ),
                  metric,
              ].dropna().to_numpy()
  
              position = (
                  population_positions[
                      population
                  ]
                  + generation_offsets[
                      generation
                  ]
              )
  
              positions.append(position)
              values_for_boxes.append(values)
  
              jitter = plot_rng.normal(
                  0.0,
                  0.025,
                  size=len(values),
              )
  
              axis.scatter(
                  np.full(
                      len(values),
                      position,
                  )
                  + jitter,
                  values,
                  s=12,
                  alpha=0.18,
                  zorder=1,
              )
  
          boxplot = axis.boxplot(
              values_for_boxes,
              positions=positions,
              widths=0.28,
              patch_artist=True,
              showfliers=False,
              medianprops={
                  "linewidth": 2.0,
              },
              boxprops={
                  "alpha": 0.65,
              },
          )
  
          legend_handles.append(
              boxplot["boxes"][0]
          )
  
          legend_labels.append(
              f"Generation {generation}"
          )
  
      axis.set_xticks(
          [
              population_positions[p]
              for p in POPULATIONS
          ]
      )
  
      axis.set_xticklabels(
          POPULATIONS
      )
  
      axis.set_xlabel(
          "Population"
      )
  
      axis.set_ylabel(
          metric_label
      )
  
      axis.set_title(
          metric_label
      )
  
      axis.spines["top"].set_visible(False)
      axis.spines["right"].set_visible(False)
  
      axis.tick_params(
          direction="out"
      )
  
      axis.legend(
          legend_handles,
          legend_labels,
          frameon=False,
      )
  
  
  fig.suptitle(
      (
          "tesis1: diversity of the functional mobilome\n"
          "TE lineages with active fraction ≥ 0.70"
      ),
      fontsize=15,
  )
  
  fig.tight_layout(
      rect=[
          0,
          0,
          1,
          0.92,
      ]
  )
  
  png_file = (
      OUT_DIR
      / "tesis1_functional_TE_richness_Shannon.png"
  )
  
  pdf_file = (
      OUT_DIR
      / "tesis1_functional_TE_richness_Shannon.pdf"
  )
  
  svg_file = (
      OUT_DIR
      / "tesis1_functional_TE_richness_Shannon.svg"
  )
  
  fig.savefig(
      png_file,
      dpi=300,
      bbox_inches="tight",
  )
  
  fig.savefig(
      pdf_file,
      bbox_inches="tight",
  )
  
  fig.savefig(
      svg_file,
      format="svg",
      bbox_inches="tight",
  )
  
  plt.close(fig)
  
  
  # ============================================================
  # MOSTRAR RESULTADOS
  # ============================================================
  
  print("\nGLOBAL PERMUTATION TESTS")
  print("=" * 80)
  
  print(
      global_results.to_string(
          index=False,
          float_format=lambda value: (
              f"{value:.6g}"
          ),
      )
  )
  
  print("\nPAIRWISE PERMUTATION TESTS + HOLM")
  print("=" * 80)
  
  print(
      pairwise_results[
          [
              "metric",
              "generation",
              "comparison",
              "mean_difference_A_minus_B",
              "paired_dz",
              "raw_permutation_p",
              "holm_adjusted_p",
              "significant_after_holm",
          ]
      ].to_string(
          index=False,
          float_format=lambda value: (
              f"{value:.6g}"
          ),
      )
  )
  
  print("\nWrote:")
  print(descriptive_file)
  print(global_file)
  print(pairwise_file)
  print(png_file)
  print(pdf_file)
  print(svg_file)
