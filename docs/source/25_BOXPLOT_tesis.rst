1) extract_functional_TE_diversity_one_rep.py
--------------------------------------------------

.. code-block:: bash

    nano extract_functional_TE_diversity_one_rep.py

.. code-block:: bash

  #!/usr/bin/env python3
  
  from __future__ import annotations
  
  from pathlib import Path
  import argparse
  import csv
  import sys
  
  import numpy as np
  import pandas as pd
  
  
  # ============================================================
  # CONFIGURACIÓN GENERAL
  # ============================================================
  
  BASE = Path(
      "/lustre/scratch/mhoyosro/project1/SLIM/tesis1_output"
  )
  
  INPUT_DIR = (
      BASE
      / "analisis"
  )
  
  OUT_DIR = (
      BASE
      / "functional_TE_diversity"
      / "per_rep"
  )
  
  OUT_DIR.mkdir(
      parents=True,
      exist_ok=True,
  )
  
  JOB_ID = "24929362"
  
  TARGET_GENERATIONS = (
      1046,
      5000,
  )
  
  TARGET_POPULATIONS = (
      "p2",
      "p3",
      "p4",
  )
  
  ACTIVITY_THRESHOLD = 0.70
  
  CHUNKSIZE = 500_000
  
  
  # ============================================================
  # FUNCIONES
  # ============================================================
  
  def parse_te_type(
      series: pd.Series,
  ) -> pd.DataFrame:
      """
      Separa TE_Type en clase de TE y población.
  
      Ejemplos:
  
      DNA_TE_p2
      RNA_TE_p3
      LTR_TE_p4
      SINE_TE_p2
      """
  
      parsed = series.astype(str).str.extract(
          r"^(DNA_TE|RNA_TE|LTR_TE|SINE_TE)_(p[1-4])$"
      )
  
      parsed.columns = [
          "te_class",
          "population",
      ]
  
      parsed["te_class"] = (
          parsed["te_class"]
          .str.upper()
      )
  
      parsed["population"] = (
          parsed["population"]
          .str.lower()
      )
  
      return parsed
  
  
  def shannon_index(
      abundances: list[int],
  ) -> float:
      """
      Calcula Shannon usando las copias activas como abundancia.
  
      H = -sum(p_i * ln(p_i))
      """
  
      values = np.asarray(
          abundances,
          dtype=float,
      )
  
      values = values[
          np.isfinite(values)
          & (values > 0)
      ]
  
      if len(values) == 0:
          return 0.0
  
      total = values.sum()
  
      if total <= 0:
          return 0.0
  
      proportions = values / total
  
      return float(
          -np.sum(
              proportions
              * np.log(proportions)
          )
      )
  
  
  def validate_input_columns(
      path: Path,
  ) -> None:
  
      header = pd.read_csv(
          path,
          nrows=0,
      )
  
      required = {
          "Generation",
          "TE_Type",
          "TAG",
          "ORIGIN_TICK",
          "CARRIER_FREQ",
          "ACTIVE_COPIES",
          "DISABLED_COPIES",
          "ACTIVE_PERCENT",
          "DISABLED_PERCENT",
      }
  
      missing = sorted(
          required.difference(
              header.columns
          )
      )
  
      if missing:
          raise ValueError(
              f"Faltan columnas obligatorias en {path.name}: "
              f"{missing}"
          )
  
  
  def read_target_lineages(
      path: Path,
  ) -> dict:
      """
      Lee el CSV por chunks y conserva únicamente los linajes de:
  
      - generación 1046
      - generación 5000
      - poblaciones p2, p3 y p4
      """
  
      usecols = [
          "Generation",
          "TE_Type",
          "TAG",
          "ORIGIN_TICK",
          "CARRIER_FREQ",
          "ACTIVE_COPIES",
          "DISABLED_COPIES",
          "ACTIVE_PERCENT",
          "DISABLED_PERCENT",
      ]
  
      lineages = {}
  
      rows_seen = 0
  
      reader = pd.read_csv(
          path,
          usecols=usecols,
          chunksize=CHUNKSIZE,
          low_memory=False,
      )
  
      for chunk_number, chunk in enumerate(
          reader,
          start=1,
      ):
  
          rows_seen += len(chunk)
  
          chunk = chunk.rename(
              columns={
                  "Generation": "generation",
                  "TE_Type": "te_type",
                  "TAG": "tag",
                  "ORIGIN_TICK": "origin_tick",
                  "CARRIER_FREQ": "carrier_frequency",
                  "ACTIVE_COPIES": "active_copies",
                  "DISABLED_COPIES": "disabled_copies",
                  "ACTIVE_PERCENT": "active_percent",
                  "DISABLED_PERCENT": "disabled_percent",
              }
          )
  
          chunk["generation"] = pd.to_numeric(
              chunk["generation"],
              errors="coerce",
          )
  
          target = chunk[
              chunk["generation"].isin(
                  TARGET_GENERATIONS
              )
          ].copy()
  
          if target.empty:
              if chunk_number % 10 == 0:
                  print(
                      f"  chunk {chunk_number}: "
                      f"{rows_seen:,} filas revisadas"
                  )
              continue
  
          parsed = parse_te_type(
              target["te_type"]
          )
  
          target["te_class"] = (
              parsed["te_class"]
          )
  
          target["population"] = (
              parsed["population"]
          )
  
          numeric_columns = [
              "tag",
              "origin_tick",
              "carrier_frequency",
              "active_copies",
              "disabled_copies",
              "active_percent",
              "disabled_percent",
          ]
  
          for column in numeric_columns:
              target[column] = pd.to_numeric(
                  target[column],
                  errors="coerce",
              )
  
          target = target.dropna(
              subset=[
                  "generation",
                  "tag",
                  "origin_tick",
                  "carrier_frequency",
                  "active_copies",
                  "disabled_copies",
                  "te_class",
                  "population",
              ]
          ).copy()
  
          target["generation"] = (
              target["generation"]
              .astype(int)
          )
  
          target["tag"] = (
              target["tag"]
              .astype(int)
          )
  
          target["origin_tick"] = (
              target["origin_tick"]
              .astype(int)
          )
  
          target["active_copies"] = (
              target["active_copies"]
              .astype(int)
          )
  
          target["disabled_copies"] = (
              target["disabled_copies"]
              .astype(int)
          )
  
          target = target[
              target["population"].isin(
                  TARGET_POPULATIONS
              )
          ].copy()
  
          for row in target.itertuples(
              index=False
          ):
  
              total_copies = (
                  row.active_copies
                  + row.disabled_copies
              )
  
              if total_copies <= 0:
                  continue
  
              active_fraction = (
                  row.active_copies
                  / total_copies
              )
  
              functional = (
                  active_fraction
                  >= ACTIVITY_THRESHOLD
                  and row.active_copies > 0
              )
  
              key = (
                  row.generation,
                  row.population,
                  row.te_class,
                  row.tag,
              )
  
              current = {
                  "generation": row.generation,
                  "population": row.population,
                  "te_class": row.te_class,
                  "tag": row.tag,
                  "origin_tick": row.origin_tick,
                  "carrier_frequency": (
                      row.carrier_frequency
                  ),
                  "active_copies": (
                      row.active_copies
                  ),
                  "disabled_copies": (
                      row.disabled_copies
                  ),
                  "total_copies": (
                      total_copies
                  ),
                  "active_fraction": (
                      active_fraction
                  ),
                  "functional": (
                      functional
                  ),
              }
  
              if key in lineages:
                  previous = lineages[key]
  
                  same_values = (
                      previous["active_copies"]
                      == current["active_copies"]
                      and previous["disabled_copies"]
                      == current["disabled_copies"]
                      and np.isclose(
                          previous["carrier_frequency"],
                          current["carrier_frequency"],
                          equal_nan=True,
                      )
                  )
  
                  if not same_values:
                      raise RuntimeError(
                          "El mismo linaje apareció más de una vez "
                          "con valores diferentes:\n"
                          f"{key}"
                      )
  
                  continue
  
              lineages[key] = current
  
          if chunk_number % 10 == 0:
              print(
                  f"  chunk {chunk_number}: "
                  f"{rows_seen:,} filas revisadas"
              )
  
      print(
          f"Total de filas revisadas: {rows_seen:,}"
      )
  
      return lineages
  
  
  # ============================================================
  # ARGUMENTOS
  # ============================================================
  
  parser = argparse.ArgumentParser(
      description=(
          "Extrae riqueza y Shannon del moviloma funcional "
          "para una réplica de tesis1 a partir del CSV de análisis."
      )
  )
  
  parser.add_argument(
      "rep",
      type=int,
      help="Número de réplica, entre 1 y 100.",
  )
  
  args = parser.parse_args()
  
  rep = args.rep
  
  if rep < 1 or rep > 100:
      raise SystemExit(
          "El número de réplica debe estar entre 1 y 100."
      )
  
  
  # ============================================================
  # ARCHIVOS
  # ============================================================
  
  input_file = (
      INPUT_DIR
      / f"tesis1_{JOB_ID}_{rep}.csv"
  )
  
  lineages_out = (
      OUT_DIR
      / f"rep{rep}_functional_TE_lineages.csv"
  )
  
  metrics_out = (
      OUT_DIR
      / f"rep{rep}_functional_TE_diversity.csv"
  )
  
  if not input_file.is_file():
      raise FileNotFoundError(
          f"No existe el archivo de entrada:\n{input_file}"
      )
  
  validate_input_columns(
      input_file
  )
  
  print("=" * 70)
  print(f"Replica:   {rep}")
  print(f"Input:     {input_file}")
  print(f"Threshold: {ACTIVITY_THRESHOLD:.2f}")
  print(f"Chunksize: {CHUNKSIZE:,}")
  print("=" * 70)
  
  
  # ============================================================
  # EXTRAER LINAJES EN 1046 Y 5000
  # ============================================================
  
  lineages = read_target_lineages(
      input_file
  )
  
  if not lineages:
      raise RuntimeError(
          f"No se extrajo ningún linaje de {input_file.name}."
      )
  
  
  # ============================================================
  # AÑADIR NÚMERO DE RÉPLICA
  # ============================================================
  
  for row in lineages.values():
      row["rep"] = rep
  
  
  # ============================================================
  # GUARDAR TODOS LOS LINAJES
  # ============================================================
  
  lineage_columns = [
      "rep",
      "generation",
      "population",
      "te_class",
      "tag",
      "origin_tick",
      "carrier_frequency",
      "active_copies",
      "disabled_copies",
      "total_copies",
      "active_fraction",
      "functional",
  ]
  
  with lineages_out.open(
      "w",
      newline="",
  ) as handle:
  
      writer = csv.DictWriter(
          handle,
          fieldnames=lineage_columns,
      )
  
      writer.writeheader()
  
      for key in sorted(lineages):
          writer.writerow(
              lineages[key]
          )
  
  
  # ============================================================
  # CALCULAR RIQUEZA Y SHANNON FUNCIONALES
  # ============================================================
  
  metric_rows = []
  
  for generation in TARGET_GENERATIONS:
  
      for population in TARGET_POPULATIONS:
  
          selected = [
              row
              for row in lineages.values()
              if (
                  row["generation"] == generation
                  and row["population"] == population
                  and row["functional"]
              )
          ]
  
          active_abundances = [
              row["active_copies"]
              for row in selected
          ]
  
          functional_richness = len(
              selected
          )
  
          functional_shannon = shannon_index(
              active_abundances
          )
  
          total_active_copies = sum(
              active_abundances
          )
  
          if selected:
              mean_active_fraction = float(
                  np.mean(
                      [
                          row["active_fraction"]
                          for row in selected
                      ]
                  )
              )
          else:
              mean_active_fraction = 0.0
  
          metric_rows.append(
              {
                  "rep": rep,
                  "generation": generation,
                  "population": population,
                  "activity_threshold": (
                      ACTIVITY_THRESHOLD
                  ),
                  "functional_richness": (
                      functional_richness
                  ),
                  "functional_shannon": (
                      functional_shannon
                  ),
                  "total_active_copies": (
                      total_active_copies
                  ),
                  "mean_active_fraction": (
                      mean_active_fraction
                  ),
              }
          )
  
  
  metrics_columns = [
      "rep",
      "generation",
      "population",
      "activity_threshold",
      "functional_richness",
      "functional_shannon",
      "total_active_copies",
      "mean_active_fraction",
  ]
  
  with metrics_out.open(
      "w",
      newline="",
  ) as handle:
  
      writer = csv.DictWriter(
          handle,
          fieldnames=metrics_columns,
      )
  
      writer.writeheader()
      writer.writerows(metric_rows)
  
  
  # ============================================================
  # VALIDACIÓN
  # ============================================================
  
  if len(metric_rows) != 6:
      raise RuntimeError(
          f"Se produjeron {len(metric_rows)} filas de métricas; "
          "se esperaban exactamente 6."
      )
  
  observed_combinations = {
      (
          row["generation"],
          row["population"],
      )
      for row in metric_rows
  }
  
  expected_combinations = {
      (
          generation,
          population,
      )
      for generation in TARGET_GENERATIONS
      for population in TARGET_POPULATIONS
  }
  
  if observed_combinations != expected_combinations:
      raise RuntimeError(
          "Las combinaciones generación-población "
          "no son las esperadas."
      )
  
  print(
      f"Total lineages extracted: {len(lineages):,}"
  )
  
  print(
      "Functional lineages: "
      f"{sum(row['functional'] for row in lineages.values()):,}"
  )
  
  print(f"Wrote: {lineages_out}")
  print(f"Wrote: {metrics_out}")
  print("Finished successfully.")


2. Lanzar el código para 100 réplicas
--------------------------------------------------

.. code-block:: bash

    nano run_functional_TE_diversity_tesis1.sh

.. code-block:: bash

  #!/bin/bash
  #SBATCH --job-name=divTEt1
  #SBATCH --output=logs_analysis/divTEt1_%A_%a.out
  #SBATCH --error=logs_analysis/divTEt1_%A_%a.err
  #SBATCH --partition=nocona
  #SBATCH --nodes=1
  #SBATCH --ntasks=1
  #SBATCH --cpus-per-task=1
  #SBATCH --array=1-100%20
  #SBATCH --time=04:00:00
  #SBATCH --mem=4G
  
  set -euo pipefail
  
  BASE="/lustre/scratch/mhoyosro/project1/SLIM/tesis1_output"
  
  cd "$BASE" || exit 1
  
  mkdir -p logs_analysis
  mkdir -p functional_TE_diversity/per_rep
  
  . "$HOME/conda/etc/profile.d/conda.sh"
  conda activate biopython
  
  REP="${SLURM_ARRAY_TASK_ID}"
  
  echo "Starting rep ${REP}"
  date
  
  python3 \
      extract_functional_TE_diversity_one_rep.py \
      "${REP}"
  
  echo "Finished rep ${REP}"
  date



3. Unir las 100 réplicas
--------------------------------------------------

.. code-block:: bash

    nano merge_functional_TE_diversity_tesis1.py

.. code-block:: bash

  #!/usr/bin/env python3
  
  from pathlib import Path
  import re
  
  import pandas as pd
  
  
  # ============================================================
  # CONFIGURACIÓN
  # ============================================================
  
  BASE = Path(
      "/lustre/scratch/mhoyosro/project1/SLIM/tesis1_output"
  )
  
  INPUT_DIR = (
      BASE
      / "functional_TE_diversity"
      / "per_rep"
  )
  
  OUTPUT_FILE = (
      BASE
      / "functional_TE_diversity"
      / "tesis1_functional_TE_diversity_metrics.csv"
  )
  
  EXPECTED_REPLICATES = 100
  EXPECTED_ROWS_PER_REP = 6
  
  
  # ============================================================
  # FUNCIONES
  # ============================================================
  
  def extract_rep(path: Path) -> int:
  
      match = re.fullmatch(
          r"rep(\d+)_functional_TE_diversity\.csv",
          path.name,
      )
  
      if match is None:
          raise ValueError(
              f"Nombre inesperado: {path.name}"
          )
  
      return int(
          match.group(1)
      )
  
  
  # ============================================================
  # LOCALIZAR ARCHIVOS
  # ============================================================
  
  files = sorted(
      INPUT_DIR.glob(
          "rep*_functional_TE_diversity.csv"
      ),
      key=extract_rep,
  )
  
  print(
      f"Files found: {len(files)}"
  )
  
  if len(files) != EXPECTED_REPLICATES:
      raise RuntimeError(
          f"Se encontraron {len(files)} archivos; "
          f"se esperaban {EXPECTED_REPLICATES}."
      )
  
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
          "Faltan réplicas:\n"
          + ", ".join(
              map(str, missing_reps)
          )
      )
  
  if duplicated_reps:
      raise RuntimeError(
          "Hay réplicas duplicadas:\n"
          + ", ".join(
              map(str, duplicated_reps)
          )
      )
  
  
  # ============================================================
  # LEER Y VALIDAR
  # ============================================================
  
  tables = []
  reference_columns = None
  
  for path in files:
  
      rep = extract_rep(path)
  
      table = pd.read_csv(
          path
      )
  
      if len(table) != EXPECTED_ROWS_PER_REP:
          raise RuntimeError(
              f"{path.name} contiene {len(table)} filas; "
              f"se esperaban {EXPECTED_ROWS_PER_REP}."
          )
  
      if reference_columns is None:
          reference_columns = (
              table.columns.tolist()
          )
  
      elif table.columns.tolist() != reference_columns:
          raise RuntimeError(
              f"Columnas incompatibles en {path.name}."
          )
  
      if set(table["rep"].unique()) != {rep}:
          raise RuntimeError(
              f"La columna rep de {path.name} no coincide "
              f"con rep{rep}."
          )
  
      observed_generations = set(
          table["generation"].unique()
      )
  
      if observed_generations != {1046, 5000}:
          raise RuntimeError(
              f"Generaciones incorrectas en {path.name}: "
              f"{sorted(observed_generations)}"
          )
  
      observed_populations = set(
          table["population"].unique()
      )
  
      if observed_populations != {
          "p2",
          "p3",
          "p4",
      }:
          raise RuntimeError(
              f"Poblaciones incorrectas en {path.name}: "
              f"{sorted(observed_populations)}"
          )
  
      tables.append(table)
  
      print(
          f"rep{rep}: OK"
      )
  
  
  # ============================================================
  # UNIR
  # ============================================================
  
  combined = pd.concat(
      tables,
      ignore_index=True,
  )
  
  combined = combined.sort_values(
      [
          "generation",
          "population",
          "rep",
      ]
  ).reset_index(drop=True)
  
  expected_total_rows = (
      EXPECTED_REPLICATES
      * EXPECTED_ROWS_PER_REP
  )
  
  if len(combined) != expected_total_rows:
      raise RuntimeError(
          f"El archivo combinado tiene {len(combined)} filas; "
          f"se esperaban {expected_total_rows}."
      )
  
  combined.to_csv(
      OUTPUT_FILE,
      index=False,
  )
  
  print("\nMerge completed successfully.")
  print(f"Wrote: {OUTPUT_FILE}")
  print(f"Rows: {len(combined)}")
  print(
      f"Replicates: {combined['rep'].nunique()}"
  )

4. Pruebas de permutación y figuras
-----------------------------------
  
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
  
  POPULATIONS = (
      "p2",
      "p3",
      "p4",
  )
  
  GENERATIONS = (
      1046,
      5000,
  )
  
  METRICS = {
      "functional_richness": (
          "Functional TE richness"
      ),
      "functional_shannon": (
          "Functional TE Shannon diversity"
      ),
  }
  
  N_PERMUTATIONS = 99_999
  BATCH_SIZE = 2_000
  RANDOM_SEED = 20260714
  ALPHA = 0.05
  
  
  # ============================================================
  # FUNCIONES ESTADÍSTICAS
  # ============================================================
  
  def global_statistic(
      values: np.ndarray,
  ) -> float:
      """
      Variación entre las medias de p2, p3 y p4.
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
  
  
  def blocked_global_test(
      values: np.ndarray,
      rng: np.random.Generator,
  ) -> tuple[float, float]:
      """
      Permuta las etiquetas p2, p3 y p4 dentro de cada réplica.
      """
  
      observed = global_statistic(
          values
      )
  
      possible_orders = np.asarray(
          list(
              permutations(
                  [0, 1, 2]
              )
          ),
          dtype=int,
      )
  
      n_reps = values.shape[0]
  
      n_extreme = 0
      completed = 0
  
      while completed < N_PERMUTATIONS:
  
          current_batch = min(
              BATCH_SIZE,
              N_PERMUTATIONS - completed,
          )
  
          selections = rng.integers(
              0,
              len(possible_orders),
              size=(
                  current_batch,
                  n_reps,
              ),
          )
  
          indexes = possible_orders[
              selections
          ]
  
          permuted = np.take_along_axis(
              values[None, :, :],
              indexes,
              axis=2,
          )
  
          means = np.mean(
              permuted,
              axis=1,
          )
  
          grand_means = np.mean(
              means,
              axis=1,
              keepdims=True,
          )
  
          statistics = np.sum(
              (
                  means
                  - grand_means
              ) ** 2,
              axis=1,
          )
  
          n_extreme += int(
              np.sum(
                  statistics >= observed
              )
          )
  
          completed += current_batch
  
      p_value = (
          n_extreme + 1
      ) / (
          N_PERMUTATIONS + 1
      )
  
      return observed, float(p_value)
  
  
  def paired_permutation_test(
      values_a: np.ndarray,
      values_b: np.ndarray,
      rng: np.random.Generator,
  ) -> tuple[float, float]:
      """
      Prueba pareada mediante cambio aleatorio de signo de las
      diferencias dentro de cada réplica.
      """
  
      differences = (
          values_a
          - values_b
      ).astype(float)
  
      observed = abs(
          float(
              np.mean(differences)
          )
      )
  
      n_reps = len(
          differences
      )
  
      n_extreme = 0
      completed = 0
  
      while completed < N_PERMUTATIONS:
  
          current_batch = min(
              BATCH_SIZE,
              N_PERMUTATIONS - completed,
          )
  
          signs = rng.choice(
              (-1.0, 1.0),
              size=(
                  current_batch,
                  n_reps,
              ),
          )
  
          statistics = np.abs(
              np.mean(
                  signs
                  * differences[None, :],
                  axis=1,
              )
          )
  
          n_extreme += int(
              np.sum(
                  statistics >= observed
              )
          )
  
          completed += current_batch
  
      p_value = (
          n_extreme + 1
      ) / (
          N_PERMUTATIONS + 1
      )
  
      return observed, float(p_value)
  
  
  def holm_adjust(
      p_values: list[float],
  ) -> list[float]:
      """
      Corrección de Holm para las tres comparaciones pareadas.
      """
  
      p_array = np.asarray(
          p_values,
          dtype=float,
      )
  
      n_tests = len(
          p_array
      )
  
      order = np.argsort(
          p_array
      )
  
      sorted_adjusted = np.empty(
          n_tests,
          dtype=float,
      )
  
      running_max = 0.0
  
      for rank, original_index in enumerate(
          order
      ):
  
          candidate = min(
              1.0,
              (
                  n_tests - rank
              )
              * p_array[original_index],
          )
  
          running_max = max(
              running_max,
              candidate,
          )
  
          sorted_adjusted[rank] = (
              running_max
          )
  
      adjusted = np.empty(
          n_tests,
          dtype=float,
      )
  
      for rank, original_index in enumerate(
          order
      ):
          adjusted[original_index] = (
              sorted_adjusted[rank]
          )
  
      return adjusted.tolist()
  
  
  # ============================================================
  # LEER DATOS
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
  
  missing = (
      required_columns
      - set(data.columns)
  )
  
  if missing:
      raise ValueError(
          "Faltan columnas:\n"
          + "\n".join(
              sorted(missing)
          )
      )
  
  if len(data) != 600:
      raise RuntimeError(
          f"El archivo tiene {len(data)} filas; "
          "se esperaban 600."
      )
  
  
  # ============================================================
  # DESCRIPTIVOS Y PRUEBAS
  # ============================================================
  
  rng = np.random.default_rng(
      RANDOM_SEED
  )
  
  descriptive_rows = []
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
              subset=list(POPULATIONS)
          )
  
          wide = wide[
              list(POPULATIONS)
          ]
  
          if len(wide) != 100:
              raise RuntimeError(
                  f"{metric}, generación {generation}: "
                  f"hay {len(wide)} réplicas completas; "
                  "se esperaban 100."
              )
  
          for population in POPULATIONS:
  
              values = wide[
                  population
              ]
  
              descriptive_rows.append(
                  {
                      "metric": metric,
                      "metric_label": (
                          metric_label
                      ),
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
  
          matrix = wide.to_numpy(
              dtype=float
          )
  
          observed_global, global_p = (
              blocked_global_test(
                  matrix,
                  rng,
              )
          )
  
          global_rows.append(
              {
                  "metric": metric,
                  "metric_label": metric_label,
                  "generation": generation,
                  "n_replicates": len(wide),
                  "n_permutations": (
                      N_PERMUTATIONS
                  ),
                  "observed_statistic": (
                      observed_global
                  ),
                  "permutation_p_value": (
                      global_p
                  ),
                  "significant_at_0.05": (
                      global_p < ALPHA
                  ),
                  "mean_p2": wide["p2"].mean(),
                  "mean_p3": wide["p3"].mean(),
                  "mean_p4": wide["p4"].mean(),
                  "median_p2": (
                      wide["p2"].median()
                  ),
                  "median_p3": (
                      wide["p3"].median()
                  ),
                  "median_p4": (
                      wide["p4"].median()
                  ),
              }
          )
  
          temporary_rows = []
  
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
                  paired_permutation_test(
                      values_a,
                      values_b,
                      rng,
                  )
              )
  
              differences = (
                  values_a
                  - values_b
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
  
              temporary_rows.append(
                  {
                      "metric": metric,
                      "metric_label": (
                          metric_label
                      ),
                      "generation": generation,
                      "comparison": (
                          f"{pop_a} vs {pop_b}"
                      ),
                      "population_A": pop_a,
                      "population_B": pop_b,
                      "n_pairs": len(wide),
                      "mean_A": (
                          np.mean(values_a)
                      ),
                      "mean_B": (
                          np.mean(values_b)
                      ),
                      "median_A": (
                          np.median(values_a)
                      ),
                      "median_B": (
                          np.median(values_b)
                      ),
                      "mean_difference_A_minus_B": (
                          np.mean(differences)
                      ),
                      "absolute_observed_difference": (
                          observed_difference
                      ),
                      "paired_dz": paired_dz,
                      "raw_permutation_p": raw_p,
                  }
              )
  
          corrected = holm_adjust(
              [
                  row["raw_permutation_p"]
                  for row in temporary_rows
              ]
          )
  
          for row, corrected_p in zip(
              temporary_rows,
              corrected,
          ):
  
              row["holm_adjusted_p"] = (
                  corrected_p
              )
  
              row["significant_after_holm"] = (
                  corrected_p < ALPHA
              )
  
              row["global_test_significant"] = (
                  global_p < ALPHA
              )
  
              pairwise_rows.append(row)
  
  
  descriptive = pd.DataFrame(
      descriptive_rows
  )
  
  global_results = pd.DataFrame(
      global_rows
  )
  
  pairwise_results = pd.DataFrame(
      pairwise_rows
  )
  
  
  # ============================================================
  # GUARDAR TABLAS
  # ============================================================
  
  descriptive_file = (
      OUT_DIR
      / "functional_TE_diversity_descriptive.csv"
  )
  
  global_file = (
      OUT_DIR
      / "functional_TE_diversity_global_permutation_tests.csv"
  )
  
  pairwise_file = (
      OUT_DIR
      / "functional_TE_diversity_pairwise_permutation_holm.csv"
  )
  
  descriptive.to_csv(
      descriptive_file,
      index=False,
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
  # FIGURA: RIQUEZA Y SHANNON
  # ============================================================
  
  fig, axes = plt.subplots(
      nrows=1,
      ncols=2,
      figsize=(14, 6),
  )
  
  population_positions = {
      "p2": 1.0,
      "p3": 2.0,
      "p4": 3.0,
  }
  
  generation_offsets = {
      1046: -0.18,
      5000: 0.18,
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
  
          box_values = []
          box_positions = []
  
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
              ].to_numpy(dtype=float)
  
              position = (
                  population_positions[
                      population
                  ]
                  + generation_offsets[
                      generation
                  ]
              )
  
              box_values.append(values)
              box_positions.append(position)
  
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
                  s=13,
                  alpha=0.18,
                  zorder=1,
              )
  
          boxes = axis.boxplot(
              box_values,
              positions=box_positions,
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
              boxes["boxes"][0]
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
  
      axis.legend(
          legend_handles,
          legend_labels,
          frameon=False,
      )
  
      axis.spines["top"].set_visible(
          False
      )
  
      axis.spines["right"].set_visible(
          False
      )
  
      axis.tick_params(
          direction="out"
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


5. mejor plot
-------------

.. code-block:: bash

  nano plot_functional_TE_diversity_tesis1.py

.. code-block:: bash


  #!/usr/bin/env python3
  
  from pathlib import Path
  
  import numpy as np
  import pandas as pd
  import matplotlib.pyplot as plt
  from matplotlib.patches import Patch
  
  
  # ============================================================
  # CONFIGURATION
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
  
  GENERATIONS = (
      1046,
      5000,
  )
  
  POPULATIONS = (
      "p2",
      "p3",
      "p4",
  )
  
  RANDOM_SEED = 20260714
  
  
  # ============================================================
  # PLOT APPEARANCE
  # ============================================================
  
  # Generation 1046:
  # transparent box with a black border.
  GEN_1046_FACE = "none"
  
  # Generation 5000:
  # light-gray box.
  GEN_5000_FACE = "lightgray"
  
  BOX_EDGE_COLOR = "black"
  MEDIAN_COLOR = "black"
  
  # Keep the replicate-point colors used previously.
  POPULATION_POINT_COLORS = {
      "p2": "tab:red",
      "p3": "tab:purple",
      "p4": "tab:brown",
  }
  
  # Horizontal separation between generations within a population.
  GENERATION_OFFSETS = {
      1046: -0.18,
      5000: 0.18,
  }
  
  POPULATION_POSITIONS = {
      "p2": 1.0,
      "p3": 2.0,
      "p4": 3.0,
  }
  
  
  # ============================================================
  # READ AND VALIDATE DATA
  # ============================================================
  
  if not INPUT_FILE.is_file():
      raise FileNotFoundError(
          f"Input file not found:\n{INPUT_FILE}"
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
          "The following required columns are missing:\n"
          + "\n".join(
              sorted(missing_columns)
          )
      )
  
  data = data[
      data["generation"].isin(GENERATIONS)
      & data["population"].isin(POPULATIONS)
  ].copy()
  
  if len(data) != 600:
      raise RuntimeError(
          f"The input table contains {len(data)} rows; "
          "600 rows were expected "
          "(100 replicates × 3 populations × 2 generations)."
      )
  
  duplicated = data.duplicated(
      subset=[
          "rep",
          "generation",
          "population",
      ]
  )
  
  if duplicated.any():
      raise RuntimeError(
          "Duplicated replicate-generation-population rows "
          "were detected in the input table."
      )
  
  
  # ============================================================
  # METRICS AND LABELS
  # ============================================================
  
  METRICS = {
      "functional_richness": {
          "panel_title": (
              "Richness of the functional TE fraction"
          ),
          "panel_subtitle": (
              "Number of TE lineages with active fraction ≥ 0.70"
          ),
          "y_label": (
              "Richness of the functional TE fraction"
          ),
      },
  
      "functional_shannon": {
          "panel_title": (
              "Diversity of the functional TE fraction"
          ),
          "panel_subtitle": (
              "Shannon index for TE lineages "
              "with active fraction ≥ 0.70"
          ),
          "y_label": (
              "Diversity of the functional TE fraction\n"
              "(Shannon index)"
          ),
      },
  }
  
  
  # ============================================================
  # CREATE FIGURE
  # ============================================================
  
  fig, axes = plt.subplots(
      nrows=1,
      ncols=2,
      figsize=(16, 7),
  )
  
  plot_rng = np.random.default_rng(
      RANDOM_SEED
  )
  
  
  for axis, (
      metric,
      labels,
  ) in zip(
      axes,
      METRICS.items(),
  ):
  
      for generation in GENERATIONS:
  
          box_values = []
          box_positions = []
  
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
              ].dropna().to_numpy(
                  dtype=float
              )
  
              if len(values) != 100:
                  raise RuntimeError(
                      f"{metric}, generation {generation}, "
                      f"{population}: found {len(values)} values; "
                      "100 were expected."
                  )
  
              position = (
                  POPULATION_POSITIONS[population]
                  + GENERATION_OFFSETS[generation]
              )
  
              box_values.append(
                  values
              )
  
              box_positions.append(
                  position
              )
  
              # Keep population-specific colors for replicate points.
              jitter = plot_rng.normal(
                  loc=0.0,
                  scale=0.025,
                  size=len(values),
              )
  
              axis.scatter(
                  np.full(
                      len(values),
                      position,
                  )
                  + jitter,
                  values,
                  s=18,
                  alpha=0.18,
                  color=POPULATION_POINT_COLORS[
                      population
                  ],
                  edgecolors="none",
                  zorder=1,
              )
  
          if generation == 1046:
              box_face_color = GEN_1046_FACE
          else:
              box_face_color = GEN_5000_FACE
  
          boxplot = axis.boxplot(
              box_values,
              positions=box_positions,
              widths=0.28,
              patch_artist=True,
              showfliers=False,
              zorder=2,
  
              boxprops={
                  "facecolor": box_face_color,
                  "edgecolor": BOX_EDGE_COLOR,
                  "linewidth": 1.4,
              },
  
              medianprops={
                  "color": MEDIAN_COLOR,
                  "linewidth": 2.2,
              },
  
              whiskerprops={
                  "color": BOX_EDGE_COLOR,
                  "linewidth": 1.3,
              },
  
              capprops={
                  "color": BOX_EDGE_COLOR,
                  "linewidth": 1.3,
              },
          )
  
          # Matplotlib may not fully respect "none" in some versions.
          # This explicitly removes the fill from Generation 1046.
          if generation == 1046:
              for box in boxplot["boxes"]:
                  box.set_facecolor("none")
                  box.set_alpha(1.0)
  
          else:
              for box in boxplot["boxes"]:
                  box.set_facecolor(
                      GEN_5000_FACE
                  )
                  box.set_alpha(1.0)
  
  
      # --------------------------------------------------------
      # Axes and labels
      # --------------------------------------------------------
  
      axis.set_xticks(
          [
              POPULATION_POSITIONS[
                  population
              ]
              for population in POPULATIONS
          ]
      )
  
      axis.set_xticklabels(
          POPULATIONS,
          fontsize=12,
      )
  
      axis.set_xlabel(
          "Population",
          fontsize=12,
      )
  
      axis.set_ylabel(
          labels["y_label"],
          fontsize=12,
      )
  
      axis.set_title(
          labels["panel_title"]
          + "\n"
          + labels["panel_subtitle"],
          fontsize=13,
          pad=14,
      )
  
      axis.spines["top"].set_visible(
          False
      )
  
      axis.spines["right"].set_visible(
          False
      )
  
      axis.tick_params(
          direction="out",
          labelsize=11,
      )
  
  
  # ============================================================
  # SINGLE LEGEND FOR THE WHOLE FIGURE
  # ============================================================
  
  legend_handles = [
      Patch(
          facecolor="none",
          edgecolor=BOX_EDGE_COLOR,
          linewidth=1.4,
          label=(
              "Generation 1046 "
              "(immediately after divergence)"
          ),
      ),
  
      Patch(
          facecolor=GEN_5000_FACE,
          edgecolor=BOX_EDGE_COLOR,
          linewidth=1.4,
          label=(
              "Generation 5000 "
              "(end of simulation)"
          ),
      ),
  ]
  
  fig.legend(
      handles=legend_handles,
      loc="lower center",
      bbox_to_anchor=(
          0.5,
          0.04,
      ),
      ncol=2,
      frameon=False,
      fontsize=11,
  )
  
  
  # ============================================================
  # GENERAL TITLE
  # ============================================================
  
  fig.suptitle(
      (
          "tesis1: diversity of the functional TE fraction\n"
          "TE lineages retained when active fraction ≥ 0.70"
      ),
      fontsize=16,
      y=0.98,
  )
  
  
  # Leave room at the bottom for the shared legend.
  fig.subplots_adjust(
      top=0.78,
      bottom=0.20,
      left=0.08,
      right=0.98,
      wspace=0.22,
  )
  
  
  # ============================================================
  # SAVE FIGURE
  # ============================================================
  
  png_file = (
      OUT_DIR
      / "tesis1_functional_TE_richness_Shannon_corrected.png"
  )
  
  pdf_file = (
      OUT_DIR
      / "tesis1_functional_TE_richness_Shannon_corrected.pdf"
  )
  
  svg_file = (
      OUT_DIR
      / "tesis1_functional_TE_richness_Shannon_corrected.svg"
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
  
  print("Figure completed successfully.")
  print(f"Wrote: {png_file}")
  print(f"Wrote: {pdf_file}")
  print(f"Wrote: {svg_file}")
