1. GRAFICAR EL SITE FREQUENCY SPECTRUM
-------------------------------------------

.. code-block:: bash

  nano plotSFS.py

.. code-block:: bash

  #!/usr/bin/env python3
  
  from pathlib import Path
  from collections import Counter
  import bisect
  import csv
  import math
  import re
  
  import matplotlib.pyplot as plt
  from matplotlib.ticker import FixedLocator, FuncFormatter, NullLocator
  import numpy as np
  
  
  # =============================================================================
  # CONFIGURACIÓN
  # =============================================================================
  
  INPUT_DIR = Path(
      "/lustre/scratch/mhoyosro/project1/SLIM/tesis1_output"
  )
  
  OUTPUT_DIR = INPUT_DIR / "SFS_barplots_percent_log"
  OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
  
  FREQUENCY_LABELS = [
      0.01,
      0.05,
      0.10,
      0.20,
      0.30,
      0.40,
      0.50,
      0.70,
      0.90,
      1.00,
  ]
  
  MUTATION_CLASSES = [
      "NEUTRAL",
      "CONTROL",
      "DNA_TE",
      "RNA_TE",
      "LTR_TE",
      "SINE_TE",
  ]
  
  COLORS = {
      "NEUTRAL": "#4C78A8",
      "CONTROL": "#A6A6A6",
      "DNA_TE": "#E6C36A",
      "RNA_TE": "#D65F5F",
      "LTR_TE": "#8E6BBE",
      "SINE_TE": "#4F9D69",
  }
  
  # False: incluye todas las variantes presentes.
  # True: conserva solo variantes introducidas inicialmente.
  ANCESTRAL_ONLY = False
  
  # Escala logarítmica.
  USE_LOG_SCALE = True
  
  
  # =============================================================================
  # MARCAS DEL EJE Y
  # =============================================================================
  
  # Marcas disponibles para el eje Y.
  #
  # El programa seleccionará automáticamente:
  # - una marca inmediatamente por debajo del menor valor;
  # - todas las marcas intermedias;
  # - una marca inmediatamente por encima del mayor valor.
  #
  # Por ejemplo:
  # máximo observado = 64 %
  # límite superior = 70 %
  PERCENTAGE_TICKS = [
      0.001,
      0.002,
      0.004,
      0.006,
      0.01,
      0.02,
      0.04,
      0.06,
      0.10,
      0.20,
      0.40,
      0.60,
      1.0,
      2.0,
      4.0,
      6.0,
      10.0,
      20.0,
      30.0,
      40.0,
      50.0,
      60.0,
      70.0,
      80.0,
      90.0,
      100.0,
  ]
  
  
  def format_percentage_tick(value, position=None):
      """
      Convierte valores numéricos del eje Y en porcentajes legibles.
      """
      if value >= 1:
          return f"{value:g}%"
  
      if value >= 0.1:
          return f"{value:.1f}%"
  
      if value >= 0.01:
          return f"{value:.2f}%"
  
      return f"{value:.3f}%"
  
  
  def previous_available_tick(value):
      """
      Devuelve la marca disponible inmediatamente inferior o igual al valor.
      """
      candidates = [
          tick
          for tick in PERCENTAGE_TICKS
          if tick <= value
      ]
  
      if candidates:
          return max(candidates)
  
      return PERCENTAGE_TICKS[0]
  
  
  def next_available_tick(value):
      """
      Devuelve la primera marca disponible estrictamente superior al valor.
  
      Esto garantiza que exista una marca adicional por encima de la barra
      o del intervalo de confianza más alto.
      """
      candidates = [
          tick
          for tick in PERCENTAGE_TICKS
          if tick > value
      ]
  
      if candidates:
          return min(candidates)
  
      return PERCENTAGE_TICKS[-1]
  
  
  # =============================================================================
  # INTERVALOS DE FRECUENCIA
  # =============================================================================
  
  BIN_BOUNDARIES = [
      (
          FREQUENCY_LABELS[i]
          + FREQUENCY_LABELS[i + 1]
      ) / 2
      for i in range(len(FREQUENCY_LABELS) - 1)
  ]
  
  
  def assign_frequency_bin(frequency):
      index = bisect.bisect_right(
          BIN_BOUNDARIES,
          frequency,
      )
  
      return FREQUENCY_LABELS[index]
  
  
  def extract_replicate(path):
      match = re.search(
          r"_rep(\d+)\.txt$",
          path.name,
      )
  
      if match is None:
          raise ValueError(
              f"No se pudo extraer la réplica de {path.name}"
          )
  
      return int(match.group(1))
  
  
  # =============================================================================
  # LECTURA DE ARCHIVOS
  # =============================================================================
  
  def count_one_file(path):
      """
      Cuenta variantes por clase y bin de frecuencia.
  
      El archivo se lee línea por línea para reducir el uso de memoria.
      """
      counts = Counter()
  
      with path.open(
          "r",
          encoding="utf-8",
          errors="replace",
      ) as handle:
  
          reader = csv.DictReader(
              handle,
              delimiter="\t",
          )
  
          required = {
              "Mutation_class",
              "initialFreq",
              "frequency",
          }
  
          if reader.fieldnames is None:
              raise ValueError(
                  f"{path.name} no tiene encabezado."
              )
  
          missing = required.difference(
              reader.fieldnames
          )
  
          if missing:
              raise ValueError(
                  f"{path.name} no contiene estas columnas: "
                  f"{sorted(missing)}"
              )
  
          for row in reader:
              mutation_class = row["Mutation_class"]
  
              if mutation_class not in MUTATION_CLASSES:
                  continue
  
              try:
                  frequency = float(
                      row["frequency"]
                  )
  
                  initial_frequency = float(
                      row["initialFreq"]
                  )
  
              except (ValueError, TypeError):
                  continue
  
              if frequency <= 0.0 or frequency > 1.0:
                  continue
  
              if ANCESTRAL_ONLY and initial_frequency < 0.0:
                  continue
  
              frequency_bin = assign_frequency_bin(
                  frequency
              )
  
              counts[
                  (mutation_class, frequency_bin)
              ] += 1
  
      return counts
  
  
  # =============================================================================
  # PORCENTAJES POR CLASE
  # =============================================================================
  
  def counts_to_percentages(counts):
      """
      Convierte conteos absolutos en porcentajes dentro de cada clase.
  
      Para cada clase:
  
          suma de todos los bins = 100 %
      """
      percentages = {}
  
      for mutation_class in MUTATION_CLASSES:
  
          total = sum(
              counts.get(
                  (mutation_class, frequency_bin),
                  0,
              )
              for frequency_bin in FREQUENCY_LABELS
          )
  
          for frequency_bin in FREQUENCY_LABELS:
  
              count = counts.get(
                  (mutation_class, frequency_bin),
                  0,
              )
  
              if total > 0:
                  percentage = 100.0 * count / total
              else:
                  percentage = 0.0
  
              percentages[
                  (mutation_class, frequency_bin)
              ] = percentage
  
      return percentages
  
  
  # =============================================================================
  # RESUMEN ENTRE RÉPLICAS
  # =============================================================================
  
  def summarize_files(file_pattern):
      paths = sorted(
          INPUT_DIR.glob(file_pattern),
          key=extract_replicate,
      )
  
      if not paths:
          print(
              f"ADVERTENCIA: no hay archivos para {file_pattern}"
          )
          return None
  
      replicate_percentages = []
  
      print(
          f"\nProcesando {len(paths)} archivos:"
          f"\n  {file_pattern}"
      )
  
      for number, path in enumerate(
          paths,
          start=1,
      ):
          counts = count_one_file(path)
  
          percentages = counts_to_percentages(
              counts
          )
  
          replicate_percentages.append(
              percentages
          )
  
          if number % 10 == 0 or number == len(paths):
              print(
                  f"  {number}/{len(paths)} archivos procesados"
              )
  
      summary = {}
  
      for mutation_class in MUTATION_CLASSES:
  
          for frequency_bin in FREQUENCY_LABELS:
  
              values = np.array(
                  [
                      replicate[
                          (mutation_class, frequency_bin)
                      ]
                      for replicate in replicate_percentages
                  ],
                  dtype=float,
              )
  
              mean = float(
                  np.mean(values)
              )
  
              if len(values) > 1:
                  sd = float(
                      np.std(
                          values,
                          ddof=1,
                      )
                  )
  
                  se = sd / math.sqrt(
                      len(values)
                  )
  
                  ci95 = 1.96 * se
  
              else:
                  sd = 0.0
                  se = 0.0
                  ci95 = 0.0
  
              summary[
                  (mutation_class, frequency_bin)
              ] = {
                  "mean": mean,
                  "sd": sd,
                  "se": se,
                  "ci95": ci95,
                  "n": len(values),
              }
  
      return summary
  
  
  # =============================================================================
  # TABLAS
  # =============================================================================
  
  def save_summary_table(summary, label):
      output_file = (
          OUTPUT_DIR
          / f"SFS_percent_summary_{label}.tsv"
      )
  
      with output_file.open(
          "w",
          newline="",
      ) as handle:
  
          writer = csv.writer(
              handle,
              delimiter="\t",
          )
  
          writer.writerow(
              [
                  "Dataset",
                  "Mutation_class",
                  "Frequency_bin",
                  "Mean_percentage",
                  "SD",
                  "SE",
                  "CI95",
                  "N_replicates",
              ]
          )
  
          for frequency_bin in FREQUENCY_LABELS:
  
              for mutation_class in MUTATION_CLASSES:
  
                  values = summary[
                      (mutation_class, frequency_bin)
                  ]
  
                  writer.writerow(
                      [
                          label,
                          mutation_class,
                          frequency_bin,
                          values["mean"],
                          values["sd"],
                          values["se"],
                          values["ci95"],
                          values["n"],
                      ]
                  )
  
      print(
          f"Tabla escrita: {output_file}"
      )
  
  
  # =============================================================================
  # GRÁFICA
  # =============================================================================
  
  def plot_grouped_bars(summary, title, output_name):
      x = np.arange(
          len(FREQUENCY_LABELS)
      )
  
      total_width = 0.84
      bar_width = total_width / len(MUTATION_CLASSES)
  
      fig, ax = plt.subplots(
          figsize=(15, 8)
      )
  
      all_positive_values = []
      all_upper_values = []
  
      for class_index, mutation_class in enumerate(
          MUTATION_CLASSES
      ):
  
          means = np.array(
              [
                  summary[
                      (mutation_class, frequency_bin)
                  ]["mean"]
                  for frequency_bin in FREQUENCY_LABELS
              ],
              dtype=float,
          )
  
          ci95 = np.array(
              [
                  summary[
                      (mutation_class, frequency_bin)
                  ]["ci95"]
                  for frequency_bin in FREQUENCY_LABELS
              ],
              dtype=float,
          )
  
          all_positive_values.extend(
              means[means > 0].tolist()
          )
  
          upper_values = means + ci95
  
          all_upper_values.extend(
              upper_values[
                  upper_values > 0
              ].tolist()
          )
  
          offset = (
              class_index
              - (len(MUTATION_CLASSES) - 1) / 2
          ) * bar_width
  
          ax.bar(
              x + offset,
              means,
              width=bar_width,
              label=mutation_class,
              color=COLORS[mutation_class],
              yerr=ci95,
              capsize=3,
              error_kw={
                  "elinewidth": 1.0,
                  "capthick": 1.0,
              },
              edgecolor="black",
              linewidth=0.35,
          )
  
  
      # -------------------------------------------------------------------------
      # EJE X
      # -------------------------------------------------------------------------
  
      ax.set_xticks(x)
  
      ax.set_xticklabels(
          [
              f"{frequency:g}"
              for frequency in FREQUENCY_LABELS
          ]
      )
  
      ax.set_xlabel(
          "Population frequency",
          fontsize=12,
          labelpad=8,
      )
  
  
      # -------------------------------------------------------------------------
      # EJE Y
      # -------------------------------------------------------------------------
  
      ax.set_ylabel(
          "Percentage of variants within each class",
          fontsize=12,
      )
  
      ax.set_title(
          title,
          fontsize=14,
          pad=15,
      )
  
      if USE_LOG_SCALE:
  
          ax.set_yscale("log")
  
          if all_positive_values:
  
              minimum_positive = min(
                  all_positive_values
              )
  
              maximum_upper = max(
                  all_upper_values
              )
  
              # Marca inmediatamente inferior al menor valor.
              lower_reference = previous_available_tick(
                  minimum_positive
              )
  
              # Se deja algo de espacio inferior para evitar que la barra
              # coincida exactamente con el borde.
              lower_limit = max(
                  lower_reference * 0.90,
                  PERCENTAGE_TICKS[0],
              )
  
              # Marca inmediatamente superior al máximo valor + IC.
              #
              # Ejemplo:
              # máximo = 64 %
              # límite superior = 70 %
              upper_limit = next_available_tick(
                  maximum_upper
              )
  
              ax.set_ylim(
                  lower_limit,
                  upper_limit,
              )
  
              visible_ticks = [
                  tick
                  for tick in PERCENTAGE_TICKS
                  if lower_reference <= tick <= upper_limit
              ]
  
              ax.yaxis.set_major_locator(
                  FixedLocator(
                      visible_ticks
                  )
              )
  
              ax.yaxis.set_major_formatter(
                  FuncFormatter(
                      format_percentage_tick
                  )
              )
  
              # Todas las marcas visibles son controladas explícitamente.
              ax.yaxis.set_minor_locator(
                  NullLocator()
              )
  
      else:
  
          maximum_upper = max(
              all_upper_values
          )
  
          upper_limit = next_available_tick(
              maximum_upper
          )
  
          ax.set_ylim(
              0,
              upper_limit,
          )
  
          visible_ticks = [
              tick
              for tick in PERCENTAGE_TICKS
              if 0 < tick <= upper_limit
          ]
  
          ax.yaxis.set_major_locator(
              FixedLocator(
                  visible_ticks
              )
          )
  
          ax.yaxis.set_major_formatter(
              FuncFormatter(
                  format_percentage_tick
              )
          )
  
  
      # -------------------------------------------------------------------------
      # LEYENDA DEBAJO DEL EJE X
      # -------------------------------------------------------------------------
  
      ax.legend(
          title="Class",
          ncol=len(MUTATION_CLASSES),
          frameon=False,
          loc="upper center",
          bbox_to_anchor=(0.5, -0.16),
          columnspacing=1.5,
          handlelength=1.8,
          fontsize=10,
          title_fontsize=11,
      )
  
  
      # -------------------------------------------------------------------------
      # CUADRÍCULA
      # -------------------------------------------------------------------------
  
      ax.grid(
          axis="y",
          which="major",
          alpha=0.30,
          linewidth=0.75,
      )
  
      ax.set_axisbelow(True)
  
      ax.spines["top"].set_visible(False)
      ax.spines["right"].set_visible(False)
  
      ax.tick_params(
          axis="both",
          which="major",
          labelsize=10,
      )
  
  
      # -------------------------------------------------------------------------
      # DISTRIBUCIÓN DE ESPACIO
      # -------------------------------------------------------------------------
  
      # Se reserva espacio inferior para la leyenda.
      fig.subplots_adjust(
          left=0.08,
          right=0.98,
          top=0.92,
          bottom=0.23,
      )
  
  
      # -------------------------------------------------------------------------
      # GUARDAR
      # -------------------------------------------------------------------------
  
      png_path = OUTPUT_DIR / output_name
  
      fig.savefig(
          png_path,
          dpi=300,
          bbox_inches="tight",
      )
  
      print(
          f"Figura escrita: {png_path}"
      )
  
      svg_path = png_path.with_suffix(
          ".svg"
      )
  
      fig.savefig(
          svg_path,
          bbox_inches="tight",
      )
  
      print(
          f"Figura escrita: {svg_path}"
      )
  
      plt.close(fig)
  
  
  # =============================================================================
  # DATASETS
  # =============================================================================
  
  DATASETS = [
      {
          "label": "t0_p1",
          "pattern": "SPF_t0_p1_rep*.txt",
          "title": "Site Frequency Spectrum: p1 at t0",
      },
      {
          "label": "t1045_p1",
          "pattern": "SFS_t1045_p1_rep*.txt",
          "title": "Site Frequency Spectrum: p1 at t1045",
      },
      {
          "label": "t1046_p2",
          "pattern": "SFS_t1046_p2_rep*.txt",
          "title": "Site Frequency Spectrum: p2 at t1046",
      },
      {
          "label": "t1046_p3",
          "pattern": "SFS_t1046_p3_rep*.txt",
          "title": "Site Frequency Spectrum: p3 at t1046",
      },
      {
          "label": "t1046_p4",
          "pattern": "SFS_t1046_p4_rep*.txt",
          "title": "Site Frequency Spectrum: p4 at t1046",
      },
      {
          "label": "t5000_p2",
          "pattern": "SFS_t5000_p2_rep*.txt",
          "title": "Site Frequency Spectrum: p2 at t5000",
      },
      {
          "label": "t5000_p3",
          "pattern": "SFS_t5000_p3_rep*.txt",
          "title": "Site Frequency Spectrum: p3 at t5000",
      },
      {
          "label": "t5000_p4",
          "pattern": "SFS_t5000_p4_rep*.txt",
          "title": "Site Frequency Spectrum: p4 at t5000",
      },
  ]
  
  
  # =============================================================================
  # EJECUCIÓN
  # =============================================================================
  
  def main():
      print(
          f"Entrada: {INPUT_DIR}"
      )
  
      print(
          f"Salida:  {OUTPUT_DIR}"
      )
  
      print(
          f"Solo ancestrales: {ANCESTRAL_ONLY}"
      )
  
      print(
          f"Escala logarítmica: {USE_LOG_SCALE}"
      )
  
      for dataset in DATASETS:
  
          summary = summarize_files(
              dataset["pattern"]
          )
  
          if summary is None:
              continue
  
          save_summary_table(
              summary,
              dataset["label"],
          )
  
          plot_grouped_bars(
              summary,
              dataset["title"],
              f"SFS_percent_log_{dataset['label']}.png",
          )
  
      print(
          "\nAnálisis terminado."
      )
  
  
  if __name__ == "__main__":
      main()
