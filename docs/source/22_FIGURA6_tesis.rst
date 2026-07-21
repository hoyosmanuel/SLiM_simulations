1) Combined bar plot
------------------------

.. code-block:: bash

    nano combined_barplot.py

.. code-block:: SLIM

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
  # CONFIGURACIÓN GENERAL
  # =============================================================================
  
  SIMULATION_DIRS = {
      "Simulation 1": Path(
          "/lustre/scratch/mhoyosro/project1/SLIM/tesis1_output"
      ),
  
      # CAMBIA ESTA RUTA SI TU DIRECTORIO TIENE OTRO NOMBRE.
      "Simulation 2": Path(
          "/lustre/scratch/mhoyosro/project1/SLIM/tesis2_output"
      ),
  }
  
  OUTPUT_DIR = Path(
      "/lustre/scratch/mhoyosro/project1/SLIM/"
      "SFS_final_comparison_figures"
  )
  
  OUTPUT_DIR.mkdir(
      parents=True,
      exist_ok=True,
  )
  
  
  # =============================================================================
  # ARCHIVOS QUE SE COMPARARÁN
  # =============================================================================
  
  POPULATIONS = {
      "p2": "SFS_t5000_p2_rep*.txt",
      "p3": "SFS_t5000_p3_rep*.txt",
      "p4": "SFS_t5000_p4_rep*.txt",
  }
  
  
  # =============================================================================
  # BINS DEL SFS
  # =============================================================================
  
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
  
  BIN_BOUNDARIES = [
      (
          FREQUENCY_LABELS[i]
          + FREQUENCY_LABELS[i + 1]
      ) / 2
      for i in range(
          len(FREQUENCY_LABELS) - 1
      )
  ]
  
  
  # =============================================================================
  # CLASES DE MUTACIONES
  # =============================================================================
  
  ALL_MUTATION_CLASSES = [
      "NEUTRAL",
      "CONTROL",
      "DNA_TE",
      "RNA_TE",
      "LTR_TE",
      "SINE_TE",
  ]
  
  TE_CLASSES = [
      "DNA_TE",
      "RNA_TE",
      "LTR_TE",
      "SINE_TE",
  ]
  
  NEUTRAL_CLASSES = [
      "NEUTRAL",
      "CONTROL",
  ]
  
  
  # =============================================================================
  # COLORES
  # =============================================================================
  
  COLORS = {
      "NEUTRAL": "#4C78A8",
      "CONTROL": "#A6A6A6",
      "DNA_TE": "#E6C36A",
      "RNA_TE": "#D65F5F",
      "LTR_TE": "#8E6BBE",
      "SINE_TE": "#4F9D69",
  }
  
  
  # =============================================================================
  # OPCIONES
  # =============================================================================
  
  # False: incluye todas las variantes presentes.
  # True: conserva únicamente variantes introducidas inicialmente.
  ANCESTRAL_ONLY = False
  
  # Se mantiene la escala logarítmica.
  USE_LOG_SCALE = True
  
  # Tamaño de la figura completa.
  FIGURE_SIZE = (18, 10.5)
  
  # Resolución del PNG.
  PNG_DPI = 400
  
  
  # =============================================================================
  # MARCAS PORCENTUALES DEL EJE Y
  # =============================================================================
  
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
      Convierte las marcas numéricas del eje Y en porcentajes.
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
      Marca disponible inmediatamente inferior o igual a value.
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
      Marca disponible inmediatamente superior a value.
  
      Esto deja una marca adicional por encima de la barra o del
      intervalo de confianza más alto.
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
  # FUNCIONES AUXILIARES
  # =============================================================================
  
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
  # LECTURA DE CADA ARCHIVO
  # =============================================================================
  
  def count_one_file(path):
      """
      Cuenta variantes por clase y bin de frecuencia.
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
  
              if mutation_class not in ALL_MUTATION_CLASSES:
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
  # CONVERSIÓN A PORCENTAJES
  # =============================================================================
  
  def counts_to_percentages(counts):
      """
      Convierte los conteos absolutos en porcentajes dentro de cada clase.
  
      Para cada clase de mutación, la suma de los bins es igual a 100 %.
      """
      percentages = {}
  
      for mutation_class in ALL_MUTATION_CLASSES:
  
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
  
  def summarize_dataset(input_dir, file_pattern):
      paths = sorted(
          input_dir.glob(file_pattern),
          key=extract_replicate,
      )
  
      if not paths:
          raise FileNotFoundError(
              f"No se encontraron archivos:\n"
              f"  Directorio: {input_dir}\n"
              f"  Patrón: {file_pattern}"
          )
  
      replicate_percentages = []
  
      print(
          f"\nProcesando {len(paths)} archivos:"
          f"\n  {input_dir / file_pattern}"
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
  
      for mutation_class in ALL_MUTATION_CLASSES:
  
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
  # CARGAR LOS SEIS DATASETS
  # =============================================================================
  
  def load_all_summaries():
      """
      Devuelve:
  
          summaries["Simulation 1"]["p2"]
          summaries["Simulation 1"]["p3"]
          summaries["Simulation 1"]["p4"]
          summaries["Simulation 2"]["p2"]
          ...
      """
      summaries = {}
  
      for simulation_name, input_dir in SIMULATION_DIRS.items():
  
          summaries[simulation_name] = {}
  
          for population, pattern in POPULATIONS.items():
  
              summaries[simulation_name][population] = (
                  summarize_dataset(
                      input_dir,
                      pattern,
                  )
              )
  
      return summaries
  
  
  # =============================================================================
  # LÍMITES COMUNES DEL EJE Y
  # =============================================================================
  
  def determine_common_y_limits(
      summaries,
      displayed_classes,
  ):
      """
      Calcula un único intervalo vertical para los seis paneles.
  
      Esto permite comparar directamente las alturas de las barras.
      """
      all_positive_means = []
      all_upper_values = []
  
      for simulation_name in SIMULATION_DIRS:
  
          for population in POPULATIONS:
  
              summary = summaries[
                  simulation_name
              ][population]
  
              for mutation_class in displayed_classes:
  
                  for frequency_bin in FREQUENCY_LABELS:
  
                      values = summary[
                          (
                              mutation_class,
                              frequency_bin,
                          )
                      ]
  
                      mean = values["mean"]
                      upper = mean + values["ci95"]
  
                      if mean > 0:
                          all_positive_means.append(
                              mean
                          )
  
                      if upper > 0:
                          all_upper_values.append(
                              upper
                          )
  
      if not all_positive_means:
          raise ValueError(
              "No se encontraron valores positivos para graficar."
          )
  
      minimum_positive = min(
          all_positive_means
      )
  
      maximum_upper = max(
          all_upper_values
      )
  
      lower_reference = previous_available_tick(
          minimum_positive
      )
  
      lower_limit = max(
          lower_reference * 0.90,
          PERCENTAGE_TICKS[0],
      )
  
      upper_limit = next_available_tick(
          maximum_upper
      )
  
      visible_ticks = [
          tick
          for tick in PERCENTAGE_TICKS
          if lower_reference <= tick <= upper_limit
      ]
  
      return (
          lower_limit,
          upper_limit,
          visible_ticks,
      )
  
  
  # =============================================================================
  # DIBUJAR UN PANEL
  # =============================================================================
  
  def draw_panel(
      ax,
      summary,
      displayed_classes,
      lower_limit,
      upper_limit,
      visible_ticks,
  ):
      x = np.arange(
          len(FREQUENCY_LABELS)
      )
  
      total_width = 0.82
  
      bar_width = (
          total_width
          / len(displayed_classes)
      )
  
      for class_index, mutation_class in enumerate(
          displayed_classes
      ):
  
          means = np.array(
              [
                  summary[
                      (
                          mutation_class,
                          frequency_bin,
                      )
                  ]["mean"]
                  for frequency_bin in FREQUENCY_LABELS
              ],
              dtype=float,
          )
  
          ci95 = np.array(
              [
                  summary[
                      (
                          mutation_class,
                          frequency_bin,
                      )
                  ]["ci95"]
                  for frequency_bin in FREQUENCY_LABELS
              ],
              dtype=float,
          )
  
          offset = (
              class_index
              - (len(displayed_classes) - 1) / 2
          ) * bar_width
  
          # Evita que el extremo inferior de una barra de error
          # llegue a cero o sea negativo en escala logarítmica.
          lower_errors = np.minimum(
              ci95,
              np.maximum(
                  means - lower_limit * 1.001,
                  0.0,
              ),
          )
  
          upper_errors = ci95
  
          asymmetric_errors = np.vstack(
              [
                  lower_errors,
                  upper_errors,
              ]
          )
  
          ax.bar(
              x + offset,
              means,
              width=bar_width,
              label=mutation_class,
              color=COLORS[mutation_class],
              yerr=asymmetric_errors,
              capsize=2.5,
              error_kw={
                  "elinewidth": 0.9,
                  "capthick": 0.9,
              },
              edgecolor="black",
              linewidth=0.35,
          )
  
      ax.set_xticks(x)
  
      ax.set_xticklabels(
          [
              f"{frequency:g}"
              for frequency in FREQUENCY_LABELS
          ],
          fontsize=11,
      )
  
      if USE_LOG_SCALE:
          ax.set_yscale("log")
  
      ax.set_ylim(
          lower_limit,
          upper_limit,
      )
  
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
  
      ax.yaxis.set_minor_locator(
          NullLocator()
      )
  
      ax.tick_params(
          axis="y",
          labelsize=11,
      )
  
      ax.grid(
          axis="y",
          which="major",
          alpha=0.27,
          linewidth=0.7,
      )
  
      ax.set_axisbelow(True)
  
      ax.spines["top"].set_visible(False)
      ax.spines["right"].set_visible(False)
  
  
  # =============================================================================
  # FIGURA COMPARATIVA
  # =============================================================================
  
  def plot_comparison_figure(
      summaries,
      displayed_classes,
      figure_title,
      output_stem,
  ):
      """
      Crea una figura de 2 filas × 3 columnas.
  
      Filas:
          Simulation 1
          Simulation 2
  
      Columnas:
          p2
          p3
          p4
      """
      (
          lower_limit,
          upper_limit,
          visible_ticks,
      ) = determine_common_y_limits(
          summaries,
          displayed_classes,
      )
  
      simulation_names = list(
          SIMULATION_DIRS.keys()
      )
  
      population_names = list(
          POPULATIONS.keys()
      )
  
      fig, axes = plt.subplots(
          nrows=2,
          ncols=3,
          figsize=FIGURE_SIZE,
          sharex=True,
          sharey=True,
      )
  
      for row_index, simulation_name in enumerate(
          simulation_names
      ):
  
          for column_index, population in enumerate(
              population_names
          ):
  
              ax = axes[
                  row_index,
                  column_index,
              ]
  
              summary = summaries[
                  simulation_name
              ][population]
  
              draw_panel(
                  ax=ax,
                  summary=summary,
                  displayed_classes=displayed_classes,
                  lower_limit=lower_limit,
                  upper_limit=upper_limit,
                  visible_ticks=visible_ticks,
              )
  
              # Títulos de columna únicamente en la primera fila.
              if row_index == 0:
                  ax.set_title(
                      population,
                      fontsize=16,
                      fontweight="bold",
                      pad=10,
                  )
  
              # Etiqueta del eje X únicamente en la fila inferior.
              if row_index == 1:
                  ax.set_xlabel(
                      "Population frequency",
                      fontsize=13,
                      labelpad=8,
                  )
  
              # Etiqueta del eje Y únicamente en la primera columna.
              if column_index == 0:
                  ax.set_ylabel(
                      "Percentage of variants\nwithin each class",
                      fontsize=13,
                      labelpad=10,
                  )
  
      # -------------------------------------------------------------------------
      # ETIQUETAS DE LAS FILAS
      # -------------------------------------------------------------------------
  
      fig.text(
          0.025,
          0.685,
          "Simulation 1",
          rotation=90,
          ha="center",
          va="center",
          fontsize=16,
          fontweight="bold",
      )
  
      fig.text(
          0.025,
          0.285,
          "Simulation 2",
          rotation=90,
          ha="center",
          va="center",
          fontsize=16,
          fontweight="bold",
      )
  
  
      # -------------------------------------------------------------------------
      # TÍTULO GENERAL
      # -------------------------------------------------------------------------
  
      fig.suptitle(
          figure_title,
          fontsize=19,
          fontweight="bold",
          y=0.985,
      )
  
  
      # -------------------------------------------------------------------------
      # LEYENDA ÚNICA
      # -------------------------------------------------------------------------
  
      legend_handles = []
  
      for mutation_class in displayed_classes:
  
          handle = plt.Rectangle(
              (0, 0),
              1,
              1,
              facecolor=COLORS[mutation_class],
              edgecolor="black",
              linewidth=0.35,
          )
  
          legend_handles.append(
              handle
          )
  
      fig.legend(
          handles=legend_handles,
          labels=displayed_classes,
          title="Class",
          ncol=len(displayed_classes),
          loc="lower center",
          bbox_to_anchor=(0.5, 0.015),
          frameon=False,
          fontsize=12,
          title_fontsize=13,
          columnspacing=2.2,
          handlelength=2.0,
      )
  
  
      # -------------------------------------------------------------------------
      # ESPACIO ENTRE PANELES
      # -------------------------------------------------------------------------
  
      fig.subplots_adjust(
          left=0.09,
          right=0.985,
          top=0.91,
          bottom=0.13,
          wspace=0.12,
          hspace=0.17,
      )
  
  
      # -------------------------------------------------------------------------
      # GUARDAR
      # -------------------------------------------------------------------------
  
      png_path = OUTPUT_DIR / f"{output_stem}.png"
  
      fig.savefig(
          png_path,
          dpi=PNG_DPI,
          bbox_inches="tight",
          facecolor="white",
      )
  
      print(
          f"Figura escrita: {png_path}"
      )
  
      pdf_path = OUTPUT_DIR / f"{output_stem}.pdf"
  
      fig.savefig(
          pdf_path,
          bbox_inches="tight",
          facecolor="white",
      )
  
      print(
          f"Figura escrita: {pdf_path}"
      )
  
      svg_path = OUTPUT_DIR / f"{output_stem}.svg"
  
      fig.savefig(
          svg_path,
          bbox_inches="tight",
          facecolor="white",
      )
  
      print(
          f"Figura escrita: {svg_path}"
      )
  
      plt.close(fig)
  
  
  # =============================================================================
  # EJECUCIÓN
  # =============================================================================
  
  def main():
      print(
          "Cargando datos de las dos simulaciones..."
      )
  
      summaries = load_all_summaries()
  
      # -------------------------------------------------------------------------
      # FIGURA 1: ELEMENTOS TRANSPONIBLES
      # -------------------------------------------------------------------------
  
      plot_comparison_figure(
          summaries=summaries,
          displayed_classes=TE_CLASSES,
          figure_title=(
              "Final site frequency spectra of transposable elements"
          ),
          output_stem=(
              "SFS_comparison_TE_classes"
          ),
      )
  
  
      # -------------------------------------------------------------------------
      # FIGURA 2: MUTACIONES NEUTRALES
      # -------------------------------------------------------------------------
  
      plot_comparison_figure(
          summaries=summaries,
          displayed_classes=NEUTRAL_CLASSES,
          figure_title=(
              "Final site frequency spectra of neutral mutations"
          ),
          output_stem=(
              "SFS_comparison_neutral_classes"
          ),
      )
  
      print(
          "\nAnálisis terminado."
      )
  
  
  if __name__ == "__main__":
      main()
