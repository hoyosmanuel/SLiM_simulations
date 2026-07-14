1. Extraer el Ne calculado de Both
-----------------------------------

Esto saca el Ne basado en heterocigocisidad de cada una de las réplicas de las poblaciones.

.. code-block:: bash

    python3 - << 'EOF'
    import pandas as pd
    
    d = pd.read_csv("tesis1_final_Ne_by_rep.csv")
    
    summary = (
        d.assign(
            between_200_300=d["Ne_final"].between(200, 300)
        )
        .groupby("population")
        .agg(
            n=("Ne_final", "size"),
            n_between_200_300=("between_200_300", "sum"),
            proportion_between_200_300=("between_200_300", "mean"),
            median_Ne=("Ne_final", "median"),
        )
    )
    
    print(summary)
    EOF
  
  2. Analisis de Anova y Tukey en R
  -----------------------------------
  
  .. code-block:: bash
  
    # ==============================================================================
    # ANÁLISIS DE DIFERENCIAS ENTRE POBLACIONES (ANOVA Y TUKEY)
    # ==============================================================================
    
    # 1. DEFINIR LA RUTA Y CARGAR LOS DATOS ----------------------------------------
    ruta_archivo <- "/Users/manuelhoyos/Desktop/AVANCES/tesis1.csv"
    
    # Leer el archivo CSV (asumiendo que usa coma ',' como separador)
    datos <- read.csv(ruta_archivo)
    
    # 2. PREPARACIÓN DE LAS VARIABLES ---------------------------------------------
    # Revisar los nombres de las columnas para asegurarnos de que R los lee bien
    names(datos)
    
    # Para asegurar que el código funcione, vamos a renombrar la cuarta columna 
    # a un nombre más seguro: "final_size"
    names(datos)[4] <- "final_size"
    
    # Convertir la columna 'Poblacion' en un "Factor". 
    # Esto le dice a R que p2, p3 y p4 son etiquetas de grupos y no texto plano.
    datos$Poblacion <- as.factor(datos$Poblacion)
  
    
    # 3. ANÁLISIS ESTADÍSTICO PRINCIPAL (ANOVA) -----------------------------------
    # Ejecutar el ANOVA de un factor. 
    # La fórmula significa: Evaluar el 'final_size' en función de la 'Poblacion'
    modelo_anova <- aov(final_size ~ Poblacion, data = datos)
    
    # Mostramos el resumen del ANOVA en la consola
    print("--- RESUMEN DEL ANOVA ---")
    summary(modelo_anova)
    
    # > CÓMO INTERPRETAR EL ANOVA:
    # Busca la columna "Pr(>F)". Si el valor es menor a 0.05 (ej. <2e-16 o 0.001),
    # significa que las poblaciones NO son iguales; hay diferencias reales.
    
    
    # 4. PRUEBA POST-HOC (COMPARACIÓN POR PAREJAS) --------------------------------
    # Como el ANOVA solo dice "hay diferencias", usamos Tukey para ver cuáles cambian.
    print("--- PRUEBA DE TUKEY (COMPARACIONES EN PAREJA) ---")
    resultado_tukey <- TukeyHSD(modelo_anova)
    print(resultado_tukey)
    
    # > CÓMO INTERPRETAR TUKEY:
    # Mira la última columna "p adj" (p-valor ajustado) para cada par:
    # - p3-p2: Si p adj < 0.05, p3 y p2 son significativamente diferentes.
    # - p4-p2: Si p adj < 0.05, p4 y p2 son significativamente diferentes.
    # - p4-p3: Si p adj < 0.05, p4 y p3 son significativamente diferentes.
    
    
    # 5. BONUS: VISUALIZACIÓN DE LOS DATOS (OPCIONAL) -----------------------------
    # Graficar un diagrama de caja (Boxplot) para tu reporte o tesis
    boxplot(final_size ~ Poblacion, data = datos,
            main = "Comparación del Tamaño Final por Población",
            xlab = "Población",
            ylab = "Tamaño Final",
            col = c("#99ffff", "#ff99ff", "#ffff99"))
  
  
  
  3. Analisis de Site Frequency Spectrum
  ---------------------------------------
  
  .. code-block:: bash
  
  #!/usr/bin/env python3
  
  from pathlib import Path
  from collections import Counter
  import bisect
  import csv
  import math
  import re
  
  import matplotlib.pyplot as plt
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
  
  # Paleta sobria inspirada en figuras de revistas científicas.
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
  
  # Escala logarítmica para evitar que NEUTRAL y CONTROL oculten los TEs.
  USE_LOG_SCALE = True
  
  
  # =============================================================================
  # INTERVALOS
  # =============================================================================
  
  BIN_BOUNDARIES = [
      (FREQUENCY_LABELS[i] + FREQUENCY_LABELS[i + 1]) / 2
      for i in range(len(FREQUENCY_LABELS) - 1)
  ]
  
  
  def assign_frequency_bin(frequency):
      index = bisect.bisect_right(BIN_BOUNDARIES, frequency)
      return FREQUENCY_LABELS[index]
  
  
  def extract_replicate(path):
      match = re.search(r"_rep(\d+)\.txt$", path.name)
  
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
      Lee línea por línea y usa poca memoria.
      """
      counts = Counter()
  
      with path.open("r", encoding="utf-8", errors="replace") as handle:
          reader = csv.DictReader(handle, delimiter="\t")
  
          required = {
              "Mutation_class",
              "initialFreq",
              "frequency",
          }
  
          if reader.fieldnames is None:
              raise ValueError(f"{path.name} no tiene encabezado.")
  
          missing = required.difference(reader.fieldnames)
  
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
                  frequency = float(row["frequency"])
                  initial_frequency = float(row["initialFreq"])
              except (ValueError, TypeError):
                  continue
  
              if frequency <= 0.0 or frequency > 1.0:
                  continue
  
              if ANCESTRAL_ONLY and initial_frequency < 0.0:
                  continue
  
              frequency_bin = assign_frequency_bin(frequency)
  
              counts[(mutation_class, frequency_bin)] += 1
  
      return counts
  
  
  # =============================================================================
  # PORCENTAJES POR CLASE
  # =============================================================================
  
  def counts_to_percentages(counts):
      """
      Convierte conteos absolutos en porcentajes dentro de cada clase.
  
      Para cada clase:
          suma de todos los bins = 100 %
  
      Ejemplo:
          si DNA_TE tiene 100 inserciones totales y 25 están en bin 0.01,
          ese bin representa 25 % de los DNA_TE.
      """
      percentages = {}
  
      for mutation_class in MUTATION_CLASSES:
          total = sum(
              counts.get((mutation_class, frequency_bin), 0)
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
  
              percentages[(mutation_class, frequency_bin)] = percentage
  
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
          print(f"ADVERTENCIA: no hay archivos para {file_pattern}")
          return None
  
      replicate_percentages = []
  
      print(
          f"\nProcesando {len(paths)} archivos:"
          f"\n  {file_pattern}"
      )
  
      for number, path in enumerate(paths, start=1):
          counts = count_one_file(path)
          percentages = counts_to_percentages(counts)
          replicate_percentages.append(percentages)
  
          if number % 10 == 0 or number == len(paths):
              print(f"  {number}/{len(paths)} archivos procesados")
  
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
  
              mean = float(np.mean(values))
  
              if len(values) > 1:
                  sd = float(np.std(values, ddof=1))
                  se = sd / math.sqrt(len(values))
                  ci95 = 1.96 * se
              else:
                  sd = 0.0
                  se = 0.0
                  ci95 = 0.0
  
              summary[(mutation_class, frequency_bin)] = {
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
      output_file = OUTPUT_DIR / f"SFS_percent_summary_{label}.tsv"
  
      with output_file.open("w", newline="") as handle:
          writer = csv.writer(handle, delimiter="\t")
  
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
                  values = summary[(mutation_class, frequency_bin)]
  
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
  
      print(f"Tabla escrita: {output_file}")
  
  
  # =============================================================================
  # GRÁFICA
  # =============================================================================
  
  def plot_grouped_bars(summary, title, output_name):
      x = np.arange(len(FREQUENCY_LABELS))
  
      total_width = 0.84
      bar_width = total_width / len(MUTATION_CLASSES)
  
      fig, ax = plt.subplots(figsize=(15, 8))
  
      all_positive_values = []
  
      for class_index, mutation_class in enumerate(MUTATION_CLASSES):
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
  
          offset = (
              class_index
              - (len(MUTATION_CLASSES) - 1) / 2
          ) * bar_width
  
          bars = ax.bar(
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
  
          # Etiquetas porcentuales por encima de la barra y del IC.
          for bar, mean, error in zip(bars, means, ci95):
              if mean <= 0:
                  continue
  
              label_y = mean + error
  
              # En escala log, multiplicamos la posición vertical.
              if USE_LOG_SCALE:
                  label_y *= 1.18
              else:
                  label_y += max(0.4, mean * 0.04)
  
              if mean >= 10:
                  label = f"{mean:.1f}%"
              elif mean >= 1:
                  label = f"{mean:.2f}%"
              else:
                  label = f"{mean:.3f}%"
  
              ax.text(
                  bar.get_x() + bar.get_width() / 2,
                  label_y,
                  label,
                  ha="center",
                  va="bottom",
                  fontsize=7,
                  rotation=90,
                  clip_on=False,
              )
  
      ax.set_xticks(x)
      ax.set_xticklabels(
          [f"{frequency:g}" for frequency in FREQUENCY_LABELS]
      )
  
      ax.set_xlabel(
          "Population frequency",
          fontsize=12,
      )
  
      ax.set_ylabel(
          "Percentage of variants within each class(%)",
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
              minimum_positive = min(all_positive_values)
  
              # Evita valores cero en escala log.
              lower_limit = max(
                  minimum_positive / 4,
                  0.001,
              )
  
              upper_limit = max(all_positive_values) * 2.5
  
              ax.set_ylim(
                  lower_limit,
                  upper_limit,
              )
  
      ax.legend(
          title="Class",
          ncol=3,
          frameon=False,
          loc="upper right",
      )
  
      ax.grid(
          axis="y",
          which="both",
          alpha=0.22,
          linewidth=0.7,
      )
  
      ax.spines["top"].set_visible(False)
      ax.spines["right"].set_visible(False)
  
      fig.tight_layout()
  
      output_path = OUTPUT_DIR / output_name
      fig.savefig(
          output_path,
          dpi=300,
          bbox_inches="tight",
      )
  
      plt.close(fig)
  
      print(f"Figura escrita: {output_path}")
  
  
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
  
  
  def main():
      print(f"Entrada: {INPUT_DIR}")
      print(f"Salida:  {OUTPUT_DIR}")
      print(f"Solo ancestrales: {ANCESTRAL_ONLY}")
      print(f"Escala logarítmica: {USE_LOG_SCALE}")
  
      for dataset in DATASETS:
          summary = summarize_files(dataset["pattern"])
  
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
  
      print("\nAnálisis terminado.")
  
  
  if __name__ == "__main__":
      main()


 
