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


 
4. Calcular riqueza y Shannon funcionales
-----------------------------------------

.. code-block:: bash

    #!/usr/bin/env python3
    
    from __future__ import annotations
    
    from pathlib import Path
    import argparse
    import re
    
    import numpy as np
    import pandas as pd
    
    
    # ============================================================
    # CONFIGURACIÓN
    # ============================================================
    
    BASE = Path(
        "/lustre/scratch/mhoyosro/project1/SLIM/tesis1_output"
    )
    
    DEFAULT_LOG_DIR = BASE / "logs"
    
    OUT_DIR = BASE / "functional_TE_diversity"
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    
    TARGET_GENERATIONS = {1046, 5000}
    TARGET_POPULATIONS = {"p2", "p3", "p4"}
    
    EXPECTED_REPLICATES = 100
    
    # Un linaje pertenece al moviloma funcional cuando al menos
    # el 70% de sus copias continúan activas.
    DEFAULT_ACTIVITY_THRESHOLD = 0.70
    
    
    # ============================================================
    # FORMATO ESPERADO DE LAS LÍNEAS
    # ============================================================
    
    # Ejemplo:
    #
    # Generation 5000, DNA_TE_p2, tag 12, originTick 1,
    # disabledTick -1, disabled75FixedTick -1,
    # carrier_frequency 0.25000, active_copies 80,
    # disabled_copies 10, active 88.89%, disabled 11.11%
    #
    # El nombre del campo FixedTick cambia entre las clases de TE.
    # Por eso se captura de forma general, pero no se utiliza.
    
    TE_PATTERN = re.compile(
        r"Generation\s+(?P<generation>\d+),\s+"
        r"(?P<te_class>DNA_TE|RNA_TE|LTR_TE|SINE_TE)_"
        r"(?P<population>p[1-4]),\s+"
        r"tag\s+(?P<tag>-?\d+),\s+"
        r"originTick\s+(?P<origin_tick>-?\d+),\s+"
        r"disabledTick\s+(?P<disabled_tick>-?\d+),\s+"
        r"(?P<fixed_field>[A-Za-z0-9_]+)\s+"
        r"(?P<fixed_tick>-?\d+),\s+"
        r"carrier_frequency\s+"
        r"(?P<carrier_frequency>[0-9.eE+-]+),\s+"
        r"active_copies\s+(?P<active_copies>\d+),\s+"
        r"disabled_copies\s+(?P<disabled_copies>\d+),\s+"
        r"active\s+(?P<active_percent>[0-9.eE+-]+)%,\s+"
        r"disabled\s+(?P<disabled_percent>[0-9.eE+-]+)%"
    )
    
    
    # ============================================================
    # FUNCIONES
    # ============================================================
    
    def extract_rep(path: Path) -> int:
        """
        Reconoce números de réplica en nombres como:
    
        tesis1_rep1.out
        tesis1_rep100.log
        tesis1_123456_17.out
        coalTesis1_123456_17.err
        """
    
        rep_match = re.search(
            r"rep(?:licate)?[_-]?(\d+)",
            path.name,
            flags=re.IGNORECASE,
        )
    
        if rep_match is not None:
            return int(rep_match.group(1))
    
        array_match = re.search(
            r"[_-](\d+)\.(?:out|err|log|txt)$",
            path.name,
            flags=re.IGNORECASE,
        )
    
        if array_match is not None:
            return int(array_match.group(1))
    
        raise ValueError(
            f"No pude identificar la réplica en {path.name}"
        )
    
    
    def shannon_index(abundances: np.ndarray) -> float:
        """
        Índice de Shannon usando logaritmo natural.
    
        Cada abundancia corresponde al número de copias activas
        de un linaje funcional definido por clase de TE + tag.
        """
    
        abundances = np.asarray(abundances, dtype=float)
    
        abundances = abundances[
            np.isfinite(abundances)
            & (abundances > 0)
        ]
    
        total = abundances.sum()
    
        if total <= 0:
            return 0.0
    
        proportions = abundances / total
    
        return float(
            -np.sum(
                proportions * np.log(proportions)
            )
        )
    
    
    # ============================================================
    # ARGUMENTOS
    # ============================================================
    
    parser = argparse.ArgumentParser(
        description=(
            "Calcula riqueza y Shannon del moviloma funcional "
            "de tesis1 en las generaciones 1046 y 5000."
        )
    )
    
    parser.add_argument(
        "--log-dir",
        type=Path,
        default=DEFAULT_LOG_DIR,
        help=(
            "Carpeta con los archivos de salida de SLiM/SLURM. "
            f"Por defecto: {DEFAULT_LOG_DIR}"
        ),
    )
    
    parser.add_argument(
        "--threshold",
        type=float,
        default=DEFAULT_ACTIVITY_THRESHOLD,
        help=(
            "Fracción activa mínima para conservar un linaje. "
            "Por defecto: 0.70."
        ),
    )
    
    args = parser.parse_args()
    
    log_dir = args.log_dir
    threshold = args.threshold
    
    if not log_dir.is_dir():
        raise FileNotFoundError(
            f"No existe la carpeta:\n{log_dir}"
        )
    
    if not 0.0 <= threshold <= 1.0:
        raise ValueError(
            "El umbral debe estar entre 0 y 1."
        )
    
    
    # ============================================================
    # LOCALIZAR ARCHIVOS
    # ============================================================
    
    accepted_suffixes = {
        ".out",
        ".err",
        ".log",
        ".txt",
    }
    
    candidate_files = [
        path
        for path in sorted(log_dir.iterdir())
        if (
            path.is_file()
            and path.suffix.lower() in accepted_suffixes
            and path.stat().st_size > 0
        )
    ]
    
    if not candidate_files:
        raise FileNotFoundError(
            f"No encontré archivos utilizables en:\n{log_dir}"
        )
    
    print(f"Archivos candidatos: {len(candidate_files)}")
    
    
    # ============================================================
    # EXTRAER LOS REGISTROS
    # ============================================================
    
    records: list[dict] = []
    
    for path in candidate_files:
    
        try:
            rep = extract_rep(path)
        except ValueError:
            # Ignorar archivos auxiliares sin número de réplica.
            continue
    
        n_matches = 0
    
        with path.open(
            "r",
            encoding="utf-8",
            errors="replace",
        ) as handle:
    
            for raw_line in handle:
    
                line = raw_line.strip()
    
                # Filtro rápido para no ejecutar la regex sobre
                # todas las generaciones del archivo.
                if not line.startswith("Generation "):
                    continue
    
                if (
                    not line.startswith("Generation 1046,")
                    and not line.startswith("Generation 5000,")
                ):
                    continue
    
                match = TE_PATTERN.search(line)
    
                if match is None:
                    continue
    
                values = match.groupdict()
    
                generation = int(values["generation"])
                population = values["population"]
    
                if generation not in TARGET_GENERATIONS:
                    continue
    
                if population not in TARGET_POPULATIONS:
                    continue
    
                active_copies = int(
                    values["active_copies"]
                )
    
                disabled_copies = int(
                    values["disabled_copies"]
                )
    
                total_copies = (
                    active_copies
                    + disabled_copies
                )
    
                if total_copies <= 0:
                    continue
    
                active_fraction = (
                    active_copies / total_copies
                )
    
                records.append(
                    {
                        "rep": rep,
                        "generation": generation,
                        "population": population,
                        "te_class": values["te_class"],
                        "tag": int(values["tag"]),
                        "origin_tick": int(
                            values["origin_tick"]
                        ),
                        "carrier_frequency": float(
                            values["carrier_frequency"]
                        ),
                        "active_copies": active_copies,
                        "disabled_copies": disabled_copies,
                        "total_copies": total_copies,
                        "active_fraction": active_fraction,
                        "functional": (
                            active_fraction >= threshold
                            and active_copies > 0
                        ),
                        "source_file": path.name,
                    }
                )
    
                n_matches += 1
    
        if n_matches > 0:
            print(
                f"{path.name}: {n_matches} registros"
            )
    
    
    if not records:
        raise RuntimeError(
            "No se encontraron registros compatibles.\n\n"
            "Comprueba manualmente con:\n"
            "grep -h -m 5 'Generation 1046,' logs/*"
        )
    
    
    # ============================================================
    # TABLA MAESTRA DE LINAJES
    # ============================================================
    
    lineages = pd.DataFrame(records)
    
    # Un linaje está definido por:
    #
    # réplica + generación + población + clase + tag
    #
    # Si la misma información aparece en .out y .err,
    # se conserva una sola copia.
    
    lineage_key = [
        "rep",
        "generation",
        "population",
        "te_class",
        "tag",
    ]
    
    before_deduplication = len(lineages)
    
    lineages = (
        lineages
        .sort_values(lineage_key)
        .drop_duplicates(
            subset=lineage_key,
            keep="first",
        )
        .reset_index(drop=True)
    )
    
    duplicates_removed = (
        before_deduplication
        - len(lineages)
    )
    
    print(
        f"Duplicados eliminados: {duplicates_removed}"
    )
    
    all_lineages_file = (
        OUT_DIR
        / "tesis1_TE_lineages_1046_5000.csv"
    )
    
    lineages.to_csv(
        all_lineages_file,
        index=False,
    )
    
    
    # ============================================================
    # MOVILOMA FUNCIONAL
    # ============================================================
    
    functional = lineages[
        lineages["functional"]
    ].copy()
    
    functional_file = (
        OUT_DIR
        / "tesis1_functional_TE_lineages_threshold_0.70.csv"
    )
    
    functional.to_csv(
        functional_file,
        index=False,
    )
    
    
    # ============================================================
    # TODAS LAS COMBINACIONES ESPERADAS
    # ============================================================
    
    # Creamos explícitamente las 600 combinaciones:
    #
    # 100 réplicas × 2 generaciones × 3 poblaciones
    #
    # Así, una población con cero linajes funcionales no
    # desaparece del análisis: recibe riqueza=0 y Shannon=0.
    
    expected_groups = pd.MultiIndex.from_product(
        [
            range(1, EXPECTED_REPLICATES + 1),
            sorted(TARGET_GENERATIONS),
            sorted(TARGET_POPULATIONS),
        ],
        names=[
            "rep",
            "generation",
            "population",
        ],
    ).to_frame(index=False)
    
    
    # ============================================================
    # RIQUEZA Y SHANNON
    # ============================================================
    
    metric_rows: list[dict] = []
    
    for (
        rep,
        generation,
        population,
    ), group in functional.groupby(
        [
            "rep",
            "generation",
            "population",
        ],
        sort=True,
    ):
    
        metric_rows.append(
            {
                "rep": int(rep),
                "generation": int(generation),
                "population": population,
                "activity_threshold": threshold,
    
                # Cada fila del grupo corresponde a un linaje
                # único definido por clase + tag.
                "functional_richness": int(
                    len(group)
                ),
    
                # Shannon se calcula con copias activas,
                # no con activas + desactivadas.
                "functional_shannon": shannon_index(
                    group["active_copies"].to_numpy(
                        dtype=float
                    )
                ),
    
                "total_active_copies": int(
                    group["active_copies"].sum()
                ),
    
                "mean_active_fraction": float(
                    group["active_fraction"].mean()
                ),
            }
        )
    
    
    metrics = pd.DataFrame(metric_rows)
    
    metrics = expected_groups.merge(
        metrics,
        on=[
            "rep",
            "generation",
            "population",
        ],
        how="left",
    )
    
    metrics["activity_threshold"] = (
        metrics["activity_threshold"]
        .fillna(threshold)
    )
    
    metrics["functional_richness"] = (
        metrics["functional_richness"]
        .fillna(0)
        .astype(int)
    )
    
    metrics["functional_shannon"] = (
        metrics["functional_shannon"]
        .fillna(0.0)
    )
    
    metrics["total_active_copies"] = (
        metrics["total_active_copies"]
        .fillna(0)
        .astype(int)
    )
    
    metrics["mean_active_fraction"] = (
        metrics["mean_active_fraction"]
        .fillna(0.0)
    )
    
    metrics = metrics.sort_values(
        [
            "generation",
            "population",
            "rep",
        ]
    ).reset_index(drop=True)
    
    metrics_file = (
        OUT_DIR
        / "tesis1_functional_TE_diversity_metrics.csv"
    )
    
    metrics.to_csv(
        metrics_file,
        index=False,
    )
    
    
    # ============================================================
    # VALIDACIONES
    # ============================================================
    
    observed_reps = set(
        lineages["rep"].unique()
    )
    
    expected_reps = set(
        range(1, EXPECTED_REPLICATES + 1)
    )
    
    missing_reps = sorted(
        expected_reps - observed_reps
    )
    
    print("\nRESUMEN")
    print("=" * 70)
    print(f"Linajes registrados: {len(lineages)}")
    print(f"Linajes funcionales: {len(functional)}")
    print(f"Filas de métricas: {len(metrics)}")
    print("Filas esperadas: 600")
    
    if missing_reps:
        print(
            "ADVERTENCIA: no se encontraron datos de las réplicas:"
        )
        print(
            ", ".join(map(str, missing_reps))
        )
    
    print("\nWrote:")
    print(all_lineages_file)
    print(functional_file)
    print(metrics_file)
