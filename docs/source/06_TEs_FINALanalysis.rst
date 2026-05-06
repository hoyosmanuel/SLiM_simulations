VI. Voy a cambiar la cantidad inicial de una de las clases de TEs de 50 a 200
===============================================================================



1) create the simulation
------------------------

.. code-block:: SLiM

  nano .slim

.. code-block:: SLiM

  ////////////////////////////////////////////// DEFINE CONDITIONS OF THE GENOME  

2) Rum the simulation
------------------------

Pero vamos a correr esa simulacion 100 veces para podamos sacar algo de ahí

  .. code-block:: bash

    nano running_ABR_28.sh

  .. code-block:: bash

    #!/bin/bash
    #SBATCH --job-name=AB28slim
    #SBATCH --partition=nocona
    #SBATCH --nodes=1
    #SBATCH --ntasks=1
    #SBATCH --array=1-100
    #SBATCH --output=/lustre/scratch/mhoyosro/project1/SLIM/ABR_28_output/logs/%x_%A_%a.out
    #SBATCH --error=/lustre/scratch/mhoyosro/project1/SLIM/ABR_28_output/logs/%x_%A_%a.err
    
    cd /lustre/scratch/mhoyosro/project1/SLIM || exit 1
    export PATH=/lustre/work/mhoyosro/software/SLiM-master/build:${PATH}
    mkdir -p /lustre/scratch/mhoyosro/project1/SLIM/ABR_28_output/logs
    
    slim -d rep=${SLURM_ARRAY_TASK_ID} ABR_28.slim


3) limpiar los datos
---------------------------

A) En todos los archivos resultantes voy a reemplazar estos valores por el numero 0
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. code-block:: bash
  
  sed -i \
  -e 's/p1.census=0/0/g' \
  -e 's/p1.Ne=0/0/g' \
  -e 's/p1.NeN=0/0/g' \
  -e 's/p2.census=0/0/g' \
  -e 's/p2.Ne=0/0/g' \
  -e 's/p2.NeN=0/0/g' \
  -e 's/p3.census=0/0/g' \
  -e 's/p3.Ne=0/0/g' \
  -e 's/p3.NeN=0/0/g' \
  -e 's/p4.census=0/0/g' \
  -e 's/p4.Ne=0/0/g' \
  -e 's/p4.NeN=0/0/g' \
  IGU2_0.01_rep*.txt

B) Eliminar el espacio que hay debajo del encabezado en cada archivo
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. code-block:: bash

  for f in IGU2_0.01_rep*.txt; do
      awk 'NR==1{print; next} NF>0' "$f" > tmp && mv tmp "$f"
  done




3) Código python para contar los TEs que son fijos osea que tienen 1.00 en la poblacion
----------------------------------------------------------------------------------------

En este caso vamos a tener en cuenta los TEs que tienen fijacion 1 o fijacion total

.. code-block:: bash

  nano count_one.py

.. code-block:: bash

  import re
  import sys
  from pathlib import Path
  
  INPUT_DIR = Path("/lustre/scratch/mhoyosro/project1/SLIM/iguales2_output/logs")
  OUTPUT_DIR = Path("/lustre/scratch/mhoyosro/project1/SLIM/iguales2_output/logs/final_counts")
  OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
  
  task_id = int(sys.argv[1])
  
  logfiles = sorted(INPUT_DIR.glob("IGU2slim_*.out"))
  
  if task_id < 1 or task_id > len(logfiles):
      raise ValueError(f"Task ID {task_id} is outside range 1-{len(logfiles)}")
  
  logfile = logfiles[task_id - 1]
  
  generation_pattern = re.compile(r'"Generation:\s+(\d+)')
  te_pattern = re.compile(r'^(DNA|RNA)_TE_p([1-4]) at .*frequency ([0-9]+\.[0-9]+)')
  
  header = [
      "Generation",
      "DNA_p1_Total", "DNA_p1_fijos",
      "DNA_p2_Total", "DNA_p2_fijos",
      "DNA_p3_Total", "DNA_p3_fijos",
      "DNA_p4_Total", "DNA_p4_fijos",
      "RNA_p1_Total", "RNA_p1_fijos",
      "RNA_p2_Total", "RNA_p2_fijos",
      "RNA_p3_Total", "RNA_p3_fijos",
      "RNA_p4_Total", "RNA_p4_fijos",
  ]
  
  def make_empty_counts():
      return {
  	f"{te_type}_p{pop}_{kind}": 0
          for te_type in ["DNA", "RNA"]
          for pop in ["1", "2", "3", "4"]
          for kind in ["Total", "fijos"]
      }
  
  rep = logfile.stem.split("_")[-1]
  outfile = OUTPUT_DIR / f"IGU2_0.01_rep{rep}.TEcounts.tsv"
  
  current_gen = None
  counts = make_empty_counts()
  
  with logfile.open("r") as f, outfile.open("w") as out:
      out.write("\t".join(header) + "\n")
  
      for line in f:
          line = line.strip()
  
          gen_match = generation_pattern.search(line)
          if gen_match:
              new_gen = int(gen_match.group(1))
  
              if current_gen is None:
                  current_gen = new_gen
  
              elif new_gen != current_gen:
                  row = [current_gen]
                  for te_type in ["DNA", "RNA"]:
                      for pop in ["1", "2", "3", "4"]:
                          row.append(counts[f"{te_type}_p{pop}_Total"])
                          row.append(counts[f"{te_type}_p{pop}_fijos"])
  
                  out.write("\t".join(map(str, row)) + "\n")
  
                  current_gen = new_gen
                  counts = make_empty_counts()
  
          te_match = te_pattern.match(line)
          if te_match:
              te_type = te_match.group(1)
              pop = te_match.group(2)
              freq = te_match.group(3)
  
              counts[f"{te_type}_p{pop}_Total"] += 1
  
              if freq == "1.000":
                  counts[f"{te_type}_p{pop}_fijos"] += 1
  
      if current_gen is not None:
          row = [current_gen]
          for te_type in ["DNA", "RNA"]:
              for pop in ["1", "2", "3", "4"]:
                  row.append(counts[f"{te_type}_p{pop}_Total"])
                  row.append(counts[f"{te_type}_p{pop}_fijos"])
  
          out.write("\t".join(map(str, row)) + "\n")
  
  print(f"Done: {outfile}")

  
.. code-block:: bash

  nano count_array.sh
  
.. code-block:: bash

  #!/bin/bash
  #SBATCH --job-name=tbls2
  #SBATCH --output=/lustre/scratch/mhoyosro/project1/SLIM/iguales2_output/logs/count_logs/%x_%A_%a.out
  #SBATCH --error=/lustre/scratch/mhoyosro/project1/SLIM/iguales2_output/logs/count_logs/%x_%A_%a.err
  #SBATCH --partition=nocona
  #SBATCH --nodes=1
  #SBATCH --ntasks=1
  #SBATCH --array=1-1000%50
  
  cd /lustre/scratch/mhoyosro/project1/SLIM/iguales2_output || exit 1
  
  mkdir -p /lustre/scratch/mhoyosro/project1/SLIM/iguales2_output/logs/count_logs
  
  . $HOME/conda/etc/profile.d/conda.sh
  conda activate biopython

  python count_one.py ${SLURM_ARRAY_TASK_ID}








6) ahora vamos a juntar datos de riqueza de TEs y de Ne por poblacion.
----------------------------------------------------------------------

Aca depende de como esten organizadas tus carpetas pero lo importante es juntar las dos tablas que salen de cada replica:

.. code-block:: bash

  nano merge.sh

.. code-block:: bash

  #!/bin/bash
  #SBATCH --job-name=TEs
  #SBATCH --output=%x.%j.out
  #SBATCH --error=%x.%j.err
  #SBATCH --partition=nocona
  #SBATCH --nodes=1
  #SBATCH --ntasks=1
  
  NE_DIR="/lustre/scratch/mhoyosro/project1/SLIM/iguales2_output"
  TE_DIR="/lustre/scratch/mhoyosro/project1/SLIM/iguales2_output/logs/final_counts"
  OUT_DIR="/lustre/scratch/mhoyosro/project1/SLIM/iguales2_output/merged_tables"
  
  mkdir -p "$OUT_DIR"
  
  for nefile in "$NE_DIR"/IGU2_0.01_rep*.txt
  do
      rep=$(basename "$nefile" .txt | sed -E 's/^IGU_0.01_rep([0-9]+)$/\1/')
      tefile="$TE_DIR/IGU2_0.01_rep${rep}.TEcounts.tsv"
      outfile="$OUT_DIR/IGU2_0.01_rep${rep}.NETEmerged.tsv"
  
      if [ ! -f "$tefile" ]; then
          echo "Missing TEcounts file for replicate $rep"
          continue
      fi
  
      awk 'BEGIN{FS=OFS="\t"}
           NR==FNR{
               if (FNR==1) next
               te[$1]=$0
               next
           }
           FNR==1{
               print $0, \
                     "DNA_p1_Total","DNA_p1_fijos","DNA_p2_Total","DNA_p2_fijos","DNA_p3_Total","DNA_p3_fijos","DNA_p4_Total","DNA_p4_fijos", \
                     "RNA_p1_Total","RNA_p1_fijos","RNA_p2_Total","RNA_p2_fijos","RNA_p3_Total","RNA_p3_fijos","RNA_p4_Total","RNA_p4_fijos"
               next
           }
           {
               if ($1 in te) {
                   split(te[$1], a, FS)
                   print $0, \
                         a[2],a[3],a[4],a[5],a[6],a[7],a[8],a[9], \
                         a[10],a[11],a[12],a[13],a[14],a[15],a[16],a[17]
               }
           }' "$tefile" "$nefile" > "$outfile"
  
      echo "Done: $outfile"
  done



7) ahora vamos a dibujar
----------------------------------------------------------------------

Aca depende de como esten organizadas tus carpetas pero lo importante es juntar las dos tablas que salen de cada replica:

.. code-block:: bash

  . $HOME/conda/etc/profile.d/conda.sh
  conda activate biopython
  iphyton
  
.. code-block:: bash

  import pandas as pd
  import matplotlib.pyplot as plt
  import glob
  import numpy as np
  from matplotlib.lines import Line2D
  
  files = sorted(glob.glob("IGU2_0.01_rep*.NETEmerged.tsv"))
  populations = ["p1", "p2", "p3", "p4"]
  
  print(f"Files found: {len(files)}")
  
  if len(files) == 0:
      raise FileNotFoundError("No se encontraron archivos MAY_02_rep*.NETEmerged.tsv")
  
  # -----------------------------
  # Style
  # -----------------------------
  plt.style.use("default")
  plt.rcParams.update({
      "figure.dpi": 120,
      "savefig.dpi": 600,
      "font.size": 11,
      "axes.labelsize": 12,
      "axes.titlesize": 12,
      "xtick.labelsize": 10,
      "ytick.labelsize": 10,
  })
  
  # -----------------------------
  # Global limits
  # -----------------------------
  global_xmax = 0
  global_census_max = 0
  global_ne_max = 0
  global_te_total_max = 0
  global_te_fixed_max = 0
  
  for f in files:
      df = pd.read_csv(f, sep="\t")
      global_xmax = max(global_xmax, df["Generation"].max())
  
      for pop in populations:
          cols = [
              f"Census_{pop}",
              f"Ne_{pop}",
              f"DNA_{pop}_Total",
              f"RNA_{pop}_Total",
              f"DNA_{pop}_fijos",
              f"RNA_{pop}_fijos"
          ]
  
          for col in cols:
              vals = df[col].replace(0, np.nan)
  
              if vals.notna().any():
                  max_val = vals.max()
  
                  if col.startswith("Census"):
                      global_census_max = max(global_census_max, max_val)
                  elif col.startswith("Ne"):
                      global_ne_max = max(global_ne_max, max_val)
                  elif "Total" in col:
                      global_te_total_max = max(global_te_total_max, max_val)
                  elif "fijos" in col:
                      global_te_fixed_max = max(global_te_fixed_max, max_val)
  
  CENSUS_YMAX = global_census_max * 1.05
  NE_YMAX = global_ne_max * 1.05
  TE_TOTAL_YMAX = global_te_total_max * 1.05
  TE_FIXED_YMAX = global_te_fixed_max * 1.05
  
  # -----------------------------
  # Plot
  # -----------------------------
  for pop in populations:
  
      census_col = f"Census_{pop}"
      ne_col = f"Ne_{pop}"
  
      dna_total_col = f"DNA_{pop}_Total"
      rna_total_col = f"RNA_{pop}_Total"
  
      dna_fixed_col = f"DNA_{pop}_fijos"
      rna_fixed_col = f"RNA_{pop}_fijos"
  
      fig, (ax0, ax1, ax2, ax3) = plt.subplots(
          4, 1,
          figsize=(9, 12),
          sharex=True,
          constrained_layout=True
      )
  
      fig.patch.set_alpha(0)
  
      all_census = []
      all_ne = []
      all_dna_total = []
      all_rna_total = []
      all_dna_fixed = []
      all_rna_fixed = []
  
      for f in files:
          df = pd.read_csv(f, sep="\t")
  
          df["Generation"] = pd.to_numeric(df["Generation"], errors="coerce")
          df = df.dropna(subset=["Generation"])
          df["Generation"] = df["Generation"].astype(int)
  
          df = df.set_index("Generation")
          generation = df.index
  
          census_vals = df[census_col].replace(0, np.nan)
          ne_vals = df[ne_col].replace(0, np.nan)
  
          dna_total_vals = df[dna_total_col].replace(0, np.nan)
          rna_total_vals = df[rna_total_col].replace(0, np.nan)
  
          dna_fixed_vals = df[dna_fixed_col].replace(0, np.nan)
          rna_fixed_vals = df[rna_fixed_col].replace(0, np.nan)
  
          # Replicate lines
          ax0.plot(generation, census_vals, color="0.65", alpha=0.25, linewidth=0.6)
          ax1.plot(generation, ne_vals, color="0.6", alpha=0.25, linewidth=0.6)
  
          ax2.plot(generation, dna_total_vals, color="pink", alpha=0.20, linewidth=0.6)
          ax2.plot(generation, rna_total_vals, color="skyblue", alpha=0.20, linewidth=0.6)
  
          ax3.plot(generation, dna_fixed_vals, color="pink", alpha=0.20, linewidth=0.6)
          ax3.plot(generation, rna_fixed_vals, color="skyblue", alpha=0.20, linewidth=0.6)
  
          # Store aligned by Generation
          all_census.append(census_vals)
          all_ne.append(ne_vals)
  
          all_dna_total.append(dna_total_vals)
          all_rna_total.append(rna_total_vals)
  
          all_dna_fixed.append(dna_fixed_vals)
          all_rna_fixed.append(rna_fixed_vals)
  
      # -----------------------------
      # Align different-length replicates by Generation
      # -----------------------------
      all_census = pd.concat(all_census, axis=1)
      all_ne = pd.concat(all_ne, axis=1)
  
      all_dna_total = pd.concat(all_dna_total, axis=1)
      all_rna_total = pd.concat(all_rna_total, axis=1)
  
      all_dna_fixed = pd.concat(all_dna_fixed, axis=1)
      all_rna_fixed = pd.concat(all_rna_fixed, axis=1)
  
      mean_census = all_census.mean(axis=1, skipna=True).sort_index()
      mean_ne = all_ne.mean(axis=1, skipna=True).sort_index()
  
      mean_dna_total = all_dna_total.mean(axis=1, skipna=True).sort_index()
      mean_rna_total = all_rna_total.mean(axis=1, skipna=True).sort_index()
  
      mean_dna_fixed = all_dna_fixed.mean(axis=1, skipna=True).sort_index()
      mean_rna_fixed = all_rna_fixed.mean(axis=1, skipna=True).sort_index()
  
      # Mean lines
      ax0.plot(mean_census.index, mean_census, color="black", linewidth=2)
      ax1.plot(mean_ne.index, mean_ne, color="black", linewidth=2)
  
      ax2.plot(mean_dna_total.index, mean_dna_total, color="red", linewidth=2)
      ax2.plot(mean_rna_total.index, mean_rna_total, color="blue", linewidth=2)
  
      ax3.plot(mean_dna_fixed.index, mean_dna_fixed, color="red", linewidth=2)
      ax3.plot(mean_rna_fixed.index, mean_rna_fixed, color="blue", linewidth=2)
  
      # Labels
      ax0.set_ylabel("Census")
      ax1.set_ylabel(r"$N_e$")
      ax2.set_ylabel("TE counts")
      ax3.set_ylabel("Fixed TEs")
      ax3.set_xlabel("Generations")
      ax0.set_title(f"{pop}: Census, Ne, total TEs and fixed TEs")
  
      # Scales
      ax0.set_ylim(0, CENSUS_YMAX)
      ax1.set_ylim(0, NE_YMAX)
      ax2.set_ylim(0, TE_TOTAL_YMAX)
      ax3.set_ylim(0, TE_FIXED_YMAX)
  
      # Right-to-left, ending at 0
      ax0.set_xlim(global_xmax, 0)
      ax1.set_xlim(global_xmax, 0)
      ax2.set_xlim(global_xmax, 0)
      ax3.set_xlim(global_xmax, 0)
  
      # Aesthetics
      for ax in (ax0, ax1, ax2, ax3):
          ax.spines["top"].set_visible(False)
          ax.spines["right"].set_visible(False)
          ax.set_facecolor("none")
          ax.grid(axis="y", color="0.9", linewidth=0.7)
  
      ax0.tick_params(axis="x", labelbottom=False)
      ax1.tick_params(axis="x", labelbottom=False)
      ax2.tick_params(axis="x", labelbottom=False)
  
      # Legends
      ax0.legend(
          handles=[Line2D([0], [0], color="black", lw=2, label="Mean census")],
          frameon=False,
          loc="upper left",
          bbox_to_anchor=(1.01, 1.0)
      )
  
      ax1.legend(
          handles=[Line2D([0], [0], color="black", lw=2, label=r"Mean $N_e$")],
          frameon=False,
          loc="upper left",
          bbox_to_anchor=(1.01, 1.0)
      )
  
      ax2.legend(
          handles=[
              Line2D([0], [0], color="red", lw=2, label="DNA TEs total"),
              Line2D([0], [0], color="blue", lw=2, label="RNA TEs total")
          ],
          frameon=False,
          loc="upper left",
          bbox_to_anchor=(1.01, 1.0)
      )
  
      ax3.legend(
          handles=[
              Line2D([0], [0], color="red", lw=2, label="DNA TEs fixed"),
              Line2D([0], [0], color="blue", lw=2, label="RNA TEs fixed")
          ],
          frameon=False,
          loc="upper left",
          bbox_to_anchor=(1.01, 1.0)
      )
  
      # Save transparent PNG
      plt.savefig(
          f"{pop}_Census_Ne_TEtotal_TEfixed_panels.png",
          bbox_inches="tight",
          transparent=True
      )
  
      # Save vector SVG
      plt.savefig(
          f"{pop}_Census_Ne_TEtotal_TEfixed_panels.svg",
          bbox_inches="tight",
          transparent=True
      )
  
      # Save vector PDF
      plt.savefig(
          f"{pop}_Census_Ne_TEtotal_TEfixed_panels.pdf",
          bbox_inches="tight",
          transparent=True
      )
  
      plt.close()
  
      print(f"Saved plots for {pop}")
  
  print("Done.")
  
