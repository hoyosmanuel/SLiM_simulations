VII. Voy a cambiar la cantidad inicial de una de las clases de TEs de 50 a 200
===============================================================================

1) Rum the simulation
------------------------

Pero vamos a correr esa simulacion 100 veces para podamos sacar algo de ahí

.. code-block:: bash

 nano running_REAL.sh

.. code-block:: bash

 #!/bin/bash
 #SBATCH --job-name=REslim
 #SBATCH --partition=nocona
 #SBATCH --nodes=1
 #SBATCH --ntasks=1
 #SBATCH --array=1-500
 #SBATCH --output=/lustre/scratch/mhoyosro/project1/SLIM/REAL_output/logs/%x_%A_%a.out
 #SBATCH --error=/lustre/scratch/mhoyosro/project1/SLIM/REAL_output/logs/%x_%A_%a.err
 
 cd /lustre/scratch/mhoyosro/project1/SLIM || exit 1
 export PATH=/lustre/work/mhoyosro/software/SLiM-master/build:${PATH}
 mkdir -p /lustre/scratch/mhoyosro/project1/SLIM/REAL_output/logs
 
 slim -d rep=${SLURM_ARRAY_TASK_ID} REAL.slim



2) Extraer los numeros fijos
----------------------------

.. code-block:: bash
 
 cd /lustre/scratch/mhoyosro/project1/SLIM/REAL_output/logs
 nano fixed.sh

.. code-block:: bash
    
 #!/bin/bash
 #SBATCH --job-name=fixed
 #SBATCH --output=%x.%A_%a.out
 #SBATCH --error=%x.%A_%a.err
 #SBATCH --partition=nocona
 #SBATCH --nodes=1
 #SBATCH --ntasks=1
 #SBATCH --array=1-500%50
 
 cd /lustre/scratch/mhoyosro/project1/SLIM/REAL_output/logs || exit
 
 f=$(printf "REslim_24210459_%d.out" "$SLURM_ARRAY_TASK_ID")
     
 grep 'frequency 1.000' "$f" > "${f%.out}.fixed.txt"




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
	-e 's/G_ratio_p1=0/0/g' \
	-e 's/G_ratio_p2=0/0/g' \
	-e 's/G_ratio_p3=0/0/g' \
	-e 's/G_ratio_p4=0/0/g' \
	REAL_rep*.txt

B) Eliminar el espacio que hay debajo del encabezado en cada archivo
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. code-block:: bash

  for f in REAL_rep*.txt; do
      awk 'NR==1{print; next} NF>0' "$f" > tmp && mv tmp "$f"
  done




3) Código python para contar los TEs que son fijos osea que tienen 1.00 en la poblacion
----------------------------------------------------------------------------------------


A) Crear el código python
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~



En este caso vamos a tener en cuenta los TEs que tienen fijacion 1 o fijacion total

.. code-block:: bash

  nano count_TEs.py

.. code-block:: bash

	import re
	import sys
	from pathlib import Path
	
	INPUT_DIR = Path("/lustre/scratch/mhoyosro/project1/SLIM/REAL_output/logs")
	OUTPUT_DIR = Path("/lustre/scratch/mhoyosro/project1/SLIM/REAL_output/logs/final_counts")
	OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
	
	task_id = int(sys.argv[1])
	
	logfiles = sorted(INPUT_DIR.glob("REslim_*.out"))
	
	if task_id < 1 or task_id > len(logfiles):
	    raise ValueError(f"Task ID {task_id} is outside range 1-{len(logfiles)}")
	
	logfile = logfiles[task_id - 1]
	
	generation_pattern = re.compile(r'"Generation:\s+(\d+)')
	te_pattern = re.compile(
	    r"^\s*(DNA|RNA)_TE_p([1-4]) at .*frequency\s+([0-9]+(?:\.[0-9]+)?)"
	)
	
	metrics = ["Total", "fixed", "fixed_active", "fixed_disabled"]
	
	header = ["Generation"]
	for te_type in ["DNA", "RNA"]:
	    for pop in ["1", "2", "3", "4"]:
	        for metric in metrics:
	            header.append(f"{te_type}_p{pop}_{metric}")
	
	def make_empty_counts():
	    return {
	        f"{te_type}_p{pop}_{metric}": 0
	        for te_type in ["DNA", "RNA"]
	        for pop in ["1", "2", "3", "4"]
	        for metric in metrics
	    }
	
	def write_row(out, generation, counts):
	    row = [generation]
	    for te_type in ["DNA", "RNA"]:
	        for pop in ["1", "2", "3", "4"]:
	            for metric in metrics:
	                row.append(counts[f"{te_type}_p{pop}_{metric}"])
	    out.write("\t".join(map(str, row)) + "\n")
	
	rep = logfile.stem.split("_")[-1]
	outfile = OUTPUT_DIR / f"REAL_rep{rep}.TEcounts.tsv"
	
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
	                write_row(out, current_gen, counts)
	                current_gen = new_gen
	                counts = make_empty_counts()
	
	            continue
	
	        te_match = te_pattern.match(line)
	        if te_match:
	            te_type = te_match.group(1)
	            pop = te_match.group(2)
	            freq = float(te_match.group(3))
	
	            prefix = f"{te_type}_p{pop}"
	
	            if "disabled" in line:
	                status = "disabled"
	            elif "active" in line:
	                status = "active"
	            else:
	                continue
	
	            counts[f"{prefix}_Total"] += 1
	
	            if freq >= 0.999:
	                counts[f"{prefix}_fixed"] += 1
	
	                if status == "active":
	                    counts[f"{prefix}_fixed_active"] += 1
	
	                elif status == "disabled":
	                    counts[f"{prefix}_fixed_disabled"] += 1
	
	    if current_gen is not None:
	        write_row(out, current_gen, counts)
	
	print(f"Done: {outfile}")

B) Crear el código para correr el código 
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~


.. code-block:: bash

  nano count_TEs_array.sh
  
.. code-block:: bash

  #!/bin/bash
  #SBATCH --job-name=TE-ct
  #SBATCH --output=/lustre/scratch/mhoyosro/project1/SLIM/REAL_output/logs/count_logs/%x_%A_%a.out
  #SBATCH --error=/lustre/scratch/mhoyosro/project1/SLIM/REAL_output/logs/count_logs/%x_%A_%a.err
  #SBATCH --partition=nocona
  #SBATCH --nodes=1
  #SBATCH --ntasks=1
  #SBATCH --array=1-500%50
  
  cd /lustre/scratch/mhoyosro/project1/SLIM/REAL_output || exit 1
  
  mkdir -p /lustre/scratch/mhoyosro/project1/SLIM/REAL_output/logs/count_logs
  
  . $HOME/conda/etc/profile.d/conda.sh
  conda activate biopython

  python count_TEs.py ${SLURM_ARRAY_TASK_ID}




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
	
	NE_DIR="/lustre/scratch/mhoyosro/project1/SLIM/REAL_output"
	TE_DIR="/lustre/scratch/mhoyosro/project1/SLIM/REAL_output/logs/final_counts"
	OUT_DIR="/lustre/scratch/mhoyosro/project1/SLIM/REAL_output/merged_tables"
	
	mkdir -p "$OUT_DIR"
	
	for nefile in "$NE_DIR"/REAL_rep*.txt
	do
	    rep=$(basename "$nefile" .txt | sed -E 's/^REAL_rep([0-9]+)$/\1/')
	    tefile="$TE_DIR/REAL_rep${rep}.TEcounts.tsv"
	    outfile="$OUT_DIR/REAL_rep${rep}.NETEmerged.tsv"
	
	    if [ ! -f "$tefile" ]; then
	        echo "Missing TEcounts file for replicate $rep"
	        continue
	    fi
	
	    awk 'BEGIN{FS=OFS="\t"}
	        NR==FNR {
	            if (FNR==1) {
	                te_header = ""
	                for (i=2; i<=NF; i++) {
	                    te_header = te_header OFS $i
	                }
	                next
	            }
	
	            te[$1] = ""
	            for (i=2; i<=NF; i++) {
	                te[$1] = te[$1] OFS $i
	            }
	            next
	        }
	
	        FNR==1 {
	            print $0 te_header
	            next
	        }
	
	        {
	            if ($1 in te) {
	                print $0 te[$1]
	            }
	        }
	    ' "$tefile" "$nefile" > "$outfile"
	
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
	
	files = sorted(glob.glob("REAL_rep*.NETEmerged.tsv"))
	populations = ["p1", "p2", "p3", "p4"]
	
	print(f"Files found: {len(files)}")
	
	if len(files) == 0:
	    raise FileNotFoundError("No se encontraron archivos REAL_rep*.NETEmerged.tsv")
	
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
	
	global_xmax = 0
	global_census_max = 0
	global_nen_max = 0
	global_te_total_max = 0
	global_te_fixed_max = 0
	
	for f in files:
	    df = pd.read_csv(f, sep="\t")
	    global_xmax = max(global_xmax, df["Generation"].max())
	
	    for pop in populations:
	        cols = [
	            f"Census_{pop}",
	            f"NeN_{pop}",
	            f"DNA_{pop}_Total",
	            f"RNA_{pop}_Total",
	            f"DNA_{pop}_fixed",
	            f"DNA_{pop}_fixed_active",
	            f"DNA_{pop}_fixed_disabled",
	            f"RNA_{pop}_fixed",
	            f"RNA_{pop}_fixed_active",
	            f"RNA_{pop}_fixed_disabled",
	        ]
	
	        for col in cols:
	            if col not in df.columns:
	                print(f"Warning: missing column {col} in {f}")
	                continue
	
	            vals = pd.to_numeric(df[col], errors="coerce").replace(0, np.nan)
	
	            if vals.notna().any():
	                max_val = vals.max()
	
	                if col.startswith("Census"):
	                    global_census_max = max(global_census_max, max_val)
	                elif col.startswith("NeN"):
	                    global_nen_max = max(global_nen_max, max_val)
	                elif "Total" in col:
	                    global_te_total_max = max(global_te_total_max, max_val)
	                elif "fixed" in col:
	                    global_te_fixed_max = max(global_te_fixed_max, max_val)
	
	CENSUS_YMAX = global_census_max * 1.05
	NEN_YMAX = global_nen_max * 1.05
	TE_TOTAL_YMAX = global_te_total_max * 1.05
	TE_FIXED_YMAX = global_te_fixed_max * 1.05
	
	for pop in populations:
	
	    census_col = f"Census_{pop}"
	    nen_col = f"NeN_{pop}"
	
	    dna_total_col = f"DNA_{pop}_Total"
	    rna_total_col = f"RNA_{pop}_Total"
	
	    dna_fixed_col = f"DNA_{pop}_fixed"
	    dna_fixed_active_col = f"DNA_{pop}_fixed_active"
	    dna_fixed_disabled_col = f"DNA_{pop}_fixed_disabled"
	
	    rna_fixed_col = f"RNA_{pop}_fixed"
	    rna_fixed_active_col = f"RNA_{pop}_fixed_active"
	    rna_fixed_disabled_col = f"RNA_{pop}_fixed_disabled"
	
	    fig, (ax0, ax1, ax2, ax3) = plt.subplots(
	        4, 1,
	        figsize=(10, 13),
	        sharex=True,
	        constrained_layout=True
	    )
	
	    fig.patch.set_alpha(0)
	
	    all_census = []
	    all_nen = []
	    all_dna_total = []
	    all_rna_total = []
	
	    all_dna_fixed = []
	    all_dna_fixed_active = []
	    all_dna_fixed_disabled = []
	
	    all_rna_fixed = []
	    all_rna_fixed_active = []
	    all_rna_fixed_disabled = []
	
	    for f in files:
	        df = pd.read_csv(f, sep="\t")
	
	        df["Generation"] = pd.to_numeric(df["Generation"], errors="coerce")
	        df = df.dropna(subset=["Generation"])
	        df["Generation"] = df["Generation"].astype(int)
	        df = df.set_index("Generation")
	
	        generation = df.index
	
	        census_vals = pd.to_numeric(df[census_col], errors="coerce").replace(0, np.nan)
	        nen_vals = pd.to_numeric(df[nen_col], errors="coerce").replace(0, np.nan)
	
	        dna_total_vals = pd.to_numeric(df[dna_total_col], errors="coerce").replace(0, np.nan)
	        rna_total_vals = pd.to_numeric(df[rna_total_col], errors="coerce").replace(0, np.nan)
	
	        dna_fixed_vals = pd.to_numeric(df[dna_fixed_col], errors="coerce").replace(0, np.nan)
	        dna_fixed_active_vals = pd.to_numeric(df[dna_fixed_active_col], errors="coerce").replace(0, np.nan)
	        dna_fixed_disabled_vals = pd.to_numeric(df[dna_fixed_disabled_col], errors="coerce").replace(0, np.nan)
	
	        rna_fixed_vals = pd.to_numeric(df[rna_fixed_col], errors="coerce").replace(0, np.nan)
	        rna_fixed_active_vals = pd.to_numeric(df[rna_fixed_active_col], errors="coerce").replace(0, np.nan)
	        rna_fixed_disabled_vals = pd.to_numeric(df[rna_fixed_disabled_col], errors="coerce").replace(0, np.nan)
	
	        ax0.plot(generation, census_vals, color="0.65", alpha=0.25, linewidth=0.6)
	        ax1.plot(generation, nen_vals, color="0.6", alpha=0.25, linewidth=0.6)
	
	        ax2.plot(generation, dna_total_vals, color="pink", alpha=0.20, linewidth=0.6)
	        ax2.plot(generation, rna_total_vals, color="skyblue", alpha=0.20, linewidth=0.6)
	
	        ax3.plot(generation, dna_fixed_vals, color="lightcoral", alpha=0.15, linewidth=0.5)
	        ax3.plot(generation, dna_fixed_active_vals, color="red", alpha=0.15, linewidth=0.5)
	        ax3.plot(generation, dna_fixed_disabled_vals, color="darkred", alpha=0.15, linewidth=0.5)
	
	        ax3.plot(generation, rna_fixed_vals, color="lightskyblue", alpha=0.15, linewidth=0.5)
	        ax3.plot(generation, rna_fixed_active_vals, color="blue", alpha=0.15, linewidth=0.5)
	        ax3.plot(generation, rna_fixed_disabled_vals, color="navy", alpha=0.15, linewidth=0.5)
	
	        all_census.append(census_vals)
	        all_nen.append(nen_vals)
	
	        all_dna_total.append(dna_total_vals)
	        all_rna_total.append(rna_total_vals)
	
	        all_dna_fixed.append(dna_fixed_vals)
	        all_dna_fixed_active.append(dna_fixed_active_vals)
	        all_dna_fixed_disabled.append(dna_fixed_disabled_vals)
	
	        all_rna_fixed.append(rna_fixed_vals)
	        all_rna_fixed_active.append(rna_fixed_active_vals)
	        all_rna_fixed_disabled.append(rna_fixed_disabled_vals)
	
	    all_census = pd.concat(all_census, axis=1)
	    all_nen = pd.concat(all_nen, axis=1)
	
	    all_dna_total = pd.concat(all_dna_total, axis=1)
	    all_rna_total = pd.concat(all_rna_total, axis=1)
	
	    all_dna_fixed = pd.concat(all_dna_fixed, axis=1)
	    all_dna_fixed_active = pd.concat(all_dna_fixed_active, axis=1)
	    all_dna_fixed_disabled = pd.concat(all_dna_fixed_disabled, axis=1)
	
	    all_rna_fixed = pd.concat(all_rna_fixed, axis=1)
	    all_rna_fixed_active = pd.concat(all_rna_fixed_active, axis=1)
	    all_rna_fixed_disabled = pd.concat(all_rna_fixed_disabled, axis=1)
	
	    mean_census = all_census.mean(axis=1, skipna=True).sort_index()
	    mean_nen = all_nen.mean(axis=1, skipna=True).sort_index()
	
	    mean_dna_total = all_dna_total.mean(axis=1, skipna=True).sort_index()
	    mean_rna_total = all_rna_total.mean(axis=1, skipna=True).sort_index()
	
	    mean_dna_fixed = all_dna_fixed.mean(axis=1, skipna=True).sort_index()
	    mean_dna_fixed_active = all_dna_fixed_active.mean(axis=1, skipna=True).sort_index()
	    mean_dna_fixed_disabled = all_dna_fixed_disabled.mean(axis=1, skipna=True).sort_index()
	
	    mean_rna_fixed = all_rna_fixed.mean(axis=1, skipna=True).sort_index()
	    mean_rna_fixed_active = all_rna_fixed_active.mean(axis=1, skipna=True).sort_index()
	    mean_rna_fixed_disabled = all_rna_fixed_disabled.mean(axis=1, skipna=True).sort_index()
	
	    ax0.plot(mean_census.index, mean_census, color="black", linewidth=2)
	    ax1.plot(mean_nen.index, mean_nen, color="black", linewidth=2)
	
	    ax2.plot(mean_dna_total.index, mean_dna_total, color="red", linewidth=2)
	    ax2.plot(mean_rna_total.index, mean_rna_total, color="blue", linewidth=2)
	
	    ax3.plot(mean_dna_fixed.index, mean_dna_fixed, color="red", linewidth=2, linestyle="-")
	    ax3.plot(mean_dna_fixed_active.index, mean_dna_fixed_active, color="red", linewidth=2, linestyle="--")
	    ax3.plot(mean_dna_fixed_disabled.index, mean_dna_fixed_disabled, color="red", linewidth=2, linestyle=":")
	
	    ax3.plot(mean_rna_fixed.index, mean_rna_fixed, color="blue", linewidth=2, linestyle="-")
	    ax3.plot(mean_rna_fixed_active.index, mean_rna_fixed_active, color="blue", linewidth=2, linestyle="--")
	    ax3.plot(mean_rna_fixed_disabled.index, mean_rna_fixed_disabled, color="blue", linewidth=2, linestyle=":")
	
	    ax0.set_ylabel("Census")
	    ax1.set_ylabel(r"$N_{eN}$")
	    ax2.set_ylabel("TE counts")
	    ax3.set_ylabel("Fixed TEs")
	    ax3.set_xlabel("Generations")
	
	    ax0.set_title(f"{pop}: Census, neutral Ne, total TEs, and fixed TE status")
	
	    ax0.set_ylim(0, CENSUS_YMAX)
	    ax1.set_ylim(0, NEN_YMAX)
	    ax2.set_ylim(0, TE_TOTAL_YMAX)
	    ax3.set_ylim(0, TE_FIXED_YMAX)
	
	    ax0.set_xlim(global_xmax, 0)
	    ax1.set_xlim(global_xmax, 0)
	    ax2.set_xlim(global_xmax, 0)
	    ax3.set_xlim(global_xmax, 0)
	
	    for ax in (ax0, ax1, ax2, ax3):
	        ax.spines["top"].set_visible(False)
	        ax.spines["right"].set_visible(False)
	        ax.set_facecolor("none")
	        ax.grid(axis="y", color="0.9", linewidth=0.7)
	
	    ax0.tick_params(axis="x", labelbottom=False)
	    ax1.tick_params(axis="x", labelbottom=False)
	    ax2.tick_params(axis="x", labelbottom=False)
	
	    ax0.legend(
	        handles=[Line2D([0], [0], color="black", lw=2, label="Mean census")],
	        frameon=False,
	        loc="upper left",
	        bbox_to_anchor=(1.01, 1.0)
	    )
	
	    ax1.legend(
	        handles=[Line2D([0], [0], color="black", lw=2, label=r"Mean $N_{eN}$")],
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
	            Line2D([0], [0], color="red", lw=2, linestyle="-", label="DNA fixed total"),
	            Line2D([0], [0], color="red", lw=2, linestyle="--", label="DNA fixed active"),
	            Line2D([0], [0], color="red", lw=2, linestyle=":", label="DNA fixed disabled"),
	            Line2D([0], [0], color="blue", lw=2, linestyle="-", label="RNA fixed total"),
	            Line2D([0], [0], color="blue", lw=2, linestyle="--", label="RNA fixed active"),
	            Line2D([0], [0], color="blue", lw=2, linestyle=":", label="RNA fixed disabled"),
	        ],
	        frameon=False,
	        loc="upper left",
	        bbox_to_anchor=(1.01, 1.0)
	    )
	
	    base = f"{pop}_Census_NeN_TEtotal_TEfixed_status_panels"
	
	    plt.savefig(f"{base}.png", bbox_inches="tight", transparent=True)
	    plt.savefig(f"{base}.svg", bbox_inches="tight", transparent=True)
	    plt.savefig(f"{base}.pdf", bbox_inches="tight", transparent=True)
	
	    plt.close()
	
	    print(f"Saved plots for {pop}")
	
	print("Done.")




8) ahora vamos a dibujar
----------------------------------------------------------------------

Aca depende de como esten organizadas tus carpetas pero lo importante es juntar las dos tablas que salen de cada replica:

.. code-block:: bash

  . $HOME/conda/etc/profile.d/conda.sh
  conda activate biopython
  iphyton

.. code-block:: python

	import pandas as pd
	import matplotlib.pyplot as plt
	import glob
	import numpy as np
	from matplotlib.lines import Line2D
	
	files = sorted(glob.glob("REAL_rep*.txt"))
	populations = ["p1", "p2", "p3", "p4"]
	
	print(f"Files found: {len(files)}")
	
	if len(files) == 0:
	    raise FileNotFoundError("No se encontraron archivos REAL_rep*.txt")
	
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
	global_gratio_max = 0
	
	for f in files:
	    df = pd.read_csv(f, sep="\t")
	
	    df["Generation"] = pd.to_numeric(df["Generation"], errors="coerce")
	    df = df.dropna(subset=["Generation"])
	
	    global_xmax = max(global_xmax, df["Generation"].max())
	
	    for pop in populations:
	        col = f"G_ratio_{pop}"
	
	        if col not in df.columns:
	            print(f"Warning: missing column {col} in {f}")
	            continue
	
	        vals = pd.to_numeric(df[col], errors="coerce").replace(0, np.nan)
	
	        if vals.notna().any():
	            global_gratio_max = max(global_gratio_max, vals.max())
	
	G_RATIO_YMAX = global_gratio_max * 1.05
	
	# -----------------------------
	# Plot one independent graph per population
	# -----------------------------
	for pop in populations:
	
	    ratio_col = f"G_ratio_{pop}"
	
	    fig, ax = plt.subplots(
	        figsize=(9, 4.5),
	        constrained_layout=True
	    )
	
	    fig.patch.set_alpha(0)
	
	    all_ratios = []
	
	    for f in files:
	        df = pd.read_csv(f, sep="\t")
	
	        df["Generation"] = pd.to_numeric(df["Generation"], errors="coerce")
	        df = df.dropna(subset=["Generation"])
	        df["Generation"] = df["Generation"].astype(int)
	        df = df.set_index("Generation")
	
	        if ratio_col not in df.columns:
	            continue
	
	        ratio_vals = pd.to_numeric(df[ratio_col], errors="coerce").replace(0, np.nan)
	
	        generation = df.index
	
	        # Replicate lines
	        ax.plot(
	            generation,
	            ratio_vals,
	            color="0.65",
	            alpha=0.25,
	            linewidth=0.6
	        )
	
	        all_ratios.append(ratio_vals)
	
	    # Mean line
	    all_ratios = pd.concat(all_ratios, axis=1)
	    mean_ratio = all_ratios.mean(axis=1, skipna=True).sort_index()
	
	    ax.plot(
	        mean_ratio.index,
	        mean_ratio,
	        color="black",
	        linewidth=2
	    )
	
	    # Labels
	    ax.set_ylabel(r"$H_{TE} / H_{neutral}$")
	    ax.set_xlabel("Generations")
	    ax.set_title(f"{pop}: TE-to-neutral heterozygosity ratio")
	
	    # Same y-axis across all populations
	    ax.set_ylim(0, G_RATIO_YMAX)
	
	    # Right-to-left, ending at 0
	    ax.set_xlim(global_xmax, 0)
	
	    # Aesthetics
	    ax.spines["top"].set_visible(False)
	    ax.spines["right"].set_visible(False)
	    ax.set_facecolor("none")
	    ax.grid(axis="y", color="0.9", linewidth=0.7)
	
	    ax.legend(
	        handles=[
	            Line2D([0], [0], color="0.65", lw=1, alpha=0.5, label="Replicates"),
	            Line2D([0], [0], color="black", lw=2, label="Mean")
	        ],
	        frameon=False,
	        loc="upper left",
	        bbox_to_anchor=(1.01, 1.0)
	    )
	
	    base = f"{pop}_G_ratio_HetTE_HetNeutral"
	
	    plt.savefig(f"{base}.png", bbox_inches="tight", transparent=True)
	    plt.savefig(f"{base}.svg", bbox_inches="tight", transparent=True)
	    plt.savefig(f"{base}.pdf", bbox_inches="tight", transparent=True)
	
	    plt.close()
	
	    print(f"Saved plot for {pop}")
	
	print("Done.")







9) Hacer una tabla con valores shanon de los TEs fijos y desactivados
----------------------------------------------------------------------

A) Crear el código python
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. code-block:: bash

	nano make_disabledTE_shannon_tables.py

.. code-block:: python

	import sys
	import numpy as np
	import pandas as pd
	from pathlib import Path
	
	INPUT_DIR = Path("/lustre/scratch/mhoyosro/project1/SLIM/REAL_output/merged_tables")
	OUTPUT_DIR = Path("/lustre/scratch/mhoyosro/project1/SLIM/REAL_output/shannon_tables")
	OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
	
	task_id = int(sys.argv[1])
	
	files = sorted(INPUT_DIR.glob("REAL_rep*.NETEmerged.tsv"))
	
	if task_id < 1 or task_id > len(files):
	    raise ValueError(f"Task ID {task_id} is outside range 1-{len(files)}")
	
	file = files[task_id - 1]
	
	def shannon_two_categories(dna, rna):
	    total = dna + rna
	
	    if total <= 0:
	        return 0.0
	
	    h = 0.0
	
	    for x in (dna, rna):
	        if x > 0:
	            p = x / total
	            h -= p * np.log(p)
	
	    return h
	
	df = pd.read_csv(file, sep="\t")
	
	out = pd.DataFrame()
	out["Generation"] = df["Generation"]
	
	for pop in ["p1", "p2", "p3", "p4"]:
	    out[f"NeN_{pop}"] = pd.to_numeric(df[f"NeN_{pop}"], errors="coerce").fillna(0)
	
	for pop in ["p1", "p2", "p3", "p4"]:
	    dna_col = f"DNA_{pop}_fixed_disabled"
	    rna_col = f"RNA_{pop}_fixed_disabled"
	
	    dna = pd.to_numeric(df[dna_col], errors="coerce").fillna(0)
	    rna = pd.to_numeric(df[rna_col], errors="coerce").fillna(0)
	
	    out[dna_col] = dna
	    out[rna_col] = rna
	
	    shannon_col = f"SHANNON_{pop}"
	    ratio_col = f"NeN_{pop}_over_SHANNON_{pop}"
	
	    out[shannon_col] = [
	        shannon_two_categories(d, r)
	        for d, r in zip(dna, rna)
	    ]
	
	    out[ratio_col] = np.where(
	        out[shannon_col] > 0,
	        out[f"NeN_{pop}"] / out[shannon_col],
	        0.0
	    )
	
	rep = file.stem.replace(".NETEmerged", "")
	outfile = OUTPUT_DIR / f"{rep}.disabledTE_Shannon.tsv"
	
	out.to_csv(outfile, sep="\t", index=False)
	
	print(f"Input: {file}")
	print(f"Output: {outfile}")



A) Correrolo
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. code-block:: bash

	nano make_disabledTE_shannon_array.sh

.. code-block:: bash

	#!/bin/bash
	#SBATCH --job-name=TEsh
	#SBATCH --output=/lustre/scratch/mhoyosro/project1/SLIM/REAL_output/logs/shannon_logs/%x_%A_%a.out
	#SBATCH --error=/lustre/scratch/mhoyosro/project1/SLIM/REAL_output/logs/shannon_logs/%x_%A_%a.err
	#SBATCH --partition=nocona
	#SBATCH --nodes=1
	#SBATCH --ntasks=1
	#SBATCH --array=1-500%50
	
	cd /lustre/scratch/mhoyosro/project1/SLIM/REAL_output || exit 1
	
	mkdir -p /lustre/scratch/mhoyosro/project1/SLIM/REAL_output/logs/shannon_logs
	mkdir -p /lustre/scratch/mhoyosro/project1/SLIM/REAL_output/shannon_tables
	
	. $HOME/conda/etc/profile.d/conda.sh
	conda activate biopython
	
	python make_disabledTE_shannon_one.py ${SLURM_ARRAY_TASK_ID}






10) aDIBUJAR OTRA VEZ
----------------------------------------------------------------------

.. code-block:: bash

  . $HOME/conda/etc/profile.d/conda.sh
  conda activate biopython
  iphyton

.. code-block:: python

	import pandas as pd
	import matplotlib.pyplot as plt
	import glob
	import numpy as np
	from matplotlib.lines import Line2D
	
	files = sorted(glob.glob("REAL_rep*.disabledTE_Shannon.tsv"))
	populations = ["p1", "p2", "p3", "p4"]
	
	print(f"Files found: {len(files)}")
	
	if len(files) == 0:
	    raise FileNotFoundError("No se encontraron archivos REAL_rep*.disabledTE_Shannon.tsv")
	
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
	global_ratio_max = 0
	
	for f in files:
	    df = pd.read_csv(f, sep="\t")
	    df.columns = df.columns.str.strip()
	
	    df["Generation"] = pd.to_numeric(df["Generation"], errors="coerce")
	    df = df.dropna(subset=["Generation"])
	
	    global_xmax = max(global_xmax, df["Generation"].max())
	
	    for pop in populations:
	        col = f"NeN_{pop}_over_SHANNON_{pop}"
	
	        if col not in df.columns:
	            print(f"Warning: missing column {col} in {f}")
	            continue
	
	        vals = pd.to_numeric(df[col], errors="coerce").replace(0, np.nan)
	
	        if vals.notna().any():
	            global_ratio_max = max(global_ratio_max, vals.max())
	
	RATIO_YMAX = global_ratio_max * 1.05
	
	# -----------------------------
	# Plot one graph per population
	# -----------------------------
	for pop in populations:
	
	    ratio_col = f"NeN_{pop}_over_SHANNON_{pop}"
	
	    fig, ax = plt.subplots(
	        figsize=(9, 4.5),
	        constrained_layout=True
	    )
	
	    fig.patch.set_alpha(0)
	
	    all_ratios = []
	
	    for f in files:
	        df = pd.read_csv(f, sep="\t")
	        df.columns = df.columns.str.strip()
	
	        df["Generation"] = pd.to_numeric(df["Generation"], errors="coerce")
	        df = df.dropna(subset=["Generation"])
	        df["Generation"] = df["Generation"].astype(int)
	        df = df.set_index("Generation")
	
	        if ratio_col not in df.columns:
	            continue
	
	        ratio_vals = pd.to_numeric(df[ratio_col], errors="coerce").replace(0, np.nan)
	
	        generation = df.index
	
	        ax.plot(
	            generation,
	            ratio_vals,
	            color="0.65",
	            alpha=0.25,
	            linewidth=0.6
	        )
	
	        all_ratios.append(ratio_vals)
	
	    if len(all_ratios) == 0:
	        print(f"No data for {pop}")
	        plt.close()
	        continue
	
	    all_ratios = pd.concat(all_ratios, axis=1)
	    mean_ratio = all_ratios.mean(axis=1, skipna=True).sort_index()
	
	    ax.plot(
	        mean_ratio.index,
	        mean_ratio,
	        color="black",
	        linewidth=2
	    )
	
	    ax.set_ylabel(r"$N_{eN}$ / Shannon")
	    ax.set_xlabel("Generations")
	    ax.set_title(f"{pop}: neutral Ne relative to disabled fixed TE Shannon diversity")
	
	    ax.set_ylim(0, RATIO_YMAX)
	    ax.set_xlim(global_xmax, 0)
	
	    ax.spines["top"].set_visible(False)
	    ax.spines["right"].set_visible(False)
	    ax.set_facecolor("none")
	    ax.grid(axis="y", color="0.9", linewidth=0.7)
	
	    ax.legend(
	        handles=[
	            Line2D([0], [0], color="0.65", lw=1, alpha=0.5, label="Replicates"),
	            Line2D([0], [0], color="black", lw=2, label="Mean")
	        ],
	        frameon=False,
	        loc="upper left",
	        bbox_to_anchor=(1.01, 1.0)
	    )
	
	    base = f"{pop}_NeN_over_disabledTE_Shannon"
	
	    plt.savefig(f"{base}.png", bbox_inches="tight", transparent=True)
	    plt.savefig(f"{base}.svg", bbox_inches="tight", transparent=True)
	    plt.savefig(f"{base}.pdf", bbox_inches="tight", transparent=True)
	
	    plt.close()
	
	    print(f"Saved plot for {pop}")
	
	print("Done.")
