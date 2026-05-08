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
	active_header_pattern = re.compile(r"Active (DNA|RNA)_TEs in population ([1-4]):")
	disabled_header_pattern = re.compile(r"Completely disabled (DNA|RNA) TEs in p([1-4]):")
	
	te_pattern = re.compile(
	    r"^\s*(DNA|RNA)_TE_p([1-4]) at .*frequency ([0-9]+\.[0-9]+)"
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
	
	rep = logfile.stem.split("_")[-1]
	outfile = OUTPUT_DIR / f"REAL_rep{rep}.TEcounts.tsv"
	
	current_gen = None
	counts = make_empty_counts()
	
	# Tracks whether current TE lines are active or disabled
	current_status = None   # "active" or "disabled"
	
	def write_row(out, generation, counts):
	    row = [generation]
	    for te_type in ["DNA", "RNA"]:
	        for pop in ["1", "2", "3", "4"]:
	            for metric in metrics:
	                row.append(counts[f"{te_type}_p{pop}_{metric}"])
	    out.write("\t".join(map(str, row)) + "\n")
	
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
	
	            current_status = None
	            continue
	
	        active_header = active_header_pattern.search(line)
	        if active_header:
	            current_status = "active"
	            continue
	
	        disabled_header = disabled_header_pattern.search(line)
	        if disabled_header:
	            current_status = "disabled"
	            continue
	
	        te_match = te_pattern.match(line)
	        if te_match and current_status is not None:
	            te_type = te_match.group(1)
	            pop = te_match.group(2)
	            freq = te_match.group(3)
	
	            prefix = f"{te_type}_p{pop}"
	
	            # Total includes active + disabled
	            counts[f"{prefix}_Total"] += 1
	
	            if freq == "1.000":
	                counts[f"{prefix}_fixed"] += 1
	
	                if current_status == "active":
	                    counts[f"{prefix}_fixed_active"] += 1
	
	                elif current_status == "disabled":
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
  #SBATCH --job-name=tbls2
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
  
  NE_DIR="/lustre/scratch/mhoyosro/project1/SLIM/SLIMdata"
  TE_DIR="/lustre/scratch/mhoyosro/project1/SLIM/SLIMdata/logs/final_counts"
  OUT_DIR="/lustre/scratch/mhoyosro/project1/SLIM/SLIMdata/merged_tables"
  
  mkdir -p "$OUT_DIR"
  
  for nefile in "$NE_DIR"/DEC_3_rep*.txt
  do
      rep=$(basename "$nefile" .txt | sed -E 's/^DEC_3_rep([0-9]+)$/\1/')
      tefile="$TE_DIR/DEC_3_rep${rep}.counts.tsv"
      outfile="$OUT_DIR/DEC_3_rep${rep}.merged.tsv"
  
      if [ ! -f "$tefile" ]; then
          echo "Missing counts file for replicate $rep"
          continue
      fi
  
      awk 'BEGIN{FS=OFS="\t"}
           NR==FNR{
               if (FNR==1) next
               te[$1]=$0
               next
           }
           FNR==1{
               print $0, "DNA_p1","DNA_p2","DNA_p3","DNA_p4","RNA_p1","RNA_p2","RNA_p3","RNA_p4"
               next
           }
           {
               if ($1 in te) {
                   split(te[$1], a, FS)
                   print $0, a[2],a[3],a[4],a[5],a[6],a[7],a[8],a[9]
               }
           }' "$tefile" "$nefile" > "$outfile"
  
      echo "Done: $outfile"
  done


7) ahora vamos a juntar datos de riqueza de TEs y de Ne por poblacion.
----------------------------------------------------------------------

Aca depende de como esten organizadas tus carpetas pero lo importante es juntar las dos tablas que salen de cada replica:

.. code-block:: bash

  nano merge2.sh

.. code-block:: bash
  
  #!/bin/bash
  #SBATCH --job-name=TEs
  #SBATCH --output=%x.%j.out
  #SBATCH --error=%x.%j.err
  #SBATCH --partition=nocona
  #SBATCH --nodes=1
  #SBATCH --ntasks=1
  
  NE_DIR="/lustre/scratch/mhoyosro/project1/SLIM/SLIMdata"
  TE_DIR="/lustre/scratch/mhoyosro/project1/SLIM/ABR_28_output/logs/final_counts
  OUT_DIR="/lustre/scratch/mhoyosro/project1/SLIM/SLIMdata/merged_tables"
  
  mkdir -p "$OUT_DIR"
  
  for nefile in "$NE_DIR"/DEC_3_rep*.txt
  do
      rep=$(basename "$nefile" .txt | sed -E 's/^DEC_3_rep([0-9]+)$/\1/')
      tefile="$TE_DIR/DEC_3_rep${rep}.TEcounts.tsv"
      outfile="$OUT_DIR/DEC_3_rep${rep}.NETEmerged.tsv"
  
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


