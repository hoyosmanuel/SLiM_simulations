1) Calcular la neutralidad
----------------------------
De todas las mutaciones que ocurrieron en la simulación de SLiM (guardadas en el .trees), 
hay qué saber qué proporción corresponde a los tipos que definimos como "neutrales" versus el total.

Guarda este código dentro de: ``cd /lustre/scratch/mhoyosro/project1/SLIM/tesis1_output``

.. code-block:: bash

    nano check_neutral_types_in_trees.py

.. code-block:: SLIM

  import tskit
  from collections import Counter
  
  # Cargar un árbol
  ts = tskit.load("trees/tesis1_rep1_sampled.trees")
  
  # Contar los mutation_type presentes
  counts = Counter()
  
  for mut in ts.mutations():
      for item in mut.metadata.get("mutation_list", []):
          counts[item["mutation_type"]] += 1
  
  print("Mutation types encontrados:\n")
  
  for mt in sorted(counts):
      print(f"m{mt}: {counts[mt]}")
  
  # En tesis1 y tesis2 las únicas mutaciones neutrales son:
  neutral_types = {1, 6}
  
  neutral_total = sum(counts[t] for t in neutral_types if t in counts)
  all_total = sum(counts.values())
  
  print("\nResumen")
  print("-------")
  print("Mutaciones neutrales:", neutral_total)
  print("Mutaciones totales:", all_total)
  print("Fracción neutral:", neutral_total / all_total)

Corre este código así:

.. code-block:: bash

  . $HOME/conda/etc/profile.d/conda.sh
  conda activate biopython
  python3 check_neutral_types_in_trees.py





2) Crear el VCF
----------------------------
Como MSMC2 no puede leer directamente .trees. Necesita un VCF con variantes neutrales.
Guarda este código dentro de: ``cd /lustre/scratch/mhoyosro/project1/SLIM/tesis1_output``

.. code-block:: bash

  nano trees_to_neutral_vcf.py

.. code-block:: bash

  from pathlib import Path
  import re
  import sys
  import tskit
  
  # Directorios de tesis1
  BASE_DIR = Path(
      "/lustre/scratch/mhoyosro/project1/SLIM/tesis1_output"
  )
  
  TREE_DIR = BASE_DIR / "trees"
  OUT_DIR = BASE_DIR / "msmc2_pipeline" / "neutral_vcf"
  OUT_DIR.mkdir(parents=True, exist_ok=True)
  
  # En tesis1 las únicas mutaciones neutrales son m1 y m6.
  NEUTRAL_TYPES = {1, 6}
  
  # Buscar y ordenar los archivos por número de réplica.
  tree_files = sorted(
      TREE_DIR.glob("tesis1_rep*_sampled.trees"),
      key=lambda p: int(re.search(r"rep(\d+)", p.name).group(1))
  )
  
  # El argumento corresponde al índice del SLURM array:
  # 1 selecciona la primera réplica, 2 la segunda, etc.
  if len(sys.argv) < 2:
      raise SystemExit(
          "Uso: python3 trees_to_neutral_vcf.py <array_index>"
      )
  
  idx = int(sys.argv[1]) - 1
  
  if idx < 0 or idx >= len(tree_files):
      raise SystemExit(
          f"Índice {idx + 1} fuera de rango. "
          f"Se encontraron {len(tree_files)} archivos .trees."
      )
  
  tree_file = tree_files[idx]
  rep = int(re.search(r"rep(\d+)", tree_file.name).group(1))
  
  out_vcf = OUT_DIR / f"tesis1_rep{rep}_neutral_AT.vcf"
  
  print(f"Cargando: {tree_file}", flush=True)
  
  ts = tskit.load(tree_file)
  
  # Copiar todas las tablas, pero borrar los sitios y mutaciones.
  # Después se reconstruirán únicamente con las mutaciones neutrales.
  tables = ts.dump_tables()
  tables.sites.clear()
  tables.mutations.clear()
  
  kept_sites = 0
  kept_mutations = 0
  dropped_sites = 0
  dropped_mutations = 0
  
  for site in ts.sites():
  
      neutral_muts = []
  
      # Revisar todas las mutaciones presentes en el sitio.
      for mut in site.mutations:
  
          is_neutral = False
  
          for item in mut.metadata.get("mutation_list", []):
              if item.get("mutation_type") in NEUTRAL_TYPES:
                  is_neutral = True
                  break
  
          if is_neutral:
              neutral_muts.append(mut)
          else:
              dropped_mutations += 1
  
      # Eliminar sitios que no contienen ninguna mutación neutral.
      if not neutral_muts:
          dropped_sites += 1
          continue
  
      # Crear nuevamente el sitio usando A como estado ancestral.
      new_site_id = tables.sites.add_row(
          position=site.position,
          ancestral_state="A",
          metadata=site.metadata
      )
  
      kept_sites += 1
      old_mut_to_new_mut = {}
  
      for mut in neutral_muts:
  
          # Conservar la relación padre-hija cuando la mutación parental
          # también haya sido retenida.
          if mut.parent == tskit.NULL:
              new_parent = tskit.NULL
          elif mut.parent in old_mut_to_new_mut:
              new_parent = old_mut_to_new_mut[mut.parent]
          else:
              new_parent = tskit.NULL
  
          # Usar T como estado derivado para producir SNPs A/T.
          new_mut_id = tables.mutations.add_row(
              site=new_site_id,
              node=mut.node,
              derived_state="T",
              parent=new_parent,
              metadata=mut.metadata,
              time=mut.time
          )
  
          old_mut_to_new_mut[mut.id] = new_mut_id
          kept_mutations += 1
  
  tables.sort()
  neutral_ts = tables.tree_sequence()
  
  print(f"Sitios originales: {ts.num_sites}", flush=True)
  print(f"Mutaciones originales: {ts.num_mutations}", flush=True)
  print(f"Sitios neutrales conservados: {kept_sites}", flush=True)
  print(f"Mutaciones neutrales conservadas: {kept_mutations}", flush=True)
  print(f"Sitios no neutrales eliminados: {dropped_sites}", flush=True)
  print(f"Mutaciones no neutrales eliminadas: {dropped_mutations}", flush=True)
  
  print(f"Escribiendo: {out_vcf}", flush=True)
  
  with open(out_vcf, "w") as f:
      neutral_ts.write_vcf(
          f,
          contig_id="chr1",
          allow_position_zero=True
      )
  
  print("Terminado.", flush=True)





3) Crear el lanzador
----------------------------
                
.. code-block:: bash

  nano run_neutral_vcf_AT.sh

.. code-block:: bash

  #!/bin/bash
  #SBATCH --job-name=vcf_tesis1
  #SBATCH --output=msmc2_pipeline/logs/%x_%A_%a.out
  #SBATCH --error=msmc2_pipeline/logs/%x_%A_%a.err
  #SBATCH --partition=nocona
  #SBATCH --nodes=1
  #SBATCH --ntasks=1
  #SBATCH --cpus-per-task=1
  #SBATCH --array=1-100%10
  
  cd /lustre/scratch/mhoyosro/project1/SLIM/tesis1_output || exit 1
  
  mkdir -p msmc2_pipeline/logs
  
  . "$HOME/conda/etc/profile.d/conda.sh"
  conda activate biopython
  
  python3 trees_to_neutral_vcf.py "${SLURM_ARRAY_TASK_ID}"

Y ahora lanzalo:

.. code-block:: bash
  
  sbatch run_neutral_vcf_AT.sh



4) Crear la mascara
-------------------

Una máscara le dice a MSMC2: "Estas posiciones del genoma son confiables. Puedes usarlas.
En datos reales, una máscara excluye:

| ·regiones sin cobertura,
| ·Ns del ensamblaje,
| ·regiones repetitivas imposibles de genotipar,
| ·regiones de mala calidad.

ejemplo:

| ``chr1   0        253422``
| ``chr1   340000   890000``
| ``chr1   950000   1200000``

Eso signifca del cromosoma 1 usar únicamente de 0 a 253422 luego de 340000 a 890000 y despues de 950000 a 1200000 que se ignore lo demás.

En la simulacion en cambio todo el cromosoma es valido.

.. code-block:: bash

    cd /lustre/scratch/mhoyosro/project1/SLIM/tesis1_output
    mkdir -p msmc2_pipeline/masks
    printf "chr1\t0\t50000000\n" > msmc2_pipeline/masks/chr1.mask.bed
    bgzip -f msmc2_pipeline/masks/chr1.mask.bed
    tabix -f -p bed msmc2_pipeline/masks/chr1.mask.bed.gz



5) crear las carpetas de trabajo para 2 haplotipos y 4 haplotipos
-----------------------------------------------------------------

.. code-block:: bash

    cd /lustre/scratch/mhoyosro/project1/SLIM/tesis1_output
    mkdir -p \
    msmc2_pipeline/individual_vcfs_p2_1ind \
    msmc2_pipeline/individual_vcfs_p3_1ind \
    msmc2_pipeline/individual_vcfs_p4_1ind \
    msmc2_pipeline/multihetsep_p2_1ind \
    msmc2_pipeline/multihetsep_p3_1ind \
    msmc2_pipeline/multihetsep_p4_1ind \
    msmc2_pipeline/msmc2_p2_1ind_2haps_p30x1_10x2 \
    msmc2_pipeline/msmc2_p3_1ind_2haps_p30x1_10x2 \
    msmc2_pipeline/msmc2_p4_1ind_2haps_p30x1_10x2 \
    msmc2_pipeline/individual_vcfs_p2_2inds \
    msmc2_pipeline/individual_vcfs_p3_2inds \
    msmc2_pipeline/individual_vcfs_p4_2inds \
    msmc2_pipeline/multihetsep_p2_2inds \
    msmc2_pipeline/multihetsep_p3_2inds \
    msmc2_pipeline/multihetsep_p4_2inds \
    msmc2_pipeline/msmc2_p2_2inds_4haps_p30x1_10x2 \
    msmc2_pipeline/msmc2_p3_2inds_4haps_p30x1_10x2 \
    msmc2_pipeline/msmc2_p4_2inds_4haps_p30x1_10x2 \
    msmc2_pipeline/logs \
    msmc2_pipeline/individual_vcfs_p2_1ind \
    msmc2_pipeline/individual_vcfs_p3_1ind \
    msmc2_pipeline/individual_vcfs_p4_1ind \
    msmc2_pipeline/individual_vcfs_p2_2inds \
    msmc2_pipeline/individual_vcfs_p3_2inds \
    msmc2_pipeline/individual_vcfs_p4_2inds \
    msmc2_pipeline/msmc2_p2_2inds_4haps_p1x2_16x1_1x2 \
    msmc2_pipeline/msmc2_p3_2inds_4haps_p1x2_16x1_1x2 \
    msmc2_pipeline/msmc2_p4_2inds_4haps_p1x2_16x1_1x2





6) Identificar las poblaciones 
-------------------------------

``1`` Este paso es muy importante porque debemos cargar el .trees; ``2`` identificar los individuos que tienen nodos de muestra; ``3`` determinar la población de cada individuo; ``4`` reproducir el orden con el que tskit.write_vcf() asigna los nombres tsk_0, tsk_1, etc.; ``5`` imprimir el primer y último tsk_* de cada población.

Así confirmamos que para dos individuos por población podemos usar:

| ``p2: tsk_0 y tsk_1``
| ``p3: tsk_260 y tsk_261``
| ``p4: tsk_618 y tsk_619``


.. code-block:: bash

    cd /lustre/scratch/mhoyosro/project1/SLIM/tesis2_output
    nano check_vcf_sample_populations.py

.. code-block:: bash

    import tskit
    from collections import defaultdict
    
    # Cargar una réplica
    ts = tskit.load("trees/tesis2_rep1_sampled.trees")
    
    sample_nodes = set(ts.samples())
    populations = defaultdict(list)
    
    # write_vcf() nombra los individuos como tsk_0, tsk_1, etc.
    vcf_number = 0
    
    for individual in ts.individuals():
    
        nodes = [n for n in individual.nodes if n in sample_nodes]
    
        if not nodes:
            continue
    
        pop_id = ts.node(nodes[0]).population
        pop_name = ts.population(pop_id).metadata.get("name", f"pop_{pop_id}")
    
        populations[pop_name].append(f"tsk_{vcf_number}")
        vcf_number += 1
    
    for pop_name, samples in populations.items():
        print(
            f"{pop_name}: {samples[0]} hasta {samples[-1]} "
            f"({len(samples)} individuos)"
        )

Anota los números que te salgan. En este caso salieron para tesis2:

| p2: tsk_0 hasta tsk_99 (100 individuos)
| p3: tsk_100 hasta tsk_599 (500 individuos)
| p4: tsk_600 hasta tsk_849 (250 individuos)
| 
y para tesis1:

| p2: tsk_0 hasta tsk_259 (260 individuos)
| p3: tsk_260 hasta tsk_617 (358 individuos)
| p4: tsk_618 hasta tsk_922 (305 individuos)








7) Crear los VCF individuales para 2 haplotipos y 4 haplotipos
--------------------------------------------------------------

tesis2: 2 individuos por población = 4 haplotipos
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. code-block:: bash

    nano make_individual_vcfs_2inds.sh

.. code-block:: bash

    #!/bin/bash
    #SBATCH --job-name=ind2_tesis2
    #SBATCH --output=msmc2_pipeline/logs/%x_%A_%a.out
    #SBATCH --error=msmc2_pipeline/logs/%x_%A_%a.err
    #SBATCH --partition=nocona
    #SBATCH --nodes=1
    #SBATCH --ntasks=1
    #SBATCH --cpus-per-task=1
    #SBATCH --array=1-100%10
    
    cd /lustre/scratch/mhoyosro/project1/SLIM/tesis2_output || exit 1
    
    . "$HOME/conda/etc/profile.d/conda.sh"
    conda activate alineador
    
    REP=${SLURM_ARRAY_TASK_ID}
    
    IN_VCF="msmc2_pipeline/neutral_vcf/tesis2_rep${REP}_neutral_AT.vcf"
    
    [ -s "$IN_VCF" ] || {
        echo "Falta el archivo: $IN_VCF"
        exit 1
    }
    
    # p2: primeros dos individuos
    for i in 0 1
    do
        S="tsk_${i}"
        OUT="msmc2_pipeline/individual_vcfs_p2_2inds/rep${REP}_p2_${S}.vcf.gz"
    
        bcftools view -s "$S" -Oz -o "$OUT" "$IN_VCF"
        tabix -f -p vcf "$OUT"
    done
    
    # p3: primeros dos individuos
    for i in 100 101
    do
        S="tsk_${i}"
        OUT="msmc2_pipeline/individual_vcfs_p3_2inds/rep${REP}_p3_${S}.vcf.gz"
    
        bcftools view -s "$S" -Oz -o "$OUT" "$IN_VCF"
        tabix -f -p vcf "$OUT"
    done
    
    # p4: primeros dos individuos
    for i in 600 601
    do
        S="tsk_${i}"
        OUT="msmc2_pipeline/individual_vcfs_p4_2inds/rep${REP}_p4_${S}.vcf.gz"
    
        bcftools view -s "$S" -Oz -o "$OUT" "$IN_VCF"
        tabix -f -p vcf "$OUT"
    done


tesis2: 1 individuo por población = 2 haplotipos
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. code-block:: bash

    nano make_individual_vcfs_1ind.sh

.. code-block:: bash

    #!/bin/bash
    #SBATCH --job-name=ind1_tesis2
    #SBATCH --output=msmc2_pipeline/logs/%x_%A_%a.out
    #SBATCH --error=msmc2_pipeline/logs/%x_%A_%a.err
    #SBATCH --partition=nocona
    #SBATCH --nodes=1
    #SBATCH --ntasks=1
    #SBATCH --cpus-per-task=1
    #SBATCH --array=1-100%10
    
    cd /lustre/scratch/mhoyosro/project1/SLIM/tesis2_output || exit 1
    
    . "$HOME/conda/etc/profile.d/conda.sh"
    conda activate alineador
    
    REP=${SLURM_ARRAY_TASK_ID}
    
    IN_VCF="msmc2_pipeline/neutral_vcf/tesis2_rep${REP}_neutral_AT.vcf"
    
    [ -s "$IN_VCF" ] || {
        echo "Falta el archivo: $IN_VCF"
        exit 1
    }
    
    # p2: primer individuo
    S="tsk_0"
    OUT="msmc2_pipeline/individual_vcfs_p2_1ind/rep${REP}_p2_${S}.vcf.gz"
    
    bcftools view -s "$S" -Oz -o "$OUT" "$IN_VCF"
    tabix -f -p vcf "$OUT"
    
    # p3: primer individuo
    S="tsk_100"
    OUT="msmc2_pipeline/individual_vcfs_p3_1ind/rep${REP}_p3_${S}.vcf.gz"
    
    bcftools view -s "$S" -Oz -o "$OUT" "$IN_VCF"
    tabix -f -p vcf "$OUT"
    
    # p4: primer individuo
    S="tsk_600"
    OUT="msmc2_pipeline/individual_vcfs_p4_1ind/rep${REP}_p4_${S}.vcf.gz"
    
    bcftools view -s "$S" -Oz -o "$OUT" "$IN_VCF"
    tabix -f -p vcf "$OUT"











tesis1: 2 individuos por población = 4 haplotipos
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. code-block:: bash

    nano make_individual_vcfs_2inds.sh

.. code-block:: bash

    #!/bin/bash
    #SBATCH --job-name=ind2_tesis1
    #SBATCH --output=msmc2_pipeline/logs/%x_%A_%a.out
    #SBATCH --error=msmc2_pipeline/logs/%x_%A_%a.err
    #SBATCH --partition=nocona
    #SBATCH --nodes=1
    #SBATCH --ntasks=1
    #SBATCH --cpus-per-task=1
    #SBATCH --array=1-100%10
    
    cd /lustre/scratch/mhoyosro/project1/SLIM/tesis1_output || exit 1
    
    . "$HOME/conda/etc/profile.d/conda.sh"
    conda activate alineador
    
    REP=${SLURM_ARRAY_TASK_ID}
    
    IN_VCF="msmc2_pipeline/neutral_vcf/tesis1_rep${REP}_neutral_AT.vcf"
    
    [ -s "$IN_VCF" ] || {
        echo "Falta el archivo: $IN_VCF"
        exit 1
    }
    
    # p2: primeros dos individuos
    for i in 0 1
    do
        S="tsk_${i}"
        OUT="msmc2_pipeline/individual_vcfs_p2_2inds/rep${REP}_p2_${S}.vcf.gz"
    
        bcftools view -s "$S" -Oz -o "$OUT" "$IN_VCF"
        tabix -f -p vcf "$OUT"
    done
    
    # p3: primeros dos individuos
    for i in 260 261
    do
        S="tsk_${i}"
        OUT="msmc2_pipeline/individual_vcfs_p3_2inds/rep${REP}_p3_${S}.vcf.gz"
    
        bcftools view -s "$S" -Oz -o "$OUT" "$IN_VCF"
        tabix -f -p vcf "$OUT"
    done
    
    # p4: primeros dos individuos
    for i in 618 619
    do
        S="tsk_${i}"
        OUT="msmc2_pipeline/individual_vcfs_p4_2inds/rep${REP}_p4_${S}.vcf.gz"
    
        bcftools view -s "$S" -Oz -o "$OUT" "$IN_VCF"
        tabix -f -p vcf "$OUT"
    done


tesis1: 1 individuo por población = 2 haplotipos
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. code-block:: bash

    nano make_individual_vcfs_1ind.sh

.. code-block:: bash

    #!/bin/bash
    #SBATCH --job-name=ind1_tesis1
    #SBATCH --output=msmc2_pipeline/logs/%x_%A_%a.out
    #SBATCH --error=msmc2_pipeline/logs/%x_%A_%a.err
    #SBATCH --partition=nocona
    #SBATCH --nodes=1
    #SBATCH --ntasks=1
    #SBATCH --cpus-per-task=1
    #SBATCH --array=1-100%10
    
    cd /lustre/scratch/mhoyosro/project1/SLIM/tesis1_output || exit 1
    
    . "$HOME/conda/etc/profile.d/conda.sh"
    conda activate alineador
    
    REP=${SLURM_ARRAY_TASK_ID}
    
    IN_VCF="msmc2_pipeline/neutral_vcf/tesis1_rep${REP}_neutral_AT.vcf"
    
    [ -s "$IN_VCF" ] || {
        echo "Falta el archivo: $IN_VCF"
        exit 1
    }
    
    # p2: primer individuo
    S="tsk_0"
    OUT="msmc2_pipeline/individual_vcfs_p2_1ind/rep${REP}_p2_${S}.vcf.gz"
    
    bcftools view -s "$S" -Oz -o "$OUT" "$IN_VCF"
    tabix -f -p vcf "$OUT"
    
    # p3: primer individuo
    S="tsk_260"
    OUT="msmc2_pipeline/individual_vcfs_p3_1ind/rep${REP}_p3_${S}.vcf.gz"
    
    bcftools view -s "$S" -Oz -o "$OUT" "$IN_VCF"
    tabix -f -p vcf "$OUT"
    
    # p4: primer individuo
    S="tsk_618"
    OUT="msmc2_pipeline/individual_vcfs_p4_1ind/rep${REP}_p4_${S}.vcf.gz"
    
    bcftools view -s "$S" -Oz -o "$OUT" "$IN_VCF"
    tabix -f -p vcf "$OUT"






8) Multihetsep
--------------------------------------------------------------

tesis1: 4 haplotipos
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. code-block:: bash

    cd /lustre/scratch/mhoyosro/project1/SLIM/tesis1_output
    nano make_multihetsep_2inds.sh

.. code-block:: bash

    #!/bin/bash
    #SBATCH --job-name=mh2_tesis1
    #SBATCH --output=msmc2_pipeline/logs/%x_%A_%a.out
    #SBATCH --error=msmc2_pipeline/logs/%x_%A_%a.err
    #SBATCH --partition=nocona
    #SBATCH --nodes=1
    #SBATCH --ntasks=1
    #SBATCH --cpus-per-task=1
    #SBATCH --array=1-100%10
    
    cd /lustre/scratch/mhoyosro/project1/SLIM/tesis1_output || exit 1
    
    . "$HOME/conda/etc/profile.d/conda.sh"
    conda activate alineador
    
    REP=${SLURM_ARRAY_TASK_ID}
    
    MASK="msmc2_pipeline/masks/chr1.mask.bed.gz"
    TOOL="/lustre/scratch/mhoyosro/project1/SLIM/msmc-tools-master/generate_multihetsep.py"
    
    [ -s "$MASK" ] || exit 1
    [ -f "$TOOL" ] || exit 1
    
    python "$TOOL" \
        --mask "$MASK" --mask "$MASK" \
        msmc2_pipeline/individual_vcfs_p2_2inds/rep${REP}_p2_tsk_0.vcf.gz \
        msmc2_pipeline/individual_vcfs_p2_2inds/rep${REP}_p2_tsk_1.vcf.gz \
        > msmc2_pipeline/multihetsep_p2_2inds/rep${REP}_p2_2inds_AT.multihetsep.txt
    
    python "$TOOL" \
        --mask "$MASK" --mask "$MASK" \
        msmc2_pipeline/individual_vcfs_p3_2inds/rep${REP}_p3_tsk_260.vcf.gz \
        msmc2_pipeline/individual_vcfs_p3_2inds/rep${REP}_p3_tsk_261.vcf.gz \
        > msmc2_pipeline/multihetsep_p3_2inds/rep${REP}_p3_2inds_AT.multihetsep.txt
    
    python "$TOOL" \
        --mask "$MASK" --mask "$MASK" \
        msmc2_pipeline/individual_vcfs_p4_2inds/rep${REP}_p4_tsk_618.vcf.gz \
        msmc2_pipeline/individual_vcfs_p4_2inds/rep${REP}_p4_tsk_619.vcf.gz \
        > msmc2_pipeline/multihetsep_p4_2inds/rep${REP}_p4_2inds_AT.multihetsep.txt

.. code-block:: bash

    sbatch make_multihetsep_2inds.sh

tesis1: 2 haplotipos
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. code-block:: bash

    nano make_multihetsep_1ind.sh

.. code-block:: bash

    #!/bin/bash
    #SBATCH --job-name=mh1_tesis1
    #SBATCH --output=msmc2_pipeline/logs/%x_%A_%a.out
    #SBATCH --error=msmc2_pipeline/logs/%x_%A_%a.err
    #SBATCH --partition=nocona
    #SBATCH --nodes=1
    #SBATCH --ntasks=1
    #SBATCH --cpus-per-task=1
    #SBATCH --array=1-100%10
    
    cd /lustre/scratch/mhoyosro/project1/SLIM/tesis1_output || exit 1
    
    . "$HOME/conda/etc/profile.d/conda.sh"
    conda activate alineador
    
    REP=${SLURM_ARRAY_TASK_ID}
    
    MASK="msmc2_pipeline/masks/chr1.mask.bed.gz"
    TOOL="/lustre/scratch/mhoyosro/project1/SLIM/msmc-tools-master/generate_multihetsep.py"
    
    [ -s "$MASK" ] || exit 1
    [ -f "$TOOL" ] || exit 1
    
    python "$TOOL" \
        --mask "$MASK" \
        msmc2_pipeline/individual_vcfs_p2_1ind/rep${REP}_p2_tsk_0.vcf.gz \
        > msmc2_pipeline/multihetsep_p2_1ind/rep${REP}_p2_1ind_AT.multihetsep.txt
    
    python "$TOOL" \
        --mask "$MASK" \
        msmc2_pipeline/individual_vcfs_p3_1ind/rep${REP}_p3_tsk_260.vcf.gz \
        > msmc2_pipeline/multihetsep_p3_1ind/rep${REP}_p3_1ind_AT.multihetsep.txt
    
    python "$TOOL" \
        --mask "$MASK" \
        msmc2_pipeline/individual_vcfs_p4_1ind/rep${REP}_p4_tsk_618.vcf.gz \
        > msmc2_pipeline/multihetsep_p4_1ind/rep${REP}_p4_1ind_AT.multihetsep.txt

.. code-block:: bash

    make_multihetsep_1ind.sh

tesis2: 4 haplotipos
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. code-block:: bash

    cd /lustre/scratch/mhoyosro/project1/SLIM/tesis2_output
    nano make_multihetsep_2inds.sh

.. code-block:: bash

    #!/bin/bash
    #SBATCH --job-name=mh2_tesis2
    #SBATCH --output=msmc2_pipeline/logs/%x_%A_%a.out
    #SBATCH --error=msmc2_pipeline/logs/%x_%A_%a.err
    #SBATCH --partition=nocona
    #SBATCH --nodes=1
    #SBATCH --ntasks=1
    #SBATCH --cpus-per-task=1
    #SBATCH --array=1-100%10
    
    cd /lustre/scratch/mhoyosro/project1/SLIM/tesis2_output || exit 1
    
    . "$HOME/conda/etc/profile.d/conda.sh"
    conda activate alineador
    
    REP=${SLURM_ARRAY_TASK_ID}
    
    MASK="msmc2_pipeline/masks/chr1.mask.bed.gz"
    TOOL="/lustre/scratch/mhoyosro/project1/SLIM/msmc-tools-master/generate_multihetsep.py"
    
    [ -s "$MASK" ] || exit 1
    [ -f "$TOOL" ] || exit 1
    
    python "$TOOL" \
        --mask "$MASK" --mask "$MASK" \
        msmc2_pipeline/individual_vcfs_p2_2inds/rep${REP}_p2_tsk_0.vcf.gz \
        msmc2_pipeline/individual_vcfs_p2_2inds/rep${REP}_p2_tsk_1.vcf.gz \
        > msmc2_pipeline/multihetsep_p2_2inds/rep${REP}_p2_2inds_AT.multihetsep.txt
    
    python "$TOOL" \
        --mask "$MASK" --mask "$MASK" \
        msmc2_pipeline/individual_vcfs_p3_2inds/rep${REP}_p3_tsk_100.vcf.gz \
        msmc2_pipeline/individual_vcfs_p3_2inds/rep${REP}_p3_tsk_101.vcf.gz \
        > msmc2_pipeline/multihetsep_p3_2inds/rep${REP}_p3_2inds_AT.multihetsep.txt
    
    python "$TOOL" \
        --mask "$MASK" --mask "$MASK" \
        msmc2_pipeline/individual_vcfs_p4_2inds/rep${REP}_p4_tsk_600.vcf.gz \
        msmc2_pipeline/individual_vcfs_p4_2inds/rep${REP}_p4_tsk_601.vcf.gz \
        > msmc2_pipeline/multihetsep_p4_2inds/rep${REP}_p4_2inds_AT.multihetsep.txt


tesis2: 2 haplotipos
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. code-block:: bash

    nano make_multihetsep_1ind.sh

.. code-block:: bash

    #!/bin/bash
    #SBATCH --job-name=mh1_tesis2
    #SBATCH --output=msmc2_pipeline/logs/%x_%A_%a.out
    #SBATCH --error=msmc2_pipeline/logs/%x_%A_%a.err
    #SBATCH --partition=nocona
    #SBATCH --nodes=1
    #SBATCH --ntasks=1
    #SBATCH --cpus-per-task=1
    #SBATCH --array=1-100%10
    
    cd /lustre/scratch/mhoyosro/project1/SLIM/tesis2_output || exit 1
    
    . "$HOME/conda/etc/profile.d/conda.sh"
    conda activate alineador
    
    REP=${SLURM_ARRAY_TASK_ID}
    
    MASK="msmc2_pipeline/masks/chr1.mask.bed.gz"
    TOOL="/lustre/scratch/mhoyosro/project1/SLIM/msmc-tools-master/generate_multihetsep.py"
    
    [ -s "$MASK" ] || exit 1
    [ -f "$TOOL" ] || exit 1
    
    python "$TOOL" \
        --mask "$MASK" \
        msmc2_pipeline/individual_vcfs_p2_1ind/rep${REP}_p2_tsk_0.vcf.gz \
        > msmc2_pipeline/multihetsep_p2_1ind/rep${REP}_p2_1ind_AT.multihetsep.txt
    
    python "$TOOL" \
        --mask "$MASK" \
        msmc2_pipeline/individual_vcfs_p3_1ind/rep${REP}_p3_tsk_100.vcf.gz \
        > msmc2_pipeline/multihetsep_p3_1ind/rep${REP}_p3_1ind_AT.multihetsep.txt
    
    python "$TOOL" \
        --mask "$MASK" \
        msmc2_pipeline/individual_vcfs_p4_1ind/rep${REP}_p4_tsk_600.vcf.gz \
        > msmc2_pipeline/multihetsep_p4_1ind/rep${REP}_p4_1ind_AT.multihetsep.txt





9) MSMC2
--------------------------------------------------------------
tesis1: 2 haplotipos
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. code-block:: bash

    cd /lustre/scratch/mhoyosro/project1/SLIM/tesis1_output
    nano run_msmc2_tesis1_4haps_pattern_A.sh

.. code-block:: bash

    #!/bin/bash
    #SBATCH --job-name=msmcA4_t1
    #SBATCH --output=msmc2_pipeline/logs/%x_%A_%a.out
    #SBATCH --error=msmc2_pipeline/logs/%x_%A_%a.err
    #SBATCH --partition=nocona
    #SBATCH --nodes=1
    #SBATCH --ntasks=1
    #SBATCH --cpus-per-task=4
    #SBATCH --array=1-100%50
    #SBATCH --time=12:00:00
    
    cd /lustre/scratch/mhoyosro/project1/SLIM/tesis1_output || exit 1
    
    MSMC2="/lustre/work/mhoyosro/software/msmc2-2.1.4/build/release/msmc2"
    
    REP=${SLURM_ARRAY_TASK_ID}
    PATTERN="1*2+16*1+1*2"
    
    "$MSMC2" \
        -t 4 \
        -p "$PATTERN" \
        -o msmc2_pipeline/msmc2_p2_2inds_4haps_p1x2_16x1_1x2/rep${REP}_p2 \
        msmc2_pipeline/multihetsep_p2_2inds/rep${REP}_p2_2inds_AT.multihetsep.txt
    
    "$MSMC2" \
        -t 4 \
        -p "$PATTERN" \
        -o msmc2_pipeline/msmc2_p3_2inds_4haps_p1x2_16x1_1x2/rep${REP}_p3 \
        msmc2_pipeline/multihetsep_p3_2inds/rep${REP}_p3_2inds_AT.multihetsep.txt
    
    "$MSMC2" \
        -t 4 \
        -p "$PATTERN" \
        -o msmc2_pipeline/msmc2_p4_2inds_4haps_p1x2_16x1_1x2/rep${REP}_p4 \
        msmc2_pipeline/multihetsep_p4_2inds/rep${REP}_p4_2inds_AT.multihetsep.txt

.. code-block:: bash

    sbatch run_msmc2_tesis1_4haps_pattern_A.sh

tesis2: 2 haplotipos
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. code-block:: bash

    cd /lustre/scratch/mhoyosro/project1/SLIM/tesis2_output
    nano run_msmc2_tesis2_4haps_pattern_A.sh

.. code-block:: bash

    #!/bin/bash
    #SBATCH --job-name=msmcA4_t2
    #SBATCH --output=msmc2_pipeline/logs/%x_%A_%a.out
    #SBATCH --error=msmc2_pipeline/logs/%x_%A_%a.err
    #SBATCH --partition=nocona
    #SBATCH --nodes=1
    #SBATCH --ntasks=1
    #SBATCH --cpus-per-task=4
    #SBATCH --array=1-100%50
    #SBATCH --time=12:00:00
    
    cd /lustre/scratch/mhoyosro/project1/SLIM/tesis2_output || exit 1
    
    MSMC2="/lustre/work/mhoyosro/software/msmc2-2.1.4/build/release/msmc2"
    
    REP=${SLURM_ARRAY_TASK_ID}
    PATTERN="1*2+16*1+1*2"
    
    "$MSMC2" \
        -t 4 \
        -p "$PATTERN" \
        -o msmc2_pipeline/msmc2_p2_2inds_4haps_p1x2_16x1_1x2/rep${REP}_p2 \
        msmc2_pipeline/multihetsep_p2_2inds/rep${REP}_p2_2inds_AT.multihetsep.txt
    
    "$MSMC2" \
        -t 4 \
        -p "$PATTERN" \
        -o msmc2_pipeline/msmc2_p3_2inds_4haps_p1x2_16x1_1x2/rep${REP}_p3 \
        msmc2_pipeline/multihetsep_p3_2inds/rep${REP}_p3_2inds_AT.multihetsep.txt
    
    "$MSMC2" \
        -t 4 \
        -p "$PATTERN" \
        -o msmc2_pipeline/msmc2_p4_2inds_4haps_p1x2_16x1_1x2/rep${REP}_p4 \
        msmc2_pipeline/multihetsep_p4_2inds/rep${REP}_p4_2inds_AT.multihetsep.txt





10) DIBUJAR EL MSMC2
-------------------------------------------------------------
tesis1: 
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. code-block:: bash

    cd /lustre/scratch/mhoyosro/project1/SLIM/tesis1_output
    nano plot_tesis1_msmc2_converged.py

.. code-block:: bash

    #!/usr/bin/env python3
    
    from pathlib import Path
    import re
    
    import numpy as np
    import pandas as pd
    import matplotlib.pyplot as plt
    
    
    # ============================================================
    # CONFIGURACIÓN
    # ============================================================
    
    BASE = Path(
        "/lustre/scratch/mhoyosro/project1/SLIM/tesis1_output"
    )
    
    POPULATIONS = ["p2", "p3", "p4"]
    
    RESULT_DIR_TEMPLATE = (
        "msmc2_pipeline/"
        "msmc2_{population}_2inds_4haps_p1x2_16x1_1x2"
    )
    
    FINAL_GENERATION = 5000
    SPLIT_GENERATION = 1046
    
    # Tasa usada hasta ahora para convertir los resultados de MSMC2.
    MU = 2e-7
    
    # Malla temporal común para resumir las réplicas.
    GRID_STEP = 50
    
    # Soporte mínimo para dibujar un punto.
    MIN_N = 10
    
    OUTPUT_DIR = (
        BASE
        / "msmc2_pipeline"
        / "summary_pattern_A_4haps"
    )
    
    OUTPUT_DIR.mkdir(
        parents=True,
        exist_ok=True,
    )
    
    FIGURE_PNG = (
        OUTPUT_DIR
        / "tesis1_MSMC2_pattern_A_4haps_converged.png"
    )
    
    FIGURE_SVG = (
        OUTPUT_DIR
        / "tesis1_MSMC2_pattern_A_4haps_converged.svg"
    )
    
    
    # ============================================================
    # FUNCIONES
    # ============================================================
    
    def log_reached_20_iterations(log_path):
        """
        Devuelve True únicamente si el log interno de MSMC2 contiene
        la iteración 20/20.
        """
    
        if not log_path.is_file() or log_path.stat().st_size == 0:
            return False
    
        with log_path.open(
            "r",
            encoding="utf-8",
            errors="ignore",
        ) as handle:
    
            for line in handle:
                if "[20/20] Baumwelch iteration" in line:
                    return True
    
        return False
    
    
    def read_complete_replicate(
        final_path,
        log_path,
        replicate,
    ):
        """
        Lee una corrida únicamente cuando:
    
        1. el archivo .log alcanzó 20/20;
        2. el archivo .final.txt existe y no está vacío;
        3. las columnas necesarias son válidas.
        """
    
        if not log_reached_20_iterations(log_path):
            return None
    
        if (
            not final_path.is_file()
            or final_path.stat().st_size == 0
        ):
            print(
                f"Advertencia: réplica {replicate} llegó a 20/20, "
                f"pero falta {final_path.name}"
            )
            return None
    
        df = pd.read_csv(
            final_path,
            sep=r"\s+",
        )
    
        required = {
            "left_time_boundary",
            "right_time_boundary",
            "lambda",
        }
    
        if not required.issubset(df.columns):
            print(
                f"Advertencia: columnas incorrectas en "
                f"{final_path}"
            )
            return None
    
        for column in required:
            df[column] = pd.to_numeric(
                df[column],
                errors="coerce",
            )
    
        df = df.dropna(
            subset=list(required)
        ).copy()
    
        df = df[
            np.isfinite(df["left_time_boundary"])
            & np.isfinite(df["right_time_boundary"])
            & np.isfinite(df["lambda"])
            & (df["right_time_boundary"]
               > df["left_time_boundary"])
            & (df["lambda"] > 0)
        ].copy()
    
        if df.empty:
            return None
    
        # Límites de los intervalos expresados en generaciones
        # antes del presente.
        df["left_time_generations"] = (
            df["left_time_boundary"] / MU
        )
    
        df["right_time_generations"] = (
            df["right_time_boundary"] / MU
        )
    
        # Conversión de lambda a Ne diploide.
        df["Ne_msmc2"] = (
            1.0
            / (2.0 * MU * df["lambda"])
        )
    
        df["rep"] = replicate
    
        return df[
            [
                "rep",
                "left_time_generations",
                "right_time_generations",
                "Ne_msmc2",
            ]
        ]
    
    
    def evaluate_step_trajectory(
        intervals,
        generations_slim,
    ):
        """
        Evalúa una trayectoria escalonada de MSMC2 sobre una malla
        común de generaciones de SLiM.
    
        generation_slim = 5000 corresponde al presente.
        generation_slim = 0 corresponde a 5000 generaciones atrás.
        """
    
        time_before_present = (
            FINAL_GENERATION
            - generations_slim
        )
    
        left = intervals[
            "left_time_generations"
        ].to_numpy()
    
        right = intervals[
            "right_time_generations"
        ].to_numpy()
    
        ne = intervals[
            "Ne_msmc2"
        ].to_numpy()
    
        order = np.argsort(left)
    
        left = left[order]
        right = right[order]
        ne = ne[order]
    
        values = np.full(
            len(generations_slim),
            np.nan,
            dtype=float,
        )
    
        # Para cada tiempo, localiza el último intervalo cuyo límite
        # izquierdo sea menor o igual al tiempo consultado.
        indices = (
            np.searchsorted(
                left,
                time_before_present,
                side="right",
            )
            - 1
        )
    
        valid_index = indices >= 0
    
        candidate = indices[valid_index]
        candidate_times = time_before_present[valid_index]
    
        inside_interval = (
            candidate_times
            >= left[candidate]
        ) & (
            candidate_times
            < right[candidate]
        )
    
        output_positions = np.where(valid_index)[0]
        output_positions = output_positions[inside_interval]
        candidate = candidate[inside_interval]
    
        values[output_positions] = ne[candidate]
    
        return values
    
    
    def load_population(population):
        """
        Carga todas las réplicas convergentes de una población y las
        proyecta sobre la misma malla temporal.
        """
    
        result_dir = (
            BASE
            / RESULT_DIR_TEMPLATE.format(
                population=population
            )
        )
    
        grid = np.arange(
            0,
            FINAL_GENERATION + GRID_STEP,
            GRID_STEP,
            dtype=float,
        )
    
        trajectories = []
        accepted_replicates = []
        rejected_replicates = []
    
        for replicate in range(1, 101):
    
            prefix = (
                result_dir
                / f"rep{replicate}_{population}"
            )
    
            log_path = Path(
                str(prefix) + ".log"
            )
    
            final_path = Path(
                str(prefix) + ".final.txt"
            )
    
            intervals = read_complete_replicate(
                final_path=final_path,
                log_path=log_path,
                replicate=replicate,
            )
    
            if intervals is None:
                rejected_replicates.append(
                    replicate
                )
                continue
    
            values = evaluate_step_trajectory(
                intervals=intervals,
                generations_slim=grid,
            )
    
            if not np.isfinite(values).any():
                rejected_replicates.append(
                    replicate
                )
                continue
    
            trajectories.append(values)
            accepted_replicates.append(
                replicate
            )
    
        if not trajectories:
            raise RuntimeError(
                f"No se encontraron corridas convergentes "
                f"para {population}."
            )
    
        matrix = np.vstack(
            trajectories
        )
    
        with np.errstate(
            invalid="ignore",
        ):
            median = np.nanmedian(
                matrix,
                axis=0,
            )
    
            lo = np.nanquantile(
                matrix,
                0.025,
                axis=0,
            )
    
            hi = np.nanquantile(
                matrix,
                0.975,
                axis=0,
            )
    
        n = np.sum(
            np.isfinite(matrix),
            axis=0,
        )
    
        summary = pd.DataFrame({
            "population": population,
            "generation_slim": grid.astype(int),
            "median_Ne_msmc2": median,
            "lo_2.5": lo,
            "hi_97.5": hi,
            "n": n,
        })
    
        # No dibujar puntos con soporte insuficiente.
        unsupported = (
            summary["n"] < MIN_N
        )
    
        summary.loc[
            unsupported,
            [
                "median_Ne_msmc2",
                "lo_2.5",
                "hi_97.5",
            ],
        ] = np.nan
    
        return (
            summary,
            accepted_replicates,
            rejected_replicates,
        )
    
    
    # ============================================================
    # CARGAR Y RESUMIR
    # ============================================================
    
    summaries = {}
    audit_rows = []
    
    for population in POPULATIONS:
    
        (
            summary,
            accepted,
            rejected,
        ) = load_population(
            population
        )
    
        summaries[population] = summary
    
        summary_path = (
            OUTPUT_DIR
            / (
                f"tesis1_{population}_"
                f"MSMC2_pattern_A_4haps_summary.csv"
            )
        )
    
        summary.to_csv(
            summary_path,
            index=False,
        )
    
        for replicate in accepted:
            audit_rows.append({
                "population": population,
                "rep": replicate,
                "status": "converged_20_of_20",
            })
    
        for replicate in rejected:
            audit_rows.append({
                "population": population,
                "rep": replicate,
                "status": "not_converged_or_missing",
            })
    
        print(
            f"{population}: "
            f"{len(accepted)} réplicas convergentes; "
            f"{len(rejected)} excluidas."
        )
    
        print(
            f"Resumen guardado en: {summary_path}"
        )
    
    
    audit = pd.DataFrame(
        audit_rows
    )
    
    audit_path = (
        OUTPUT_DIR
        / "tesis1_MSMC2_pattern_A_4haps_audit.csv"
    )
    
    audit.to_csv(
        audit_path,
        index=False,
    )
    
    print(
        f"Auditoría guardada en: {audit_path}"
    )
    
    
    # ============================================================
    # FIGURA
    # ============================================================
    
    fig, axes = plt.subplots(
        3,
        1,
        figsize=(11, 13),
        sharex=True,
    )
    
    for ax, population in zip(
        axes,
        POPULATIONS,
    ):
    
        summary = summaries[
            population
        ]
    
        valid = (
            np.isfinite(
                summary["median_Ne_msmc2"]
            )
            & np.isfinite(
                summary["lo_2.5"]
            )
            & np.isfinite(
                summary["hi_97.5"]
            )
            & (
                summary["median_Ne_msmc2"]
                > 0
            )
            & (
                summary["lo_2.5"]
                > 0
            )
            & (
                summary["hi_97.5"]
                > 0
            )
        )
    
        plot_data = summary.loc[
            valid
        ].copy()
    
        n_replicates = audit[
            (
                audit["population"]
                == population
            )
            & (
                audit["status"]
                == "converged_20_of_20"
            )
        ]["rep"].nunique()
    
        line = ax.step(
            plot_data["generation_slim"],
            plot_data["median_Ne_msmc2"],
            where="mid",
            linewidth=2,
            label=(
                f"Median MSMC2 "
                f"(n = {n_replicates})"
            ),
        )
    
        line_color = line[0].get_color()
    
        ax.fill_between(
            plot_data["generation_slim"],
            plot_data["lo_2.5"],
            plot_data["hi_97.5"],
            step="mid",
            alpha=0.20,
            color=line_color,
            label="Empirical 95% interval",
        )
    
        ax.axvline(
            SPLIT_GENERATION,
            linestyle="--",
            linewidth=1.3,
            color="black",
            label="Population split",
        )
    
        ax.set_title(
            population
        )
    
        ax.set_ylabel(
            r"$N_e$ inferred by MSMC2"
        )
    
        ax.set_yscale(
            "log"
        )
        
    # Establecer el inicio del eje Y en 10^2 (100)
        ax.set_ylim(bottom=100)
        
        ax.grid(
            axis="y",
            which="both",
            alpha=0.25,
        )
    
        ax.spines[
            "top"
        ].set_visible(False)
    
        ax.spines[
            "right"
        ].set_visible(False)
    
        ax.legend(
            frameon=False,
        )
    
    
    axes[-1].set_xlabel(
        "SLiM generation"
    )
    
    # Presente a la izquierda.
    axes[-1].set_xlim(
        FINAL_GENERATION,
        0,
    )
    
    fig.suptitle(
        (
            "Simulation 1: MSMC2 trajectories from convergent runs\n"
            "4 haplotypes; pattern 1*2+16*1+1*2"
        ),
        fontsize=16,
    )
    
    fig.tight_layout(
        rect=[0, 0, 1, 0.95]
    )
    
    fig.savefig(
        FIGURE_PNG,
        dpi=400,
        bbox_inches="tight",
        facecolor="white",
    )
    
    fig.savefig(
        FIGURE_SVG,
        bbox_inches="tight",
        facecolor="white",
    )
    
    plt.close(fig)
    
    print()
    print("Figura creada:")
    print(FIGURE_PNG)
    print(FIGURE_SVG)
    print()
    print(
        "Solo se incluyeron corridas cuyo log "
        "alcanzó [20/20] Baumwelch iteration."
    )

