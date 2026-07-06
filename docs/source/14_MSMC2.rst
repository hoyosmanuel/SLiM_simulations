10) MSMC2 con 4 haplotipos, patrón p30x1_10x2
------------------------------------------------

Máscara
~~~~~~~

.. code-block:: bash

    cat > msmc2_pipeline/masks/chr1.mask.bed << 'EOF'
    chr1    0   50000000
    EOF

    bgzip -c msmc2_pipeline/masks/chr1.mask.bed > msmc2_pipeline/masks/chr1.mask.bed.gz
    tabix -f -p bed msmc2_pipeline/masks/chr1.mask.bed.gz

.. code-block:: bash

    cd /lustre/scratch/mhoyosro/project1/SLIM/entendiendo9-100_output

    mkdir -p msmc2_pipeline/logs
    mkdir -p msmc2_pipeline/neutral_vcf_AT
    mkdir -p msmc2_pipeline/masks

    mkdir -p msmc2_pipeline/individual_vcfs_p2_2inds
    mkdir -p msmc2_pipeline/individual_vcfs_p3_2inds
    mkdir -p msmc2_pipeline/individual_vcfs_p4_2inds

    mkdir -p msmc2_pipeline/multihetsep_p2_2inds
    mkdir -p msmc2_pipeline/multihetsep_p3_2inds
    mkdir -p msmc2_pipeline/multihetsep_p4_2inds

    mkdir -p msmc2_pipeline/msmc2_p2_2inds_4haps_p30x1_10x2
    mkdir -p msmc2_pipeline/msmc2_p3_2inds_4haps_p30x1_10x2
    mkdir -p msmc2_pipeline/msmc2_p4_2inds_4haps_p30x1_10x2


VCF neutral desde .trees
-----------------------

.. code-block:: bash

    nano trees_to_neutral_vcf.py
 
.. code-block:: python

    from pathlib import Path
    import re
    import sys
    import tskit

    BASE = Path("/lustre/scratch/mhoyosro/project1/SLIM/entendiendo9-100_output")
    TREE_DIR = BASE / "trees"
    OUT_DIR = BASE / "msmc2_pipeline/neutral_vcf_AT"
    OUT_DIR.mkdir(parents=True, exist_ok=True)

    NEUTRAL_TYPES = set([1, 6] + list(range(11, 109)))

    tree_files = sorted(
        TREE_DIR.glob("entendiendo9-100_rep*_sampled.trees"),
        key=lambda p: int(re.search(r"rep(\d+)", p.name).group(1))
    )

    if len(sys.argv) < 2:
        raise SystemExit("Usage: python3 trees_to_neutral_vcf.py <array_index>")

    idx = int(sys.argv[1]) - 1
    tree_file = tree_files[idx]
    rep = int(re.search(r"rep(\d+)", tree_file.name).group(1))

    out_vcf = OUT_DIR / f"entendiendo9-100_rep{rep}_neutral_AT.vcf"

    ts = tskit.load(tree_file)
    tables = ts.dump_tables()
    tables.sites.clear()
    tables.mutations.clear()

    kept_sites = 0
    kept_mutations = 0

    for site in ts.sites():
        neutral_muts = []

        for mut in site.mutations:
            for item in mut.metadata.get("mutation_list", []):
                if item.get("mutation_type") in NEUTRAL_TYPES:
                    neutral_muts.append(mut)
                    break

        if len(neutral_muts) == 0:
            continue

        new_site_id = tables.sites.add_row(
            position=site.position,
            ancestral_state="A",
            metadata=site.metadata
        )

        old_to_new = {}

        for mut in neutral_muts:
            new_parent = old_to_new.get(mut.parent, tskit.NULL)

            new_id = tables.mutations.add_row(
                site=new_site_id,
                node=mut.node,
                derived_state="T",
                parent=new_parent,
                metadata=mut.metadata,
                time=mut.time
            )

            old_to_new[mut.id] = new_id
            kept_mutations += 1

        kept_sites += 1

    tables.sort()
    neutral_ts = tables.tree_sequence()

    print("rep:", rep)
    print("kept_sites:", kept_sites)
    print("kept_mutations:", kept_mutations)

    with open(out_vcf, "w") as f:
        neutral_ts.write_vcf(f, contig_id="chr1", allow_position_zero=True)


.. code-block:: bash

    nano run_neutral_vcf_AT.sh

.. code-block:: bash

    #!/bin/bash
    #SBATCH --job-name=vcf100
    #SBATCH --output=msmc2_pipeline/logs/%x_%A_%a.out
    #SBATCH --error=msmc2_pipeline/logs/%x_%A_%a.err
    #SBATCH --partition=nocona
    #SBATCH --nodes=1
    #SBATCH --ntasks=1
    #SBATCH --cpus-per-task=1
    #SBATCH --array=1-50%10

    cd /lustre/scratch/mhoyosro/project1/SLIM/entendiendo9-100_output || exit 1

    . $HOME/conda/etc/profile.d/conda.sh
    conda activate biopython

    python3 trees_to_neutral_vcf.py ${SLURM_ARRAY_TASK_ID}

.. code-block:: bash

    sbatch run_neutral_vcf_AT.sh


VCFs individuales: 2 individuos por población
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. code-block:: bash

    nano make_individual_vcfs_2inds.sh

.. code-block:: bash

    #!/bin/bash
    #SBATCH --job-name=ind2_100
    #SBATCH --output=msmc2_pipeline/logs/%x_%A_%a.out
    #SBATCH --error=msmc2_pipeline/logs/%x_%A_%a.err
    #SBATCH --partition=nocona
    #SBATCH --nodes=1
    #SBATCH --ntasks=1
    #SBATCH --cpus-per-task=1
    #SBATCH --array=1-50%10

    cd /lustre/scratch/mhoyosro/project1/SLIM/entendiendo9-100_output || exit 1

    . $HOME/conda/etc/profile.d/conda.sh
    conda activate alineador

    REP=${SLURM_ARRAY_TASK_ID}
    IN_VCF="msmc2_pipeline/neutral_vcf_AT/entendiendo9-100_rep${REP}_neutral_AT.vcf"

    for i in 0 1
    do
        S="tsk_${i}"
        bcftools view -s ${S} -Oz -o msmc2_pipeline/individual_vcfs_p2_2inds/rep${REP}_p2_${S}.vcf.gz ${IN_VCF}
        tabix -f -p vcf msmc2_pipeline/individual_vcfs_p2_2inds/rep${REP}_p2_${S}.vcf.gz
    done

    for i in 150 151
    do
        S="tsk_${i}"
        bcftools view -s ${S} -Oz -o msmc2_pipeline/individual_vcfs_p3_2inds/rep${REP}_p3_${S}.vcf.gz ${IN_VCF}
        tabix -f -p vcf msmc2_pipeline/individual_vcfs_p3_2inds/rep${REP}_p3_${S}.vcf.gz
    done

    for i in 335 336
    do
        S="tsk_${i}"
        bcftools view -s ${S} -Oz -o msmc2_pipeline/individual_vcfs_p4_2inds/rep${REP}_p4_${S}.vcf.gz ${IN_VCF}
        tabix -f -p vcf msmc2_pipeline/individual_vcfs_p4_2inds/rep${REP}_p4_${S}.vcf.gz
    done

.. code-block:: bash

    sbatch make_individual_vcfs_2inds.sh


Multihetsep
~~~~~~~~~~~

.. code-block:: bash

    nano make_multihetsep_2inds.sh

.. code-block:: bash

    #!/bin/bash
    #SBATCH --job-name=mh2_100
    #SBATCH --output=msmc2_pipeline/logs/%x_%A_%a.out
    #SBATCH --error=msmc2_pipeline/logs/%x_%A_%a.err
    #SBATCH --partition=nocona
    #SBATCH --nodes=1
    #SBATCH --ntasks=1
    #SBATCH --cpus-per-task=1
    #SBATCH --array=1-50%10

    cd /lustre/scratch/mhoyosro/project1/SLIM/entendiendo9-100_output || exit 1

    . $HOME/conda/etc/profile.d/conda.sh
    conda activate alineador

    REP=${SLURM_ARRAY_TASK_ID}
    MASK="msmc2_pipeline/masks/chr1.mask.bed.gz"

    python msmc-tools-master/generate_multihetsep.py \
        --mask ${MASK} --mask ${MASK} \
        msmc2_pipeline/individual_vcfs_p2_2inds/rep${REP}_p2_tsk_0.vcf.gz \
        msmc2_pipeline/individual_vcfs_p2_2inds/rep${REP}_p2_tsk_1.vcf.gz \
        > msmc2_pipeline/multihetsep_p2_2inds/rep${REP}_p2_2inds_AT.multihetsep.txt

    python msmc-tools-master/generate_multihetsep.py \
        --mask ${MASK} --mask ${MASK} \
        msmc2_pipeline/individual_vcfs_p3_2inds/rep${REP}_p3_tsk_150.vcf.gz \
        msmc2_pipeline/individual_vcfs_p3_2inds/rep${REP}_p3_tsk_151.vcf.gz \
        > msmc2_pipeline/multihetsep_p3_2inds/rep${REP}_p3_2inds_AT.multihetsep.txt

    python msmc-tools-master/generate_multihetsep.py \
        --mask ${MASK} --mask ${MASK} \
        msmc2_pipeline/individual_vcfs_p4_2inds/rep${REP}_p4_tsk_335.vcf.gz \
        msmc2_pipeline/individual_vcfs_p4_2inds/rep${REP}_p4_tsk_336.vcf.gz \
        > msmc2_pipeline/multihetsep_p4_2inds/rep${REP}_p4_2inds_AT.multihetsep.txt

.. code-block:: bash

    sbatch make_multihetsep_2inds.sh


MSMC2: patrón p30x1_10x2
~~~~~~~~~~~~~~~~~~~~~~~~~

.. code-block:: bash

    nano run_msmc2_2inds_p30x1_10x2.sh

.. code-block:: bash

    #!/bin/bash
    #SBATCH --job-name=msmc2p30
    #SBATCH --output=msmc2_pipeline/logs/%x_%A_%a.out
    #SBATCH --error=msmc2_pipeline/logs/%x_%A_%a.err
    #SBATCH --partition=nocona
    #SBATCH --nodes=1
    #SBATCH --ntasks=1
    #SBATCH --cpus-per-task=4
    #SBATCH --array=1-50%5
    #SBATCH --time=12:00:00

    cd /lustre/scratch/mhoyosro/project1/SLIM/entendiendo9-100_output || exit 1

    export PATH=/lustre/work/mhoyosro/software/msmc2-2.1.4/build/release:${PATH}

    REP=${SLURM_ARRAY_TASK_ID}

    msmc2 -t 4 -p 30*1+10*2 \
        -o msmc2_pipeline/msmc2_p2_2inds_4haps_p30x1_10x2/rep${REP}_p2_2inds_AT_4haps_p30x1_10x2 \
        msmc2_pipeline/multihetsep_p2_2inds/rep${REP}_p2_2inds_AT.multihetsep.txt

    msmc2 -t 4 -p 30*1+10*2 \
        -o msmc2_pipeline/msmc2_p3_2inds_4haps_p30x1_10x2/rep${REP}_p3_2inds_AT_4haps_p30x1_10x2 \
        msmc2_pipeline/multihetsep_p3_2inds/rep${REP}_p3_2inds_AT.multihetsep.txt

    msmc2 -t 4 -p 30*1+10*2 \
        -o msmc2_pipeline/msmc2_p4_2inds_4haps_p30x1_10x2/rep${REP}_p4_2inds_AT_4haps_p30x1_10x2 \
        msmc2_pipeline/multihetsep_p4_2inds/rep${REP}_p4_2inds_AT.multihetsep.txt

.. code-block:: bash

    sbatch run_msmc2_2inds_p30x1_10x2.sh



Verificación
~~~~~~~~~~~

.. code-block:: bash

    ls msmc2_pipeline/msmc2_p2_2inds_4haps_p30x1_10x2/*.final.txt | wc -l
    ls msmc2_pipeline/msmc2_p3_2inds_4haps_p30x1_10x2/*.final.txt | wc -l
    ls msmc2_pipeline/msmc2_p4_2inds_4haps_p30x1_10x2/*.final.txt | wc -l

    awk '{print length($4)}' msmc2_pipeline/multihetsep_p2_2inds/rep1_p2_2inds_AT.multihetsep.txt | sort | uniq -c





11) MSMC2 con 2 haplotipos, patrón p30x1_10x2
---------------------------------------------

.. code-block:: bash

    cd /lustre/scratch/mhoyosro/project1/SLIM/entendiendo9-100_output

    mkdir -p msmc2_pipeline/logs
    mkdir -p msmc2_pipeline/neutral_vcf_AT
    mkdir -p msmc2_pipeline/masks

    mkdir -p msmc2_pipeline/individual_vcfs_p2_1ind
    mkdir -p msmc2_pipeline/individual_vcfs_p3_1ind
    mkdir -p msmc2_pipeline/individual_vcfs_p4_1ind

    mkdir -p msmc2_pipeline/multihetsep_p2_1ind
    mkdir -p msmc2_pipeline/multihetsep_p3_1ind
    mkdir -p msmc2_pipeline/multihetsep_p4_1ind

    mkdir -p msmc2_pipeline/msmc2_p2_1ind_2haps_p30x1_10x2
    mkdir -p msmc2_pipeline/msmc2_p3_1ind_2haps_p30x1_10x2
    mkdir -p msmc2_pipeline/msmc2_p4_1ind_2haps_p30x1_10x2


Máscara
~~~~~~~

.. code-block:: bash

    cat > msmc2_pipeline/masks/chr1.mask.bed << 'EOF'
    chr1    0   50000000
    EOF

    bgzip -c msmc2_pipeline/masks/chr1.mask.bed > msmc2_pipeline/masks/chr1.mask.bed.gz
    tabix -f -p bed msmc2_pipeline/masks/chr1.mask.bed.gz


VCF neutral desde .trees
~~~~~~~~~~~~~~~~~~~~~~~~

.. code-block:: bash

    nano trees_to_neutral_vcf.py

.. code-block:: python

    from pathlib import Path
    import re
    import sys
    import tskit

    BASE = Path("/lustre/scratch/mhoyosro/project1/SLIM/entendiendo9-100_output")
    TREE_DIR = BASE / "trees"
    OUT_DIR = BASE / "msmc2_pipeline/neutral_vcf_AT"
    OUT_DIR.mkdir(parents=True, exist_ok=True)

    NEUTRAL_TYPES = set([1, 6] + list(range(11, 109)))

    tree_files = sorted(
        TREE_DIR.glob("entendiendo9-100_rep*_sampled.trees"),
        key=lambda p: int(re.search(r"rep(\d+)", p.name).group(1))
    )

    if len(sys.argv) < 2:
        raise SystemExit("Usage: python3 trees_to_neutral_vcf.py <array_index>")

    idx = int(sys.argv[1]) - 1

    if idx < 0 or idx >= len(tree_files):
        raise SystemExit(f"Index {idx + 1} out of range. Found {len(tree_files)} tree files.")

    tree_file = tree_files[idx]
    rep = int(re.search(r"rep(\d+)", tree_file.name).group(1))

    out_vcf = OUT_DIR / f"entendiendo9-100_rep{rep}_neutral_AT.vcf"

    print(f"Loading {tree_file}", flush=True)

    ts = tskit.load(tree_file)

    tables = ts.dump_tables()
    tables.sites.clear()
    tables.mutations.clear()

    kept_sites = 0
    kept_mutations = 0
    dropped_sites = 0
    dropped_mutations = 0

    for site in ts.sites():

        neutral_muts = []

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

        if len(neutral_muts) == 0:
            dropped_sites += 1
            continue

        new_site_id = tables.sites.add_row(
            position=site.position,
            ancestral_state="A",
            metadata=site.metadata
        )

        kept_sites += 1
        old_mut_to_new_mut = {}

        for mut in neutral_muts:

            if mut.parent == tskit.NULL:
                new_parent = tskit.NULL
            elif mut.parent in old_mut_to_new_mut:
                new_parent = old_mut_to_new_mut[mut.parent]
            else:
                new_parent = tskit.NULL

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

    print(f"Original sites: {ts.num_sites}", flush=True)
    print(f"Original mutations: {ts.num_mutations}", flush=True)
    print(f"Kept neutral sites: {kept_sites}", flush=True)
    print(f"Kept neutral mutations: {kept_mutations}", flush=True)
    print(f"Dropped non-neutral-only sites: {dropped_sites}", flush=True)
    print(f"Dropped non-neutral mutations: {dropped_mutations}", flush=True)

    print(f"Writing {out_vcf}", flush=True)

    with open(out_vcf, "w") as f:
        neutral_ts.write_vcf(
            f,
            contig_id="chr1",
            allow_position_zero=True
        )

    print("Done.", flush=True)


.. code-block:: bash

    nano run_neutral_vcf_AT.sh

.. code-block:: bash

    #!/bin/bash
    #SBATCH --job-name=vcf100
    #SBATCH --output=msmc2_pipeline/logs/%x_%A_%a.out
    #SBATCH --error=msmc2_pipeline/logs/%x_%A_%a.err
    #SBATCH --partition=nocona
    #SBATCH --nodes=1
    #SBATCH --ntasks=1
    #SBATCH --cpus-per-task=1
    #SBATCH --array=1-50%10

    cd /lustre/scratch/mhoyosro/project1/SLIM/entendiendo9-100_output || exit 1

    . $HOME/conda/etc/profile.d/conda.sh
    conda activate biopython

    python3 trees_to_neutral_vcf.py ${SLURM_ARRAY_TASK_ID}

.. code-block:: bash

    sbatch run_neutral_vcf_AT.sh

Verificar:

.. code-block:: bash

    ls msmc2_pipeline/neutral_vcf_AT/*_neutral_AT.vcf | wc -l
    grep -i "error\|traceback\|failed" msmc2_pipeline/logs/vcf100_*.err | head


VCFs individuales: 1 individuo por población
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. code-block:: bash

    nano make_individual_vcfs_1ind.sh

.. code-block:: bash

    #!/bin/bash
    #SBATCH --job-name=ind1_100
    #SBATCH --output=msmc2_pipeline/logs/%x_%A_%a.out
    #SBATCH --error=msmc2_pipeline/logs/%x_%A_%a.err
    #SBATCH --partition=nocona
    #SBATCH --nodes=1
    #SBATCH --ntasks=1
    #SBATCH --cpus-per-task=1
    #SBATCH --array=1-50%10

    cd /lustre/scratch/mhoyosro/project1/SLIM/entendiendo9-100_output || exit 1

    . $HOME/conda/etc/profile.d/conda.sh
    conda activate alineador

    REP=${SLURM_ARRAY_TASK_ID}
    IN_VCF="msmc2_pipeline/neutral_vcf_AT/entendiendo9-100_rep${REP}_neutral_AT.vcf"

    # p2: 1 individuo = tsk_0 = 2 haplotipos
    S="tsk_0"
    bcftools view \
        -s ${S} \
        -Oz \
        -o msmc2_pipeline/individual_vcfs_p2_1ind/rep${REP}_p2_${S}.vcf.gz \
        ${IN_VCF}

    tabix -f -p vcf msmc2_pipeline/individual_vcfs_p2_1ind/rep${REP}_p2_${S}.vcf.gz

    # p3: 1 individuo = tsk_150 = 2 haplotipos
    S="tsk_150"
    bcftools view \
        -s ${S} \
        -Oz \
        -o msmc2_pipeline/individual_vcfs_p3_1ind/rep${REP}_p3_${S}.vcf.gz \
        ${IN_VCF}

    tabix -f -p vcf msmc2_pipeline/individual_vcfs_p3_1ind/rep${REP}_p3_${S}.vcf.gz

    # p4: 1 individuo = tsk_335 = 2 haplotipos
    S="tsk_335"
    bcftools view \
        -s ${S} \
        -Oz \
        -o msmc2_pipeline/individual_vcfs_p4_1ind/rep${REP}_p4_${S}.vcf.gz \
        ${IN_VCF}

    tabix -f -p vcf msmc2_pipeline/individual_vcfs_p4_1ind/rep${REP}_p4_${S}.vcf.gz

.. code-block:: bash

    sbatch make_individual_vcfs_1ind.sh

Verificar:

.. code-block:: bash

    ls msmc2_pipeline/individual_vcfs_p2_1ind/*.vcf.gz | wc -l
    ls msmc2_pipeline/individual_vcfs_p3_1ind/*.vcf.gz | wc -l
    ls msmc2_pipeline/individual_vcfs_p4_1ind/*.vcf.gz | wc -l

Cada uno debe dar:

.. code-block:: bash

    50


Multihetsep: 2 haplotipos
~~~~~~~~~~~~~~~~~~~~~~~~~

.. code-block:: bash

    nano make_multihetsep_1ind.sh

.. code-block:: bash

    #!/bin/bash
    #SBATCH --job-name=mh1_100
    #SBATCH --output=msmc2_pipeline/logs/%x_%A_%a.out
    #SBATCH --error=msmc2_pipeline/logs/%x_%A_%a.err
    #SBATCH --partition=nocona
    #SBATCH --nodes=1
    #SBATCH --ntasks=1
    #SBATCH --cpus-per-task=1
    #SBATCH --array=1-50%10

    cd /lustre/scratch/mhoyosro/project1/SLIM/entendiendo9-100_output || exit 1

    . $HOME/conda/etc/profile.d/conda.sh
    conda activate alineador

    REP=${SLURM_ARRAY_TASK_ID}
    MASK="msmc2_pipeline/masks/chr1.mask.bed.gz"

    python msmc-tools-master/generate_multihetsep.py \
        --mask ${MASK} \
        msmc2_pipeline/individual_vcfs_p2_1ind/rep${REP}_p2_tsk_0.vcf.gz \
        > msmc2_pipeline/multihetsep_p2_1ind/rep${REP}_p2_1ind_AT.multihetsep.txt

    python msmc-tools-master/generate_multihetsep.py \
        --mask ${MASK} \
        msmc2_pipeline/individual_vcfs_p3_1ind/rep${REP}_p3_tsk_150.vcf.gz \
        > msmc2_pipeline/multihetsep_p3_1ind/rep${REP}_p3_1ind_AT.multihetsep.txt

    python msmc-tools-master/generate_multihetsep.py \
        --mask ${MASK} \
        msmc2_pipeline/individual_vcfs_p4_1ind/rep${REP}_p4_tsk_335.vcf.gz \
        > msmc2_pipeline/multihetsep_p4_1ind/rep${REP}_p4_1ind_AT.multihetsep.txt

.. code-block:: bash

    sbatch make_multihetsep_1ind.sh

Verificar:

.. code-block:: bash

    ls msmc2_pipeline/multihetsep_p2_1ind/*.multihetsep.txt | wc -l
    ls msmc2_pipeline/multihetsep_p3_1ind/*.multihetsep.txt | wc -l
    ls msmc2_pipeline/multihetsep_p4_1ind/*.multihetsep.txt | wc -l

Cada uno debe dar:

.. code-block:: bash

    50

Verificar longitud de haplotipos:

.. code-block:: bash

    awk '{print length($4)}' msmc2_pipeline/multihetsep_p2_1ind/rep1_p2_1ind_AT.multihetsep.txt | sort | uniq -c
    awk '{print length($4)}' msmc2_pipeline/multihetsep_p3_1ind/rep1_p3_1ind_AT.multihetsep.txt | sort | uniq -c
    awk '{print length($4)}' msmc2_pipeline/multihetsep_p4_1ind/rep1_p4_1ind_AT.multihetsep.txt | sort | uniq -c

Debe dar longitud:

.. code-block:: bash

    2


MSMC2: patrón p30x1_10x2
~~~~~~~~~~~~~~~~~~~~~~~~

.. code-block:: bash

    nano run_msmc2_1ind_p30x1_10x2.sh

.. code-block:: bash

    #!/bin/bash
    #SBATCH --job-name=msmc1p30
    #SBATCH --output=msmc2_pipeline/logs/%x_%A_%a.out
    #SBATCH --error=msmc2_pipeline/logs/%x_%A_%a.err
    #SBATCH --partition=nocona
    #SBATCH --nodes=1
    #SBATCH --ntasks=1
    #SBATCH --cpus-per-task=4
    #SBATCH --array=1-50%5
    #SBATCH --time=12:00:00

    cd /lustre/scratch/mhoyosro/project1/SLIM/entendiendo9-100_output || exit 1

    export PATH=/lustre/work/mhoyosro/software/msmc2-2.1.4/build/release:${PATH}

    REP=${SLURM_ARRAY_TASK_ID}

    msmc2 -t 4 -p 30*1+10*2 \
        -o msmc2_pipeline/msmc2_p2_1ind_2haps_p30x1_10x2/rep${REP}_p2_1ind_AT_2haps_p30x1_10x2 \
        msmc2_pipeline/multihetsep_p2_1ind/rep${REP}_p2_1ind_AT.multihetsep.txt

    msmc2 -t 4 -p 30*1+10*2 \
        -o msmc2_pipeline/msmc2_p3_1ind_2haps_p30x1_10x2/rep${REP}_p3_1ind_AT_2haps_p30x1_10x2 \
        msmc2_pipeline/multihetsep_p3_1ind/rep${REP}_p3_1ind_AT.multihetsep.txt

    msmc2 -t 4 -p 30*1+10*2 \
        -o msmc2_pipeline/msmc2_p4_1ind_2haps_p30x1_10x2/rep${REP}_p4_1ind_AT_2haps_p30x1_10x2 \
        msmc2_pipeline/multihetsep_p4_1ind/rep${REP}_p4_1ind_AT.multihetsep.txt

.. code-block:: bash

    sbatch run_msmc2_1ind_p30x1_10x2.sh

Verificar:

.. code-block:: bash

    ls msmc2_pipeline/msmc2_p2_1ind_2haps_p30x1_10x2/*.final.txt | wc -l
    ls msmc2_pipeline/msmc2_p3_1ind_2haps_p30x1_10x2/*.final.txt | wc -l
    ls msmc2_pipeline/msmc2_p4_1ind_2haps_p30x1_10x2/*.final.txt | wc -l

Cada uno debería dar:

.. code-block:: bash

    50
