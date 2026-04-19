IV. Vamos a dibujar entonces las cosas completas
===============================================

.. code-block:: python

  . $HOME/conda/etc/profile.d/conda.sh
  conda activate biopython
  ipython

.. code-block:: python

  import pandas as pd
  import matplotlib.pyplot as plt
  import glob
  import numpy as np
  
  files = sorted(glob.glob("DEC_3_rep*.merged.tsv"))
  populations = ["p1", "p2", "p3", "p4"]
  
  # style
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
  # Get global max Ne and TE values
  # -----------------------------
  global_ne_max = 0
  global_te_max = 0
  
  for f in files:
      df = pd.read_csv(f, sep="\t")
      for pop in populations:
          ne_col = f"Ne_{pop}"
          dna_col = f"DNA_{pop}"
          rna_col = f"RNA_{pop}"
  
          global_ne_max = max(global_ne_max, np.nanmax(df[ne_col].values))
          global_te_max = max(
              global_te_max,
              np.nanmax(df[dna_col].values),
              np.nanmax(df[rna_col].values)
          )
  
  # -----------------------------
  # Plot one figure per population
  # -----------------------------
  for pop in populations:
      ne_col = f"Ne_{pop}"
      dna_col = f"DNA_{pop}"
      rna_col = f"RNA_{pop}"
  
      fig, ax1 = plt.subplots(figsize=(9, 5))
      ax2 = ax1.twinx()
  
      all_ne = []
      all_dna = []
      all_rna = []
  
      for f in files:
          df = pd.read_csv(f, sep="\t")
  
          generation = df["Generation"].values
          ne_vals = df[ne_col].values
          dna_vals = df[dna_col].values
          rna_vals = df[rna_col].values
  
          # Replicates for Ne
          ax1.plot(
              generation,
              ne_vals,
              color="0.6",
              alpha=0.25,
              linewidth=0.6
          )
  
          # Replicates for TE type 1 (DNA) -> pink
          ax2.plot(
              generation,
              dna_vals,
              color="pink",
              alpha=0.20,
              linewidth=0.6
          )
  
          # Replicates for TE type 2 (RNA) -> skyblue
          ax2.plot(
              generation,
              rna_vals,
              color="skyblue",
              alpha=0.20,
              linewidth=0.6
          )
  
          all_ne.append(ne_vals)
          all_dna.append(dna_vals)
          all_rna.append(rna_vals)
  
      all_ne = np.array(all_ne)
      all_dna = np.array(all_dna)
      all_rna = np.array(all_rna)
  
      mean_ne = all_ne.mean(axis=0)
      mean_dna = all_dna.mean(axis=0)
      mean_rna = all_rna.mean(axis=0)
  
      # Mean Ne
      ax1.plot(
          generation,
          mean_ne,
          color="black",
          linewidth=2
      )
  
      # Mean TE type 1 (DNA) -> red
      ax2.plot(
          generation,
          mean_dna,
          color="red",
          linewidth=2,
          label="TE type 1"
      )
  
      # Mean TE type 2 (RNA) -> blue
      ax2.plot(
          generation,
          mean_rna,
          color="blue",
          linewidth=2,
          label="TE type 2"
      )
  
      # Labels
      ax1.set_xlabel("Generation")
      ax1.set_ylabel(r"$N_e$")
      ax2.set_ylabel("TE richness")
      ax1.set_title(f"{pop}: Ne and TE richness")
  
      # MSMC-like orientation
      ax1.invert_xaxis()
  
      # Fix same axes across populations
      ax1.set_ylim(0, global_ne_max * 1.05)
      ax2.set_ylim(0, global_te_max * 1.05)
  
      # Aesthetics
      ax1.spines["top"].set_visible(False)
      ax2.spines["top"].set_visible(False)
      ax1.spines["right"].set_visible(False)
      ax1.set_facecolor("white")
      ax1.grid(axis="y", color="0.9", linewidth=0.7)
  
      # Legend only for TE types
      ax2.legend(frameon=False, loc="upper left")
  
      plt.tight_layout()
      plt.savefig(f"{pop}_Ne_vs_TEtypes.png")
      plt.close()
