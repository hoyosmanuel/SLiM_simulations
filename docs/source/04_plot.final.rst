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
  import os
  import re
  
  # -----------------------------
  # Files
  # -----------------------------
  ne_files = sorted(glob.glob("DEC_3_rep*.txt"))
  count_files = sorted(glob.glob("final_counts/*_counts.tsv"))
  
  populations = ["p1", "p2", "p3", "p4"]
  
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
  # Helper: extract replicate id
  # -----------------------------
  def extract_rep_id(filepath):
      name = os.path.basename(filepath)
      m = re.search(r"rep(\d+)", name)
      if m:
          return int(m.group(1))
      m = re.search(r"_(\d+)_counts", name)
      if m:
          return int(m.group(1))
      return None
  
  # -----------------------------
  # Map files by replicate id
  # -----------------------------
  ne_map = {extract_rep_id(f): f for f in ne_files if extract_rep_id(f) is not None}
  count_map = {extract_rep_id(f): f for f in count_files if extract_rep_id(f) is not None}
  
  common_reps = sorted(set(ne_map.keys()) & set(count_map.keys()))
  
  if len(common_reps) == 0:
      raise ValueError("No matching replicate IDs found between Ne files and counts tables.")
  
  # -----------------------------
  # Read all data first
  # -----------------------------
  all_data = {}
  
  global_ne_max = 0
  global_te_max = 0
  
  for rep in common_reps:
      ne_df = pd.read_csv(ne_map[rep], sep="\t")
      te_df = pd.read_csv(count_map[rep], sep="\t")
  
      # Merge by Generation
      df = pd.merge(ne_df, te_df, on="Generation", how="inner")
      all_data[rep] = df
  
      # Update global maxima
      for pop in populations:
          ne_col = f"Ne_{pop}"
          te_col = f"DNA_{pop}" if f"DNA_{pop}" in df.columns else None
          rna_col = f"RNA_{pop}" if f"RNA_{pop}" in df.columns else None
  
          if ne_col in df.columns:
              global_ne_max = max(global_ne_max, np.nanmax(df[ne_col].values))
  
          if te_col is not None and rna_col is not None:
              te_richness = df[te_col].values + df[rna_col].values
              global_te_max = max(global_te_max, np.nanmax(te_richness))
  
  # -----------------------------
  # Plot one figure per population
  # -----------------------------
  for pop in populations:
      fig, ax1 = plt.subplots(figsize=(9, 5))
      ax2 = ax1.twinx()
  
      all_ne = []
      all_te = []
  
      for rep in common_reps:
          df = all_data[rep]
          generation = df["Generation"].values
  
          ne_col = f"Ne_{pop}"
          dna_col = f"DNA_{pop}"
          rna_col = f"RNA_{pop}"
  
          ne_vals = df[ne_col].values
          te_vals = df[dna_col].values + df[rna_col].values
  
          # Replicates: Ne
          ax1.plot(
              generation,
              ne_vals,
              color="0.6",
              alpha=0.25,
              linewidth=0.7
          )
  
          # Replicates: TE richness
          ax2.plot(
              generation,
              te_vals,
              alpha=0.20,
              linewidth=0.7
          )
  
          all_ne.append(ne_vals)
          all_te.append(te_vals)
  
      # Mean lines
      all_ne = np.array(all_ne)
      all_te = np.array(all_te)
  
      mean_ne = all_ne.mean(axis=0)
      mean_te = all_te.mean(axis=0)
  
      ax1.plot(
          generation,
          mean_ne,
          linewidth=2
      )
  
      ax2.plot(
          generation,
          mean_te,
          linewidth=2
      )
  
      # Axis labels
      ax1.set_xlabel("Generation")
      ax1.set_ylabel(r"$N_e$")
      ax2.set_ylabel("TE richness")
  
      ax1.set_title(f"{pop}: Ne and TE richness")
  
      # MSMC-like orientation
      ax1.invert_xaxis()
  
      # Same Ne axis across all plots
      ax1.set_ylim(0, global_ne_max * 1.05)
  
      # Optional: same TE axis across all plots too
      ax2.set_ylim(0, global_te_max * 1.05)
  
      # Aesthetics
      ax1.spines["top"].set_visible(False)
      ax2.spines["top"].set_visible(False)
      ax1.set_facecolor("white")
      ax1.grid(axis="y", color="0.9", linewidth=0.7)
  
      plt.tight_layout()
      plt.savefig(f"{pop}_Ne_vs_TErichness.png")
      plt.close()
