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
  from matplotlib.lines import Line2D
  
  files = sorted(glob.glob("DEC_3_rep*.merged.tsv"))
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
  # Global limits
  # -----------------------------
  global_xmax = 0
  global_census_max = 0
  global_ne_max = 0
  global_te_max = 0
  
  for f in files:
      df = pd.read_csv(f, sep="\t")
      global_xmax = max(global_xmax, df["Generation"].max())
  
      for pop in populations:
          census_col = f"Census_{pop}"
          ne_col = f"Ne_{pop}"
          dna_col = f"DNA_{pop}"
          rna_col = f"RNA_{pop}"
  
          census_vals = df[census_col].replace(0, np.nan).values
          ne_vals = df[ne_col].replace(0, np.nan).values
          dna_vals = df[dna_col].replace(0, np.nan).values
          rna_vals = df[rna_col].replace(0, np.nan).values
  
          if not np.all(np.isnan(census_vals)):
              global_census_max = max(global_census_max, np.nanmax(census_vals))
  
          if not np.all(np.isnan(ne_vals)):
              global_ne_max = max(global_ne_max, np.nanmax(ne_vals))
  
          if not np.all(np.isnan(dna_vals)):
              global_te_max = max(global_te_max, np.nanmax(dna_vals))
  
          if not np.all(np.isnan(rna_vals)):
              global_te_max = max(global_te_max, np.nanmax(rna_vals))
  
  CENSUS_YMAX = global_census_max * 1.05
  NE_YMAX = global_ne_max * 1.05
  TE_YMAX = global_te_max * 1.05
  
  # -----------------------------
  # Plot
  # -----------------------------
  for pop in populations:
      census_col = f"Census_{pop}"
      ne_col = f"Ne_{pop}"
      dna_col = f"DNA_{pop}"
      rna_col = f"RNA_{pop}"
  
      fig, (ax0, ax1, ax2) = plt.subplots(
          3, 1,
          figsize=(9, 9.5),
          sharex=True,
          constrained_layout=True
      )
  
      # Transparent figure
      fig.patch.set_alpha(0)
  
      all_census = []
      all_ne = []
      all_dna = []
      all_rna = []
  
      generation_ref = None
  
      for f in files:
          df = pd.read_csv(f, sep="\t")
  
          generation = df["Generation"].values
          generation_ref = generation
  
          census_vals = df[census_col].replace(0, np.nan).values
          ne_vals = df[ne_col].replace(0, np.nan).values
          dna_vals = df[dna_col].replace(0, np.nan).values
          rna_vals = df[rna_col].replace(0, np.nan).values
  
          # Replicates
          ax0.plot(generation, census_vals, color="0.65", alpha=0.25, linewidth=0.6)
          ax1.plot(generation, ne_vals, color="0.6", alpha=0.25, linewidth=0.6)
          ax2.plot(generation, dna_vals, color="pink", alpha=0.20, linewidth=0.6)
          ax2.plot(generation, rna_vals, color="skyblue", alpha=0.20, linewidth=0.6)
  
          all_census.append(census_vals)
          all_ne.append(ne_vals)
          all_dna.append(dna_vals)
          all_rna.append(rna_vals)
  
      all_census = np.array(all_census, dtype=float)
      all_ne = np.array(all_ne, dtype=float)
      all_dna = np.array(all_dna, dtype=float)
      all_rna = np.array(all_rna, dtype=float)
  
      mean_census = np.nanmean(all_census, axis=0)
      mean_ne = np.nanmean(all_ne, axis=0)
      mean_dna = np.nanmean(all_dna, axis=0)
      mean_rna = np.nanmean(all_rna, axis=0)
  
      # Mean lines
      ax0.plot(generation_ref, mean_census, color="black", linewidth=2)
      ax1.plot(generation_ref, mean_ne, color="black", linewidth=2)
      ax2.plot(generation_ref, mean_dna, color="red", linewidth=2)
      ax2.plot(generation_ref, mean_rna, color="blue", linewidth=2)
  
      # Labels
      ax0.set_ylabel("Census")
      ax1.set_ylabel(r"$N_e$")
      ax2.set_ylabel("TE counts")
      ax2.set_xlabel("Generations")
      ax0.set_title(f"{pop}: Census, Ne and TE dynamics")
  
      # Scales
      ax0.set_ylim(0, CENSUS_YMAX)
      ax1.set_ylim(0, NE_YMAX)
      ax2.set_ylim(0, TE_YMAX)
  
      # Right-to-left ending at 0
      ax0.set_xlim(global_xmax, 0)
      ax1.set_xlim(global_xmax, 0)
      ax2.set_xlim(global_xmax, 0)
  
      # Aesthetics
      for ax in (ax0, ax1, ax2):
          ax.spines["top"].set_visible(False)
          ax.spines["right"].set_visible(False)
          ax.set_facecolor("none")
          ax.grid(axis="y", color="0.9", linewidth=0.7)
  
      # Hide upper x labels
      ax0.tick_params(axis="x", labelbottom=False)
      ax1.tick_params(axis="x", labelbottom=False)
  
      # Legends outside
      census_legend = [
          Line2D([0], [0], color="black", lw=2, label="Mean census")
      ]
      ne_legend = [
          Line2D([0], [0], color="black", lw=2, label=r"Mean $N_e$")
      ]
      te_legend = [
          Line2D([0], [0], color="red", lw=2, label="DNA TEs"),
          Line2D([0], [0], color="blue", lw=2, label="RNA TEs")
      ]
  
      ax0.legend(
          handles=census_legend,
          frameon=False,
          loc="upper left",
          bbox_to_anchor=(1.01, 1.0)
      )
  
      ax1.legend(
          handles=ne_legend,
          frameon=False,
          loc="upper left",
          bbox_to_anchor=(1.01, 1.0)
      )
  
      ax2.legend(
          handles=te_legend,
          frameon=False,
          loc="upper left",
          bbox_to_anchor=(1.01, 1.0)
      )
  
      # Save transparent PNG
      plt.savefig(
          f"{pop}_Census_Ne_TE_panels.png",
          bbox_inches="tight",
          transparent=True
      )
  
      # Save vector SVG
      plt.savefig(
          f"{pop}_Census_Ne_TE_panels.svg",
          bbox_inches="tight",
          transparent=True
      )
  
      # Save vector PDF
      plt.savefig(
          f"{pop}_Census_Ne_TE_panels.pdf",
          bbox_inches="tight",
          transparent=True
      )
  
      plt.close()
