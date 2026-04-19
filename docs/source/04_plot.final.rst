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
  
  global_ne_max = 0
  global_te_max = 0
  global_xmin = np.inf
  global_xmax = -np.inf
  
  for f in files:
      df = pd.read_csv(f, sep="\t")
      global_xmin = min(global_xmin, df["Generation"].min())
      global_xmax = max(global_xmax, df["Generation"].max())
  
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
  
  NE_YMAX = global_ne_max * 1.05
  TE_YMAX = global_te_max * 1.05
  
  for pop in populations:
      ne_col = f"Ne_{pop}"
      dna_col = f"DNA_{pop}"
      rna_col = f"RNA_{pop}"
  
      fig, (ax1, ax2) = plt.subplots(
          2, 1,
          figsize=(9, 7),
          sharex=True,
          constrained_layout=True
      )
  
      all_ne = []
      all_dna = []
      all_rna = []
  
      for f in files:
          df = pd.read_csv(f, sep="\t")
  
          generation = df["Generation"].values
          ne_vals = df[ne_col].values
          dna_vals = df[dna_col].values
          rna_vals = df[rna_col].values
  
          ax1.plot(
              generation,
              ne_vals,
              color="0.6",
              alpha=0.25,
              linewidth=0.6
          )
  
          ax2.plot(
              generation,
              dna_vals,
              color="pink",
              alpha=0.20,
              linewidth=0.6
          )
  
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
  
      ax1.plot(
          generation,
          mean_ne,
          color="black",
          linewidth=2
      )
  
      ax2.plot(
          generation,
          mean_dna,
          color="red",
          linewidth=2
      )
  
      ax2.plot(
          generation,
          mean_rna,
          color="blue",
          linewidth=2
      )
  
      ax1.set_ylabel(r"$N_e$")
      ax2.set_ylabel("TE counts")
      ax2.set_xlabel("Generation")
      ax1.set_title(f"{pop}: Ne and TE dynamics")
  
      ax1.set_ylim(0, NE_YMAX)
      ax2.set_ylim(0, TE_YMAX)
  
      # Force MSMC-like orientation: right to left
      ax1.set_xlim(global_xmax, global_xmin)
      ax2.set_xlim(global_xmax, global_xmin)
  
      for ax in (ax1, ax2):
          ax.spines["top"].set_visible(False)
          ax.spines["right"].set_visible(False)
          ax.set_facecolor("white")
          ax.grid(axis="y", color="0.9", linewidth=0.7)
  
      ax1.tick_params(axis="x", labelbottom=False)
  
      ne_legend = [
          Line2D([0], [0], color="black", lw=2, label="Mean $N_e$")
      ]
      te_legend = [
          Line2D([0], [0], color="red", lw=2, label="TE type 1"),
          Line2D([0], [0], color="blue", lw=2, label="TE type 2")
      ]
  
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
  
      plt.savefig(f"{pop}_Ne_TE_panels.png", bbox_inches="tight")
      plt.close()
