III. analizar la salida de los datos
====================================

1) los datos que salieron
---------------------------

a mi me salieron todos estos archivos:

.. code-block:: bash

  DEC_3_rep1.txt
  DEC_3_rep10.txt
  DEC_3_rep100.tx
  DEC_3_rep11.txt
  DEC_3_rep12.txt
  DEC_3_rep13.txt
  DEC_3_rep14.txt
  DEC_3_rep15.txt
  DEC_3_rep16.txt
  DEC_3_rep17.txt
  DEC_3_rep18.txt
  DEC_3_rep19.txt
  DEC_3_rep2.txt
  DEC_3_rep20.txt
  DEC_3_rep21.txt
  DEC_3_rep22.txt
  DEC_3_rep23.txt
  DEC_3_rep24.txt
  DEC_3_rep25.txt
  DEC_3_rep26.txt
  DEC_3_rep27.txt
  DEC_3_rep28.txt
  DEC_3_rep29.txt
  DEC_3_rep3.txt
  DEC_3_rep30.txt
  DEC_3_rep31.txt
  DEC_3_rep32.txt
  DEC_3_rep33.txt
  DEC_3_rep34.txt
  DEC_3_rep35.txt
  DEC_3_rep36.txt
  DEC_3_rep37.txt
  DEC_3_rep38.txt
  DEC_3_rep39.txt
  DEC_3_rep4.txt
  DEC_3_rep40.txt
  DEC_3_rep41.txt
  DEC_3_rep42.txt
  DEC_3_rep43.txt
  DEC_3_rep44.txt
  DEC_3_rep45.txt
  DEC_3_rep46.txt
  DEC_3_rep47.txt
  DEC_3_rep48.txt
  DEC_3_rep49.txt
  DEC_3_rep5.txt
  DEC_3_rep50.txt
  DEC_3_rep51.txt
  DEC_3_rep52.txt
  DEC_3_rep53.txt
  DEC_3_rep54.txt
  DEC_3_rep55.txt
  DEC_3_rep56.txt
  DEC_3_rep57.txt
  DEC_3_rep58.txt
  DEC_3_rep59.txt
  DEC_3_rep6.txt
  DEC_3_rep60.txt
  DEC_3_rep61.txt
  DEC_3_rep62.txt
  DEC_3_rep63.txt
  DEC_3_rep64.txt
  DEC_3_rep65.txt
  DEC_3_rep66.txt
  DEC_3_rep67.txt
  DEC_3_rep68.txt
  DEC_3_rep69.txt
  DEC_3_rep7.txt
  DEC_3_rep70.txt
  DEC_3_rep71.txt
  DEC_3_rep72.txt
  DEC_3_rep73.txt
  DEC_3_rep74.txt
  DEC_3_rep75.txt
  DEC_3_rep76.txt
  DEC_3_rep77.txt
  DEC_3_rep78.txt
  DEC_3_rep79.txt
  DEC_3_rep8.txt
  DEC_3_rep80.txt
  DEC_3_rep81.txt
  DEC_3_rep82.txt
  DEC_3_rep83.txt
  DEC_3_rep84.txt
  DEC_3_rep85.txt
  DEC_3_rep86.txt
  DEC_3_rep87.txt
  DEC_3_rep88.txt
  DEC_3_rep89.txt
  DEC_3_rep9.txt
  DEC_3_rep90.txt
  DEC_3_rep91.txt
  DEC_3_rep92.txt
  DEC_3_rep93.txt
  DEC_3_rep94.txt
  DEC_3_rep95.txt
  DEC_3_rep96.txt
  DEC_3_rep97.txt
  DEC_3_rep98.txt
  DEC_3_rep99.txt


2) Limpiar los datos
--------------------------

En todos los archivos resultantes voy a reemplazar estos valores por el numero 0

.. codel-block:: bash

  p1.census=0
  p2.Ne=0	
  p3.census=0	
  p3.Ne=0	
  p4.census=0	
  p4.Ne=0
  p1.Ne=0

.. code-block:: bash
  
  sed -i \
  -e 's/p1.census=0/0/g' \
  -e 's/p2.Ne=0/0/g' \
  -e 's/p2.census=0/0/g' \
  -e 's/p3.census=0/0/g' \
  -e 's/p3.Ne=0/0/g' \
  -e 's/p4.census=0/0/g' \
  -e 's/p4.Ne=0/0/g' \
  -e 's/p1.Ne=0/0/g' \
  DEC_3_rep*.txt

3) Visualizar los tamaños efectivos
-----------------------------------

Es mas práctico hacer una sola tabla con los datos así que vamos a usar python para eso

.. code-block:: python

  #En mi caso ten my python de conda en este ambiente así que tengo que activarlo primero
  . $HOME/conda/etc/profile.d/conda.sh
  conda activate biopython
  ipython

  import pandas as pd
  import matplotlib.pyplot as plt
  import glob
  import numpy as np
  
  files = sorted(glob.glob("DEC_3_rep*.txt"))
  populations = ["Ne_p1", "Ne_p2", "Ne_p3", "Ne_p4"]
  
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
  
  for pop in populations:
      fig, ax = plt.subplots(figsize=(9, 5))
      all_vals = []
  
      for f in files:
          df = pd.read_csv(f, sep="\t")
          generation = df["Generation"].values
          y = df[pop].values
  
          # réplicas: gris más definido
          ax.plot(
              generation,
              y,
              color="0.6",      # Grey color mild
              alpha=0.25,       # visibility
              linewidth=0.7
          )
  
          all_vals.append(y)
  
      all_vals = np.array(all_vals)
      mean_vals = all_vals.mean(axis=0)
  
      # MEAN: color black 
      ax.plot(
          generation,
          mean_vals,
          color="black",
          linewidth=2
      )
  
      # Details in the stetic
      ax.set_xlabel("Generation")
      ax.set_ylabel(r"$N_e$")
      ax.set_title(pop)
  
      # No borders
      ax.spines["top"].set_visible(False)
      ax.spines["right"].set_visible(False)
  
      # white background
      ax.set_facecolor("white")
  
      # grid 
      ax.grid(axis="y", color="0.9", linewidth=0.7)
  
      plt.tight_layout()
      plt.savefig(f"{pop}_all_replicates_mean.png")
      plt.close()


3) Visualizar el cambio en TEs
-----------------------------------
