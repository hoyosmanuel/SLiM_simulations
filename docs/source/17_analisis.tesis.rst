1. Extraer el Ne calculado de Both
-----------------------------------

Esto saca el Ne basado en heterocigocisidad de cada una de las réplicas de las poblaciones.

.. code-block:: bash

  python3 - << 'EOF'
  import pandas as pd
  
  d = pd.read_csv("tesis1_final_Ne_by_rep.csv")
  
  summary = (
      d.assign(
          between_200_300=d["Ne_final"].between(200, 300)
      )
      .groupby("population")
      .agg(
          n=("Ne_final", "size"),
          n_between_200_300=("between_200_300", "sum"),
          proportion_between_200_300=("between_200_300", "mean"),
          median_Ne=("Ne_final", "median"),
      )
  )
  
  print(summary)
  EOF
