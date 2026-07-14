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

2. Analisis de Anova y Tukey en R
-----------------------------------

  # ==============================================================================
  # ANÁLISIS DE DIFERENCIAS ENTRE POBLACIONES (ANOVA Y TUKEY)
  # ==============================================================================
  
  # 1. DEFINIR LA RUTA Y CARGAR LOS DATOS ----------------------------------------
  ruta_archivo <- "/Users/manuelhoyos/Desktop/AVANCES/tesis1.csv"
  
  # Leer el archivo CSV (asumiendo que usa coma ',' como separador)
  datos <- read.csv(ruta_archivo)
  
  # 2. PREPARACIÓN DE LAS VARIABLES ---------------------------------------------
  # Revisar los nombres de las columnas para asegurarnos de que R los lee bien
  names(datos)
  
  # Para asegurar que el código funcione, vamos a renombrar la cuarta columna 
  # a un nombre más seguro: "final_size"
  names(datos)[4] <- "final_size"
  
  # Convertir la columna 'Poblacion' en un "Factor". 
  # Esto le dice a R que p2, p3 y p4 son etiquetas de grupos y no texto plano.
  datos$Poblacion <- as.factor(datos$Poblacion)

  
  # 3. ANÁLISIS ESTADÍSTICO PRINCIPAL (ANOVA) -----------------------------------
  # Ejecutar el ANOVA de un factor. 
  # La fórmula significa: Evaluar el 'final_size' en función de la 'Poblacion'
  modelo_anova <- aov(final_size ~ Poblacion, data = datos)
  
  # Mostramos el resumen del ANOVA en la consola
  print("--- RESUMEN DEL ANOVA ---")
  summary(modelo_anova)
  
  # > CÓMO INTERPRETAR EL ANOVA:
  # Busca la columna "Pr(>F)". Si el valor es menor a 0.05 (ej. <2e-16 o 0.001),
  # significa que las poblaciones NO son iguales; hay diferencias reales.
  
  
  # 4. PRUEBA POST-HOC (COMPARACIÓN POR PAREJAS) --------------------------------
  # Como el ANOVA solo dice "hay diferencias", usamos Tukey para ver cuáles cambian.
  print("--- PRUEBA DE TUKEY (COMPARACIONES EN PAREJA) ---")
  resultado_tukey <- TukeyHSD(modelo_anova)
  print(resultado_tukey)
  
  # > CÓMO INTERPRETAR TUKEY:
  # Mira la última columna "p adj" (p-valor ajustado) para cada par:
  # - p3-p2: Si p adj < 0.05, p3 y p2 son significativamente diferentes.
  # - p4-p2: Si p adj < 0.05, p4 y p2 son significativamente diferentes.
  # - p4-p3: Si p adj < 0.05, p4 y p3 son significativamente diferentes.
  
  
  # 5. BONUS: VISUALIZACIÓN DE LOS DATOS (OPCIONAL) -----------------------------
  # Graficar un diagrama de caja (Boxplot) para tu reporte o tesis
  boxplot(final_size ~ Poblacion, data = datos,
          main = "Comparación del Tamaño Final por Población",
          xlab = "Población",
          ylab = "Tamaño Final",
          col = c("#99ffff", "#ff99ff", "#ffff99"))
