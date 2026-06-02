1) Extraer los TEs fijados
-----------------------------
Entonces la vaina es que he cometido un error conceptual porque me enfoqué en los TEs totalmente fijados y eso es no es realista por que un perfil de RepeatMasker puede tener TEs que no necesarimente están fijados en la población. Entonces voy a usar una aproximación arbiatraria.
la lógica es la siguiente:
Voy a buscar los TEs que al final de simulación alcanzan un fijación de 0.7 a 0.8 (sin llegar a 0.8) e identifico cuando ese grupo alcanzó por primera vez una frecuencia de 0.7, 
luego busco los TEs que al final de simulación alcanzan un fijación de 0.8 a 0.9 (sin llegar a 0.9) e identifico cuando ese grupo alcanzó por primera vez 0.8, 
luego busco los TEs que al final de simulación alcanzan un fijación de 0.9 a 1 (sin llegar a 1) e identifico cuando ese grupo alcanzó por primera vez la frecuencia de 0.9. 
Finalmente busco los TEs que al final de simulación alcanzan un fijación de 1 e identifico cuando ese grupo alcanzó por primera vez la frecuencia de 1. 

.. code-block:: python

    from pathlib import Path
    import pandas as pd
    import numpy as np
    
    # =========================
    # PATHS
    # =========================
    
    INPUT_DIR = Path("/lustre/scratch/mhoyosro/project1/SLIM/entendiendo2_output/analisis")
    
    OUTPUT_DIR = INPUT_DIR / "highfreq_unique_tables"
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    
    MIN_FREQ = 0.7
    FIXED_TOL = 1e-9
    
    combined_rows = []
    
    # =========================
    # FUNCTIONS
    # =========================
    
    def classify_final_frequency(freq):
        if np.isclose(freq, 1.0, atol=FIXED_TOL):
            return "fixed"
        elif 0.9 <= freq < 1.0:
            return "0.9-1.0"
        elif 0.8 <= freq < 0.9:
            return "0.8-0.9"
        elif 0.7 <= freq < 0.8:
            return "0.7-0.8"
        else:
            return "below_0.7"
    
    
    def threshold_for_class(freq_class):
        if freq_class == "fixed":
            return 1.0
        elif freq_class == "0.9-1.0":
            return 0.9
        elif freq_class == "0.8-0.9":
            return 0.8
        elif freq_class == "0.7-0.8":
            return 0.7
        else:
            return np.nan
    
    
    # =========================
    # PROCESS FILES
    # =========================
    
    for csvfile in sorted(INPUT_DIR.glob("*.csv")):
        print(f"Processing {csvfile.name}")
    
        df = pd.read_csv(csvfile)
    
        # Make sure columns have correct types
        df["Generation"] = df["Generation"].astype(int)
        df["TAG"] = df["TAG"].astype(int)
        df["CARRIER_FREQ"] = df["CARRIER_FREQ"].astype(float)
    
        if "FIXATION_TICK" in df.columns:
            df["FIXATION_TICK"] = df["FIXATION_TICK"].astype(int)
    
        final_generation = df["Generation"].max()
    
        # -------------------------------------------------
        # 1. Get final state of each TE
        # -------------------------------------------------
    
        df_sorted = df.sort_values(
            by=["TE_Type", "TAG", "Generation"],
            ascending=[True, True, True]
        )
    
        final_df = df_sorted.drop_duplicates(
            subset=["TE_Type", "TAG"],
            keep="last"
        ).copy()
    
        final_df = final_df.rename(columns={
            "Generation": "Final_Generation",
            "CARRIER_FREQ": "Final_CARRIER_FREQ"
        })
    
        # Keep only TEs ending at frequency >= 0.7
        final_df = final_df[final_df["Final_CARRIER_FREQ"] >= MIN_FREQ].copy()
    
        if final_df.empty:
            print(f"  No TEs with final frequency >= {MIN_FREQ}")
            continue
    
        # Classify by final frequency
        final_df["Final_Frequency_Class"] = final_df["Final_CARRIER_FREQ"].apply(
            classify_final_frequency
        )
    
        final_df["Threshold_Used"] = final_df["Final_Frequency_Class"].apply(
            threshold_for_class
        )
    
        # -------------------------------------------------
        # 2. For each TE, find first generation reaching
        #    its relevant threshold
        # -------------------------------------------------
    
        result_rows = []
    
        for _, row in final_df.iterrows():
    
            te_type = row["TE_Type"]
            tag = row["TAG"]
            freq_class = row["Final_Frequency_Class"]
            threshold = row["Threshold_Used"]
    
            te_history = df[
                (df["TE_Type"] == te_type) &
                (df["TAG"] == tag)
            ].copy()
    
            te_history = te_history.sort_values("Generation")
    
            if freq_class == "fixed":
                # Prefer recorded fixation tick if available and valid
                fixation_tick = row.get("FIXATION_TICK", -1)
    
                if pd.notna(fixation_tick) and int(fixation_tick) != -1:
                    threshold_tick = int(fixation_tick)
                else:
                    fixed_rows = te_history[
                        np.isclose(te_history["CARRIER_FREQ"], 1.0, atol=FIXED_TOL)
                    ]
                    if fixed_rows.empty:
                        continue
                    threshold_tick = int(fixed_rows["Generation"].iloc[0])
    
            else:
                threshold_rows = te_history[
                    te_history["CARRIER_FREQ"] >= threshold
                ]
    
                if threshold_rows.empty:
                    continue
    
                threshold_tick = int(threshold_rows["Generation"].iloc[0])
    
            outrow = row.copy()
            outrow["Threshold_Tick"] = threshold_tick
            outrow["Age_Since_Threshold"] = final_generation - threshold_tick
            outrow["SourceFile"] = csvfile.name
    
            result_rows.append(outrow)
    
        if not result_rows:
            print(f"  No valid high-frequency TEs after threshold search")
            continue
    
        df_unique = pd.DataFrame(result_rows)
    
        # -------------------------------------------------
        # 3. Save individual file
        # -------------------------------------------------
    
        outname = OUTPUT_DIR / f"{csvfile.stem}_highfreq_final_state_unique.csv"
        df_unique.to_csv(outname, index=False)
    
        combined_rows.append(df_unique)
    
    # =========================
    # COMBINE ALL REPLICATES
    # =========================
    
    if combined_rows:
        combined = pd.concat(combined_rows, ignore_index=True)
    
        combined_out = OUTPUT_DIR / "ALL_highfreq_final_state_unique_TEs.csv"
        combined.to_csv(combined_out, index=False)
    
        print("Done.")
        print(f"Individual files saved in: {OUTPUT_DIR}")
        print(f"Combined file: {combined_out}")
    else:
        print("No high-frequency TEs found in any file.")
