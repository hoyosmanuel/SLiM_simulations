1) Extraer los TEs fijados
-----------------------------
Entonces la vaina es que he cometido un error conceptual porque me enfoqué en los TEs totalmente fijados y eso es no es realista por que un perfil de RepeatMasker puede tener TEs que no necesarimente están fijados en la población. Entonces voy a usar una aproximación arbiatraria.
la lógica es la siguiente:
Voy a buscar los TEs que al final de simulación alcanzan un fijación de 0.7 a 0.8 (sin llegar a 0.8) e identifico cuando ese grupo alcanzó por primera vez una frecuencia de 0.7, 
luego busco los TEs que al final de simulación alcanzan un fijación de 0.8 a 0.9 (sin llegar a 0.9) e identifico cuando ese grupo alcanzó por primera vez 0.8, 
luego busco los TEs que al final de simulación alcanzan un fijación de 0.9 a 1 (sin llegar a 1) e identifico cuando ese grupo alcanzó por primera vez la frecuencia de 0.9. 
Finalmente busco los TEs que al final de simulación alcanzan un fijación de 1 e identifico cuando ese grupo alcanzó por primera vez la frecuencia de 1. 

El problema con esta aproximación es que cuando un TE llega a una frecuencia de 0.7 en un momento dado esa frecuencia puede descender en la siguiente generacion, entonces este codigo va a contar cuando se alcanza el umbral deseado y no se devuelve de ahi.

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
    
    # =========================
    # SETTINGS
    # =========================
    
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
    
        df["Generation"] = df["Generation"].astype(int)
        df["TAG"] = df["TAG"].astype(int)
        df["CARRIER_FREQ"] = df["CARRIER_FREQ"].astype(float)
    
        if "FIXATION_TICK" in df.columns:
            df["FIXATION_TICK"] = df["FIXATION_TICK"].astype(int)
    
        final_generation = df["Generation"].max()
    
        # -------------------------------------------------
        # 1. Keep only records from the true final generation
        # -------------------------------------------------
    
        df_final_only = df[df["Generation"] == final_generation].copy()
    
        if df_final_only.empty:
            print(f"  No records found at final generation {final_generation}")
            continue
    
        final_df = df_final_only.drop_duplicates(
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
    
        final_df["Final_Frequency_Class"] = final_df["Final_CARRIER_FREQ"].apply(
            classify_final_frequency
        )
    
        final_df["Threshold_Used"] = final_df["Final_Frequency_Class"].apply(
            threshold_for_class
        )
    
        # -------------------------------------------------
        # 2. For each TE, find stable threshold tick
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
    
            te_history = te_history.sort_values("Generation").copy()
    
            if freq_class == "fixed":
                fixation_tick = row.get("FIXATION_TICK", -1)
    
                if pd.notna(fixation_tick) and int(fixation_tick) != -1:
                    threshold_tick = int(fixation_tick)
                else:
                    fixed_rows = te_history[
                        np.isclose(
                            te_history["CARRIER_FREQ"],
                            1.0,
                            atol=FIXED_TOL
                        )
                    ]
    
                    if fixed_rows.empty:
                        continue
    
                    threshold_tick = int(fixed_rows["Generation"].iloc[0])
    
            else:
                # Interpretation B:
                # first generation from which the TE remains above
                # its threshold until the final generation
                te_history["below_threshold_after_this_point"] = (
                    te_history["CARRIER_FREQ"][::-1]
                    .lt(threshold)
                    .cummax()[::-1]
                )
    
                stable_rows = te_history[
                    (te_history["CARRIER_FREQ"] >= threshold) &
                    (~te_history["below_threshold_after_this_point"])
                ]
    
                if stable_rows.empty:
                    continue
    
                threshold_tick = int(stable_rows["Generation"].iloc[0])
    
            outrow = row.copy()
            outrow["Threshold_Tick"] = threshold_tick
            outrow["Age_Since_Threshold"] = final_generation - threshold_tick
            outrow["SourceFile"] = csvfile.name
    
            result_rows.append(outrow)
    
        if not result_rows:
            print("  No valid high-frequency TEs after threshold search")
            continue
    
        df_unique = pd.DataFrame(result_rows)
    
        outname = OUTPUT_DIR / f"{csvfile.stem}_highfreq_final_state_unique.csv"
        df_unique.to_csv(outname, index=False)
    
        combined_rows.append(df_unique)
    
    # =========================
    # COMBINE ALL REPLICATES
    # =========================
    
    if combined_rows:
        combined = pd.concat(combined_rows, ignore_index=True)
    
        combined_out = OUTPUT_DIR / "highfreq_unique_TEs.csv"
        combined.to_csv(combined_out, index=False)
    
        print("Done.")
        print(f"Individual files saved in: {OUTPUT_DIR}")
        print(f"Combined file: {combined_out}")
    else:
        print("No high-frequency TEs found in any file.")


2) convertir los datos anteriores en tablas de conteo con humbrales
-------------------------------------------------------------------

.. code-block:: python

    from pathlib import Path
    import pandas as pd
    
    # =============================================================================
    # INPUT / OUTPUT
    # =============================================================================
    
    INPUT_DIR = Path(
        "/lustre/scratch/mhoyosro/project1/SLIM/entendiendo2_output/"
        "analisis/highfreq_unique_tables"
    )
    
    OUTPUT_DIR = INPUT_DIR / "generation_count_tables"
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    
    # =============================================================================
    # SETTINGS
    # =============================================================================
    
    MAX_GENERATION = 5000
    
    populations = ["p1", "p2", "p3", "p4"]
    te_classes = ["RNA", "DNA"]
    
    freq_classes = ["fixed", "0.9-1.0", "0.8-0.9", "0.7-0.8"]
    
    # =============================================================================
    # PROCESS EACH HIGH-FREQUENCY UNIQUE FILE
    # =============================================================================
    
    files = sorted(INPUT_DIR.glob("*_highfreq_final_state_unique.csv"))
    
    print(f"Files found: {len(files)}")
    
    if len(files) == 0:
        raise FileNotFoundError(
            f"No *_highfreq_final_state_unique.csv files found in {INPUT_DIR}"
        )
    
    for csvfile in files:
    
        print(f"Processing {csvfile.name}")
    
        df = pd.read_csv(csvfile)
    
        required_cols = [
            "Threshold_Tick",
            "TE_Type",
            "Final_Frequency_Class"
        ]
    
        missing_cols = [c for c in required_cols if c not in df.columns]
    
        if missing_cols:
            raise ValueError(
                f"{csvfile.name} is missing required columns: {missing_cols}"
            )
    
        # Use Threshold_Tick as the generation where the TE enters
        # its final frequency class
        df["Generation"] = df["Threshold_Tick"].astype(int)
    
        # Extract TE class and population from TE_Type
        # Example: RNA_TE_p3 -> TE_CLASS = RNA, POP = p3
        df["TE_CLASS"] = df["TE_Type"].str.extract(r"^(RNA|DNA)_TE")
        df["POP"] = df["TE_Type"].str.extract(r"_(p[1-4])$")
    
        # Remove malformed rows, if any
        df = df.dropna(subset=["TE_CLASS", "POP"]).copy()
    
        # Keep only expected final frequency classes
        df["Final_Frequency_Class"] = df["Final_Frequency_Class"].astype(str)
    
        df = df[df["Final_Frequency_Class"].isin(freq_classes)].copy()
    
        # Keep only generations inside expected range
        df = df[
            (df["Generation"] >= 1) &
            (df["Generation"] <= MAX_GENERATION)
        ].copy()
    
        # Count number of TEs per generation / population / class / frequency class
        counts = (
            df.groupby(
                ["Generation", "POP", "TE_CLASS", "Final_Frequency_Class"]
            )
            .size()
            .reset_index(name="count")
        )
    
        # Create full generation table
        out = pd.DataFrame({"Generation": range(1, MAX_GENERATION + 1)})
    
        for pop in populations:
            for te_class in te_classes:
                for freq_class in freq_classes:
    
                    safe_freq_class = (
                        freq_class
                        .replace(".", "p")
                        .replace("-", "_")
                    )
    
                    colname = f"{safe_freq_class}_{te_class}_TEs_{pop}"
    
                    tmp = counts[
                        (counts["POP"] == pop) &
                        (counts["TE_CLASS"] == te_class) &
                        (counts["Final_Frequency_Class"] == freq_class)
                    ][["Generation", "count"]].rename(
                        columns={"count": colname}
                    )
    
                    out = out.merge(tmp, on="Generation", how="left")
    
        # Replace missing values with zero
        te_cols = [c for c in out.columns if c != "Generation"]
        out[te_cols] = out[te_cols].fillna(0).astype(int)
    
        # Save
        outfile = OUTPUT_DIR / f"{csvfile.stem}_generation_counts.csv"
        out.to_csv(outfile, index=False)
    
    print("Done.")
    print(f"Saved tables in: {OUTPUT_DIR}")
