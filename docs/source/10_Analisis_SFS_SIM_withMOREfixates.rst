1) Extraer los TEs fijados
-----------------------------
Como lo que me interesa es hacer una perfil similar al de repeatmasker, entonces voy a sacar los TEs fijados.

.. code-block:: python

    from pathlib import Path
    import pandas as pd
    
    INPUT_DIR = Path("/lustre/scratch/mhoyosro/project1/SLIM/entendiendo2_output/analisis")
    OUTPUT_DIR = INPUT_DIR / "fixed_unique_tables"
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    
    combined_rows = []
    
    for csvfile in sorted(INPUT_DIR.glob("*.csv")):
        print(f"Processing {csvfile.name}")
    
        df = pd.read_csv(csvfile)
    
        # Keep only fixed TEs with valid fixation tick
        df = df[
            (df["CARRIER_FREQ"] == 1) &
            (df["FIXATION_TICK"] != -1)
        ].copy()
    
        # Sort so the first row is the first observed fixation event
        df = df.sort_values(
            by=["TE_Type", "TAG", "Generation"],
            ascending=[True, True, True]
        )
    
        # Keep one row per TE identity
        df_unique = df.drop_duplicates(
            subset=["TE_Type", "TAG"],
            keep="first"
        ).copy()
    
        # Add replicate/file ID
        df_unique["SourceFile"] = csvfile.name
    
        # Save individual processed file
        outname = OUTPUT_DIR / f"{csvfile.stem}_fixed_unique.csv"
        df_unique.to_csv(outname, index=False)
    
        combined_rows.append(df_unique)
    
    # Combine all replicates into one file
    combined = pd.concat(combined_rows, ignore_index=True)
    
    combined_out = OUTPUT_DIR / "ALL_fixed_unique_TEs.csv"
    combined.to_csv(combined_out, index=False)
    
    print("Done.")
    print(f"Individual files saved in: {OUTPUT_DIR}")
    print(f"Combined file: {combined_out}")
