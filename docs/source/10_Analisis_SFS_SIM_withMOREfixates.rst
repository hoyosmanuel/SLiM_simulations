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
    
        result_rows = []
    
        # -------------------------------------------------
        # Process each TE_Type separately
        # Example: RNA_TE_p1, DNA_TE_p1, RNA_TE_p2, etc.
        # -------------------------------------------------
    
        for te_type in sorted(df["TE_Type"].dropna().unique()):
    
            df_type = df[df["TE_Type"] == te_type].copy()
    
            if df_type.empty:
                continue
    
            final_generation = df_type["Generation"].max()
    
            df_final_only = df_type[
                df_type["Generation"] == final_generation
            ].copy()
    
            if df_final_only.empty:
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
            final_df = final_df[
                final_df["Final_CARRIER_FREQ"] >= MIN_FREQ
            ].copy()
    
            if final_df.empty:
                continue
    
            final_df["Final_Frequency_Class"] = final_df[
                "Final_CARRIER_FREQ"
            ].apply(classify_final_frequency)
    
            final_df["Threshold_Used"] = final_df[
                "Final_Frequency_Class"
            ].apply(threshold_for_class)
    
            # -------------------------------------------------
            # For each TE, find stable threshold tick
            # -------------------------------------------------
    
            for _, row in final_df.iterrows():
    
                tag = row["TAG"]
                freq_class = row["Final_Frequency_Class"]
                threshold = row["Threshold_Used"]
    
                te_history = df_type[df_type["TAG"] == tag].copy()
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
                    # its threshold until the final generation of this TE_Type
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


3) Juntar las tablas
-------------------------------------------------------------------
Aqui juntamos la tabla anterior con la salida original de la simulacion

.. code-block:: python

    from pathlib import Path
    import re
    import pandas as pd
    
    # =========================
    # PATHS
    # =========================
    
    BASE_DIR = Path("/lustre/scratch/mhoyosro/project1/SLIM/entendiendo2_output")
    
    COUNT_DIR = Path(
        "/lustre/scratch/mhoyosro/project1/SLIM/entendiendo2_output/"
        "analisis/highfreq_unique_tables/generation_count_tables"
    )
    
    OUT_DIR = BASE_DIR / "merged_with_highfreq_TE_counts"
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    
    # =========================
    # FILE PATTERNS
    # =========================
    
    main_pattern = re.compile(r"entendiendo2_rep(\d+)\.txt$")
    
    count_pattern = re.compile(
        r"ENT2_\d+_(\d+)_highfreq_final_state_unique_generation_counts\.csv$"
    )
    
    # =========================
    # INDEX COUNT FILES BY REPLICATE
    # =========================
    
    count_files = {}
    
    for f in COUNT_DIR.glob("*_highfreq_final_state_unique_generation_counts.csv"):
        m = count_pattern.search(f.name)
        if m:
            rep = int(m.group(1))
            count_files[rep] = f
    
    print(f"Count files indexed: {len(count_files)}")
    
    # =========================
    # MERGE FILES
    # =========================
    
    merged_count = 0
    
    for main_file in sorted(BASE_DIR.glob("entendiendo2_rep*.txt")):
    
        m = main_pattern.search(main_file.name)
        if not m:
            continue
    
        rep = int(m.group(1))
    
        if rep not in count_files:
            print(f"WARNING: no count file found for replicate {rep}")
            continue
    
        count_file = count_files[rep]
    
        print(f"Merging replicate {rep}:")
        print(f"  main : {main_file.name}")
        print(f"  count: {count_file.name}")
    
        # Read main demographic/heterozygosity table
        main_df = pd.read_csv(main_file, sep="\t", engine="python")
    
        # Remove fully empty rows if present
        main_df = main_df.dropna(how="all")
    
        # Read high-frequency TE count table
        count_df = pd.read_csv(count_file)
    
        # Ensure Generation is integer in both
        main_df["Generation"] = main_df["Generation"].astype(int)
        count_df["Generation"] = count_df["Generation"].astype(int)
    
        # Check generation compatibility
        missing_in_counts = set(main_df["Generation"]) - set(count_df["Generation"])
        missing_in_main = set(count_df["Generation"]) - set(main_df["Generation"])
    
        if missing_in_counts:
            raise ValueError(
                f"Replicate {rep}: generations in main file missing from count file. "
                f"Example: {sorted(list(missing_in_counts))[:10]}"
            )
    
        if missing_in_main:
            print(
                f"NOTE: replicate {rep}: count file has extra generations not present "
                f"in main file. They will be ignored."
            )
    
        # Merge by Generation
        merged = main_df.merge(count_df, on="Generation", how="left")
    
        # Fill TE count columns with zero if needed
        te_count_cols = [
            c for c in merged.columns
            if (
                c.startswith("fixed_") or
                c.startswith("0p9_") or
                c.startswith("0p8_") or
                c.startswith("0p7_")
            )
        ]
    
        merged[te_count_cols] = merged[te_count_cols].fillna(0).astype(int)
    
        # Save output
        out_file = OUT_DIR / f"entendiendo2_rep{rep}_merged.txt"
        merged.to_csv(out_file, sep="\t", index=False)
    
        merged_count += 1
    
    print("Done.")
    print(f"Replicates merged: {merged_count}")
    print(f"Output written to: {OUT_DIR}")




4) Graficar todo lo que necesitamos en páneles simulando el repeatmasker output
--------------------------------------------------------------------------------

.. code-block:: python

    import pandas as pd
    import matplotlib.pyplot as plt
    import numpy as np
    from pathlib import Path
    from matplotlib.lines import Line2D
    from matplotlib.patches import Patch
    
    # =============================================================================
    # INPUT / OUTPUT
    # =============================================================================
    
    INPUT_DIR = Path("/lustre/scratch/mhoyosro/project1/SLIM/entendiendo2_output/merged_with_highfreq_TE_counts")
    OUTPUT_DIR = INPUT_DIR / "combined_panels_highfreq_TEs_split_aligned_only"
    OUTPUT_DIR.mkdir(exist_ok=True)
    
    files = sorted(INPUT_DIR.glob("entendiendo2_rep*_merged.txt"))
    
    print(f"Files found: {len(files)}")
    
    if len(files) == 0:
        raise FileNotFoundError("No merged files found.")
    
    # =============================================================================
    # SETTINGS
    # =============================================================================
    
    populations = ["p1", "p2", "p3", "p4"]
    
    NE_TYPE = "Ne_BOTH"
    
    BIN_SIZE = 100
    SPLIT_GENERATION = 1046
    
    DNA_COLOR = "red"
    RNA_COLOR = "blue"
    
    bar_width = BIN_SIZE
    alpha_bars = 0.12
    
    freq_prefixes = ["fixed", "0p9_1p0", "0p8_0p9", "0p7_0p8"]
    
    plt.rcParams.update({
        "figure.dpi": 120,
        "savefig.dpi": 600,
        "font.size": 11,
        "axes.labelsize": 12,
        "axes.titlesize": 14,
        "xtick.labelsize": 10,
        "ytick.labelsize": 10,
    })
    
    # =============================================================================
    # FUNCTIONS
    # =============================================================================
    
    def get_te_cols(pop):
        cols = []
        for prefix in freq_prefixes:
            cols.append(f"{prefix}_DNA_TEs_{pop}")
            cols.append(f"{prefix}_RNA_TEs_{pop}")
        return cols
    
    
    def make_split_aligned_edges(max_generation):
        left_edges = np.arange(SPLIT_GENERATION, 0, -BIN_SIZE)[::-1]
        right_edges = np.arange(
            SPLIT_GENERATION,
            max_generation + BIN_SIZE + 1,
            BIN_SIZE
        )
    
        edges = np.unique(np.concatenate([left_edges, right_edges]))
    
        if edges[0] > 1:
            edges = np.insert(edges, 0, 1)
    
        if edges[-1] < max_generation + 1:
            edges = np.append(edges, max_generation + 1)
    
        return edges
    
    
    def bin_dataframe_normal(df, census_col, ne_col, ratio_col):
    
        df = df.copy()
    
        df["Generation"] = pd.to_numeric(df["Generation"], errors="coerce")
        df = df.dropna(subset=["Generation"])
        df["Generation"] = df["Generation"].astype(int)
    
        df["Generation_bin"] = ((df["Generation"] - 1) // BIN_SIZE + 1) * BIN_SIZE
    
        binned = (
            df.groupby("Generation_bin")
            .agg({
                census_col: "mean",
                ne_col: "mean",
                ratio_col: "mean",
            })
            .reset_index()
            .rename(columns={"Generation_bin": "Generation"})
            .sort_values("Generation")
        )
    
        return binned
    
    
    def bin_dataframe_TE_split_aligned(df, te_cols, bin_edges):
    
        df = df.copy()
    
        df["Generation"] = pd.to_numeric(df["Generation"], errors="coerce")
        df = df.dropna(subset=["Generation"])
        df["Generation"] = df["Generation"].astype(int)
    
        df["Generation_bin"] = pd.cut(
            df["Generation"],
            bins=bin_edges,
            right=False,
            labels=bin_edges[:-1]
        )
    
        df = df.dropna(subset=["Generation_bin"])
        df["Generation_bin"] = df["Generation_bin"].astype(int)
    
        agg_dict = {c: "sum" for c in te_cols}
    
        binned = (
            df.groupby("Generation_bin", observed=True)
            .agg(agg_dict)
            .reset_index()
            .rename(columns={"Generation_bin": "Generation"})
            .sort_values("Generation")
        )
    
        return binned
    
    
    # =============================================================================
    # GLOBAL BIN EDGES
    # =============================================================================
    
    GLOBAL_XMAX = 0
    
    for f in files:
        tmp = pd.read_csv(f, sep="\t", usecols=["Generation"])
        GLOBAL_XMAX = max(GLOBAL_XMAX, tmp["Generation"].max())
    
    bin_edges = make_split_aligned_edges(GLOBAL_XMAX)
    
    print(f"GLOBAL_XMAX = {GLOBAL_XMAX}")
    print(f"BIN_SIZE = {BIN_SIZE}")
    print(f"SPLIT_GENERATION = {SPLIT_GENERATION}")
    
    # =============================================================================
    # GLOBAL LIMITS
    # =============================================================================
    
    GLOBAL_CENSUS_YMAX = 0
    GLOBAL_NE_YMAX = 0
    GLOBAL_RATIO_YMAX = 0
    GLOBAL_TE_YMAX = 0
    
    for f in files:
        for pop in populations:
    
            census_col = f"Census_{pop}"
            ne_col = f"{NE_TYPE}_{pop}"
            ratio_col = f"Gyllenhaal_ratio_{pop}"
            te_cols = get_te_cols(pop)
    
            usecols = ["Generation", census_col, ne_col, ratio_col] + te_cols
    
            df = pd.read_csv(f, sep="\t", usecols=usecols)
    
            binned_normal = bin_dataframe_normal(
                df,
                census_col,
                ne_col,
                ratio_col
            )
    
            census_vals = binned_normal[census_col].replace(0, np.nan)
            ne_vals = binned_normal[ne_col].replace(0, np.nan)
            ratio_vals = binned_normal[ratio_col].replace(0, np.nan)
    
            if census_vals.notna().any():
                GLOBAL_CENSUS_YMAX = max(GLOBAL_CENSUS_YMAX, census_vals.max())
    
            if ne_vals.notna().any():
                GLOBAL_NE_YMAX = max(GLOBAL_NE_YMAX, ne_vals.max())
    
            if ratio_vals.notna().any():
                GLOBAL_RATIO_YMAX = max(GLOBAL_RATIO_YMAX, ratio_vals.max())
    
            binned_te = bin_dataframe_TE_split_aligned(
                df,
                te_cols,
                bin_edges
            )
    
            dna_cols = [f"{prefix}_DNA_TEs_{pop}" for prefix in freq_prefixes]
            rna_cols = [f"{prefix}_RNA_TEs_{pop}" for prefix in freq_prefixes]
    
            dna_total = binned_te[dna_cols].fillna(0).sum(axis=1)
            rna_total = binned_te[rna_cols].fillna(0).sum(axis=1)
    
            te_total = dna_total + rna_total
            GLOBAL_TE_YMAX = max(GLOBAL_TE_YMAX, te_total.max())
    
    GLOBAL_CENSUS_YMAX *= 1.05
    GLOBAL_NE_YMAX *= 1.05
    GLOBAL_RATIO_YMAX *= 1.05
    GLOBAL_TE_YMAX = max(GLOBAL_TE_YMAX * 1.15, 1)
    
    print(f"GLOBAL_CENSUS_YMAX = {GLOBAL_CENSUS_YMAX}")
    print(f"GLOBAL_NE_YMAX = {GLOBAL_NE_YMAX}")
    print(f"GLOBAL_TE_YMAX = {GLOBAL_TE_YMAX}")
    print(f"GLOBAL_RATIO_YMAX = {GLOBAL_RATIO_YMAX}")
    
    # =============================================================================
    # ONE FIGURE PER POPULATION
    # =============================================================================
    
    for pop in populations:
    
        print(f"\nProcessing {pop}")
    
        census_col = f"Census_{pop}"
        ne_col = f"{NE_TYPE}_{pop}"
        ratio_col = f"Gyllenhaal_ratio_{pop}"
        te_cols = get_te_cols(pop)
    
        dna_cols = [f"{prefix}_DNA_TEs_{pop}" for prefix in freq_prefixes]
        rna_cols = [f"{prefix}_RNA_TEs_{pop}" for prefix in freq_prefixes]
    
        fig, (ax0, ax1, ax2, ax3) = plt.subplots(
            4, 1,
            figsize=(18, 14),
            sharex=True,
            constrained_layout=True
        )
    
        fig.patch.set_alpha(0)
    
        all_census = []
        all_ne = []
        all_ratio = []
    
        for f in files:
    
            usecols = ["Generation", census_col, ne_col, ratio_col] + te_cols
    
            df = pd.read_csv(f, sep="\t", usecols=usecols)
    
            # Normal binning for Census, Ne, and Gyllenhaal
            binned_normal = bin_dataframe_normal(
                df,
                census_col,
                ne_col,
                ratio_col
            ).set_index("Generation").sort_index()
    
            generation_normal = binned_normal.index
    
            census_vals = binned_normal[census_col].replace(0, np.nan)
            ne_vals = binned_normal[ne_col].replace(0, np.nan)
            ratio_vals = binned_normal[ratio_col].replace(0, np.nan)
    
            ax0.plot(
                generation_normal,
                census_vals,
                color="0.65",
                alpha=0.25,
                linewidth=0.6
            )
    
            ax1.plot(
                generation_normal,
                ne_vals,
                color="0.65",
                alpha=0.25,
                linewidth=0.6
            )
    
            ax3.plot(
                generation_normal,
                ratio_vals,
                color="0.65",
                alpha=0.25,
                linewidth=0.6
            )
    
            all_census.append(census_vals)
            all_ne.append(ne_vals)
            all_ratio.append(ratio_vals)
    
            # Split-aligned binning only for TEs
            binned_te = bin_dataframe_TE_split_aligned(
                df,
                te_cols,
                bin_edges
            ).set_index("Generation").sort_index()
    
            dna_total = binned_te[dna_cols].fillna(0).sum(axis=1)
            rna_total = binned_te[rna_cols].fillna(0).sum(axis=1)
    
            te_df = pd.DataFrame({
                "DNA": dna_total,
                "RNA": rna_total
            })
    
            te_df = te_df[(te_df["DNA"] > 0) | (te_df["RNA"] > 0)]
    
            if len(te_df) > 0:
    
                x = te_df.index
    
                ax2.bar(
                    x,
                    te_df["DNA"],
                    width=bar_width,
                    align="edge",
                    color=DNA_COLOR,
                    alpha=alpha_bars,
                    linewidth=0
                )
    
                ax2.bar(
                    x,
                    te_df["RNA"],
                    bottom=te_df["DNA"],
                    width=bar_width,
                    align="edge",
                    color=RNA_COLOR,
                    alpha=alpha_bars,
                    linewidth=0
                )
    
        # =========================================================================
        # MEAN LINES
        # =========================================================================
    
        mean_census = pd.concat(
            all_census,
            axis=1
        ).mean(axis=1, skipna=True).sort_index()
    
        mean_ne = pd.concat(
            all_ne,
            axis=1
        ).mean(axis=1, skipna=True).sort_index()
    
        mean_ratio = pd.concat(
            all_ratio,
            axis=1
        ).mean(axis=1, skipna=True).sort_index()
    
        ax0.plot(mean_census.index, mean_census, color="black", linewidth=2)
        ax1.plot(mean_ne.index, mean_ne, color="black", linewidth=2)
        ax3.plot(mean_ratio.index, mean_ratio, color="black", linewidth=2)
    
        # =========================================================================
        # LABELS
        # =========================================================================
    
        ax0.set_ylabel("Census")
        ax1.set_ylabel(r"$N_e$")
        ax2.set_ylabel(f"High-frequency TE events\nper {BIN_SIZE} generations")
        ax3.set_ylabel("Gyllenhaal ratio")
        ax3.set_xlabel("Generation")
    
        ax0.set_title(
            f"{pop}: Census, {NE_TYPE}, high-frequency TEs, and Gyllenhaal ratio "
            f"({BIN_SIZE}-generation bins; TEs split-aligned)"
        )
    
        # =========================================================================
        # SCALES
        # =========================================================================
    
        ax0.set_ylim(0, GLOBAL_CENSUS_YMAX)
        ax1.set_ylim(0, GLOBAL_NE_YMAX)
        ax2.set_ylim(0, GLOBAL_TE_YMAX)
        ax3.set_ylim(0, GLOBAL_RATIO_YMAX)
    
        for ax in (ax0, ax1, ax2, ax3):
            ax.set_xlim(GLOBAL_XMAX, 0)
            ax.spines["top"].set_visible(False)
            ax.spines["right"].set_visible(False)
            ax.set_facecolor("none")
            ax.grid(axis="y", color="0.9", linewidth=0.7)
    
        ax0.tick_params(axis="x", labelbottom=False)
        ax1.tick_params(axis="x", labelbottom=False)
        ax2.tick_params(axis="x", labelbottom=False)
    
        # =========================================================================
        # LEGENDS
        # =========================================================================
    
        ax0.legend(
            handles=[
                Line2D([0], [0], color="black", lw=2, label=f"Mean Census {pop}")
            ],
            frameon=False,
            loc="upper left",
            bbox_to_anchor=(1.01, 1.0)
        )
    
        ax1.legend(
            handles=[
                Line2D([0], [0], color="black", lw=2, label=f"Mean {NE_TYPE} {pop}")
            ],
            frameon=False,
            loc="upper left",
            bbox_to_anchor=(1.01, 1.0)
        )
    
        ax2.legend(
            handles=[
                Patch(facecolor=DNA_COLOR, alpha=0.6, label="DNA high-frequency TEs"),
                Patch(facecolor=RNA_COLOR, alpha=0.6, label="RNA high-frequency TEs"),
            ],
            frameon=False,
            loc="upper left",
            bbox_to_anchor=(1.01, 1.0)
        )
    
        ax3.legend(
            handles=[
                Line2D([0], [0], color="black", lw=2, label=f"Mean Gyllenhaal {pop}")
            ],
            frameon=False,
            loc="upper left",
            bbox_to_anchor=(1.01, 1.0)
        )
    
        # =========================================================================
        # SAVE
        # =========================================================================
    
        png_file = OUTPUT_DIR / f"{pop}_combined_panels_highfreq_TEs_split_aligned_binned{BIN_SIZE}.png"
        svg_file = OUTPUT_DIR / f"{pop}_combined_panels_highfreq_TEs_split_aligned_binned{BIN_SIZE}.svg"
        pdf_file = OUTPUT_DIR / f"{pop}_combined_panels_highfreq_TEs_split_aligned_binned{BIN_SIZE}.pdf"
    
        plt.savefig(png_file, bbox_inches="tight", dpi=600, transparent=True)
        plt.savefig(svg_file, bbox_inches="tight", transparent=True)
        plt.savefig(pdf_file, bbox_inches="tight", transparent=True)
    
        plt.close()
    
        print(f"Saved {pop}")
    
    print("\nDone.")
