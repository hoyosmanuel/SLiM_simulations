
=====================================================

1) Replotear extrayendo tablas
------------------------

.. code-block:: bash

  plot_tesis1_complete_9x3_prevalent_origins_export_summaries.py

.. code-block:: bash

  #!/usr/bin/env python3
  from pathlib import Path
  import re
  import numpy as np
  import pandas as pd
  import matplotlib.pyplot as plt
  from matplotlib.lines import Line2D
  from matplotlib.patches import Patch
  
  BASE = Path("/lustre/scratch/mhoyosro/project1/SLIM/tesis1_output")
  MERGED_DIR = BASE / "merged_with_prevalent_TE_origins"
  COAL_FILE = BASE / "pair_coalescence_Ne_50gen_allreps.csv"
  OUT_DIR = BASE / "figures_combined_prevalent_origins"
  OUT_DIR.mkdir(parents=True, exist_ok=True)
  OUT = OUT_DIR / "tesis1_complete_9x3_prevalent_origins"
  
  GEN_FINAL = 5000
  SPLIT = 1046
  BIN = 50
  TE_LOG_TRANSFORM = True
  NREP = 100
  MIN_VALID_COALESCENCE_REPLICATES = 10
  POPS = ["p2", "p3", "p4"]
  TE_CLASSES = ["DNA", "RNA", "LTR", "SINE"]
  PREFIXES = ["fixed", "0p9_1p0", "0p8_0p9", "0p7_0p8"]
  
  TE_COLORS = {
      "DNA": "#D8C9A3",
      "RNA": "#4E79A7",
      "LTR": "#76B7B2",
      "SINE": "#B07AA1",
  }
  ANCESTRAL = "#D62728"
  DESCENDANT = "black"
  INTERVAL = "lightgray"
  SPLIT_COLOR = "#666666"
  
  COLS = {
      "p1": ("Census_p1", "Ne_BOTH_p1"),
      "p2": ("Census_p2", "Ne_BOTH_p2"),
      "p3": ("Census_p3", "Ne_BOTH_p3"),
      "p4": ("Census_p4", "Ne_BOTH_p4"),
  }
  
  def repnum(path):
      m = re.search(r"rep(\d+)", path.name)
      if not m:
          raise ValueError(f"Cannot extract replicate from {path.name}")
      return int(m.group(1))
  
  def q(x, p):
      a = pd.to_numeric(x, errors="coerce").to_numpy(float)
      a = a[np.isfinite(a)]
      return np.nan if a.size == 0 else float(np.quantile(a, p))
  
  def summarize(df, x, y):
      return (df.groupby(x, as_index=False)
              .agg(median=(y, "median"), mean=(y, "mean"),
                   lo=(y, lambda z: q(z, .025)),
                   hi=(y, lambda z: q(z, .975)),
                   n=(y, "count"))
              .sort_values(x))
  
  def bin_edges():
      left = np.arange(SPLIT, 0, -BIN)[::-1]
      right = np.arange(SPLIT, GEN_FINAL + BIN + 1, BIN)
      e = np.unique(np.r_[left, right]).astype(float)
      if e[0] > 1:
          e = np.r_[1., e]
      if e[-1] < GEN_FINAL + 1:
          e = np.r_[e, float(GEN_FINAL + 1)]
      return e
  
  EDGES = bin_edges()
  
  def add_bin(df):
      d = df.copy()
      d["Generation"] = pd.to_numeric(d["Generation"], errors="coerce")
      d = d.dropna(subset=["Generation"])
      d["Generation"] = d["Generation"].astype(int)
      d["_left"] = pd.cut(d["Generation"], EDGES, right=False,
                          labels=EDGES[:-1], include_lowest=True)
      d = d.dropna(subset=["_left"])
      d["Generation_bin"] = d["_left"].astype(float) + BIN / 2
      d["Generation_bin"] = d["Generation_bin"].clip(upper=GEN_FINAL)
      return d
  
  def ratio_col(columns, pop):
      for c in [f"TE_to_neutral_heterozygosity_ratio_{pop}",
                f"Gyllenhaal_ratio_{pop}"]:
          if c in columns:
              return c
      raise RuntimeError(f"No ratio column found for {pop}")
  
  def te_cols(pop, te):
      return [f"{p}_{te}_TEs_{pop}" for p in PREFIXES]
  
  def shannon(row):
      a = np.asarray(row, float)
      a = a[np.isfinite(a) & (a > 0)]
      if a.size == 0 or a.sum() <= 0:
          return np.nan
      p = a / a.sum()
      return float(-(p * np.log(p)).sum())
  
  def prepare_demo(raw, rep, pop):
      ac, an = COLS["p1"]
      dc, dn = COLS[pop]
      a = raw.loc[raw.Generation < SPLIT, ["Generation", ac, an]].copy()
      a.columns = ["Generation", "census", "Ne_H"]
      a["phase"] = "ancestral"
      d = raw.loc[raw.Generation >= SPLIT + 1, ["Generation", dc, dn]].copy()
      d.columns = ["Generation", "census", "Ne_H"]
      d["phase"] = "descendant"
      z = add_bin(pd.concat([a, d], ignore_index=True))
      z["rep"], z["population"] = rep, pop
      return (z.groupby(["rep", "population", "phase", "Generation_bin"],
                        as_index=False, observed=True)
               .agg(census=("census", "mean"), Ne_H=("Ne_H", "mean")))
  
  def prepare_te(raw, rep, pop):
      """
      Prepare TE-origin summaries for one descendant-conditioned lineage.
  
      Columns ending in the destination population (for example, *_TEs_p2)
      contain counts of TEs that are prevalent in that destination at
      generation 5000, but each TE is placed only at its recorded ORIGIN_TICK.
      The same destination-conditioned columns are therefore used on both
      sides of the split, allowing origins in ancestral p1 and in the selected
      descendant population to be represented in one continuous trajectory.
  
      The TE-to-neutral heterozygosity ratio is different: it describes the
      population that physically exists at each generation, so the ancestral
      phase uses p1 and the descendant phase uses the selected descendant.
      """
  
      pieces = []
  
      for phase, ratio_source_pop, mask in [
          ("ancestral", "p1", raw.Generation < SPLIT),
          ("descendant", pop, raw.Generation >= SPLIT + 1),
      ]:
          rc = ratio_col(raw.columns.tolist(), ratio_source_pop)
          part = raw.loc[mask, ["Generation", rc]].copy()
          part = part.rename(columns={rc: "ratio"})
  
          # Prevalent-TE origin counts: use the destination-conditioned
          # columns throughout the complete ancestral-to-descendant trajectory.
          for te in TE_CLASSES:
              needed = te_cols(pop, te)
              missing = [c for c in needed if c not in raw.columns]
  
              if missing:
                  raise RuntimeError(
                      f"Missing destination-conditioned columns for "
                      f"{pop}/{te}: {missing}"
                  )
  
              part[te] = (
                  raw.loc[mask, needed]
                  .apply(pd.to_numeric, errors="coerce")
                  .fillna(0)
                  .sum(axis=1)
                  .to_numpy()
              )
  
          part["phase"] = phase
          pieces.append(part)
  
      z = add_bin(pd.concat(pieces, ignore_index=True))
      z["rep"], z["population"] = rep, pop
  
      agg = {te: "sum" for te in TE_CLASSES}
      agg["ratio"] = "mean"
  
      z = (
          z.groupby(
              ["rep", "population", "phase", "Generation_bin"],
              as_index=False,
              observed=True,
          )
          .agg(agg)
      )
  
      z["Shannon"] = z[TE_CLASSES].apply(shannon, axis=1)
  
      return z
  
  def style(ax):
      ax.spines["top"].set_visible(False)
      ax.spines["right"].set_visible(False)
      ax.grid(axis="y", lw=.5, alpha=.22)
      ax.tick_params(direction="out", labelsize=8, length=3.5)
      ax.axvline(SPLIT, ls="--", lw=1.05, color=SPLIT_COLOR, zorder=9)
      ax.set_xlim(GEN_FINAL, 0)
  
  demo_files = sorted(BASE.glob("tesis1_rep*.txt"), key=repnum)
  merged_files = sorted(
      MERGED_DIR.glob("tesis1_rep*_merged_prevalent_origins.txt"),
      key=repnum,
  )
  if len(demo_files) != NREP or len(merged_files) != NREP:
      raise RuntimeError(f"Expected {NREP} files; found demo={len(demo_files)}, merged={len(merged_files)}")
  demo_map = {repnum(p): p for p in demo_files}
  merged_map = {repnum(p): p for p in merged_files}
  
  all_demo, all_te, founders = [], [], []
  for rep in range(1, NREP + 1):
      print(f"Reading replicate {rep}")
      d = pd.read_csv(demo_map[rep], sep="\t")
      m = pd.read_csv(merged_map[rep], sep="\t")
      for x in [d, m]:
          x["Generation"] = pd.to_numeric(x["Generation"], errors="coerce")
          x.dropna(subset=["Generation"], inplace=True)
          x["Generation"] = x["Generation"].astype(int)
      for pop in POPS:
          all_demo.append(prepare_demo(d, rep, pop))
          all_te.append(prepare_te(m, rep, pop))
          fc, fn = COLS[pop]
          f = d.loc[d.Generation == SPLIT, [fc, fn]]
          founders.append({"rep": rep, "population": pop,
                           "census": np.nan if f.empty else f.iloc[0][fc],
                           "Ne_H": np.nan if f.empty else f.iloc[0][fn]})
  
  demo = pd.concat(all_demo, ignore_index=True)
  te = pd.concat(all_te, ignore_index=True)
  founders = pd.DataFrame(founders)
  
  coal = pd.read_csv(COAL_FILE)
  
  for c in ["rep", "generation_slim", "Ne_coal"]:
      coal[c] = pd.to_numeric(coal[c], errors="coerce")
  
  # Preserve undefined Ne_coal values. They are required to calculate how many
  # independent replicates support each temporal bin. Only rows lacking the
  # replicate, population, or generation identifiers are discarded.
  coal = coal.replace([np.inf, -np.inf], np.nan)
  coal = coal.dropna(subset=["rep", "population", "generation_slim"])
  
  coal = coal[
      coal.population.isin(POPS)
      & coal.generation_slim.between(0, GEN_FINAL)
      & (coal.Ne_coal.isna() | (coal.Ne_coal > 0))
  ].copy()
  
  coal["rep"] = coal["rep"].astype(int)
  
  S = {}
  for pop in POPS:
      dp = demo[demo.population == pop].copy()
      tp = te[te.population == pop].copy()
      cp = coal[coal.population == pop].copy()
      S[pop] = {
          "demo": dp, "te": tp, "coal": cp,
          "census": summarize(dp, "Generation_bin", "census"),
          "neh": summarize(dp, "Generation_bin", "Ne_H"),
          "coal_s": summarize(cp, "generation_slim", "Ne_coal"),
          "shannon": summarize(tp, "Generation_bin", "Shannon"),
          "ratio": summarize(tp, "Generation_bin", "ratio"),
      }
      for cls in TE_CLASSES:
          S[pop][cls] = summarize(tp, "Generation_bin", cls)
  
      # Export the complete support diagnostic before masking the plotted curve.
      diagnostic_file = OUT_DIR / f"tesis1_{pop}_coalescence_support_prevalent_origins.csv"
      S[pop]["coal_s"].to_csv(diagnostic_file, index=False)
      print(f"Coalescence diagnostic: {diagnostic_file}")
  
  
  # =============================================================================
  # EXPORT SUMMARY TABLES FOR THE GAM SYNCHRONY ANALYSIS
  # =============================================================================
  
  SUMMARY_DIR = OUT_DIR / "summary_tables"
  SUMMARY_DIR.mkdir(parents=True, exist_ok=True)
  
  for pop in POPS:
      shannon_file = (
          SUMMARY_DIR
          / f"S1_{pop}_shannon_summary.csv"
      )
  
      coalescence_file = (
          SUMMARY_DIR
          / f"S1_{pop}_coalescence_summary_supported.csv"
      )
  
      # Shannon diversity calculated from prevalent-TE origin events
      # within each 50-generation bin.
      S[pop]["shannon"].to_csv(
          shannon_file,
          index=False,
      )
  
      # Retain only coalescence bins supported by at least the minimum
      # number of finite replicate estimates.
      coalescence_supported = S[pop]["coal_s"].copy()
  
      coalescence_supported = coalescence_supported[
          coalescence_supported["n"]
          >= MIN_VALID_COALESCENCE_REPLICATES
      ].copy()
  
      coalescence_supported.to_csv(
          coalescence_file,
          index=False,
      )
  
      print(f"Shannon summary: {shannon_file}")
      print(f"Supported coalescence summary: {coalescence_file}")
  
  
  census_ylim = max(1000, q(demo.census, .995) * 1.08)
  neh_ylim = max(500, q(demo.Ne_H, .995) * 1.08)
  coal_ylim = 600
  # The TE panels show the number of origin events within each 50-generation
  # bin. A log10(events + 1) transformation is used because many bins contain
  # zero origin events; this preserves zeros and keeps a common transformed
  # Y scale for DNA, RNA, LTR, and SINE.
  te_raw_upper = max(
      S[p][c].hi.max()
      for p in POPS
      for c in TE_CLASSES
  )
  
  if TE_LOG_TRANSFORM:
      te_ylim = max(1.0, np.log10(te_raw_upper + 1.0) * 1.12)
  else:
      te_ylim = max(1.0, te_raw_upper * 1.12)
  shan_ylim = np.log(4) * 1.05
  pos_ratio = te.loc[te.ratio > 0, "ratio"]
  if pos_ratio.empty:
      raise RuntimeError("No positive ratio values")
  ratio_lo = max(pos_ratio.min() * .8, 1e-6)
  ratio_hi = max(pos_ratio.quantile(.995) * 1.25, ratio_lo * 10)
  
  fig, axes = plt.subplots(
      9, 3, figsize=(17, 22), sharex=True, sharey="row",
      gridspec_kw={"height_ratios": [1, 1.05, 1.1, .78, .78, .78, .78, .82, .92],
                   "hspace": .09, "wspace": .10})
  
  for j, pop in enumerate(POPS):
      D = S[pop]
      axc, axh, axcoal = axes[0,j], axes[1,j], axes[2,j]
      te_axes = {c: axes[3+i,j] for i,c in enumerate(TE_CLASSES)}
      axs, axr = axes[7,j], axes[8,j]
  
      cs = D["census"]
      ca, cd = cs[cs.Generation_bin < SPLIT], cs[cs.Generation_bin > SPLIT]
      axc.plot(ca.Generation_bin, ca["median"], color=ANCESTRAL, lw=2)
      axc.plot(cd.Generation_bin, cd["median"], color=DESCENDANT, lw=2)
      fm = founders.loc[founders.population == pop, "census"].median()
      if np.isfinite(fm):
          axc.scatter([SPLIT], [fm], s=25, facecolor="white",
                      edgecolor=DESCENDANT, zorder=10)
      axc.set_ylim(0, census_ylim)
      axc.set_title(f"Simulation 1 - {pop}", fontsize=12, fontweight="bold")
      axc.text(.16,.89,pop,transform=axc.transAxes,ha="center",va="top",fontsize=9)
      axc.text(.90,.89,"p1",transform=axc.transAxes,ha="center",va="top",
               fontsize=9,color=ANCESTRAL,fontweight="bold")
  
      for _, r in D["demo"].groupby("rep"):
          axh.plot(r.Generation_bin, r.Ne_H, color="gray", lw=.3, alpha=.035)
      hs = D["neh"]
      axh.fill_between(hs.Generation_bin, hs.lo, hs.hi, color=INTERVAL, alpha=.52)
      ha, hd = hs[hs.Generation_bin < SPLIT], hs[hs.Generation_bin > SPLIT]
      axh.plot(ha.Generation_bin, ha["median"], color=ANCESTRAL, lw=1.8)
      axh.plot(hd.Generation_bin, hd["median"], color=DESCENDANT, lw=1.8)
      axh.set_ylim(0, neh_ylim)
  
      for _, r in D["coal"].groupby("rep"):
          axcoal.step(r.generation_slim, r.Ne_coal, where="mid",
                      color="gray", lw=.34, alpha=.05)
      cs2 = D["coal_s"].copy()
  
      # Display the coalescence summary only where at least 10% of the
      # simulations (10 of 100 replicates) yield a finite estimate. Both the
      # median and its 95% interval are masked using the same support criterion.
      supported = cs2["n"] >= MIN_VALID_COALESCENCE_REPLICATES
      cs2.loc[~supported, ["median", "lo", "hi"]] = np.nan
  
      axcoal.fill_between(
          cs2.generation_slim,
          cs2.lo,
          cs2.hi,
          step="mid",
          color=INTERVAL,
          alpha=.5,
      )
  
      axcoal.step(
          cs2.generation_slim,
          cs2["median"],
          where="mid",
          color=DESCENDANT,
          lw=1.8,
      )
  
      axcoal.set_ylim(0, coal_ylim)
  
      for cls in TE_CLASSES:
          a = te_axes[cls]
          ss = D[cls]
  
          if TE_LOG_TRANSFORM:
              te_mean_plot = np.log10(ss["mean"].to_numpy(dtype=float) + 1.0)
              te_lo_plot = np.log10(ss.lo.to_numpy(dtype=float) + 1.0)
              te_hi_plot = np.log10(ss.hi.to_numpy(dtype=float) + 1.0)
          else:
              te_mean_plot = ss["mean"].to_numpy(dtype=float)
              te_lo_plot = ss.lo.to_numpy(dtype=float)
              te_hi_plot = ss.hi.to_numpy(dtype=float)
  
          a.fill_between(
              ss.Generation_bin,
              te_lo_plot,
              te_hi_plot,
              step="mid",
              color=TE_COLORS[cls],
              alpha=.20,
          )
  
          a.bar(
              ss.Generation_bin,
              te_mean_plot,
              width=BIN*.82,
              color=TE_COLORS[cls],
              edgecolor="black",
              linewidth=.2,
          )
  
          # Identical Y-axis limits for all four TE classes and all populations.
          a.set_ylim(0, te_ylim)
  
      ss = D["shannon"]
      axs.fill_between(ss.Generation_bin, ss.lo, ss.hi, color=".78", alpha=.35)
      axs.scatter(ss.Generation_bin, ss["mean"], s=12, color="black")
      axs.set_ylim(0, shan_ylim)
  
      rs = D["ratio"]
      axr.fill_between(rs.Generation_bin, rs.lo, rs.hi, color=INTERVAL, alpha=.45)
      axr.plot(rs.Generation_bin, rs["median"], color="black", lw=1.8)
      axr.set_yscale("log")
      axr.set_ylim(ratio_lo, ratio_hi)
  
      for i in range(9):
          style(axes[i,j])
  
  labels = [
      "Census size",
      "$N_e$ from neutral\nheterozygosity",
      "$N_e$ from pair\ncoalescence",
      "DNA origins\nlog10(events + 1)",
      "RNA origins\nlog10(events + 1)",
      "LTR origins\nlog10(events + 1)",
      "SINE origins\nlog10(events + 1)",
      "Shannon diversity\nof prevalent-TE origins",
      "TE-to-neutral\nheterozygosity ratio",
  ]
  for i, lab in enumerate(labels):
      axes[i,0].set_ylabel(lab, fontsize=9.5)
  
  
  # Shared transformed Y ticks for the four TE panels.
  # Tick positions are log10(events + 1), but labels show the original event counts.
  if TE_LOG_TRANSFORM:
      candidate_event_ticks = np.array([0, 1, 2, 5, 10, 20, 50, 100, 200, 500, 1000], dtype=float)
      candidate_positions = np.log10(candidate_event_ticks + 1.0)
      keep = candidate_positions <= te_ylim + 1e-12
      te_tick_values = candidate_event_ticks[keep]
      te_tick_positions = candidate_positions[keep]
  
      for row_index in range(3, 7):
          for column_index in range(3):
              axes[row_index, column_index].set_yticks(te_tick_positions)
              axes[row_index, column_index].set_yticklabels(
                  [str(int(value)) for value in te_tick_values]
              )
  
  ticks = [5000,4000,3000,2000,1000,0]
  for j in range(3):
      for i in range(8):
          axes[i,j].tick_params(axis="x", bottom=False, labelbottom=False)
      axes[8,j].set_xticks(ticks)
      axes[8,j].set_xlabel("SLiM generation", fontsize=10)
  
  legend = [
      Line2D([0],[0],color=ANCESTRAL,lw=2,label="Ancestral population p1"),
      Line2D([0],[0],color=DESCENDANT,lw=2,label="Descendant population"),
      Patch(facecolor=INTERVAL,alpha=.52,label="95% interval"),
      Line2D([0],[0],color=SPLIT_COLOR,ls="--",lw=1.05,label="Split at generation 1046"),
  ] + [Patch(facecolor=TE_COLORS[c],label=c) for c in TE_CLASSES]
  
  fig.legend(handles=legend, loc="upper center", bbox_to_anchor=(.5,.995),
             ncol=8, frameon=False, fontsize=8.5)
  fig.suptitle("Simulation 1: demographic history and temporal origins of prevalent TEs",
               fontsize=15, fontweight="bold", y=1.015)
  fig.align_ylabels(axes[:,0])
  
  fig.text(
      .5,
      .022,
      (
          "TE panels count each TE once, in the 50-generation bin containing its ORIGIN_TICK, "
          "provided that its carrier frequency at generation 5000 was at least 0.70. "
          "Pair-coalescence summaries are shown only where at least 10% of replicates "
          "(10 of 100) yielded finite estimates."
      ),
      ha="center",
      va="center",
      fontsize=8.5,
  )
  
  fig.subplots_adjust(top=.955,bottom=.072,left=.085,right=.99,hspace=.09,wspace=.10)
  
  for ext in ["png","pdf","svg"]:
      kwargs = {"bbox_inches":"tight"}
      if ext == "png":
          kwargs["dpi"] = 400
      fig.savefig(OUT.with_suffix("." + ext), **kwargs)
  plt.close(fig)
  
  print("Figure created successfully:")
  for ext in ["png","pdf","svg"]:
      print(OUT.with_suffix("." + ext))
