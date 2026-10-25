#!/usr/bin/env python3
"""
sim_msprime_matched.py — Fully matched per-row coalescent simulation of the
Shaw et al. (2025) dataset, with the population-size trajectory as the only
unknown (swept on a grid).

For every eligible row we KNOW, from the data:
  * early & recent sample sizes (N1, N2)
  * number of loci (N.Loci) and marker type
  * generation interval t between the two samples
  * the early (baseline) diversity value -> calibrates the per-row mutation rate
We DO NOT know how much the population changed. So we sweep it:
  * ancestral effective size Ne_anc   in --ne_grid
  * fractional size change   c        in --change_grid   (Ne_present = Ne_anc*(1+c))
    c<0 decline, c=0 stable, c>0 growth.
The size change is placed right after the early sample (at t generations ago),
so the ENTIRE inter-sample interval experiences the changed size — the most
detectable case for a real change.

This is decoupled from any external decline calibration (e.g. Mualim 2026):
the design is taken from the data, and the demography is a free parameter grid.

Mutation model: biallelic (BinaryMutationModel), per-row rate calibrated so the
ancestral equilibrium diversity equals the row's Early.Diversity:
    He-like (Group2/3): theta = He/(1-He), mu = theta/(4 Ne_anc)
    pi-like fallback  : theta = div,        mu = theta/(4 Ne_anc)
Adequate for heterozygosity-style metrics (He, Ho, pi, h). Count-valued metrics
(AR/A allelic richness, Ne) need a stepwise / estimator model — handled separately.

Output: one tidy CSV (one row per data-row x grid-cell x rep) with columns
    PaperID, RowID, Binomen.rotl, Diversity.Type, Diversity.Type.Group,
    Marker.Type.Grouped, Ne_anc, change_c, Ne_present, t_gen, n_loci, mu, rep,
    M_early_target, M_early_obs, M_recent_obs, SD_early_sim, SD_recent_sim
"""

import argparse
import csv
import os
import sys
import time
from pathlib import Path

import msprime
import numpy as np
import pandas as pd

NGL  = Path(__file__).resolve().parents[1]   # nullgeneticloss/
PROJ = NGL.parent                            # repo root
DATA = PROJ / "Supporting Data 3 (systematic review dataset)- Final Dataset.csv"

L_SITES = 100  # sites per "locus"; per-site diversity averaged within & across loci


def calibrate_mu(target_div: float, Ne: float, metric_group: str) -> float:
    target_div = max(min(target_div, 0.99), 1e-4)
    if metric_group in ("Group2", "Group3"):
        theta = target_div / (1 - target_div)   # He-like
    else:
        theta = target_div                       # pi-like fallback
    return max(min(theta / (4 * Ne), 0.5), 1e-12)


def simulate_row(Ne_present, Ne_ancestral, change_time_gen,
                 n_early, n_recent, t_gen, n_loci, mu, seed):
    """Return (He_early, He_recent, SD_early, SD_recent) across n_loci."""
    demo = msprime.Demography()
    demo.add_population(name="pop", initial_size=Ne_present)
    if Ne_ancestral != Ne_present and change_time_gen > 0:
        demo.add_population_parameters_change(
            time=change_time_gen, initial_size=Ne_ancestral, population="pop")

    samples = [
        msprime.SampleSet(num_samples=n_recent, population="pop", time=0, ploidy=2),
        msprime.SampleSet(num_samples=n_early,  population="pop", time=t_gen, ploidy=2),
    ]

    rng = np.random.default_rng(seed)
    he_recent = np.empty(n_loci)
    he_early  = np.empty(n_loci)

    for i, ts in enumerate(msprime.sim_ancestry(
            samples=samples, demography=demo,
            sequence_length=L_SITES, recombination_rate=0,
            num_replicates=n_loci, random_seed=int(rng.integers(1, 2**31)))):
        ts_mut = msprime.sim_mutations(
            ts, rate=mu, model=msprime.BinaryMutationModel(),
            discrete_genome=False, random_seed=int(rng.integers(1, 2**31)))
        nodes = list(ts_mut.samples())
        recent_nodes = [s for s in nodes if ts_mut.node(s).time == 0]
        early_nodes  = [s for s in nodes if abs(ts_mut.node(s).time - t_gen) < 1e-6]
        if not recent_nodes or not early_nodes:
            he_recent[i] = he_early[i] = np.nan
            continue
        try:
            div = ts_mut.diversity(sample_sets=[recent_nodes, early_nodes],
                                   mode="site", span_normalise=True)
            he_recent[i] = float(div[0]); he_early[i] = float(div[1])
        except Exception:
            he_recent[i] = he_early[i] = np.nan

    ne_ok = np.sum(~np.isnan(he_early)) > 1
    nr_ok = np.sum(~np.isnan(he_recent)) > 1
    return (float(np.nanmean(he_early)), float(np.nanmean(he_recent)),
            float(np.nanstd(he_early,  ddof=1)) if ne_ok else 0.0,
            float(np.nanstd(he_recent, ddof=1)) if nr_ok else 0.0)


def parse_grid(s, typ=float):
    return [typ(x) for x in s.split(",") if x != ""]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ne_grid", default="500,2000,10000",
                    help="comma-sep ancestral Ne values")
    ap.add_argument("--change_grid", default="0.5,0,-0.25,-0.5,-0.75,-0.9,-0.99",
                    help="comma-sep fractional size changes c (Ne_present=Ne_anc*(1+c))")
    ap.add_argument("--n_reps", type=int, default=15)
    ap.add_argument("--max_rows", type=int, default=0, help="0 = all eligible rows")
    ap.add_argument("--metric_groups", default="Group2,Group3,Group1")
    ap.add_argument("--max_loci", type=int, default=50)
    ap.add_argument("--output", default=str(NGL / "tmp/msprime_matched_sweep.csv"))
    ap.add_argument("--seed", type=int, default=20260630)
    args = ap.parse_args()

    Path(args.output).parent.mkdir(parents=True, exist_ok=True)
    ne_grid = parse_grid(args.ne_grid, float)
    c_grid  = parse_grid(args.change_grid, float)

    df = pd.read_csv(DATA)
    for col in ["Early.Sample.N", "Recent.Sample.N", "N.Loci",
                "Early.Diversity", "Recent.Diversity", "Gen.interval"]:
        df[col] = pd.to_numeric(df[col], errors="coerce")

    groups = args.metric_groups.split(",")
    keep = (df["Diversity.Type.Group"].isin(groups) &
            df["Early.Diversity"].between(1e-4, 0.99) &
            df["Recent.Diversity"].between(1e-4, 0.99) &
            df["Early.Sample.N"].ge(2) & df["Recent.Sample.N"].ge(2) &
            df["N.Loci"].ge(1))
    work = df[keep].copy()
    work["Gen.interval"] = work["Gen.interval"].fillna(1).clip(lower=0.1)
    if args.max_rows and len(work) > args.max_rows:
        work = work.sample(n=args.max_rows, random_state=args.seed).reset_index(drop=True)

    total_cells = len(work) * len(ne_grid) * len(c_grid)
    print(f"rows={len(work)}  Ne_grid={ne_grid}  c_grid={c_grid}  "
          f"reps={args.n_reps}  cells(row x grid)={total_cells}", flush=True)

    rng = np.random.default_rng(args.seed)
    fields = ["PaperID", "RowID", "Binomen.rotl", "Diversity.Type",
              "Diversity.Type.Group", "Marker.Type.Grouped",
              "Ne_anc", "change_c", "Ne_present", "t_gen", "n_loci", "mu", "rep",
              "M_early_target", "M_early_obs", "M_recent_obs",
              "SD_early_sim", "SD_recent_sim"]
    t0 = time.time(); done = 0
    with open(args.output, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields); w.writeheader()
        for _, row in work.iterrows():
            target = float(row["Early.Diversity"])
            grp    = row["Diversity.Type.Group"]
            n_e    = int(row["Early.Sample.N"]); n_r = int(row["Recent.Sample.N"])
            t_gen  = float(row["Gen.interval"])
            n_loci = max(1, min(int(row["N.Loci"]), args.max_loci))
            for Ne_anc in ne_grid:
                mu = calibrate_mu(target, Ne_anc, grp)
                for c in c_grid:
                    Ne_pres = max(2.0, Ne_anc * (1 + c))
                    ctime   = 0.0 if c == 0 else t_gen  # change right after early sample
                    for rep in range(args.n_reps):
                        seed = int(rng.integers(1, 2**31))
                        try:
                            Me, Mr, SDe, SDr = simulate_row(
                                Ne_pres, Ne_anc, ctime, n_e, n_r,
                                t_gen, n_loci, mu, seed)
                        except Exception as e:
                            print(f"ERR row {row.get('RowID')} Ne {Ne_anc} c {c}: {e}",
                                  file=sys.stderr)
                            Me = Mr = SDe = SDr = np.nan
                        w.writerow({
                            "PaperID": row.get("PaperID"), "RowID": row.get("RowID"),
                            "Binomen.rotl": row.get("Binomen.rotl"),
                            "Diversity.Type": row.get("Diversity.Type"),
                            "Diversity.Type.Group": grp,
                            "Marker.Type.Grouped": row.get("Marker.Type.Grouped"),
                            "Ne_anc": Ne_anc, "change_c": c, "Ne_present": Ne_pres,
                            "t_gen": t_gen, "n_loci": n_loci, "mu": mu, "rep": rep,
                            "M_early_target": target, "M_early_obs": Me,
                            "M_recent_obs": Mr, "SD_early_sim": SDe, "SD_recent_sim": SDr})
            done += 1
            if done % 25 == 0:
                el = time.time() - t0
                eta = el / done * (len(work) - done)
                print(f"  {done}/{len(work)} rows  {el:.0f}s elapsed  "
                      f"ETA {eta/60:.1f} min", flush=True)
            fh.flush()
    print(f"Wrote {args.output} in {time.time()-t0:.0f}s", flush=True)


if __name__ == "__main__":
    main()
