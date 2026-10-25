#!/usr/bin/env python3
"""
sim_msprime.py — Coalescent simulations matched to the Shaw et al. dataset.

For each row of the Shaw dataset (or a subset), simulate genetic diversity
under a specified demographic scenario using msprime, sampling individuals at
two time points matching the row's Gen.interval, and compute observed diversity
metrics. Output one CSV per scenario × replicate × row.

Scenarios implemented:
  * stable_Ne_<N>          : constant Ne (drift only); N ∈ {100, 1e3, 1e4, 1e5}
  * decline_<A>_at_<T>     : Ne reduced by factor (1-A) at time T generations ago
                             (single-step bottleneck), then constant
  * decline_recent         : Ne reduction at time = max(t_gen + 1, 5)

Mutation model:
  * SNP-like (infinite-sites) at calibrated rate so that equilibrium
    diversity matches the row's Early.Diversity:
        He_eq ≈ θ/(1+θ),  θ = 4*Ne*μ
        π_eq  ≈ θ
  * Microsatellite rows are simulated under the same SNP model with calibrated
    rate; multi-allelic richness is a different beast (next iteration).

For each row, simulate L independent loci of length 1 site each (effectively
unlinked SNPs) — this matches the assumption of independent microsat loci.

Output: tmp/msprime_results_<scenario>.csv with columns
    PaperID, RowID, rep, scenario, M_early_obs, M_recent_obs, true_delta
"""

import argparse
import csv
import math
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


# ---------- Mutation rate calibration ----------

def calibrate_mu(target_div: float, Ne: float, metric_group: str) -> float:
    """Pick μ so that equilibrium diversity ≈ target_div.

    For He-like metrics (Group2): He_eq = θ/(1+θ), θ = 4 Ne μ → μ = (He/(1-He))/(4 Ne).
    For π-like metrics (also Group2 sometimes): π_eq = θ → μ = π/(4 Ne).
    For allelic-richness Group1 we approximate with He calibration as a placeholder.
    """
    target_div = max(min(target_div, 0.99), 1e-4)
    if metric_group == "Group2":
        # He-like: θ/(1+θ) = He → θ = He/(1-He)
        theta = target_div / (1 - target_div)
    else:
        # Treat as π-like or fallback: θ = target_div
        theta = target_div
    mu = theta / (4 * Ne)
    return max(min(mu, 0.5), 1e-12)


# ---------- Single-row simulator ----------

def simulate_row(
    Ne_present: float,
    Ne_ancestral: float,
    decline_time_gen: float,
    n_early: int,
    n_recent: int,
    t_gen: float,
    n_loci: int,
    mu: float,
    seed: int,
) -> tuple[float, float]:
    """Run one msprime simulation for one row.

    Demography: present-day Ne = Ne_present. At time decline_time_gen ago (in
    generations), the population had size Ne_ancestral. If Ne_ancestral ==
    Ne_present, this is a stable scenario.

    Sampling:
        n_recent diploid individuals at time 0
        n_early  diploid individuals at time t_gen (in generations ago)

    For n_loci independent loci of length 1, average per-site He and π.

    Returns (M_early_obs, M_recent_obs) using He = 2 p (1-p) averaged across loci.
    """
    # Define demography
    demo = msprime.Demography()
    demo.add_population(name="pop", initial_size=Ne_present)
    if Ne_ancestral != Ne_present and decline_time_gen > 0:
        demo.add_population_parameters_change(
            time=decline_time_gen, initial_size=Ne_ancestral, population="pop"
        )

    # Two sampling sets at different times (msprime time is generations ago)
    samples = [
        msprime.SampleSet(num_samples=n_recent, population="pop", time=0,
                          ploidy=2),
        msprime.SampleSet(num_samples=n_early,  population="pop", time=t_gen,
                          ploidy=2),
    ]

    # Run n_loci independent simulations of 1-site sequence each.
    # We simulate as one batch via num_replicates for speed.
    rng = np.random.default_rng(seed)
    he_recent = np.empty(n_loci)
    he_early  = np.empty(n_loci)

    # Use sequence length = 1 (single-site) and high mu so each rep yields a SNP
    # most of the time. To improve efficiency, use sequence_length larger and
    # average across sites within each "locus" — set L = 100 sites.
    L_sites = 100
    seqlen  = L_sites

    # Single ancestry sim with replicates for n_loci
    for i, ts in enumerate(msprime.sim_ancestry(
        samples=samples, demography=demo,
        sequence_length=seqlen, recombination_rate=0,
        num_replicates=n_loci, random_seed=int(rng.integers(1, 2**31)),
    )):
        # BinaryMutationModel ensures genotypes are 0/1 → standard p,q allele freqs
        ts_mut = msprime.sim_mutations(
            ts, rate=mu,
            model=msprime.BinaryMutationModel(),
            discrete_genome=False,
            random_seed=int(rng.integers(1, 2**31)),
        )

        # Sample sets: split sample nodes by time
        sample_nodes = list(ts_mut.samples())
        recent_nodes = [s for s in sample_nodes
                        if ts_mut.node(s).time == 0]
        early_nodes  = [s for s in sample_nodes
                        if abs(ts_mut.node(s).time - t_gen) < 1e-6]

        if len(recent_nodes) == 0 or len(early_nodes) == 0:
            he_recent[i] = np.nan
            he_early[i]  = np.nan
            continue

        # ts.diversity computes mean per-site nucleotide diversity (= mean He)
        # for each sample set. Span-normalised by sequence length.
        try:
            div = ts_mut.diversity(
                sample_sets=[recent_nodes, early_nodes],
                mode="site", span_normalise=True,
            )
            he_recent[i] = float(div[0])
            he_early[i]  = float(div[1])
        except Exception:
            he_recent[i] = np.nan
            he_early[i]  = np.nan

    return (
        float(np.nanmean(he_early)),
        float(np.nanmean(he_recent)),
        float(np.nanstd(he_early,  ddof=1)) if np.sum(~np.isnan(he_early))  > 1 else 0.0,
        float(np.nanstd(he_recent, ddof=1)) if np.sum(~np.isnan(he_recent)) > 1 else 0.0,
    )


# ---------- Driver ----------

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--scenario", required=True,
                    help="stable_Ne_<N> or decline_<P>pct_recent (P=1..99)")
    ap.add_argument("--n_reps", type=int, default=10)
    ap.add_argument("--max_rows", type=int, default=200,
                    help="max rows to simulate (for testing)")
    ap.add_argument("--metric_groups", default="Group1,Group2",
                    help="comma-sep Diversity.Type.Group filter")
    ap.add_argument("--output", default=None)
    ap.add_argument("--seed", type=int, default=20260501)
    args = ap.parse_args()

    out_csv = args.output or str(NGL / f"tmp/msprime_results_{args.scenario}.csv")
    Path(out_csv).parent.mkdir(parents=True, exist_ok=True)

    df = pd.read_csv(DATA)
    # Coerce numerics
    for c in ["Early.Sample.N", "Recent.Sample.N", "N.Loci",
              "Early.Diversity", "Recent.Diversity", "Gen.interval"]:
        df[c] = pd.to_numeric(df[c], errors="coerce")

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

    # Scenario parameters
    if args.scenario.startswith("stable_Ne_"):
        Ne_pres = float(args.scenario.split("_")[-1])
        Ne_anc  = Ne_pres
        T_decl  = 0.0
    elif args.scenario.startswith("decline_"):
        # e.g. decline_50pct_recent -> 50% reduction, recent (5 gen ago)
        parts = args.scenario.split("_")
        pct   = int(parts[1].replace("pct", ""))
        Ne_anc  = 5000.0
        Ne_pres = Ne_anc * (1 - pct/100)
        T_decl  = 5.0
    else:
        sys.exit("unknown scenario: " + args.scenario)

    print(f"Scenario {args.scenario}: Ne_present={Ne_pres}, Ne_ancestral={Ne_anc}, "
          f"T_decline={T_decl}")
    print(f"Working set: {len(work)} rows × {args.n_reps} reps")

    rng = np.random.default_rng(args.seed)
    fieldnames = ["PaperID", "RowID", "Binomen.rotl", "Diversity.Type",
                  "Diversity.Type.Group", "Marker.Type.Grouped",
                  "rep", "scenario", "Ne_present", "Ne_ancestral",
                  "t_gen", "n_loci", "mu",
                  "M_early_target", "M_early_obs", "M_recent_obs",
                  "SD_early_sim", "SD_recent_sim"]
    t0 = time.time()
    n_done = 0
    with open(out_csv, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fieldnames)
        w.writeheader()
        for _, row in work.iterrows():
            target_div  = float(row["Early.Diversity"])
            metric_grp  = row["Diversity.Type.Group"]
            mu          = calibrate_mu(target_div, Ne_pres, metric_grp)
            n_early     = int(row["Early.Sample.N"])
            n_recent    = int(row["Recent.Sample.N"])
            t_gen       = float(row["Gen.interval"])
            n_loci      = int(row["N.Loci"])
            n_loci      = max(1, min(n_loci, 50))  # cap for compute

            for rep in range(args.n_reps):
                seed = int(rng.integers(1, 2**31))
                try:
                    Me, Mr, SDe, SDr = simulate_row(
                        Ne_present=Ne_pres, Ne_ancestral=Ne_anc,
                        decline_time_gen=T_decl,
                        n_early=n_early, n_recent=n_recent,
                        t_gen=t_gen, n_loci=n_loci, mu=mu, seed=seed)
                except Exception as e:
                    print(f"  ERR row {row.get('RowID')} rep {rep}: {e}",
                          file=sys.stderr)
                    Me, Mr, SDe, SDr = np.nan, np.nan, np.nan, np.nan
                w.writerow({
                    "PaperID": row.get("PaperID"),
                    "RowID":   row.get("RowID"),
                    "Binomen.rotl": row.get("Binomen.rotl"),
                    "Diversity.Type":      row.get("Diversity.Type"),
                    "Diversity.Type.Group": metric_grp,
                    "Marker.Type.Grouped":  row.get("Marker.Type.Grouped"),
                    "rep":      rep, "scenario":   args.scenario,
                    "Ne_present": Ne_pres, "Ne_ancestral": Ne_anc,
                    "t_gen":    t_gen, "n_loci": n_loci, "mu": mu,
                    "M_early_target": target_div,
                    "M_early_obs":    Me, "M_recent_obs": Mr,
                    "SD_early_sim":   SDe, "SD_recent_sim": SDr,
                })
            n_done += 1
            if n_done % 10 == 0:
                el = time.time() - t0
                print(f"  {n_done}/{len(work)} rows ({el:.0f}s, "
                      f"{el/n_done:.1f}s/row)", flush=True)

    print(f"Wrote {out_csv} in {time.time()-t0:.0f}s")


if __name__ == "__main__":
    main()
