#!/usr/bin/env python3
"""
sim_msprime_micro.py — Matched per-row simulation of the Shaw et al. (2025)
dataset using a MICROSATELLITE stepwise mutation model (SMM) and a
SINGLE noisy realization per row (steps A + B).

Difference from sim_msprime_matched.py:
  A. Each marker locus is ONE microsatellite site under a stepwise mutation
     model (msprime.SMM), not a 100-site linked sequence. He is computed from
     the sampled genotypes (Nei's unbiased gene diversity), so per-locus
     sampling + mutation variance is retained.
  B. The per-row diversity value is a SINGLE realization (one coalescent +
     mutation draw across the row's real n_loci), matching the fact that the
     observed datum is one noisy estimate from ~10 loci and ~n individuals.
     Replicates (--n_reps) are independent realizations, NOT averaged into the
     per-row value; each is emitted as its own row for the distribution.

Calibration (Ohta & Kimura 1973, SMM equilibrium homozygosity F = 1/sqrt(1 + 8*Ne*mu)):
     8*Ne*mu = (1/(1-He))^2 - 1 ,  i.e.  mu = ((1/(1-He))^2 - 1) / (8 Ne_anc)
     (comment corrected 2026-10-24; an earlier version of this docstring had an extra factor 4.
      The code does not use this formula: mu is found by empirical bisection, see
      calibrate_mu_empirical.)
so the ancestral equilibrium He matches the row's Early.Diversity.

C (per-row Ne distribution) and D (genotyping error) are deliberately NOT
included here; Ne is still swept on --ne_grid. Add later.

Output: one row per data-row x Ne x change x realization, columns:
    PaperID, RowID, Binomen.rotl, Diversity.Type, Diversity.Type.Group,
    Marker.Type.Grouped, Ne_anc, change_c, Ne_present, t_gen, n_loci, mu, rep,
    He_early_target, He_early_sim, He_recent_sim, pct_change_sim
"""

import argparse
import csv
import sys
import time
from pathlib import Path

import msprime
import numpy as np
import pandas as pd

NGL  = Path(__file__).resolve().parents[1]
PROJ = NGL.parent
DATA = PROJ / "Supporting Data 3 (systematic review dataset)- Final Dataset.csv"

# SMM allele range (lo must be >= 0); small + reused for speed. Over these short
# inter-sample windows the stepwise walk never approaches the bounds, so a narrow
# range is equivalent to unbounded but keeps the transition matrix tiny.
SMM_LO, SMM_HI = 0, 80
SMM_MODEL = msprime.SMM(lo=SMM_LO, hi=SMM_HI)  # build once, reuse everywhere

# Ohta-Kimura's analytic SMM calibration systematically MISSES the realized
# sample He (homoplasy + finite sample), so we calibrate mu EMPIRICALLY by
# bisection: find mu such that the mean sampled He_early of a stable population
# equals the target. A table is built per Ne over a grid of He bins at startup.
HE_BINS = np.round(np.arange(0.05, 0.96, 0.05), 2)


def calibrate_mu_empirical(target_He, Ne, seed=1, n_pilot=60, n_ind=50,
                           n_iter=12, t_gen=2.0):
    lo, hi = 1e-6, 5e-2
    for _ in range(n_iter):
        mid = np.sqrt(lo * hi)
        He, _ = simulate_row(Ne, Ne, 0.0, n_ind, n_ind, t_gen, n_pilot, mid, seed)
        if He < target_He:
            lo = mid
        else:
            hi = mid
    return float(np.sqrt(lo * hi))


def build_calibration(ne_grid):
    """{Ne: {He_bin: mu}} so the mean sampled He_early matches the target."""
    tab = {}
    for Ne in ne_grid:
        tab[Ne] = {h: calibrate_mu_empirical(h, Ne) for h in HE_BINS}
        print(f"  calibrated Ne={Ne:.0f}: "
              f"He0.3->{tab[Ne][0.3]:.2e}, He0.7->{tab[Ne][0.7]:.2e}", flush=True)
    return tab


def lookup_mu(cal_tab, Ne, target_He, metric_group):
    if metric_group in ("Group2", "Group3"):
        h = HE_BINS[int(np.argmin(np.abs(HE_BINS - target_He)))]
        return cal_tab[Ne][h]
    # pi-like fallback: analytic infinite-sites theta
    theta = max(min(target_He, 0.99), 1e-4)
    return max(min(theta / (4 * Ne), 0.5), 1e-12)


def nei_he(alleles: np.ndarray) -> float:
    """Nei's unbiased gene diversity from a vector of allele indices (gene copies)."""
    m = alleles.size
    if m < 2:
        return np.nan
    _, cnt = np.unique(alleles, return_counts=True)
    p = cnt / m
    return (m / (m - 1.0)) * (1.0 - np.sum(p ** 2))


def simulate_row(Ne_present, Ne_ancestral, change_time_gen,
                 n_early, n_recent, t_gen, n_loci, mu, seed):
    """One realization: return (He_early, He_recent) averaged over n_loci
    microsatellite loci, each a single SMM site scored from the sample."""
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
    he_early  = np.empty(n_loci)
    he_recent = np.empty(n_loci)

    for i, ts in enumerate(msprime.sim_ancestry(
            samples=samples, demography=demo,
            sequence_length=1, discrete_genome=True, recombination_rate=0,
            num_replicates=n_loci, random_seed=int(rng.integers(1, 2**31)))):
        tsm = msprime.sim_mutations(
            ts, rate=mu, model=SMM_MODEL,
            random_seed=int(rng.integers(1, 2**31)))
        samp = tsm.samples()
        tt   = tsm.nodes_time[samp]
        e_idx = np.where(np.abs(tt - t_gen) < 1e-6)[0]
        r_idx = np.where(tt == 0)[0]
        G = tsm.genotype_matrix()          # (n_sites, n_samples)
        if G.shape[0] == 0:                # no mutation -> monomorphic locus
            he_early[i]  = 0.0 if e_idx.size > 1 else np.nan
            he_recent[i] = 0.0 if r_idx.size > 1 else np.nan
            continue
        g = G[0]                           # single site per locus
        he_early[i]  = nei_he(g[e_idx])
        he_recent[i] = nei_he(g[r_idx])

    return float(np.nanmean(he_early)), float(np.nanmean(he_recent))


def parse_grid(s, typ=float):
    return [typ(x) for x in s.split(",") if x != ""]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ne_grid", default="500,2000,10000")
    ap.add_argument("--change_grid", default="0.5,0,-0.25,-0.5,-0.75,-0.9,-0.99")
    ap.add_argument("--n_reps", type=int, default=1,
                    help="independent realizations per row x cell (NOT averaged)")
    ap.add_argument("--max_rows", type=int, default=0)
    ap.add_argument("--metric_groups", default="Group2,Group3")
    ap.add_argument("--max_loci", type=int, default=50)
    ap.add_argument("--output", default=str(NGL / "tmp/msprime_micro_sweep.csv"))
    ap.add_argument("--seed", type=int, default=20260704)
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

    print(f"rows={len(work)}  Ne_grid={ne_grid}  c_grid={c_grid}  "
          f"reps={args.n_reps}", flush=True)
    print("building empirical mu-calibration table...", flush=True)
    cal_tab = build_calibration(ne_grid)

    rng = np.random.default_rng(args.seed)
    fields = ["PaperID", "RowID", "Binomen.rotl", "Diversity.Type",
              "Diversity.Type.Group", "Marker.Type.Grouped",
              "Ne_anc", "change_c", "Ne_present", "t_gen", "n_loci", "mu", "rep",
              "He_early_target", "He_early_sim", "He_recent_sim", "pct_change_sim"]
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
                mu = lookup_mu(cal_tab, Ne_anc, target, grp)
                for c in c_grid:
                    Ne_pres = max(2.0, Ne_anc * (1 + c))
                    ctime   = 0.0 if c == 0 else t_gen
                    for rep in range(args.n_reps):
                        seed = int(rng.integers(1, 2**31))
                        try:
                            Me, Mr = simulate_row(Ne_pres, Ne_anc, ctime,
                                                  n_e, n_r, t_gen, n_loci, mu, seed)
                            pct = 100.0 * (Mr - Me) / Me if (Me and Me > 0) else np.nan
                        except Exception as e:
                            print(f"ERR row {row.get('RowID')} Ne {Ne_anc} c {c}: {e}",
                                  file=sys.stderr)
                            Me = Mr = pct = np.nan
                        w.writerow({
                            "PaperID": row.get("PaperID"), "RowID": row.get("RowID"),
                            "Binomen.rotl": row.get("Binomen.rotl"),
                            "Diversity.Type": row.get("Diversity.Type"),
                            "Diversity.Type.Group": grp,
                            "Marker.Type.Grouped": row.get("Marker.Type.Grouped"),
                            "Ne_anc": Ne_anc, "change_c": c, "Ne_present": Ne_pres,
                            "t_gen": t_gen, "n_loci": n_loci, "mu": mu, "rep": rep,
                            "He_early_target": target, "He_early_sim": Me,
                            "He_recent_sim": Mr, "pct_change_sim": pct})
            done += 1
            if done % 25 == 0:
                el = time.time() - t0
                eta = el / done * (len(work) - done)
                print(f"  {done}/{len(work)} rows  {el:.0f}s  ETA {eta/60:.1f} min",
                      flush=True)
            fh.flush()
    print(f"Wrote {args.output} in {time.time()-t0:.0f}s", flush=True)


if __name__ == "__main__":
    main()
