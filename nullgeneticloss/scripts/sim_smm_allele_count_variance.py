#!/usr/bin/env python3
"""
sim_smm_allele_count_variance.py — Sampling distribution of the number of
distinct alleles K_n at ONE microsatellite locus under the stepwise mutation
model (SMM) versus the infinite-alleles model (IAM), on a grid of sample size
(n diploid individuals) and theta = 4*Ne*mu.

Purpose: companion to R/04b_power_count_metrics.R. The analytic Ewens formula
gives E[K_n] and Var[K_n] under IAM; this script (i) checks that formula by
simulation and (ii) measures how much larger (or smaller) Var[K_n] is under SMM
at the SAME expected allele count, which is what the data constrain.

Output: tmp/smm_allele_count_variance.csv with one row per
(model, n_dip, theta): mean_K, var_K, reps.

Run: ~/arg_venv/bin/python scripts/sim_smm_allele_count_variance.py
"""
import itertools
import sys
from multiprocessing import Pool
from pathlib import Path

import msprime
import numpy as np
import pandas as pd

NGL = Path(__file__).resolve().parents[1]
OUT = NGL / "tmp" / "smm_allele_count_variance.csv"

NE = 1000
N_DIP = [5, 10, 20, 40, 80, 160]
THETA = [0.25, 0.5, 1, 2, 4, 8, 16, 32]
REPS = 3000
SMM_LO, SMM_HI = 0, 600  # wide so the walk never meets a boundary

root = np.zeros(SMM_HI - SMM_LO + 1)
root[(SMM_HI - SMM_LO) // 2] = 1.0  # all lineages start at the central allele
MODELS = {
    "SMM": msprime.SMM(lo=SMM_LO, hi=SMM_HI, root_distribution=root),
    "IAM": msprime.InfiniteAlleles(),
}


def one_cell(args):
    model_name, n_dip, theta, seed = args
    rng = np.random.default_rng(seed)
    mu = theta / (4 * NE)
    model = MODELS[model_name]
    ks = np.empty(REPS, dtype=int)
    for r in range(REPS):
        s1, s2 = rng.integers(1, 2**31 - 1, size=2)
        ts = msprime.sim_ancestry(samples=n_dip, population_size=NE,
                                  sequence_length=1, ploidy=2, random_seed=int(s1))
        mts = msprime.sim_mutations(ts, rate=mu, model=model, random_seed=int(s2))
        k = 1
        for var in mts.variants():
            k = len(np.unique(var.genotypes))
        ks[r] = k
    return dict(model=model_name, n_dip=n_dip, n_genes=2 * n_dip, theta=theta,
                mean_K=ks.mean(), var_K=ks.var(ddof=1), reps=REPS)


if __name__ == "__main__":
    cells = [(m, n, t, 1000 + i)
             for i, (m, n, t) in enumerate(itertools.product(MODELS, N_DIP, THETA))]
    with Pool(8) as pool:
        rows = pool.map(one_cell, cells)
    df = pd.DataFrame(rows)
    OUT.parent.mkdir(exist_ok=True)
    df.to_csv(OUT, index=False)
    print(df.to_string())
    print("wrote", OUT)
