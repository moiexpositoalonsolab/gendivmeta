#!/usr/bin/env python3
"""
sim_variance_n_L.py -- Sampling variance of He (microsatellite, SMM), pi (sequence, infinite
sites), allele number K and rarefied allelic richness AR, as a function of the number of
individuals n and the number of INDEPENDENT (unlinked) loci L, in a STABLE population.

Design (B5 audit, 2026-10-25): for each (Ne, t, n) cell, simulate a pool of P independent loci
with msprime (two sampling times t generations apart, n diploid individuals each). Per locus
compute the metric at both times. A replicate "study" with L loci is a draw of L loci from the
pool: PAIRED = same loci (same genealogy) at both times (what a temporal study does);
UNPAIRED = independent loci at the two times (what across-locus SDs treated as independent
samples assume). Report, per cell and metric, the SD of the percent change between times and
the CV of the single-time estimate, over R replicate studies.

Microsatellite He: one SMM site per locus, mu chosen so equilibrium He ~ 0.6 (Ohta-Kimura
1/sqrt(1+8 Ne mu) = 0.4). Sequence pi: infinite sites on the same genealogy with theta_locus = 5
(= 0.01/bp x 500 bp; free recombination between loci, none within). Rarefied AR: hypergeometric
rarefaction to g = min(40, 2n) gene copies (20 individuals).
Output: tmp/sampling_variance_n_L.csv
"""
import sys, time, math, csv, os
from pathlib import Path
import numpy as np
import msprime
from multiprocessing import Pool

NGL = Path(__file__).resolve().parents[1]
OUT = NGL / "tmp" / "sampling_variance_n_L.csv"
PARTS = NGL / "tmp" / "sampvar_parts"
PARTS.mkdir(parents=True, exist_ok=True)

N_GRID = [5, 10, 20, 40, 100, 200, 500, 1000]
L_GRID = [1, 3, 10, 30, 100, 300, 1000, 3000, 10000]
R_REPS = 200
THETA_LOCUS = 5.0          # 0.01 per bp x 500 bp
HE_TARGET = 0.6
SMM = msprime.SMM(lo=0, hi=400)

def pool_size(n):
    return 20000 if n <= 100 else (10000 if n <= 500 else 5000)

def nei_he(cnt):
    m = cnt.sum()
    if m < 2: return np.nan
    p = cnt / m
    return (m / (m - 1.0)) * (1.0 - np.sum(p ** 2))

def rarefied_ar(cnt, g):
    """Hurlbert rarefaction: expected number of alleles in g gene copies drawn from m."""
    m = int(cnt.sum())
    if g > m: g = m
    if g < 2: return float((cnt > 0).sum())
    lgm = math.lgamma(m + 1) - math.lgamma(g + 1) - math.lgamma(m - g + 1)   # log C(m, g)
    tot = 0.0
    for c in cnt:
        c = int(c)
        if m - c >= g:
            lg = math.lgamma(m - c + 1) - math.lgamma(g + 1) - math.lgamma(m - c - g + 1)
            tot += 1.0 - math.exp(lg - lgm)
        else:
            tot += 1.0
    return tot

def simulate_cell(args):
    Ne, t, n = args
    t0 = time.time()
    P = pool_size(n)
    mu_ms = (1.0 / (1.0 - HE_TARGET) ** 2 - 1.0) / (8.0 * Ne)      # Ohta-Kimura calibration
    rate_pi = THETA_LOCUS / (4.0 * Ne)
    demo = msprime.Demography(); demo.add_population(name="pop", initial_size=Ne)
    samples = [msprime.SampleSet(num_samples=n, population="pop", time=0, ploidy=2),
               msprime.SampleSet(num_samples=n, population="pop", time=t, ploidy=2)]
    rng = np.random.default_rng(10_000 * int(Ne) + 100 * int(t) + int(n))
    g = min(40, 2 * n)
    he = np.empty((P, 2)); kk = np.empty((P, 2)); ar = np.empty((P, 2)); pi = np.empty((P, 2))
    for i, ts in enumerate(msprime.sim_ancestry(samples=samples, demography=demo,
                                                sequence_length=1, discrete_genome=True,
                                                recombination_rate=0, num_replicates=P,
                                                random_seed=int(rng.integers(1, 2**31)))):
        samp = ts.samples(); tt = ts.nodes_time[samp]
        e_idx = samp[np.abs(tt - t) < 1e-6]; r_idx = samp[tt == 0]
        # microsatellite (SMM) at the single site
        tsm = msprime.sim_mutations(ts, rate=mu_ms, model=SMM, random_seed=int(rng.integers(1, 2**31)))
        G = tsm.genotype_matrix()
        if G.shape[0] == 0:
            for j in range(2):
                he[i, j] = 0.0; kk[i, j] = 1.0; ar[i, j] = 1.0
        else:
            gl = G[0]
            for j, idx in enumerate((e_idx, r_idx)):
                cnt = np.bincount(gl[idx]); cnt = cnt[cnt > 0]
                he[i, j] = nei_he(cnt); kk[i, j] = float(cnt.size); ar[i, j] = rarefied_ar(cnt, g)
        # sequence pi (infinite sites) on the same genealogy
        tsp = msprime.sim_mutations(ts, rate=rate_pi, discrete_genome=False,
                                    random_seed=int(rng.integers(1, 2**31)))
        d = tsp.diversity(sample_sets=[e_idx, r_idx], mode="site", span_normalise=False)
        pi[i, 0] = d[0]; pi[i, 1] = d[1]
    rows = []
    metrics = {"He": he, "pi": pi, "K": kk, "AR20": ar}
    for L in L_GRID:
        if L > P: continue
        for name, M in metrics.items():
            sd_p = []; sd_u = []; single = []
            for r in range(R_REPS):
                idx = rng.integers(0, P, L)                      # with replacement (bootstrap)
                me = np.nanmean(M[idx, 0]); mr = np.nanmean(M[idx, 1])
                single.append(me)
                sd_p.append(100.0 * (mr - me) / me if me > 0 else np.nan)
                idx2 = rng.integers(0, P, L)
                mr2 = np.nanmean(M[idx2, 1])
                sd_u.append(100.0 * (mr2 - me) / me if me > 0 else np.nan)
            single = np.array(single)
            rows.append(dict(Ne=Ne, t=t, n=n, L=L, metric=name, pool=P, reps=R_REPS,
                             mean_early=float(np.nanmean(M[:, 0])),
                             cv_single_pct=float(100 * np.nanstd(single, ddof=1) / np.nanmean(single)),
                             sd_pct_paired=float(np.nanstd(sd_p, ddof=1)),
                             sd_pct_unpaired=float(np.nanstd(sd_u, ddof=1)),
                             q95_abs_paired=float(np.nanquantile(np.abs(sd_p), 0.95)),
                             rarefaction_g=g, mu_ms=mu_ms, realized_He=float(np.nanmean(he[:, 0]))))
    part = PARTS / f"cell_Ne{int(Ne)}_t{int(t)}_n{n}.csv"
    with open(part, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys())); w.writeheader(); w.writerows(rows)
    print(f"cell Ne={Ne} t={t} n={n} P={P} done in {time.time()-t0:.0f}s; realized He={np.nanmean(he[:,0]):.3f}", flush=True)
    return rows

def main():
    cells = [(2000, 2, n) for n in N_GRID]                                    # main grid
    cells += [(Ne, 2, n) for Ne in (500, 10000) for n in (20, 40, 200)]       # Ne sensitivity
    cells += [(2000, 10, n) for n in (20, 40, 200)]                           # t sensitivity
    # run small-n cells first for early partial results; large n last
    cells.sort(key=lambda c: (c[2], c[0], c[1]))
    print(f"{len(cells)} cells; starting", flush=True)
    with Pool(6) as pool:
        results = pool.map(simulate_cell, cells, chunksize=1)
    rows = [r for rs in results for r in rs]
    with open(OUT, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys())); w.writeheader(); w.writerows(rows)
    print(f"Wrote {OUT} ({len(rows)} rows)", flush=True)

if __name__ == "__main__":
    main()
