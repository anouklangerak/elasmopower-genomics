#!/usr/bin/env python3
"""
ibd_mantel.py — isolation by distance: Mantel test of genetic vs geographic distance   (Langerak et al. 2027)

Requires: Python 3, numpy, matplotlib

Usage:
    python3 ibd_mantel.py tope_hap1
    python3 ibd_mantel.py tope_hap1 --exclude Gg22        # sensitivity: drop sample(s)
    python3 ibd_mantel.py spurdog

Reads   <ROOT>/<species>/isolation_by_distance_v2/<species>_gendist.mdist / .mdist.id
        <ROOT>/<species>/sample_coords.txt          (sample  lat  lon; decimal degrees, whitespace-separated)
Writes  <ROOT>/<species>/isolation_by_distance_v2/<species>_ibd[_excl_<ids>].png
        <ROOT>/<species>/isolation_by_distance_v2/<species>_mantel[_excl_<ids>].txt

Genetic distance: PLINK v1.9 --distance square 1-ibs on the LD-pruned SNP set (dataset C).
Geographic distance: great-circle (haversine, km).
Mantel p: two-sided permutation test (|r_perm| >= |r_obs|), 10,000 permutations,
fixed random seed so results are reproducible.
"""
import argparse
import os
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = os.environ.get("ELASMO_ROOT", os.getcwd())   # project root; set ELASMO_ROOT to override
LABEL = {"tope_hap1": "tope", "spurdog": "spurdog"}
PERMS = 10_000
SEED = 1

ap = argparse.ArgumentParser()
ap.add_argument("species")
ap.add_argument("--exclude", nargs="*", default=[], help="sample IDs to drop (sensitivity)")
args = ap.parse_args()
SP = args.species
BASE = os.path.join(ROOT, SP)
IBD = os.path.join(BASE, "isolation_by_distance_v2")
COORDS = os.path.join(BASE, "sample_coords.txt")
TAG = "" if not args.exclude else "_excl_" + "_".join(args.exclude)


def base_id(iid):
    return iid.split("_")[0]


def haversine(lat1, lon1, lat2, lon2):
    R = 6371.0
    p1, p2 = np.radians(lat1), np.radians(lat2)
    dphi, dlam = np.radians(lat2 - lat1), np.radians(lon2 - lon1)
    a = np.sin(dphi / 2) ** 2 + np.cos(p1) * np.cos(p2) * np.sin(dlam / 2) ** 2
    return 2 * R * np.arcsin(np.sqrt(a))


# coordinates
coords = {}
with open(COORDS) as f:
    for line in f:
        p = line.split()
        if len(p) < 3 or p[0].startswith("#"):
            continue
        try:
            coords[p[0]] = (float(p[1]), float(p[2]))
        except ValueError:
            continue

# genetic distance matrix
with open(os.path.join(IBD, f"{SP}_gendist.mdist.id")) as f:
    ids = [line.split()[1] for line in f if line.strip()]
gen = np.loadtxt(os.path.join(IBD, f"{SP}_gendist.mdist"))
assert gen.shape == (len(ids), len(ids)), "matrix / id size mismatch"

# keep samples with coordinates, minus any excluded
missing = [i for i in ids if base_id(i) not in coords]
if missing:
    print(f"WARNING: no coordinates for {', '.join(missing)} — dropped")
keep = [k for k, i in enumerate(ids) if base_id(i) in coords and base_id(i) not in args.exclude]
ids = [ids[k] for k in keep]
gen = gen[np.ix_(keep, keep)]
n = len(ids)
if args.exclude:
    print(f"excluded: {', '.join(args.exclude)}")
print(f"{LABEL.get(SP, SP)}: {n} individuals, {n*(n-1)//2} pairs")

geo = np.zeros((n, n))
for i in range(n):
    for j in range(n):
        la1, lo1 = coords[base_id(ids[i])]
        la2, lo2 = coords[base_id(ids[j])]
        geo[i, j] = haversine(la1, lo1, la2, lo2)

# Mantel test
iu = np.triu_indices(n, k=1)
x, y = geo[iu], gen[iu]
r_obs = np.corrcoef(x, y)[0, 1]
rng = np.random.default_rng(SEED)
count = 0
for _ in range(PERMS):
    perm = rng.permutation(n)
    if abs(np.corrcoef(x, gen[np.ix_(perm, perm)][iu])[0, 1]) >= abs(r_obs):
        count += 1
p = (count + 1) / (PERMS + 1)

msg = (f"Mantel r = {r_obs:.4f}\nMantel p = {p:.4f}  ({PERMS:,} permutations, two-sided)\n"
       f"geographic distance range: {x.min():.0f}–{x.max():.0f} km\n"
       f"genetic distance (1-IBS) range: {y.min():.4f}–{y.max():.4f}\n")
print(msg)
with open(os.path.join(IBD, f"{SP}_mantel{TAG}.txt"), "w") as fh:
    fh.write(f"species\t{SP}\nexcluded\t{','.join(args.exclude) or 'none'}\nn\t{n}\n" + msg)

# per-sample mean genetic distance (to spot outliers driving the pattern)
mean_gd = (gen.sum(axis=1)) / (n - 1)
order = np.argsort(-mean_gd)
print("highest mean genetic distance to others:")
for k in order[:5]:
    print(f"  {base_id(ids[k]):>6}  {mean_gd[k]:.4f}")

# plot
fig, ax = plt.subplots(figsize=(7, 5))
ax.scatter(x, y, s=18, alpha=0.5, color="steelblue", edgecolor="none")
b, a = np.polyfit(x, y, 1)
xs = np.array([x.min(), x.max()])
ax.plot(xs, a + b * xs, color="red", lw=1, label=f"Mantel r = {r_obs:.3f}, p = {p:.3f}")
ax.set_xlabel("Geographic distance (km)")
ax.set_ylabel("Genetic distance (1 − IBS)")
title = f"Isolation by distance — {LABEL.get(SP, SP)}"
if args.exclude:
    title += f" (without {', '.join(args.exclude)})"
ax.set_title(title)
ax.legend()
plt.tight_layout()
out = os.path.join(IBD, f"{SP}_ibd{TAG}.png")
plt.savefig(out, dpi=150)
print(f"\nsaved {out}")
