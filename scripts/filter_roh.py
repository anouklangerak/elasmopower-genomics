#!/usr/bin/env python3
"""
filter_roh.py — remove ROH that fall in poorly callable or putative duplication / SV regions   (Langerak et al. 2027)

Requires: Python 3, numpy, pandas

Usage:
    python3 filter_roh.py spurdog --method bcftools --file spurdog_bcftools_roh_G20.txt
    python3 filter_roh.py spurdog --method plink    --file spurdog_ROH.hom

Uses the 100 kb windows of diversity_v2/<sp>_ind_windows_100kb.tsv
(written by diversity_stats.py; callable_bp = bp in the callable mask, one
heterozygosity column per individual).
bcftools input: output of `bcftools roh -G20 ... -O r` (RG lines); only ROH >= 100 kb are used.

An ROH is REMOVED if
  1. less than MIN_CALLABLE (50%) of its length is callable (data holes, gaps), or
  2. >= MAX_HIGH (20%) of its length lies in regions with excess population
     heterozygosity: windows with population median het > HIGH_POP (2x) the
     genome-wide median, joined when <= GAP_FILL windows apart and extended by
     BUFFER windows on each side (SV/duplication regions have ragged edges)
     (collapsed duplications / structural variants; individuals lacking the extra
     copy look "homozygous" there).
Criteria are fixed in advance and applied identically to both species and methods.

Output (in <sp>/roh_v2/):
  <file stem>_filt.<ext>         same format as the input, filtered (input for analyze_roh.py)
  <file stem>_removed.tsv        every removed ROH with the reason (for the supplement)
  <sp>_flagged_windows_100kb.bed windows with excess population heterozygosity
"""
import argparse
import os
from collections import defaultdict

import numpy as np
import pandas as pd

ROOT = os.environ.get("ELASMO_ROOT", os.getcwd())   # project root; set ELASMO_ROOT to override
MIN_CALLABLE = 0.5
HIGH_POP = 2.0
MAX_HIGH = 0.2
GAP_FILL = 5        # flagged windows <= 5 windows (500 kb) apart are joined into one region
BUFFER = 2          # and each region is extended by 2 windows (200 kb) on both sides
MIN_KB = 100

ap = argparse.ArgumentParser()
ap.add_argument("species")
ap.add_argument("--method", choices=["plink", "bcftools"], required=True)
ap.add_argument("--file", required=True, help="ROH file in <sp>/roh_v2/")
a = ap.parse_args()
SP = a.species
ROH = os.path.join(ROOT, SP, "roh_v2")
src = os.path.join(ROH, a.file)
stem, ext = os.path.splitext(a.file)


def base_id(s):
    return str(s).split("_")[0]


# ---- windows: callable fraction + excess population heterozygosity ----
iw = pd.read_csv(os.path.join(ROOT, SP, "diversity_v2", f"{SP}_ind_windows_100kb.tsv"), sep="\t", na_values="NA")
samples = [c for c in iw.columns if c not in ("chrom", "start", "end", "callable_bp")]
iw["callable_frac"] = iw["callable_bp"] / (iw["end"] - iw["start"]).replace(0, np.nan)
good = iw["callable_frac"] >= MIN_CALLABLE
pop_med = iw[samples].median(axis=1)
genome_med = float(np.nanmedian(pop_med[good]))
iw["high_core"] = good & (pop_med > HIGH_POP * genome_med)
# SV / duplication regions have ragged edges and internal windows just below the
# threshold: join nearby flagged windows into regions and add a small buffer
iw["high"] = False
for ch, d in iw.groupby("chrom"):
    d = d.sort_values("start")
    h = d["high_core"].to_numpy().copy()
    idx = np.flatnonzero(h)
    for i0, i1 in zip(idx[:-1], idx[1:]):
        if 1 < i1 - i0 <= GAP_FILL + 1:
            h[i0:i1] = True
    core = np.flatnonzero(h)
    for k in core:
        h[max(0, k - BUFFER):k + BUFFER + 1] = True
    iw.loc[d.index, "high"] = h
print(f"{SP}: {int(iw['high_core'].sum())} flagged windows -> {int(iw['high'].sum())} after joining gaps "
      f"<= {GAP_FILL} windows and a {BUFFER}-window buffer")
iw[iw["high"]][["chrom", "start", "end"]].to_csv(
    os.path.join(ROH, f"{SP}_flagged_windows_100kb.bed"), sep="\t", header=False, index=False)
print(f"{SP}: genome median of population het = {genome_med:.2e}; "
      f"{int(iw['high'].sum())} windows flagged (>{HIGH_POP:g}x, incl. joined gaps + buffer) ({iw['high'].sum() / good.sum() * 100:.2f}% of callable windows)")
win = {ch: d.sort_values("start")[["start", "end", "callable_bp", "high"]].to_numpy()
       for ch, d in iw.groupby("chrom")}


def assess(ch, s, e):
    """Return (callable fraction, fraction of length in flagged windows) for ROH ch:s-e."""
    w = win.get(ch)
    if w is None or e <= s:
        return 0.0, 0.0
    ov = np.clip(np.minimum(w[:, 1], e) - np.maximum(w[:, 0], s), 0, None).astype(float)
    wl = (w[:, 1] - w[:, 0]).astype(float)
    callable_bp = np.sum(ov / np.where(wl > 0, wl, np.nan) * w[:, 2].astype(float))
    high_bp = np.sum(ov[w[:, 3].astype(bool)])
    L = e - s
    return callable_bp / L, high_bp / L


# ---- read ROH, keep or remove ----
kept_lines, removed = [], []
n_in = 0
with open(src) as fh:
    if a.method == "plink":
        header = fh.readline()
        h = header.split()
        iid, c_i, s_i, e_i = h.index("IID"), h.index("CHR"), h.index("POS1"), h.index("POS2")
        kept_lines.append(header)
    for line in fh:
        p = line.split()
        if not p:
            continue
        if a.method == "plink":
            smp, ch, s, e = p[iid], p[c_i], int(p[s_i]), int(p[e_i])
            ch = ch if ch.startswith("chr") else f"chr{ch}"
        else:
            if p[0] != "RG" or int(p[5]) < MIN_KB * 1000:
                continue
            smp, ch, s, e = p[1], p[2], int(p[3]), int(p[4])
        n_in += 1
        cf, hf = assess(ch, s, e)
        reason = []
        if cf < MIN_CALLABLE:
            reason.append(f"callable {cf:.2f}")
        if hf >= MAX_HIGH:
            reason.append(f"excess-het windows {hf:.2f}")
        if reason:
            removed.append((base_id(smp), ch, s, e, round((e - s) / 1000, 1), round(cf, 2), round(hf, 2), "; ".join(reason)))
        else:
            kept_lines.append(line if line.endswith("\n") else line + "\n")

out = os.path.join(ROH, f"{stem}_filt{ext}")
with open(out, "w") as fh:
    fh.writelines(kept_lines)
rem = pd.DataFrame(removed, columns=["sample", "chrom", "start", "end", "length_kb",
                                     "callable_frac", "excess_het_frac", "reason"]).sort_values("length_kb", ascending=False)
rem.to_csv(os.path.join(ROH, f"{stem}_removed.tsv"), sep="\t", index=False)

n_rem = len(rem)
print(f"{a.method}: {n_in} ROH >= {MIN_KB} kb in, {n_rem} removed ({rem['length_kb'].sum() / 1000:.1f} Mb), "
      f"{n_in - n_rem} kept")
print(f"  low callable: {int(rem['reason'].str.contains('callable ').sum())}   "
      f"excess-het region: {int(rem['reason'].str.contains('excess').sum())}")
if n_rem:
    print("  longest removed:")
    print(rem.head(10).to_string(index=False))
print(f"wrote {out} and {stem}_removed.tsv")
