#!/usr/bin/env python3
"""
diversity_stats.py — pi, Watterson's theta, Tajima's D and heterozygosity per
callable bp, per species / chromosome / window / individual   (Langerak et al. 2027)

Requires: Python 3, numpy, bcftools (on PATH)

Usage:
    python3 diversity_stats.py tope_hap1
    python3 diversity_stats.py spurdog

Input
  <sp>/filtering_v2/<sp>_snps_HWE.vcf.gz        filtered SNPs, dataset A (no MAF filter)
  <sp>/diversity_v2/<sp>_callable.bed.gz         from callable_mask.sh
  <sp>/<sp>_chr_lengths.txt                       chromosome name and length
Only SNPs inside the callable mask are used, and every per-bp statistic is
divided by the number of CALLABLE bp (not the window length).

Per SNP (missing genotypes allowed; n = number of called alleles at that site):
  pi_site    = 2*AC*(n-AC) / (n*(n-1))               unbiased pairwise diversity
  theta_term = 1 / a_n,  a_n = sum_{i=1}^{n-1} 1/i    Watterson, per-site n
  Ho_site    = heterozygous calls / called individuals
  He_site    = n/(n-1) * (1 - p^2 - q^2)
Per region (window / chromosome / genome), L = callable bp:
  pi = sum(pi_site)/L,   theta_W = sum(theta_term)/L
  Tajima's D from sum(pi_site), S and n = round(mean n) (standard formula)
  Ho, He = means over SNPs in the region
Per individual:
  het_per_bp = heterozygous calls / (L * fraction of SNPs where the individual
               is called)  — approximates that individual's callable bp
  F = 1 - observed het / expected het (sum of 2pq over the individual's called SNPs)

Output (<sp>/diversity_v2/)
  <sp>_genome.tsv                   one line, whole genome
  <sp>_per_chrom.tsv                per chromosome
  <sp>_windows_100kb.tsv / _10kb.tsv  per window
  <sp>_per_individual.tsv           per individual, genome-wide
  <sp>_ind_windows_100kb.tsv / _10kb.tsv  per individual per window (het per bp)
"""
import gzip
import math
import os
import subprocess
import sys

import numpy as np

ROOT = os.environ.get("ELASMO_ROOT", os.getcwd())   # project root; set ELASMO_ROOT to override
WINDOWS = [100_000, 10_000]
MIN_S_TAJD = 10           # Tajima's D only for regions with >= 10 SNPs

if len(sys.argv) < 2:
    sys.exit("usage: python3 diversity_stats.py <tope_hap1|spurdog> [query_file_for_testing]")
SP = sys.argv[1]
BASE = os.path.join(ROOT, SP)
VCF = os.path.join(BASE, "filtering_v2", f"{SP}_snps_HWE.vcf.gz")
MASK = os.path.join(BASE, "diversity_v2", f"{SP}_callable.bed.gz")
LENGTHS = os.path.join(BASE, f"{SP}_chr_lengths.txt")
OUT = os.path.join(BASE, "diversity_v2")
os.makedirs(OUT, exist_ok=True)

# ---- harmonic numbers a_n and Tajima constants -------------------------------
A1 = np.zeros(1000)
A2 = np.zeros(1000)
for n in range(2, 1000):
    A1[n] = A1[n - 1] + 1 / (n - 1)
    A2[n] = A2[n - 1] + 1 / (n - 1) ** 2


def tajima_d(pi_sum, S, n):
    if S < MIN_S_TAJD or n < 4:
        return float("nan")
    a1, a2 = A1[n], A2[n]
    b1 = (n + 1) / (3 * (n - 1))
    b2 = 2 * (n * n + n + 3) / (9 * n * (n - 1))
    c1 = b1 - 1 / a1
    c2 = b2 - (n + 2) / (a1 * n) + a2 / a1 ** 2
    e1, e2 = c1 / a1, c2 / (a1 ** 2 + a2)
    var = e1 * S + e2 * S * (S - 1)
    return (pi_sum - S / a1) / math.sqrt(var) if var > 0 else float("nan")


# ---- chromosomes (only those present in the mask = kept chromosomes) --------
chr_len = {}
with open(LENGTHS) as f:
    for line in f:
        c, l = line.split()[:2]
        chr_len[c] = int(l)

# callable bp per window, per chromosome
nwin = {w: {} for w in WINDOWS}
callable_w = {w: {} for w in WINDOWS}
callable_chr = {}
with gzip.open(MASK, "rt") as f:
    for line in f:
        c, s, e = line.split()[:3]
        s, e = int(s), int(e)
        if c not in chr_len:
            continue
        callable_chr[c] = callable_chr.get(c, 0) + (e - s)
        for w in WINDOWS:
            if c not in callable_w[w]:
                nwin[w][c] = chr_len[c] // w + 1
                callable_w[w][c] = np.zeros(nwin[w][c], dtype=np.int64)
            arr = callable_w[w][c]
            b = s // w
            while b * w < e:
                lo, hi = max(s, b * w), min(e, (b + 1) * w)
                arr[b] += hi - lo
                b += 1
chroms = sorted(callable_chr, key=lambda c: (0, int(c[3:])) if c[3:].isdigit() else (1, c))
print(f"{SP}: {len(chroms)} chromosomes in mask, {sum(callable_chr.values()):,} callable bp")

# ---- sample names --------------------------------------------------------------
if len(sys.argv) > 2:                              # test mode: pre-made query table
    src = open(sys.argv[2])
    samples = src.readline().rstrip("\n").split("\t")[2:]
else:
    samples = subprocess.check_output(["bcftools", "query", "-l", VCF], text=True).split()
    proc = subprocess.Popen(["bcftools", "query", "-R", MASK, "-f", "%CHROM\t%POS[\t%GT]\n", VCF],
                            stdout=subprocess.PIPE, text=True, bufsize=1 << 20)
    src = proc.stdout
NI = len(samples)

# ---- accumulators ----------------------------------------------------------------
def zeros(c, w, extra=()):
    return np.zeros((nwin[w][c],) + extra)

acc = {w: {c: dict(S=zeros(c, w), pi=zeros(c, w), th=zeros(c, w), nsum=zeros(c, w),
                   ho=zeros(c, w), he=zeros(c, w),
                   s1=zeros(c, w), pins=zeros(c, w), thns=zeros(c, w),
                   ihet=zeros(c, w, (NI,)), icall=zeros(c, w, (NI,)))
           for c in chroms} for w in WINDOWS}
SFS = np.zeros(NI + 1)          # folded SFS (minor allele count 0..NI), fully called sites
ind_het = np.zeros(NI)
ind_call = np.zeros(NI)
ind_exphet = np.zeros(NI)
GT = {"0/0": (0, 0, 1), "0|0": (0, 0, 1), "0/1": (1, 1, 1), "1/0": (1, 1, 1), "0|1": (1, 1, 1),
      "1|0": (1, 1, 1), "1/1": (2, 0, 1), "1|1": (2, 0, 1)}            # (alt, het, called)
nsnp = 0
for line in src:
    p = line.rstrip("\n").split("\t")
    c = p[0]
    if c not in acc[WINDOWS[0]]:
        continue
    pos = int(p[1]) - 1
    alt = het = called = 0
    hetv = np.zeros(NI)
    callv = np.zeros(NI)
    for i, g in enumerate(p[2:]):
        t = GT.get(g)
        if t is None:
            continue
        alt += t[0]
        het += t[1]
        called += 1
        hetv[i] = t[1]
        callv[i] = 1
    n = 2 * called
    if n < 2 or alt == 0 or alt == n:
        continue
    pi_s = 2 * alt * (n - alt) / (n * (n - 1))
    th_s = 1 / A1[n]
    q = alt / n
    he_s = n / (n - 1) * (1 - q * q - (1 - q) ** 2)
    ho_s = het / called
    minor = min(alt, n - alt)
    single = minor == 1
    # singleton-excluded estimators (unbiased under neutrality): folded class 1 has
    # expected share n/(n-1) of theta in S and 2/(n-1) of theta in pi
    if not single and n > 3:
        pins_s = pi_s / (1 - 2 / (n - 1))
        thns_s = 1 / (A1[n] - n / (n - 1))
    else:
        pins_s = thns_s = 0.0
    if n == 2 * NI:                                   # folded SFS from fully called sites
        SFS[minor] += 1
    for w in WINDOWS:
        a = acc[w][c]
        b = pos // w
        a["S"][b] += 1; a["pi"][b] += pi_s; a["th"][b] += th_s; a["nsum"][b] += n
        a["ho"][b] += ho_s; a["he"][b] += he_s
        a["s1"][b] += single; a["pins"][b] += pins_s; a["thns"][b] += thns_s
        a["ihet"][b] += hetv; a["icall"][b] += callv
    ind_het += hetv
    ind_call += callv
    ind_exphet += callv * 2 * q * (1 - q)
    nsnp += 1
    if nsnp % 5_000_000 == 0:
        print(f"  {nsnp:,} SNPs read", flush=True)
print(f"{nsnp:,} polymorphic SNPs inside the callable mask")


# ---- summaries -------------------------------------------------------------------
def summarise(L, S, pi, th, nsum, ho, he, s1, pins, thns):
    if L <= 0:
        return [L, int(S)] + [float("nan")] * 9
    nbar = int(round(nsum / S)) if S else 0
    nan = float("nan")
    return [L, int(S), pi / L, th / L, tajima_d(pi, int(S), nbar),
            ho / S if S else nan, he / S if S else nan,
            s1 / S if S else nan, pins / L, thns / L,
            (pins / thns) if thns else nan]


HDR = ["callable_bp", "n_SNP", "pi", "theta_W", "tajima_D", "Ho_snp", "He_snp",
       "singleton_frac", "pi_nosingle", "thetaW_nosingle", "pi_thetaW_ratio_nosingle"]
FMT = ["{:d}", "{:d}", "{:.6g}", "{:.6g}", "{:.4f}", "{:.4f}", "{:.4f}",
       "{:.4f}", "{:.6g}", "{:.6g}", "{:.4f}"]
KEYS = ["S", "pi", "th", "nsum", "ho", "he", "s1", "pins", "thns"]


def fmt(vals):
    out = []
    for f, v in zip(FMT, vals):
        out.append("NA" if isinstance(v, float) and math.isnan(v) else f.format(int(v) if "d" in f else v))
    return "\t".join(out)


w0 = WINDOWS[0]
tot = np.zeros(1 + len(KEYS))
with open(os.path.join(OUT, f"{SP}_per_chrom.tsv"), "w") as fh:
    fh.write("chrom\tlength_bp\tcallable_frac\t" + "\t".join(HDR) + "\n")
    for c in chroms:
        a = acc[w0][c]
        sums = [callable_chr[c]] + [a[k].sum() for k in KEYS]
        tot += np.array(sums, dtype=float)
        fh.write(f"{c}\t{chr_len[c]}\t{callable_chr[c]/chr_len[c]:.3f}\t{fmt(summarise(*sums))}\n")

genome = summarise(*tot)
with open(os.path.join(OUT, f"{SP}_genome.tsv"), "w") as fh:
    fh.write("species\tkept_chr_bp\tcallable_frac\t" + "\t".join(HDR) + "\n")
    kept = sum(chr_len[c] for c in chroms)
    fh.write(f"{SP}\t{kept}\t{tot[0]/kept:.3f}\t{fmt(genome)}\n")
print("genome: " + ", ".join(f"{h}={v}" for h, v in zip(HDR, fmt(genome).split("\t"))))

for w in WINDOWS:
    lab = f"{w//1000}kb"
    with open(os.path.join(OUT, f"{SP}_windows_{lab}.tsv"), "w") as fh, \
         open(os.path.join(OUT, f"{SP}_ind_windows_{lab}.tsv"), "w") as fi:
        fh.write("chrom\tstart\tend\t" + "\t".join(HDR) + "\n")
        fi.write("chrom\tstart\tend\tcallable_bp\t" + "\t".join(samples) + "\n")
        for c in chroms:
            a = acc[w][c]
            L = callable_w[w][c]
            for b in range(nwin[w][c]):
                s, e = b * w, min((b + 1) * w, chr_len[c])
                fh.write(f"{c}\t{s}\t{e}\t" + fmt(summarise(L[b], *[a[k][b] for k in KEYS])) + "\n")
                if L[b] > 0:
                    S = a["S"][b]
                    frac = a["icall"][b] / S if S else np.ones(NI)
                    with np.errstate(divide="ignore", invalid="ignore"):
                        h = np.where(frac > 0, a["ihet"][b] / (L[b] * frac), np.nan)
                    fi.write(f"{c}\t{s}\t{e}\t{L[b]}\t" + "\t".join("NA" if np.isnan(x) else f"{x:.6g}" for x in h) + "\n")

# folded SFS (fully called sites) vs neutral expectation, same total number of SNPs
n = 2 * NI
exp = np.array([0.0] + [(1 / i + 1 / (n - i)) if i < n - i else 1 / i for i in range(1, NI + 1)])
obs_tot = SFS[1:].sum()
with open(os.path.join(OUT, f"{SP}_folded_sfs.tsv"), "w") as fh:
    fh.write("minor_allele_count\tobserved\tobserved_frac\tneutral_expected_frac\tobs_over_exp\n")
    for i in range(1, NI + 1):
        ef = exp[i] / exp[1:].sum()
        of = SFS[i] / obs_tot if obs_tot else float("nan")
        fh.write(f"{i}\t{int(SFS[i])}\t{of:.4f}\t{ef:.4f}\t{of/ef:.3f}\n")
print(f"folded SFS from {int(obs_tot):,} fully called SNPs written ({SP}_folded_sfs.tsv)")

Lg = tot[0]
with open(os.path.join(OUT, f"{SP}_per_individual.tsv"), "w") as fh:
    fh.write("sample\thet_per_bp\tn_het\tcalled_SNPs\tmissing_frac_SNPs\tF\n")
    for i, s in enumerate(samples):
        frac = ind_call[i] / nsnp if nsnp else 0
        hbp = ind_het[i] / (Lg * frac) if frac else float("nan")
        F = 1 - ind_het[i] / ind_exphet[i] if ind_exphet[i] else float("nan")
        fh.write(f"{s}\t{hbp:.6g}\t{int(ind_het[i])}\t{int(ind_call[i])}\t{1-frac:.4f}\t{F:.4f}\n")
print(f"outputs in {OUT}")
