#!/usr/bin/env python3
"""Draw the reads HelixMap placed over one position of the genome.

    python3 scripts/pileup.py ref.fasta out.sam 7255 docs/pileup.png --title "gyrA S84L"

Only matplotlib is needed. The SAM file is read straight through, so it does not
have to be sorted or indexed.
"""
import argparse
import re

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

BASES = {"A": "#00a37f", "C": "#257de0", "G": "#d99000", "T": "#dc3c3d"}
READ, INK, MUTED = "#dfe4ea", "#191919", "#666666"


def reads_over(sam, lo, hi):
    """Yield (start, reverse, {reference position: base}) for confident reads touching lo..hi."""
    with open(sam) as f:
        for line in f:
            if line.startswith("@"):
                continue
            c = line.split("\t", 10)
            flag, pos, mapq = int(c[1]), int(c[3]), int(c[4])
            if flag & 4 or mapq < 20 or pos > hi or pos + 400 < lo:
                continue
            at, i, bases = pos, 0, {}
            for n, op in re.findall(r"(\d+)([MIDNSHP=X])", c[5]):
                n = int(n)
                if op in "M=X":
                    bases.update({at + k: c[9][i + k] for k in range(n)})
                    at, i = at + n, i + n
                elif op in "DN":
                    at += n
                elif op in "IS":
                    i += n
            if at > lo:
                yield pos, bool(flag & 16), bases


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("ref"), p.add_argument("sam"), p.add_argument("position", type=int), p.add_argument("out")
    p.add_argument("--width", type=int, default=91)
    p.add_argument("--title", default="Pileup")
    p.add_argument("--subtitle", default="")
    a = p.parse_args()

    lo, hi = a.position - a.width // 2, a.position + a.width // 2
    with open(a.ref) as f:
        next(f)
        ref = "".join(line.strip() for line in f if not line.startswith(">")).upper()
    rows, ends = [], []
    for start, reverse, bases in sorted(reads_over(a.sam, lo, hi), key=lambda r: r[0]):
        if a.position not in bases:
            continue
        row = next((k for k, e in enumerate(ends) if e + 2 < start), len(ends))   # first free row
        if row == len(ends):
            ends.append(0)
        ends[row] = max(bases)
        rows.append((row, reverse, bases))

    n = len(ends)
    fig, ax = plt.subplots(figsize=(11, 1.9 + 0.105 * n), dpi=160)
    ax.axvspan(a.position - 0.5, a.position + 0.5, color="#fff0bf", lw=0)
    for row, _, bases in rows:
        inside = [q for q in bases if lo <= q <= hi]
        y = n - row
        ax.barh(y, max(inside) - min(inside) + 1, left=min(inside) - 0.5, height=0.72, color=READ, lw=0)
        for q in inside:
            if bases[q] != ref[q - 1] and bases[q] in BASES:
                ax.barh(y, 1, left=q - 0.5, height=0.72, color=BASES[bases[q]], lw=0)
    for q in range(lo, hi + 1):
        base = ref[q - 1]
        ax.text(q, -0.6, base, ha="center", va="top", fontsize=7.4, family="DejaVu Sans Mono",
                color=BASES.get(base, INK), weight="bold" if q == a.position else "normal")
    seen = [b[a.position] for _, _, b in rows]
    top = max(set(seen), key=seen.count)
    ax.text(a.position, n + 1.1, f"{ref[a.position - 1]} to {top} in {seen.count(top)} of {len(seen)} reads",
            ha="center", va="bottom", fontsize=10.5, color=INK, weight="bold")
    ax.set_xlim(lo - 0.5, hi + 0.5)
    ax.set_ylim(-3.4, n + 3.4)
    ax.set_yticks([])
    ax.set_xticks([lo, a.position, hi], [f"{v:,}" for v in (lo, a.position, hi)], color=MUTED)
    ax.tick_params(length=0)
    for side in ax.spines.values():
        side.set_visible(False)
    height = fig.get_figheight()
    fig.subplots_adjust(left=0.02, right=0.98, bottom=0.32 / height, top=1 - 0.86 / height)
    fig.text(0.02, 1 - 0.14 / height, a.title, fontsize=14.5, weight="bold", va="top", color=INK)
    fig.text(0.02, 1 - 0.46 / height, a.subtitle, fontsize=10.5, va="top", color=MUTED)
    fig.savefig(a.out, facecolor="white")
    print(f"{len(rows)} reads over position {a.position:,} -> {a.out}")


if __name__ == "__main__":
    main()
