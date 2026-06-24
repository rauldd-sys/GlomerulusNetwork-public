#!/usr/bin/env python3
"""Composite NORDic's own signatures_binthres=*.png across ζ thresholds.

Stitches the auto-generated NORDic signature heatmaps (raw counts, per-exp,
Fisher FDR005 podocyte PKN; full 4-exp combo) for
ζ in {0.01,0.05,0.1,0.2,0.3,0.4,0.5} into one row, labelled by ζ.

Output: data/podocyte_data/nordic_signatures_vs_threshold.png
"""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.image as mpimg

SWEEP = Path("/import/pr_mending/Raul/Sweep_Podocyte/rawcounts_perexp_allzero_limit100")
COMBO = "GPR124_OE+LATS2_OE+RARRES1_OE+VASN_KD"
OUT = Path("/projects/mending/Raul/GlomerulusNetwork/data/podocyte_data/nordic_signatures_vs_threshold.png")
ZETAS = [0.01, 0.05, 0.1, 0.2, 0.3, 0.4, 0.5]


def png_for(z):
    d = SWEEP / f"{COMBO}_STRING0.5_bin{z:g}_maxcl3_seed123456"
    hits = list(d.glob(f"signatures_binthres={z:g}_*.png"))
    if not hits:
        raise FileNotFoundError(f"no signatures png for ζ={z}")
    return hits[0]


def main():
    imgs = [(z, mpimg.imread(png_for(z))) for z in ZETAS]
    fig, axes = plt.subplots(1, len(imgs), figsize=(2.5 * len(imgs), 9))
    for ax, (z, im) in zip(axes, imgs):
        ax.imshow(im)
        ax.set_title(f"ζ = {z:g}", fontsize=12, fontweight="bold")
        ax.axis("off")
    fig.suptitle("NORDic binarization signatures vs threshold ζ\n"
                 "raw counts · per-experiment (podocyte)",
                 fontsize=13, fontweight="bold", y=1.01)
    fig.tight_layout()
    fig.savefig(OUT, dpi=200, bbox_inches="tight")
    plt.close(fig)
    print(f"wrote {OUT}")


if __name__ == "__main__":
    main()
