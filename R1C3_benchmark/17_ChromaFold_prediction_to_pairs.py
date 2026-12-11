#!/usr/bin/env python3
"""Convert ChromaFold prediction npz files to genomic 10-kb bin-pair tables.

Reviewer 1 - Comment 3 benchmark
Method: ChromaFold

The official ChromaFold inference output stores one array per chromosome in
prediction_<cell_type>_chr<chrom>.npz. Each row corresponds to a 10-kb-spaced
prediction window. Each row has 400 stripe scores:

  - positions 0..199: vertical stripe, bins [start, start + 1.99 Mb]
    paired with the center bin [start + 2.00 Mb]
  - positions 200..399: horizontal stripe, the center bin paired with
    bins [start + 2.01 Mb, start + 4.00 Mb]

This script reconstructs genomic bin pairs from that representation. By
default it keeps non-self pairs within 500 kb, matching the current R1C3
benchmark interaction distance convention.
"""

from __future__ import annotations

import argparse
import gzip
import json
import math
import pathlib
from typing import Dict, Iterable, List, Tuple

import numpy as np


HG19_CHROM_SIZES = {
    "chr1": 249250000,
    "chr2": 243190000,
    "chr3": 198020000,
    "chr4": 191150000,
    "chr5": 180910000,
    "chr6": 171110000,
    "chr7": 159130000,
    "chr8": 146360000,
    "chr9": 141210000,
    "chr10": 135530000,
    "chr11": 135000000,
    "chr12": 133850000,
    "chr13": 115160000,
    "chr14": 107340000,
    "chr15": 102530000,
    "chr16": 90350000,
    "chr17": 81190000,
    "chr18": 78070000,
    "chr19": 59120000,
    "chr20": 63020000,
    "chr21": 48120000,
    "chr22": 51300000,
    "chrX": 155270000,
    "chrY": 59380000,
}


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--prediction-dir",
        type=pathlib.Path,
        default=pathlib.Path(
            "/home/yanzijun/ZF/scr/R1C3_benchmark/"
            "ChromaFold_benchmark/pilot/20260916_105714"
        ),
    )
    parser.add_argument(
        "--cell-type-prefix",
        default="frontal_cortex_hg19_8006",
    )
    parser.add_argument(
        "--chroms",
        nargs="+",
        default=["19"],
        help="Chromosomes without or with chr prefix, e.g. 19 or chr19.",
    )
    parser.add_argument("--genome", default="hg19", choices=["hg19"])
    parser.add_argument("--offset", type=int, default=0)
    parser.add_argument("--resolution", type=int, default=10000)
    parser.add_argument("--chrom-end-offset", type=int, default=5000000)
    parser.add_argument("--max-distance", type=int, default=500000)
    parser.add_argument(
        "--out-dir",
        type=pathlib.Path,
        default=pathlib.Path(
            "/home/yanzijun/ZF/scr/R1C3_benchmark/"
            "ChromaFold_benchmark/prediction_pairs"
        ),
    )
    parser.add_argument(
        "--keep-self",
        action="store_true",
        help="Keep same-bin contacts. Default removes them.",
    )
    return parser.parse_args()


def normalize_chrom(chrom: str) -> str:
    chrom = str(chrom)
    return chrom if chrom.startswith("chr") else "chr" + chrom


def prediction_path(prediction_dir: pathlib.Path, prefix: str, chrom: str) -> pathlib.Path:
    label = chrom[3:] if chrom.startswith("chr") else chrom
    return prediction_dir / f"prediction_{prefix}_chr{label}.npz"


def load_prediction(path: pathlib.Path) -> np.ndarray:
    if not path.exists():
        raise FileNotFoundError(f"Prediction file does not exist: {path}")
    with np.load(path) as npz:
        if "arr_0" not in npz.files:
            raise ValueError(f"{path} does not contain arr_0; keys={npz.files}")
        arr = np.asarray(npz["arr_0"])
    if arr.ndim != 2:
        raise ValueError(f"{path} arr_0 is not 2D: shape={arr.shape}")
    if arr.shape[1] != 400:
        raise ValueError(f"{path} expected 400 stripe scores per row, got {arr.shape[1]}")
    return arr


def expected_starts(chrom: str, offset: int, resolution: int, chrom_end_offset: int) -> np.ndarray:
    if chrom not in HG19_CHROM_SIZES:
        raise ValueError(f"Unsupported chromosome for hg19: {chrom}")
    return np.arange(offset, HG19_CHROM_SIZES[chrom] - chrom_end_offset, resolution).astype(int)


def pair_rows(
    chrom: str,
    starts: np.ndarray,
    scores: np.ndarray,
    resolution: int,
    max_distance: int,
    keep_self: bool,
) -> Iterable[Tuple]:
    for row_index, start in enumerate(starts):
        center_start = int(start + 200 * resolution)
        center_end = center_start + resolution

        row = scores[row_index]

        for k in range(200):
            anchor_start = int(start + k * resolution)
            if anchor_start < 0:
                continue
            dist = center_start - anchor_start
            if dist < 0:
                continue
            if dist == 0 and not keep_self:
                continue
            if max_distance >= 0 and dist > max_distance:
                continue
            yield (
                chrom,
                anchor_start,
                anchor_start + resolution,
                chrom,
                center_start,
                center_end,
                dist,
                float(row[k]),
                int(start),
                "vertical",
                k,
                row_index,
            )

        for k in range(200):
            anchor_start = int(center_start + (k + 1) * resolution)
            dist = anchor_start - center_start
            if max_distance >= 0 and dist > max_distance:
                continue
            yield (
                chrom,
                center_start,
                center_end,
                chrom,
                anchor_start,
                anchor_start + resolution,
                dist,
                float(row[200 + k]),
                int(start),
                "horizontal",
                k,
                row_index,
            )


def write_chrom_pairs(
    out_path: pathlib.Path,
    chrom: str,
    starts: np.ndarray,
    scores: np.ndarray,
    resolution: int,
    max_distance: int,
    keep_self: bool,
) -> Dict[str, object]:
    n_rows = 0
    n_finite = 0
    score_min = math.inf
    score_max = -math.inf

    with gzip.open(out_path, "wt") as out:
        out.write(
            "\t".join(
                [
                    "bin1_chr",
                    "bin1_start",
                    "bin1_end",
                    "bin2_chr",
                    "bin2_start",
                    "bin2_end",
                    "distance_bp",
                    "chromafold_score",
                    "stripe_start",
                    "stripe_part",
                    "stripe_index",
                    "prediction_row",
                ]
            )
            + "\n"
        )
        for rec in pair_rows(chrom, starts, scores, resolution, max_distance, keep_self):
            score = rec[7]
            n_rows += 1
            if math.isfinite(score):
                n_finite += 1
                score_min = min(score_min, score)
                score_max = max(score_max, score)
            out.write("\t".join(map(str, rec)) + "\n")

    return {
        "chrom": chrom,
        "output": str(out_path),
        "prediction_shape": list(scores.shape),
        "expected_windows": int(len(starts)),
        "pair_rows": int(n_rows),
        "finite_scores": int(n_finite),
        "score_min": None if n_finite == 0 else score_min,
        "score_max": None if n_finite == 0 else score_max,
    }


def main() -> None:
    args = parse_args()
    args.out_dir.mkdir(parents=True, exist_ok=True)

    summaries: List[Dict[str, object]] = []
    for chrom in [normalize_chrom(c) for c in args.chroms]:
        path = prediction_path(args.prediction_dir, args.cell_type_prefix, chrom)
        scores = load_prediction(path)
        starts = expected_starts(chrom, args.offset, args.resolution, args.chrom_end_offset)
        if scores.shape[0] != len(starts):
            raise ValueError(
                f"{path} has {scores.shape[0]} rows, but expected {len(starts)} "
                f"windows for {chrom}."
            )
        out_path = args.out_dir / (
            f"ChromaFold_{args.cell_type_prefix}_{chrom}_"
            f"bin_pairs_within{args.max_distance}.tsv.gz"
        )
        summary = write_chrom_pairs(
            out_path=out_path,
            chrom=chrom,
            starts=starts,
            scores=scores,
            resolution=args.resolution,
            max_distance=args.max_distance,
            keep_self=args.keep_self,
        )
        summary["prediction_file"] = str(path)
        summaries.append(summary)
        print("WROTE", out_path)

    summary_path = args.out_dir / "17_ChromaFold_prediction_to_pairs_summary.json"
    summary_path.write_text(json.dumps({"runs": summaries}, indent=2) + "\n")
    print("SUMMARY", summary_path)


if __name__ == "__main__":
    main()
