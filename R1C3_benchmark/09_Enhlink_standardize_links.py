"""Audit a completed Enhlink run and standardize emitted links (Python >=3.7).

Coordinate IDs use 1-based inclusive starts. Pair ordering uses genomic coordinates,
not matrix row indices. Missing links are not assigned scores or negative labels.
"""
import argparse
import collections
import csv
import hashlib
import json
import math
import pathlib


def require(ok, message):
    if not ok:
        raise ValueError(message)


def digest(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(8 * 1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def read_table(path):
    with path.open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


def peak_id(c):
    return "{}:{}-{}".format(c[0], c[1] + 1, c[2])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run-dir", type=pathlib.Path, required=True)
    parser.add_argument("--peaks-bed", type=pathlib.Path)
    parser.add_argument("--out-dir", type=pathlib.Path)
    parser.add_argument("--audit-only", action="store_true")
    args = parser.parse_args()
    run = args.run_dir
    manifest = json.loads((run / "manifest.json").read_text())
    previous = json.loads((run / "summary.json").read_text())
    bedpe = run / "results_dense" / "all.bedpe"
    require(digest(bedpe) == previous["output_sha256"], "BEDPE checksum mismatch")
    meta_file = run / "targets.metadata.tsv"
    for p, suffix in ((meta_file, "promoter_associated_peak_targets.metadata.tsv"),
                      (run / "targets.bed", "promoter_associated_peak_targets.bed")):
        hashes = [v for k, v in manifest["sha256"].items() if k.endswith(suffix)]
        require(len(hashes) == 1 and digest(p) == hashes[0], "Target snapshot checksum mismatch")
    metadata = read_table(meta_file)
    require(len(metadata) == 21689, "Target count changed")
    targets = {m["target_id"].lower(): m for m in metadata}
    require(len(targets) == len(metadata), "Case-insensitive target ID collision")
    target_coords = {(m["peak_chr"], int(m["peak_start0"]), int(m["peak_end"])) for m in metadata}
    peak_indices = {}
    if args.peaks_bed:
        expected = [v for k, v in manifest["sha256"].items() if k.endswith("/peaks.bed")]
        require(len(expected) == 1 and digest(args.peaks_bed) == expected[0], "peaks.bed checksum mismatch")
        with args.peaks_bed.open() as f:
            for i, r in enumerate(csv.reader(f, delimiter="\t"), 1):
                c = (r[0], int(r[1]), int(r[2]))
                require(c not in peak_indices, "Duplicate matrix peak")
                peak_indices[c] = i
        require(len(peak_indices) == 115415, "Matrix peak count mismatch")
        for m in metadata:
            c = (m["peak_chr"], int(m["peak_start0"]), int(m["peak_end"]))
            require(peak_indices.get(c) == int(m["peak_index"]), "Target peak index mismatch")
    require(args.audit_only or (args.out_dir and args.peaks_bed),
            "Standardization requires --out-dir and --peaks-bed")
    records, seen = [], set()
    counts, sig = collections.Counter(), collections.Counter()
    pairs = collections.defaultdict(list)
    zero_p = negative = target_sources = distant_midpoints = 0
    with bedpe.open() as f:
        for line in f:
            if not line.strip() or line.startswith("#"):
                continue
            r = line.rstrip("\n").split("\t")
            require(len(r) == 10, "Unexpected BEDPE schema")
            key = r[9].lower()
            require(key in targets, "Unknown target ID: " + key)
            m = targets[key]
            a, b = (r[0], int(r[1]), int(r[2])), (r[3], int(r[4]), int(r[5]))
            require(b == (m["peak_chr"], int(m["peak_start0"]), int(m["peak_end"])), "Target coordinate mismatch")
            require(a[0] == b[0] and a != b and a[1] >= 0 and a[2] > a[1], "Invalid link coordinates")
            require(not peak_indices or a in peak_indices, "Predictor not in benchmark peaks")
            p, score, adj = map(float, r[6:9])
            require(all(math.isfinite(x) for x in (p, score, adj)) and 0 <= p <= 1, "Invalid numeric values")
            require((key, a, b) not in seen, "Duplicate target-specific link")
            seen.add((key, a, b))
            distance = abs((a[1] + a[2] - b[1] - b[2]) / 2)
            require(max(0, a[1] - b[2], b[1] - a[2]) <= 500000, "Out-of-neighborhood link")
            distant_midpoints += distance > 500000
            first, second = sorted((a, b))
            pair = peak_id(first) + "|" + peak_id(second)
            record = [pair, peak_id(a), peak_id(b), peak_indices.get(a, ""), int(m["peak_index"]),
                      m["target_id"], m["gene_symbol"], p, score, adj, int(p == 0), distance]
            records.append(record)
            pairs[pair].append(record)
            counts[key] += 1
            sig[key] += int(p < 0.05)
            zero_p += p == 0
            negative += score < 0
            target_sources += a in target_coords
    require(len(records) == previous["output_links"] and len(counts) == previous["targets_with_output"]
            and sum(sig.values()) == previous["links_fdr_lt_0.05"] and zero_p == previous["reported_zero_fdr"],
            "Recomputed statistics differ from summary")
    statuses = read_table(run / "target_output_status.tsv")
    require(len(statuses) == len(targets) and {r["target_id"].lower() for r in statuses} == set(targets),
            "Status target list mismatch")
    for r in statuses:
        key = r["target_id"].lower()
        require(int(r["output_links"]) == counts.get(key, 0) and int(r["fdr_lt_0.05"]) == sig.get(key, 0),
                "Per-target count mismatch")
    summary = dict(previous)
    summary.update(unique_coordinate_pairs=len(pairs), negative_score_links=negative,
                   links_whose_source_is_target_peak=target_sources,
                   midpoint_distance_over_500kb=distant_midpoints,
                   matrix_peak_membership_verified=bool(peak_indices),
                   pair_order="genomic coordinates, not original benchmark indices",
                   zero_p_policy="preserved as reported; no logarithmic transform",
                   interpretation="min_reported_fdr is descriptive, not a newly adjusted pair-level p-value; "
                                  "no-output targets and non-emitted pairs remain unresolved; no AUC computed")
    print("AUDIT_OK", json.dumps(summary, indent=2), flush=True)
    if args.audit_only:
        return
    out = args.out_dir
    out.mkdir(parents=True, exist_ok=False)
    def write(name, header, data):
        with (out / name).open("w") as f:
            writer = csv.writer(f, delimiter="\t", lineterminator="\n")
            writer.writerow(header)
            writer.writerows(data)
    write("Enhlink_directed_links.tsv",
          ["pair_id", "source_peak_id", "target_peak_id", "source_matrix_index", "target_matrix_index",
           "target_id", "gene_symbol", "reported_fdr", "score", "adj_score", "reported_fdr_zero", "midpoint_distance"], records)
    write("Enhlink_coordinate_pair_summary.tsv",
          ["pair_id", "n_records", "n_target_ids", "min_reported_fdr", "any_reported_fdr_lt_0.05"],
          ([p, len(rs), len({r[5] for r in rs}), min(r[7] for r in rs), int(any(r[7] < 0.05 for r in rs))]
           for p, rs in sorted(pairs.items())))
    write("Enhlink_targets_without_output.tsv", ["target_id", "gene_symbol", "peak_id", "status"],
          ([m["target_id"], m["gene_symbol"], m["peak_id"], "no_output_reason_unresolved"]
           for key, m in targets.items() if not counts.get(key, 0)))
    (out / "09_Enhlink_standardize_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    (out / "input_manifest.json").write_text(json.dumps({"run_dir": str(run), "source_manifest": manifest}, indent=2) + "\n")
    print("STANDARDIZATION_FINISHED:", out)


if __name__ == "__main__":
    main()

