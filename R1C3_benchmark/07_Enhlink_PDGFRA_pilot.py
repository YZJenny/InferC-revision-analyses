"""Audit step 06, prepare PDGFRA inputs, optionally run Enhlink (Python 3)."""
import argparse
import csv
import json
import pathlib
import shutil
import subprocess


def require(condition, message):
    if not condition:
        raise ValueError(message)


def rows(path, header=False):
    with path.open() as stream:
        return list(csv.DictReader(stream, delimiter="\t") if header
                    else csv.reader(stream, delimiter="\t"))


def audit(directory):
    stem = "hg19_TSS2kb_promoter_associated_peak_targets"
    bed = rows(directory / (stem + ".bed"))
    meta = rows(directory / (stem + ".metadata.tsv"), True)
    promoters = rows(directory / "hg19_TSS2kb_promoters.bed")
    require(len(bed) == len(meta) == 21689, "Unexpected target count")
    require(len(promoters) == 39514, "Unexpected promoter count")
    require(len({r[3] for r in bed}) == len(bed), "Duplicate target IDs")
    promoter_set = set()
    for r in promoters:
        require(len(r) == 6 and int(r[1]) >= 0 and int(r[2]) > int(r[1]),
                "Invalid promoter BED")
        require(r[5] in ("+", "-"), "Invalid promoter strand")
        promoter_set.add((r[0], int(r[1]), int(r[2]), r[3], r[5]))
    peak_map = {}
    for b, m in zip(bed, meta):
        chrom, start, end = m["peak_chr"], int(m["peak_start0"]), int(m["peak_end"])
        require(b == [chrom, str(start), str(end), m["target_id"]], "BED/metadata mismatch")
        require(start >= 0 and end > start, "Invalid target coordinates")
        require(int(m["peak_start_1based"]) == start + 1, "BED offset mismatch")
        require(m["peak_id"] == "{}:{}-{}".format(chrom, start + 1, end), "Peak ID mismatch")
        ps, pe, tss = int(m["promoter_start0"]), int(m["promoter_end"]), int(m["tss_position_1based"])
        require(chrom == m["promoter_chr"] == m["tss_chr"], "Chromosome mismatch")
        require(ps == max(0, tss - 2001) and pe == tss + 2000, "Not TSS +/- 2kb")
        require(start < pe and end > ps, "Target does not overlap its promoter")
        require((chrom, ps, pe, m["gene_symbol"], m["tss_strand"]) in promoter_set,
                "Promoter absent from BED")
        require(int(m["distance_peak_mid_to_tss"]) == abs((start + 1 + end) // 2 - tss),
                "TSS distance mismatch")
        index = int(m["peak_index"])
        require(1 <= index <= 115415, "Invalid peak index")
        coord = (chrom, start, end)
        require(index not in peak_map or peak_map[index] == coord, "Conflicting peak mapping")
        peak_map[index] = coord
    require(len({(m["peak_index"], m["gene_symbol"]) for m in meta}) == len(meta),
            "Duplicate peak-gene association")
    pilot = [m for m in meta if m["gene_symbol"] == "PDGFRA"]
    require(len(pilot) == 2, "Expected two PDGFRA targets; inspect annotation changes")
    print("AUDIT_OK: {} targets, {} unique peaks, {} genes, {} promoters".format(
        len(meta), len(peak_map), len({m["gene_symbol"] for m in meta}), len(promoters)))
    for m in pilot:
        print("PDGFRA:", m["target_id"], m["peak_id"])
    return pilot, peak_map


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--base-dir", type=pathlib.Path,
                        default=pathlib.Path("/home/yanzijun/ZF/scr/R1C3_benchmark/Enhlink_benchmark"))
    parser.add_argument("--targets-dir", type=pathlib.Path)
    parser.add_argument("--check-only", action="store_true")
    parser.add_argument("--run", action="store_true", help="Launch the two-target pilot after checks")
    parser.add_argument("--enhlink", default="enhlink", help="Executable path or PATH command")
    args = parser.parse_args()
    require(not (args.check_only and args.run), "Choose check-only or run")
    base = args.base_dir
    pilot, mapping = audit(args.targets_dir or base / "targets")
    if args.check_only:
        return
    matrix_dir = base / "filtered_peak_bc_matrix"
    peaks = rows(matrix_dir / "peaks.bed")
    cells = rows(matrix_dir / "barcodes.tsv")
    require(len(peaks) == 115415 and len(cells) == 8006, "Peak/cell counts differ from benchmark")
    require(all(len(c) == 1 and c[0] for c in cells) and
            len({tuple(c) for c in cells}) == 8006, "Invalid/duplicate barcodes")
    coords = [(p[0], int(p[1]), int(p[2])) for p in peaks]
    require(len(set(coords)) == len(coords), "Duplicate matrix peak coordinates")
    require(all(c != "chrM" and s >= 0 and e > s for c, s, e in coords), "Invalid nuclear peaks")
    require(all(coords[i - 1] == coord for i, coord in mapping.items()), "Matrix peak order mismatch")
    with (matrix_dir / "matrix.mtx").open() as stream:
        header = stream.readline().split()
        require(header[:3] == ["%%MatrixMarket", "matrix", "coordinate"] and
                len(header) == 5 and header[3] in ("integer", "real") and header[4] == "general",
                "Expected numeric general coordinate Matrix Market file")
        dims = next(line for line in stream if line.strip() and not line.startswith("%"))
        nr, nc, nnz = map(int, dims.split())
        require((nr, nc) == (115415, 8006) and nnz > 0, "Expected peaks x cells Matrix Market orientation")
    for m in pilot:
        c, s, e = mapping[int(m["peak_index"])]
        overlaps = [i + 1 for i, (pc, ps, pe) in enumerate(coords) if pc == c and ps < e and pe > s]
        require(overlaps == [int(m["peak_index"])], "Pilot target overlaps additional matrix peaks")
    dest = base / "PDGFRA_pilot"
    dest.mkdir(parents=True, exist_ok=True)
    bed_path = dest / "PDGFRA_targets.bed"
    with bed_path.open("w") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerows([m["peak_chr"], m["peak_start0"], m["peak_end"], m["target_id"]] for m in pilot)
    with (dest / "PDGFRA_targets.metadata.tsv").open("w") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(pilot[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(pilot)
    print("PREPARED:", dest, "matrix header nnz:", nnz)
    if not args.run:
        print("Preparation only. Add --run --enhlink /path/to/enhlink to execute.")
        return
    executable = shutil.which(args.enhlink)
    require(executable is not None, "Enhlink not found; supply --enhlink /absolute/path/to/enhlink")
    help_result = subprocess.run([executable, "-h"], stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                                 universal_newlines=True, timeout=30)
    (base / "07_Enhlink_PDGFRA_pilot_dense_help.log").write_text(help_result.stdout)
    flags = ("gtf", "format", "mat", "xgi", "ygi", "out", "threads", "n_boot", "threshold",
             "neighborhood", "merging_cutoff", "rmPeaksInTargets", "linkType")
    tokens = help_result.stdout.split()
    require(all("-" + flag in tokens for flag in flags), "Incompatible CLI; inspect help log (requires modern Enhlink flags)")
    # The installed 0.21.4 build calls dense-only GetCol during information gain.
    # Preserve the sparse input file but use Enhlink's default in-memory mode.
    results = dest / "results_dense"
    require(not results.exists(), "Pilot results directory already exists; preserve and inspect the previous run")
    command = [executable, "-mat", str(matrix_dir / "matrix.mtx"), "-xgi", str(matrix_dir / "barcodes.tsv"),
               "-ygi", str(matrix_dir / "peaks.bed"), "-gtf", str(bed_path), "-out", str(results),
               "-format", "cellRanger", "-threads", "4", "-n_boot", "100", "-neighborhood", "500000",
               "-merging_cutoff", "0", "-rmPeaksInTargets", "-linkType", "all", "-threshold", "1"]
    (dest / "command_dense.json").write_text(json.dumps(command, indent=2) + "\n")
    print("RUNNING:", command, flush=True)
    engine_log = base / "07_Enhlink_PDGFRA_pilot_dense_engine.log"
    with engine_log.open("w") as log:
        completed = subprocess.run(command, stdout=log, stderr=subprocess.STDOUT)
    if completed.returncode != 0:
        print("Enhlink failed; engine log:", engine_log)
        print("\n".join(engine_log.read_text(errors="replace").splitlines()[-40:]))
        raise RuntimeError("Enhlink exited with status {}".format(completed.returncode))
    require(results.exists() and any(p.is_file() for p in results.rglob("*")), "Enhlink returned no result files")
    print("PROCESS_COMPLETED. Inspect engine log and results for skipped targets before benchmarking.")


if __name__ == "__main__":
    main()

