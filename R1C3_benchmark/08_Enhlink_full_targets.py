"""Full target run using the verified PDGFRA settings (Python >=3.7).

Keep 07_Enhlink_PDGFRA_pilot.py beside this script for shared input auditing.
No R or ArchR installation is needed. All logs go directly under base-dir.
"""
import argparse
import collections
import datetime
import hashlib
import importlib.util
import json
import math
import pathlib
import shutil
import subprocess


def require(ok, message):
    if not ok:
        raise ValueError(message)


def sha256(path):
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(8 * 1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def audit_output(path, metadata, peak_coords):
    target_map = {m["target_id"].lower(): m for m in metadata}
    require(len(target_map) == len(metadata), "Case-insensitive target ID collision")
    counts = collections.Counter()
    significant = collections.Counter()
    seen = set()
    zero_p = 0
    with path.open() as stream:
        for line_number, line in enumerate(stream, 1):
            if not line.strip() or line.startswith("#"):
                continue
            row = line.rstrip("\n").split("\t")
            require(len(row) == 10, "Unexpected BEDPE columns at line {}".format(line_number))
            key = row[9].lower()
            require(key in target_map, "Unmapped target: " + key)
            m = target_map[key]
            source = (row[0], int(row[1]), int(row[2]))
            target = (row[3], int(row[4]), int(row[5]))
            expected = (m["peak_chr"], int(m["peak_start0"]), int(m["peak_end"]))
            require(target == expected and source in peak_coords, "BEDPE coordinate mismatch")
            require(source != target, "Self-link in BEDPE")
            require(source[0] == target[0], "Unexpected trans-chromosomal link")
            gap = max(0, source[1] - target[2], target[1] - source[2])
            require(gap <= 500000, "Link beyond the configured neighborhood")
            p, score, adj = map(float, row[6:9])
            require(all(math.isfinite(x) for x in (p, score, adj)) and 0 <= p <= 1,
                    "Invalid p-value or score")
            link_key = (key, source, target)
            require(link_key not in seen, "Duplicate link for one target")
            seen.add(link_key)
            counts[key] += 1
            significant[key] += int(p < 0.05)
            zero_p += int(p == 0)
    return counts, significant, zero_p


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--base-dir", type=pathlib.Path,
                        default=pathlib.Path("/home/yanzijun/ZF/scr/R1C3_benchmark/Enhlink_benchmark"))
    parser.add_argument("--enhlink", default="/home/yanzijun/software/enhlinktools/bin/enhlink")
    parser.add_argument("--threads", type=int, default=20,
                        help="Enhlink worker threads. Default: 20")
    parser.add_argument("--run", action="store_true", help="Launch Enhlink after preflight")
    args = parser.parse_args()
    require(args.threads > 0, "--threads must be positive")
    helper = pathlib.Path(__file__).with_name("07_Enhlink_PDGFRA_pilot.py")
    require(helper.is_file(), "Keep 07_Enhlink_PDGFRA_pilot.py alongside this script")
    spec = importlib.util.spec_from_file_location("pilot", str(helper))
    pilot = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(pilot)
    base = args.base_dir
    _, mapping = pilot.audit(base / "targets")
    stem = "hg19_TSS2kb_promoter_associated_peak_targets"
    bed = base / "targets" / (stem + ".bed")
    metadata_file = base / "targets" / (stem + ".metadata.tsv")
    metadata = pilot.rows(metadata_file, True)
    require(len({m["target_id"].lower() for m in metadata}) == len(metadata),
            "Case-insensitive target ID collision")
    matrix_dir = base / "filtered_peak_bc_matrix"
    peak_file, cell_file = matrix_dir / "peaks.bed", matrix_dir / "barcodes.tsv"
    peaks, cells = pilot.rows(peak_file), pilot.rows(cell_file)
    require(len(peaks) == 115415 and len(cells) == 8006, "Benchmark dimensions changed")
    require(all(len(c) == 1 and c[0] for c in cells) and len({tuple(c) for c in cells}) == 8006,
            "Invalid barcode list")
    coords = [(p[0], int(p[1]), int(p[2])) for p in peaks]
    coord_set = set(coords)
    require(len(coord_set) == 115415, "Duplicate peaks")
    require(all(c != "chrM" and s >= 0 and e > s for c, s, e in coords), "Invalid nuclear peaks")
    require(all(coords[i - 1] == coord for i, coord in mapping.items()), "Peak index mismatch")
    # Overlapping peaks could aggregate multiple features into one target signal.
    by_chr = collections.defaultdict(list)
    for index, (chrom, start, end) in enumerate(coords, 1):
        by_chr[chrom].append((start, end, index))
    ambiguous = set()
    for intervals in by_chr.values():
        active = []
        for start, end, index in sorted(intervals):
            active = [(e, i) for e, i in active if e > start]
            if active:
                ambiguous.add(index)
                ambiguous.update(i for _, i in active)
            active.append((end, index))
    require(not ambiguous.intersection(mapping),
            "Some target peaks overlap additional matrix peaks; inspect before full run")
    matrix = matrix_dir / "matrix.mtx"
    with matrix.open() as stream:
        header = stream.readline().split()
        require(len(header) == 5 and header[:3] == ["%%MatrixMarket", "matrix", "coordinate"]
                and header[3] in ("integer", "real") and header[4] == "general", "Invalid MTX format")
        dims = next(line for line in stream if line.strip() and not line.startswith("%"))
        nr, nc, nnz = map(int, dims.split())
        require((nr, nc) == (115415, 8006) and nnz > 0, "Matrix dimensions incorrect")
    print("PREFLIGHT_OK: 21689 targets; 19195 target peaks; 8006 cells; nnz header:", nnz, flush=True)
    if not args.run:
        print("Checks only. Add --run to start full analysis.")
        return
    executable = shutil.which(args.enhlink)
    require(executable is not None, "Enhlink executable not found")
    stamp = datetime.datetime.now().strftime("%Y%m%d_%H%M%S_%f")
    log_prefix = base / ("08_Enhlink_full_targets_" + stamp)
    help_result = subprocess.run([executable, "-h"], stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                                 universal_newlines=True, timeout=30)
    pathlib.Path(str(log_prefix) + "_help.log").write_text(help_result.stdout)
    flags = ["mat", "xgi", "ygi", "gtf", "out", "format", "threads", "n_boot", "neighborhood",
             "merging_cutoff", "rmPeaksInTargets", "linkType", "threshold"]
    require(all("-" + f in help_result.stdout.split() for f in flags), "Unsupported Enhlink CLI")
    version = subprocess.check_output([executable, "-version"], universal_newlines=True, timeout=30)
    require("0.21.4" in version, "Version differs from pilot; validate before proceeding")
    run_dir = base / "full_targets" / stamp
    run_dir.mkdir(parents=True, exist_ok=False)
    shutil.copyfile(bed, run_dir / "targets.bed")
    shutil.copyfile(metadata_file, run_dir / "targets.metadata.tsv")
    results = run_dir / "results_dense"
    command = [executable, "-mat", str(matrix), "-xgi", str(cell_file), "-ygi", str(peak_file),
               "-gtf", str(run_dir / "targets.bed"), "-out", str(results), "-format", "cellRanger",
               "-threads", str(args.threads), "-n_boot", "100", "-neighborhood", "500000", "-merging_cutoff", "0",
               "-rmPeaksInTargets", "-linkType", "all", "-threshold", "1"]
    manifest = {"version": version.strip(), "command": command,
                "sha256": {str(p): sha256(p) for p in
                           (pathlib.Path(executable), matrix, peak_file, cell_file, bed, metadata_file)},
                "note": "Same pilot settings; no keep_sparse. Output absence is not a negative label. "
                        "Target-overlap exclusions and eligible pair coverage require downstream auditing. "
                        "No random seed was exposed by the verified CLI; reruns can differ."}
    (run_dir / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
    engine_log = pathlib.Path(str(log_prefix) + "_engine.log")
    print("RUN_DIR:", run_dir, "\nENGINE_LOG:", engine_log, "\nCOMMAND:", command, flush=True)
    with engine_log.open("w") as stream:
        completed = subprocess.run(command, stdout=stream, stderr=subprocess.STDOUT)
    require(completed.returncode == 0, "Enhlink failed; see " + str(engine_log))
    output = results / "all.bedpe"
    require(output.is_file(), "Missing all.bedpe after run")
    counts, sig, zeros = audit_output(output, metadata, coord_set)
    with (run_dir / "target_output_status.tsv").open("w") as stream:
        stream.write("target_id\tpeak_index\tgene_symbol\toutput_links\tfdr_lt_0.05\tstatus\n")
        for m in metadata:
            key = m["target_id"].lower()
            status = "links_emitted" if counts.get(key, 0) else "no_links_emitted_reason_unresolved"
            stream.write("\t".join([m["target_id"], m["peak_index"], m["gene_symbol"],
                                    str(counts.get(key, 0)), str(sig.get(key, 0)), status]) + "\n")
    summary = {"targets_requested": len(metadata), "targets_with_output": len(counts),
               "targets_without_output": len(metadata) - len(counts), "output_links": sum(counts.values()),
               "links_fdr_lt_0.05": sum(sig.values()), "reported_zero_fdr": zeros,
               "output_sha256": sha256(output),
               "coverage_note": "Output counts are NOT the evaluated candidate-pair universe."}
    (run_dir / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print("OUTPUT_AUDIT_OK:", json.dumps(summary), "\nFULL_RUN_FINISHED:", run_dir, flush=True)


if __name__ == "__main__":
    main()

