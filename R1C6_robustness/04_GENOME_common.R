# Shared genome-build utilities. No perturbation implementation is duplicated.
# The server's toolkit XML crashes on load. Use the verified conda XML with
# the matching conda R interpreter, without modifying any shared package library.
xml_lib <- Sys.getenv("GENOME_XML_LIBRARY", "/home/yanzijun/miniconda/envs/r4.2/lib/R/library")
if (dir.exists(file.path(xml_lib,"XML"))) loadNamespace("XML", lib.loc=xml_lib)
genome_script_dir <- function() {
    a <- grep("^--file=", commandArgs(FALSE), value = TRUE)
    dirname(normalizePath(sub("^--file=", "", a[1])))
}
script_dir <- genome_script_dir()
source(file.path(script_dir, "00_R1C6_config.R"))
source(file.path(script_dir, "01_R1C6_common_functions.R"))
GB_DIR <- GENOME_OUT_DIR
dir.create(GB_DIR, recursive = TRUE, showWarnings = FALSE)
gb_write <- function(x, path) write.table(x, path, sep = "\t", quote = FALSE, row.names = FALSE)
gb_write_bed <- function(x, path) {
    y <- x
    y$start <- format(y$start, scientific = FALSE, trim = TRUE)
    y$end <- format(y$end, scientific = FALSE, trim = TRUE)
    write.table(y, path, sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
}
gb_ids <- function(x) {
    x <- as.character(x)
    # InferC connection tables use chr_start_end, whereas matrix row names use
    # chr-start-end. Replace only the final two coordinate separators so that
    # underscores within contig names are preserved.
    i <- grepl("^.+_[0-9]+_[0-9]+$", x)
    x[i] <- sub("^(.+)_([0-9]+)_([0-9]+)$", "\\1-\\2-\\3", x[i])
    x
}
gb_unique <- function(x, label) {
    if (is.null(x) || anyNA(x) || any(!nzchar(x)) || anyDuplicated(x)) stop("Invalid IDs: ", label)
    invisible(x)
}
gb_match <- function(want, have) {
    gb_unique(have, "lookup")
    i <- match(want, have)
    if (anyNA(i)) stop("Missing IDs: ", paste(head(want[is.na(i)]), collapse = ", "))
    i
}
gb_bed <- function(ids) {
    ids <- gb_ids(ids)
    if (any(!grepl("^.+-[0-9]+-[0-9]+$", ids))) stop("Invalid peak coordinates")
    out <- data.frame(
        chr = sub("-[0-9]+-[0-9]+$", "", ids),
        start = as.numeric(sub("^.*-([0-9]+)-[0-9]+$", "\\1", ids)),
        end = as.numeric(sub("^.*-[0-9]+-([0-9]+)$", "\\1", ids))
    )
    if (any(out$start < 0 | out$end <= out$start)) stop("Invalid intervals")
    out
}
gb_key <- function(a, b) paste(pmin(a, b), pmax(a, b), sep = ".And.")
gb_exec <- function(exe, args) {
    status <- system2(exe, vapply(args, shQuote, character(1)))
    if (status != 0L) stop("Command failed: ", exe)
}
gb_map <- function(ids, analysis, native) {
    # LLS IDs come from Signac GRanges (1-based); DEV annotation retains the
    # original pipeline's direct numeric BED export convention.
    gb_unique(ids, analysis)
    d <- file.path(GB_DIR, analysis)
    dir.create(d, showWarnings = FALSE)
    src <- gb_bed(ids)
    if (analysis == "LLS") src$start <- src$start - 1
    src$id <- sprintf("p%07d", seq_along(ids))
    gb_write_bed(src, file.path(d, "source.bed"))
    target <- if (native == "hg19") "hg38" else "hg19"
    lift <- Sys.getenv("LIFTOVER", "/home/yanzijun/miniconda/bin/liftOver")
    chain <- CHAIN_FILES[[paste0(native, "_to_", target)]]
    backchain <- CHAIN_FILES[[paste0(target, "_to_", native)]]
    for (p in c(lift, chain, backchain)) require_file(p)
    gb_exec(lift, c("-minMatch=1.0", file.path(d, "source.bed"), chain,
                   file.path(d, "forward.bed"), file.path(d, "forward.unmapped.bed")))
    gb_exec(lift, c("-minMatch=1.0", file.path(d, "forward.bed"), backchain,
                   file.path(d, "back.bed"), file.path(d, "back.unmapped.bed")))
    readbed <- function(p) {
        if (file.info(p)$size == 0) stop("Empty liftOver output: ", p)
        read.table(p, sep = "\t", col.names = c("chr", "start", "end", "id"))
    }
    f <- readbed(file.path(d, "forward.bed")); b <- readbed(file.path(d, "back.bed"))
    coord <- function(x) paste(x$chr, x$start, x$end, sep = "-")
    unique_both <- function(x) !duplicated(x) & !duplicated(x, fromLast = TRUE)
    f <- f[unique_both(f$id) & unique_both(coord(f)), ]
    b <- b[unique_both(b$id), ]
    fi <- match(src$id, f$id); bi <- match(src$id, b$id)
    ok <- !is.na(fi) & !is.na(bi) & coord(src) == coord(b[bi, ])
    ok[is.na(ok)] <- FALSE
    standard_chr <- function(x) grepl("^chr([1-9]|1[0-9]|2[0-2]|X|Y)$", x)
    ok <- ok & standard_chr(src$chr)
    ok[ok] <- standard_chr(f$chr[fi[ok]]) & standard_chr(b$chr[bi[ok]])
    out <- data.frame(id = src$id[ok], native_peak = ids[ok])
    if (analysis == "LLS") { src$start <- src$start + 1; f$start <- f$start + 1 }
    out[[native]] <- coord(src)[ok]; out[[target]] <- coord(f)[fi[ok]]
    if (nrow(out) < 3) stop("Insufficient reciprocal mappings")
    gb_write(out, file.path(d, "peak_map.tsv"))
    gb_write(data.frame(analysis, input = length(ids), reciprocal_exact = nrow(out),
                        excluded = sum(!ok)), file.path(d, "mapping_qc.tsv"))
    out
}
gb_readmap <- function(a) read.delim(file.path(GB_DIR, a, "peak_map.tsv"))
gb_pairs <- function(net, map, build) {
    a <- map$id[match(gb_ids(net[, 1]), map[[build]])]
    b <- map$id[match(gb_ids(net[, 2]), map[[build]])]
    key <- gb_key(a, b)
    key[is.na(a) | is.na(b) | a == b] <- NA_character_
    key
}
gb_net <- function(keys, map, build) {
    z <- do.call(rbind, strsplit(keys, ".And.", fixed = TRUE))
    matrix(map[[build]][gb_match(as.vector(z), map$id)], ncol = 2)
}
gb_eligible <- function(keys, map, window = 500000) {
    keep <- rep(TRUE, length(keys))
    for (build in c("hg19", "hg38")) {
        z <- gb_net(keys, map, build); a <- gb_bed(z[, 1]); b <- gb_bed(z[, 2])
        keep <- keep & a$chr == b$chr & abs((a$start+a$end-b$start-b$end)/2) <= window
    }
    keys[keep]
}
gb_source <- function() {
    require_file(INFERC_SOURCE)
    source(INFERC_SOURCE, local = .GlobalEnv)
}
gb_connections <- function(mat, coords, build, outdir) {
    load_cicero_environment()
    genome <- read.table(file.path("/home/database/reference", build, paste0(build, ".fa.size")),
                         col.names = c("chr", "length"))
    coords <- coords[gb_match(colnames(mat), rownames(coords)), , drop = FALSE]
    set.seed(R1C6_SEED)
    cds <- inferc.ciceroFrame_step01_prepareInput(mat, used_coords = coords,
               genome.df = genome, window = 500000, sample_num = 100)
    set.seed(R1C6_SEED)
    conns <- inferc.ciceroFrame_step02_runUsedFuntion(cds, genome, 500000, 100, inferc.rowCalD)
    saveRDS(conns, file.path(outdir, paste0(build, "_conns.rds")))
    conns
}
gb_conns_by_id <- function(conns, map, build) {
    keys <- gb_pairs(conns[, 1:2, drop = FALSE], map, build)
    ok <- !is.na(keys) & is.finite(as.numeric(conns[, 3]))
    # Symmetric directional records refer to the same undirected pair.
    tapply(as.numeric(conns[ok, 3]), keys[ok], mean)
}
gb_summary <- function(analysis, build, subset, stability, performance, n_cells,
                       n_peaks, counts, n_pairs, scope) {
    data.frame(analysis, perturbation = "genome_build", level = build, replicate = 0L,
               subset, stability_spearman = stability, performance_spearman = performance,
               n_cells, n_peaks, total_counts = counts, n_pairs, scope)
}
