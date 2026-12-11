source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value=TRUE)[1]))), "04_GENOME_common.R"))
gb_source()
suppressPackageStartupMessages({library(Seurat); library(Signac); library(Matrix); library(GenomicRanges)})
d <- file.path(GB_DIR, "LLS"); map <- gb_readmap("LLS")
pbmc <- read_required_rds(FRONTAL_FILES$seurat)
cells <- colnames(pbmc); gb_unique(cells, "frontal cells")
coords <- pbmc@reductions$umap@cell.embeddings[cells, , drop=FALSE]
types <- setNames(as.character(pbmc$type), cells)
# The original macs2 assay was created from counts without further normalization.
# Stop if the actual server object no longer follows that processing history.
if (!isTRUE(all.equal(pbmc[["macs2"]]@counts, pbmc[["macs2"]]@data)))
    stop("macs2 data differs from counts; establish normalization before recounting")
original_common_counts <- pbmc[["macs2"]]@counts[
    gb_match(map$hg19, rownames(pbmc[["macs2"]]@counts)),
    gb_match(cells, colnames(pbmc[["macs2"]]@counts)),
    drop = FALSE
]
rm(pbmc); gc()
clst <- read_required_rds(FRONTAL_FILES$cellbin)$clst
clst <- clst[gb_match(cells, names(clst))]
original_conns <- read_required_rds(FRONTAL_FILES$conns_all)
reference <- read_required_rds(FRONTAL_FILES$count_all)
net0 <- do.call(rbind, strsplit(rownames(original_conns), ".And.", fixed=TRUE))
keys <- gb_pairs(net0, map, "hg19")
ok <- !is.na(keys) & !duplicated(keys)
refrows <- rownames(original_conns)[ok]
keys <- keys[ok]
reference <- reference[gb_match(refrows, rownames(reference)), , drop=FALSE]
rownames(reference) <- keys
keys <- gb_eligible(keys, map)
reference <- reference[keys, , drop=FALSE]
type_map <- c(
    AS = "Astro",
    MG = "Microglia",
    NE = "Neuron.Ex.Glu",
    NI = "Neuron.In.GABA",
    OD = "ODC",
    OP = "OPC"
)
reference <- reference[, gb_match(c(names(type_map), "ALL"), colnames(reference)), drop=FALSE]
colnames(reference) <- c(unname(type_map), "All")
saveRDS(reference, file.path(d,"common_hg19_scHiC_reference.rds"))
rm(original_conns, net0); gc()
counts_total <- list(); bins <- list(); connections <- list()
rebuild_all <- FALSE
for (build in c("hg19", "hg38")) {
    count_path <- file.path(d, paste0(build,"_counts.rds"))
    conns_path <- file.path(d, paste0(build,"_conns.rds"))
    path <- file.path(d, paste0(build,"_fragments.sorted.tsv.gz"))
    require_file(path); require_file(paste0(path,".tbi"))
    use_cache <- file.exists(count_path) && file.exists(conns_path) && !rebuild_all
    if (use_cache) {
        message("Reusing validated ", build, " counts and connections.")
        mat <- readRDS(count_path)
        mat <- mat[gb_match(map[[build]], rownames(mat)), gb_match(cells, colnames(mat)), drop=FALSE]
        conns <- readRDS(conns_path)
        if (build == "hg19" && Matrix::nnzero(mat - original_common_counts) != 0L) {
            message("Cached hg19 counts fail the original-matrix identity check; rebuilding both builds.")
            use_cache <- FALSE
            rebuild_all <- TRUE
        }
    }
    if (!use_cache) {
        if (build == "hg19") rebuild_all <- TRUE
        bed <- gb_bed(map[[build]])
        gr <- GRanges(bed$chr, IRanges(bed$start, bed$end))
        frag <- CreateFragmentObject(path, cells=setNames(cells,cells), validate.fragments=FALSE)
        # In Signac 1.17.1, keep_all_features=TRUE expands every 2,000-feature
        # chunk to the full feature set before rbind, causing the final reorder
        # to retain only the first chunk's counts. All common peaks use canonical
        # chromosomes present in the tabix files, so no padding is required.
        mat <- FeatureMatrix(fragments=frag, features=gr, cells=cells, keep_all_features=FALSE)
        mat <- mat[gb_match(map[[build]], rownames(mat)), gb_match(cells,colnames(mat)),drop=FALSE]
        rownames(mat) <- map[[build]]
        if (build == "hg19" && Matrix::nnzero(mat - original_common_counts) != 0L) {
            stop("Recounted hg19 matrix does not reproduce the original macs2 counts on common peaks.")
        }
        saveRDS(mat, count_path)
        conns <- gb_connections(mat, coords, build, d)
    }
    counts_total[[build]] <- sum(mat)
    bins[[build]] <- inferc.generate_mean(mat, clst)
    connections[[build]] <- gb_conns_by_id(conns, map, build)
    rm(mat); gc()
}
rm(original_common_counts); gc()
keys <- Reduce(intersect, list(keys,names(connections$hg19),names(connections$hg38)))
if (length(keys)<3) stop("Insufficient common LLS pairs")
gb_write(data.frame(pair_id=keys),file.path(d,"common_pairs.tsv"))
reference <- reference[keys,,drop=FALSE]
positive <- reference[, "All"] > 0
scores <- list(); performance <- list()
for (build in c("hg19","hg38")) {
    net <- gb_net(keys,map,build)
    ils <- inferloop.inferLoopSignal(bins[[build]],net,r=0)
    ils <- ils[gb_match(paste(net[,1],net[,2],sep=".And."),rownames(ils)),,drop=FALSE]
    tab <- table(types,clst)
    tag <- rownames(tab)[apply(tab,2,which.max)]
    names(tag) <- colnames(tab)
    tag <- tag[gb_match(colnames(ils),names(tag))]
    type_ils <- inferc.generate_mean(ils,tag)
    type_names <- unname(type_map)
    type_ils <- type_ils[,gb_match(type_names,colnames(type_ils)),drop=FALSE]
    rownames(type_ils) <- keys
    bin_counts <- table(factor(tag, levels=type_names))
    if (any(bin_counts == 0L)) stop("Cannot construct ALL LLS: a Fig. 1B cell type has no bins")
    type_ils <- cbind(
        type_ils,
        All=drop(as.matrix(type_ils) %*% (as.numeric(bin_counts) / sum(bin_counts)))
    )
    weights <- matrix(connections[[build]][keys],ncol=1,dimnames=list(keys,"D"))
    scores[[build]] <- type_ils * sigmoid(weights[,1])
    perf <- evaluate_lls_benchmark(
        type_ils[,type_names,drop=FALSE],
        weights,
        reference[,type_names,drop=FALSE]
    )$summary
    all_performance <- safe_cor(scores[[build]][positive,"All"],reference[positive,"All"])
    mean_performance <- mean(c(perf$spearman_scHiC,all_performance),na.rm=TRUE)
    perf$mean_diag_spearman <- mean_performance
    performance[[build]] <- rbind(
        perf,
        data.frame(
            cell_type="All",
            spearman_scHiC=all_performance,
            mean_diag_spearman=mean_performance,
            stringsAsFactors=FALSE
        )
    )
    saveRDS(list(scores=scores[[build]],gls=weights,reference=reference),file.path(d,paste0(build,"_benchmark.rds")))
}
out <- do.call(rbind,lapply(c("hg19","hg38"),function(build) {
    do.call(rbind,lapply(seq_len(ncol(reference)),function(j) {
        subset_name <- colnames(reference)[j]
        gb_summary("LLS",build,colnames(reference)[j],
                   safe_cor(scores$hg19[positive,j],scores$hg38[positive,j]),
                   performance[[build]]$spearman_scHiC[j],
                   if (subset_name == "All") length(types) else sum(types==subset_name),
                   nrow(map),counts_total[[build]],length(keys),"fragment_conversion_recount")
    }))
}))
gb_write(out,file.path(GENOME_OUT_DIR,"R1C6_genome_LLS_common_universe_summary.tsv"))
gb_write(data.frame(candidate_common= nrow(reference),benchmark_positive=sum(positive)),file.path(d,"benchmark_qc.tsv"))
writeLines(capture.output(sessionInfo()),file.path(d,"session.txt"))
