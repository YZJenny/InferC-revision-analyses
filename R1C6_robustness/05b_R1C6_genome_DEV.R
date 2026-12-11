source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value=TRUE)[1]))), "04_GENOME_common.R"))
gb_source()
suppressPackageStartupMessages(library(Matrix))
d <- file.path(GB_DIR,"DEV"); map <- gb_readmap("DEV")
phylop <- lapply(c("hg19","hg38"),function(b) {
    p <- read.table(file.path(d,paste0(b,"_phylop.tsv")),sep="\t")
    p[gb_match(map$id,p[,1]),,drop=FALSE]
}); names(phylop) <- c("hg19","hg38")
min_coverage <- as.numeric(Sys.getenv("GENOME_MIN_PHYLOP_COVERAGE","1"))
if (!is.finite(min_coverage) || min_coverage<=0 || min_coverage>1) stop("Invalid coverage threshold")
valid <- Reduce(`&`, lapply(phylop,function(p) p[,3]>0 & p[,3]/p[,2]>=min_coverage & is.finite(p[,6])))
gb_write(data.frame(id=map$id,retained=valid),file.path(d,"phylop_eligibility.tsv"))
map <- map[valid,]; phylop <- lapply(phylop,function(p) p[valid,,drop=FALSE])
if(nrow(map)<3) stop("Insufficient common phyloP coverage")
meta <- read_required_rds(DEV_FILES$meta); gb_unique(rownames(meta),"DEV metadata")
age <- read_required_rds(DEV_FILES$age)
if(is.null(names(age))) {
    if(length(age)!=nrow(meta)) stop("Unnamed AGE length mismatch")
    names(age) <- rownames(meta)
}
agg <- read_required_rds(DEV_FILES$agg)
cells <- names(agg$clst); gb_unique(cells,"DEV cluster cells")
meta <- meta[gb_match(cells,rownames(meta)),,drop=FALSE]
age <- age[gb_match(cells,names(age))]
mat <- agg$agg[gb_match(map$native_peak,gb_ids(rownames(agg$agg))),,drop=FALSE]
coords <- read_required_rds(DEV_FILES$umap)
raw <- read_required_rds(DEV_FILES$atac)
raw <- raw[gb_match(map$native_peak,gb_ids(rownames(raw))),gb_match(cells,colnames(raw)),drop=FALSE]
total_signal <- sum(raw)
count_input <- read_required_rds(file.path(DEV_RDS_DIR,"GSE204682_count_matrix_snATAC.RDS"))
total_counts <- sum(count_input[gb_match(map$native_peak,gb_ids(rownames(count_input))),
                                gb_match(cells,colnames(count_input)),drop=FALSE])
rm(count_input); gc()
set.seed(R1C6_SEED)
sample_cells <- sort(sample(cells,min(5000L,length(cells))))
gb_write(data.frame(cell=sample_cells),file.path(d,"connection_sample_cells.tsv"))
sample_mat <- raw[,sample_cells,drop=FALSE]; rm(raw); gc()
connections <- list()
for(build in c("hg19","hg38")) {
    rownames(sample_mat) <- map[[build]]
    connections[[build]] <- gb_conns_by_id(gb_connections(sample_mat,coords,build,d),map,build)
}
keys <- gb_eligible(intersect(names(connections$hg19),names(connections$hg38)),map)
if(length(keys)<3) stop("Insufficient common DEV connections")
selected <- list(); conns <- list()
for(build in c("hg19","hg38")) {
    net <- gb_net(keys,map,build)
    conns[[build]] <- data.frame(p1=gsub("-","_",net[,1],fixed=TRUE),p2=gsub("-","_",net[,2],fixed=TRUE),D=connections[[build]][keys])
    phylop[[build]][,1] <- map[[build]]
    selected[[build]] <- gb_pairs(select_dev_conns(conns[[build]],phylop[[build]]),map,build)
}
# Both builds must score exactly the same selected pairs. A build-specific
# top-rank set alone would confound score stability with pair-set changes.
common <- intersect(selected$hg19,selected$hg38)
if(length(common)<3) stop("Insufficient jointly selected DEV pairs")
gb_write(data.frame(pair_id=common),file.path(d,"common_selected_pairs.tsv"))
gb_write(data.frame(common_candidates=length(keys),selected_hg19=length(selected$hg19),
                    selected_hg38=length(selected$hg38),joint_selected=length(common)),file.path(d,"pair_qc.tsv"))
results <- list()
for(build in c("hg19","hg38")) {
    rownames(mat) <- map[[build]]
    c2 <- conns[[build]][match(common,keys),,drop=FALSE]
    clst <- as.character(agg$clst)
    # Explicit column names prevent numeric cluster labels from being used as positions.
    gb_match(clst,colnames(mat))
    results[[build]] <- calc_dev_from_inputs(mat,c2,phylop[[build]],clst)
    names(results[[build]]$cell_score) <- cells
    saveRDS(results[[build]],file.path(d,paste0(build,"_devscore.rds")))
}
lineages <- make_lineages(meta)
out <- do.call(rbind,lapply(c("hg19","hg38"),function(build) {
    do.call(rbind,lapply(names(lineages),function(s) {
        i <- lineages[[s]]
        row <- gb_summary("DEV",build,s,
               safe_cor(results$hg19$cell_score[i],results$hg38$cell_score[i]),
               -safe_cor(results[[build]]$cell_score[i],age[i]),length(i),nrow(map),
               total_counts,length(common),"fixed_counts_coordinate_phylop")
        row$spearman_score_age <- -row$performance_spearman
        row$total_normalized_signal <- total_signal
        row
    }))
}))
gb_write(out,file.path(GENOME_OUT_DIR,"R1C6_genome_devscore_common_universe_summary.tsv"))
writeLines(capture.output(sessionInfo()),file.path(d,"session.txt"))
