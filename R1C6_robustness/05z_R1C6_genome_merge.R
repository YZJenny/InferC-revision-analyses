source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value=TRUE)[1]))), "04_GENOME_common.R"))
files <- c("R1C6_genome_LLS_common_universe_summary.tsv","R1C6_genome_devscore_common_universe_summary.tsv")
tables <- lapply(file.path(GENOME_OUT_DIR,files),function(f) {
    require_file(f); x <- read.delim(f)
    if(!setequal(x$level,c("hg19","hg38"))) stop("Missing build in ",f)
    if(anyDuplicated(x[,c("analysis","level","subset")])) stop("Duplicate summary rows")
    x
})
cols <- unique(unlist(lapply(tables,names)))
tables <- lapply(tables,function(x) {for(n in setdiff(cols,names(x))) x[[n]] <- NA; x[,cols]})
gb_write(do.call(rbind,tables),file.path(GENOME_OUT_DIR,"R1C6_genome_build_standard_long.tsv"))
gb_write(data.frame(analysis=c("LLS","DEV"),status="complete",scope=c("fragment_conversion_recount","fixed_counts_coordinate_phylop")),
         file.path(GENOME_OUT_DIR,"R1C6_genome_build_analysis_status.tsv"))
