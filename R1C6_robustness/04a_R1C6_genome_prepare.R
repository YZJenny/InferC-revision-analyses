source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value=TRUE)[1]))), "04_GENOME_common.R"))
suppressPackageStartupMessages(library(Matrix))
frontal <- read_required_rds(FRONTAL_FILES$cellbin)
lls <- gb_map(rownames(frontal$mat), "LLS", "hg19")
rm(frontal); gc()
dev <- read_required_rds(DEV_FILES$agg)
map <- gb_map(rownames(dev$agg), "DEV", "hg38")
rm(dev); gc()
tool <- Sys.getenv("BIGWIG_AVERAGE_OVER_BED", file.path(script_dir, "tools", "bigWigAverageOverBed"))
require_file(tool)
for (build in c("hg19", "hg38")) {
    bw <- Sys.getenv(paste0("PHYLOP_", toupper(build), "_BIGWIG"),
                     if(build == "hg19") "/home/database/annotation/hg19/hg19.100way.phyloP100way.bw" else "/home/database/annotation/hg38/hg38.phyloP100way.bw")
    require_file(bw)
    bed <- gb_bed(map[[build]]); bed$id <- map$id
    d <- file.path(GB_DIR, "DEV")
    bedfile <- file.path(d, paste0(build, ".bed"))
    gb_write_bed(bed, bedfile)
    output <- file.path(d, paste0(build, "_phylop.tsv"))
    gb_exec(tool, c(bw, bedfile, output))
    p <- read.table(output, sep="\t")
    if(ncol(p) != 6L) stop("Unexpected bigWigAverageOverBed schema")
    p <- p[gb_match(map$id, p[,1]), ]
    gb_write(data.frame(id=map$id, size=p[,2], covered=p[,3], coverage=p[,3]/p[,2], mean=p[,6]),
             file.path(d, paste0(build, "_coverage.tsv")))
    gb_write(data.frame(build, track=normalizePath(bw), bytes=file.info(bw)$size,
                        modified=as.character(file.info(bw)$mtime), statistic="mean_over_covered_bases"),
             file.path(d,paste0(build,"_track_provenance.tsv")))
}
gb_write(rbind(read.delim(file.path(GB_DIR,"LLS","mapping_qc.tsv")),
               read.delim(file.path(GB_DIR,"DEV","mapping_qc.tsv"))),
         file.path(GENOME_OUT_DIR,"R1C6_genome_common_mappable_summary.tsv"))
writeLines(capture.output(sessionInfo()), file.path(GB_DIR,"prepare_session.txt"))
