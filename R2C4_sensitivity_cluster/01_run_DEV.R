args<-commandArgs(TRUE);dataset<-args[1];stopifnot(dataset %in% c('Liver','Teratoma'))
f<-grep('^--file=',commandArgs(FALSE),value=TRUE)[1];root<-dirname(normalizePath(sub('^--file=','',f)));source(file.path(dirname(root),'00_revision_common.R'))
out<-file.path(root,dataset);dir.create(out,showWarnings=FALSE)
p<-file.path('/home/database/data/inferX',if(dataset=='Liver')'humanLiverOrganoid' else 'humanTeratoma','scATAC')
if(file.exists(file.path(out,'COMPLETED')))quit(status=0)
log_msg('DEV ',dataset,' loading pbmc/aggregation')
pbmc<-readRDS(file.path(p,'rds/pbmc.rds'));assay<-if(dataset=='Liver')'peaks' else 'MERGE';mat<-pbmc[[assay]]@data;cells<-colnames(mat);batch<-as.character(pbmc$batch);names(batch)<-colnames(pbmc);batch<-batch[cells]
coords<-if(dataset=='Liver')readRDS(file.path(p,'rds/pbmc_umap.rds')) else pbmc@reductions$umap@cell.embeddings
coords<-coords[cells,,drop=FALSE]
if(dataset=='Liver'){stopifnot(all(batch %in% c('hm1','hm2','dm1','dm2')));groups<-ifelse(batch %in% c('hm1','hm2'),'HM','DM');levels_group<-c('HM','DM')}else{stopifnot(any(batch=='h9esc'));groups<-ifelse(batch=='h9esc','H9_ESC','Teratoma');levels_group<-c('H9_ESC','Teratoma')}
names(groups)<-cells;write_tsv(as.data.frame(table(batch=batch,group=groups)),file.path(out,'batch_group_counts.tsv'));rm(pbmc);gc()
original<-readRDS(file.path(p,'rds/AGG.rds'));oldcl<-original$clst[cells];stopifnot(!anyNA(oldcl),length(unique(oldcl))==1000)
conns<-readRDS(file.path(p,'rds/ciceroFrame_conns_D.rds'))
phypath<-if(dataset=='Liver')file.path(p,'data/GSE159557_RAW/ALL_PEAK.bed.hg19.phyloP100way.txt') else file.path(p,'data/ALL_PEAK.bed.hg19.phyloP100way.txt')
phy<-read.table(phypath,sep='\t',stringsAsFactors=FALSE);rownames(phy)<-phy[,1];pr<-rank(phy[,6],ties.method='average');names(pr)<-gsub('-','_',phy[,1],fixed=TRUE)
# Preserve the exact original >= rank-threshold rule, including ties.
rr<-rank(conns[,3],ties.method='average')+rank(pr[as.character(conns[,1])]+pr[as.character(conns[,2])],ties.method='average')
cut<-sort(rr,decreasing=TRUE)[200000];stopifnot(is.finite(cut));selected<-which(rr>=cut)
net<-as.matrix(inferloop.getUniqLoop(conns[selected,,drop=FALSE])[,1:2,drop=FALSE]);net<-matrix(gsub('_','-',net,fixed=TRUE),ncol=2)
present_original<-net[,1] %in% rownames(original$agg) & net[,2] %in% rownames(original$agg)
write_tsv(data.frame(selected_pairs=nrow(net),excluded_by_original_calLoopScore_peak_filter=sum(!present_original)),file.path(out,'pair_coverage.tsv'))
net<-net[present_original,,drop=FALSE]
stopifnot(all(net %in% rownames(mat)));p1<-phy[net[,1],6];p2<-phy[net[,2],6];stopifnot(all(is.finite(p1)),all(is.finite(p2)))
write_tsv(data.frame(peak1=net[,1],peak2=net[,2],p1=p1,p2=p2),file.path(out,'fixed_pairs.tsv'))
mat<-mat[unique(as.vector(net)),,drop=FALSE];rm(conns,phy,rr,pr);gc()
log_msg(dataset,': cells=',length(cells),'; peaks=',nrow(mat),'; fixed loops=',nrow(net))
score_dev<-function(a,label){validate_block(a,net);nu<-de<-numeric(ncol(a))
 for(start in seq(1,nrow(net),by=1000)){ix<-start:min(nrow(net),start+999);w<-abs(score_block(a,net[ix,,drop=FALSE])$weighted);nu<-nu+as.numeric(crossprod(w,p1[ix]*p2[ix]));de<-de+as.numeric(crossprod(w,abs(p1[ix])+abs(p2[ix])));if(max(ix)%%20000==0||max(ix)==nrow(net))log_msg(label,' scored ',max(ix),'/',nrow(net))}
 cs<-setNames(nu/de,colnames(a));stopifnot(!any(is.infinite(cs)));cs}
# Baseline from the original stored AGG, without smoothing (SS1, as in Fig6B-C).
log_msg('Recompute ',dataset,' original stored aggregation')
origscore<-score_dev(as.matrix(original$agg[rownames(mat),,drop=FALSE]),paste0(dataset,' saved baseline'))
origcell<-origscore[as.character(oldcl)];names(origcell)<-cells
if(dataset=='Teratoma'){
 saved<-readRDS(file.path(p,'rds/SS1.rds'));if(!is.null(names(saved))&&setequal(names(saved),cells))saved<-saved[cells]
 archive_equal<-isTRUE(all.equal(unname(as.numeric(origcell)),unname(as.numeric(saved)),tolerance=1e-9))
 archive_cluster_match<-if(length(names(saved))==length(oldcl))mean(as.character(oldcl)==names(saved)) else NA_real_
 write_tsv(data.frame(score_cache_matches_current_AGG=archive_equal,cluster_id_agreement=archive_cluster_match,score_spearman=cor(as.numeric(origcell),as.numeric(saved),method='spearman',use='complete.obs'),reference='current original AGG and original source; fresh seed123 membership must reproduce AGG exactly'),file.path(out,'SS1_cache_reconciliation.tsv'))
 if(!archive_equal)log_msg('Stored SS1 does not correspond to current AGG. Retaining discrepancy audit; primary baseline is the fully reconstructed original pipeline.')
}
original_test<-stats::t.test(origcell[groups==levels_group[1]],origcell[groups==levels_group[2]],alternative='two.sided',paired=FALSE,var.equal=FALSE)
write_tsv(data.frame(dataset=dataset,nominal_p=original_test$p.value,mean_a=mean(origcell[groups==levels_group[1]],na.rm=TRUE),mean_b=mean(origcell[groups==levels_group[2]],na.rm=TRUE)),file.path(out,'original_reconciliation.tsv'))
if(dataset=='Liver')stopifnot(abs(original_test$p.value-0.01497)<1e-4)
results<-list()
for(k in c(500L,1000L,2000L)){
 log_msg('START ',dataset,' clusters=',k,' seed123, within batches')
 aggcheck<-inferc.aggMat(as.matrix(mat[1:10,,drop=FALSE]),coords,clstNum=k,seed=123,BATCH=batch)
 cl<-aggcheck$clst[cells];stopifnot(!anyNA(cl));a<-mean_agg(mat,cl)
 stopifnot(isTRUE(all.equal(unname(a[1:10,]),unname(aggcheck$agg[,match(colnames(a),colnames(aggcheck$agg)),drop=FALSE]),tolerance=1e-10)))
 # Computational clusters cannot mix batches or the compared developmental groups.
 stopifnot(all(colSums(table(batch,cl)>0)==1),all(colSums(table(groups,cl)>0)==1))
 cs<-score_dev(a,paste(dataset,k));ss<-cs[as.character(cl)];names(ss)<-cells
 if(k==1000){stopifnot(identical(as.integer(cl),as.integer(oldcl)),isTRUE(all.equal(unname(as.numeric(ss)),unname(as.numeric(origcell)),tolerance=1e-9)));log_msg(dataset,' original 1000-cluster score exactly reproduced')}
 x<-ss[groups==levels_group[1]];y<-ss[groups==levels_group[2]]
 tt<-stats::t.test(x,y,alternative='two.sided',paired=FALSE,var.equal=FALSE)
 results[[as.character(k)]]<-data.frame(dataset=dataset,clusters=k,seed=123,group_a=levels_group[1],group_b=levels_group[2],n_cells_a=length(x),n_cells_b=length(y),n_valid_cells_a=sum(is.finite(x)),n_valid_cells_b=sum(is.finite(y)),n_clusters_a=length(unique(cl[groups==levels_group[1]])),n_clusters_b=length(unique(cl[groups==levels_group[2]])),n_nonfinite_cluster_scores=sum(!is.finite(cs)),mean_a=mean(x,na.rm=TRUE),mean_b=mean(y,na.rm=TRUE),mean_difference=mean(x,na.rm=TRUE)-mean(y,na.rm=TRUE),median_a=median(x,na.rm=TRUE),median_b=median(y,na.rm=TRUE),t=unname(tt$statistic),df=unname(tt$parameter),nominal_p=tt$p.value,ci_low=tt$conf.int[1],ci_high=tt$conf.int[2],test='unpaired two-sided Welch t-test; nominal cell-level P')
 save_atomic(list(cluster_score=cs,cell_score=ss,clst=cl,batch=batch,group=groups,group_order=levels_group,stats=results[[as.character(k)]]),file.path(out,paste0('clusters',k,'_scores.rds')))
 log_msg('DONE ',dataset,' clusters=',k,' nominal P=',format(tt$p.value,digits=6));rm(a);gc()
}
write_tsv(do.call(rbind,results),file.path(out,'tests.tsv'));writeLines(capture.output(sessionInfo()),file.path(out,'sessionInfo.txt'));writeLines(format(Sys.time(),'%F %T'),file.path(out,'COMPLETED'))
