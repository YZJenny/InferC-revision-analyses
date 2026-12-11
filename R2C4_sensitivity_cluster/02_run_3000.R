args<-commandArgs(TRUE);dataset<-args[1];stopifnot(dataset %in% c('Liver','Teratoma'))
f<-grep('^--file=',commandArgs(FALSE),value=TRUE)[1];root<-dirname(normalizePath(sub('^--file=','',f)));dev<-dirname(root)
source(file.path(dirname(dev),'00_revision_common.R'))
out<-file.path(root,dataset);dir.create(out,showWarnings=FALSE)
if(file.exists(file.path(out,'COMPLETED')))quit(status=0)
k<-3000L
p<-file.path('/home/database/data/inferX',if(dataset=='Liver')'humanLiverOrganoid' else 'humanTeratoma','scATAC')
log_msg('START ',dataset,' clusters3000, seed123; cell-level nominal Welch ONLY')
prior<-readRDS(file.path(dev,dataset,'clusters1000_scores.rds'))
pairpath<-file.path(dev,dataset,'fixed_pairs.tsv')
z<-read.delim(pairpath,stringsAsFactors=FALSE)
stopifnot(all(c('peak1','peak2','p1','p2') %in% names(z)))
net<-as.matrix(z[,c('peak1','peak2')]);p1<-z$p1;p2<-z$p2
stopifnot(all(is.finite(p1)),all(is.finite(p2)))
write_tsv(data.frame(input=c('prior1000_scores','fixed_original_pairs','original_InferC_source'),path=c(file.path(dev,dataset,'clusters1000_scores.rds'),pairpath,INFERC_SOURCE),md5=unname(tools::md5sum(c(file.path(dev,dataset,'clusters1000_scores.rds'),pairpath,INFERC_SOURCE)))),file.path(out,'input_provenance.tsv'))
pbmc<-readRDS(file.path(p,'rds/pbmc.rds'));assay<-if(dataset=='Liver')'peaks' else 'MERGE';mat<-pbmc[[assay]]@data;cells<-colnames(mat)
batch<-setNames(as.character(pbmc$batch),colnames(pbmc))[cells]
coords<-if(dataset=='Liver')readRDS(file.path(p,'rds/pbmc_umap.rds')) else pbmc@reductions$umap@cell.embeddings
coords<-coords[cells,,drop=FALSE]
groups<-prior$group[cells];levels_group<-prior$group_order
stopifnot(identical(cells,names(prior$clst)),identical(as.character(batch),as.character(prior$batch)),!anyNA(groups),all(net %in% rownames(mat)))
mat<-mat[unique(as.vector(net)),,drop=FALSE];rm(pbmc,z);gc()
log_msg(dataset,': cells=',length(cells),'; selected peaks=',nrow(mat),'; fixed original loops=',nrow(net))
aggcheck<-inferc.aggMat(as.matrix(mat[1:10,,drop=FALSE]),coords,clstNum=k,seed=123,BATCH=batch)
cl<-aggcheck$clst[cells];stopifnot(!anyNA(cl),length(unique(cl))==k)
a<-mean_agg(mat,cl)
stopifnot(isTRUE(all.equal(unname(a[1:10,]),unname(aggcheck$agg[,match(colnames(a),colnames(aggcheck$agg)),drop=FALSE]),tolerance=1e-10)))
gt<-table(groups,cl);bt<-table(batch,cl)
audit<-data.frame(dataset=dataset,target_clusters=k,actual_clusters=length(unique(cl)),seed=123,n_cells=length(cl),n_mixed_comparison_group_clusters=sum(colSums(gt>0)!=1),n_mixed_batch_clusters=sum(colSums(bt>0)!=1),n_fixed_pairs=nrow(net))
write_tsv(audit,file.path(out,'membership_audit.tsv'))
stopifnot(audit$n_mixed_comparison_group_clusters==0,audit$n_mixed_batch_clusters==0)
log_msg('Membership audit passed for ',dataset,'; validate original scoring function')
validate_block(a,net)
nu<-de<-numeric(ncol(a))
for(start in seq(1,nrow(net),by=1000)){
 ix<-start:min(nrow(net),start+999)
 w<-abs(score_block(a,net[ix,,drop=FALSE])$weighted)
 nu<-nu+as.numeric(crossprod(w,p1[ix]*p2[ix]));de<-de+as.numeric(crossprod(w,abs(p1[ix])+abs(p2[ix])))
 if(max(ix)%%10000==0||max(ix)==nrow(net))log_msg(dataset,' clusters3000 scored ',max(ix),'/',nrow(net))
}
cs<-setNames(nu/de,colnames(a));ss<-cs[as.character(cl)];names(ss)<-cells
stopifnot(all(is.finite(cs)),all(is.finite(ss)))
x<-ss[groups==levels_group[1]];y<-ss[groups==levels_group[2]]
tt<-stats::t.test(x,y,alternative='two.sided',paired=FALSE,var.equal=FALSE)
stats<-data.frame(dataset=dataset,clusters=k,seed=123,group_a=levels_group[1],group_b=levels_group[2],n_cells_a=length(x),n_cells_b=length(y),n_valid_cells_a=sum(is.finite(x)),n_valid_cells_b=sum(is.finite(y)),n_clusters_a=length(unique(cl[groups==levels_group[1]])),n_clusters_b=length(unique(cl[groups==levels_group[2]])),n_nonfinite_cluster_scores=sum(!is.finite(cs)),mean_a=mean(x),mean_b=mean(y),mean_difference=mean(x)-mean(y),median_a=median(x),median_b=median(y),t=unname(tt$statistic),df=unname(tt$parameter),nominal_p=tt$p.value,ci_low=tt$conf.int[1],ci_high=tt$conf.int[2],test='unpaired two-sided Welch t-test; nominal cell-level P')
save_atomic(list(cluster_score=cs,cell_score=ss,clst=cl,batch=batch,group=groups,group_order=levels_group,stats=stats),file.path(out,'clusters3000_scores.rds'))
write_tsv(stats,file.path(out,'tests.tsv'))
summ<-function(use,label){v<-as.integer(table(cl[use]));data.frame(dataset=dataset,clusters=k,group=label,n_cells=sum(use),actual_clusters=length(v),mean_cells=mean(v),median_cells=median(v),min_cells=min(v),max_cells=max(v),n_singleton_clusters=sum(v==1))}
counts<-rbind(summ(rep(TRUE,length(cl)),'All'),do.call(rbind,lapply(levels_group,function(g)summ(groups==g,g))))
write_tsv(counts,file.path(out,'cell_counts.tsv'))
writeLines(capture.output(sessionInfo()),file.path(out,'sessionInfo.txt'));writeLines(format(Sys.time(),'%F %T'),file.path(out,'COMPLETED'))
log_msg('DONE ',dataset,' clusters3000 nominal cell-level P=',format(tt$p.value,digits=7))
