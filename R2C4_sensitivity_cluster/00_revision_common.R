# Shared runtime and exact-original scoring/statistics for the revised R2C4 plan.
options(warn=1)
r2lib<-'/home/yanzijun/miniconda/envs/r4.2/lib/R/library'
loadNamespace('XML',lib.loc=r2lib)
loadNamespace('matrixStats',lib.loc=r2lib)
stopifnot(as.character(packageVersion('matrixStats'))=='0.63.0')
.libPaths(unique(c('/home/yanzijun/ZF/scr/R2C4/Rlib','/home/toolkit/local/lib64/R/library',r2lib,.libPaths())))
suppressPackageStartupMessages({library(Matrix);library(Seurat);library(Signac);library(stringr);library(hash)})
INFERC_SOURCE<-'/home/database/data/inferX/frontal_cortex/scATAC/InferC.R'
source(INFERC_SOURCE)
log_msg<-function(...)message(format(Sys.time(),'%F %T'),' ',paste0(...,collapse=''))
write_tsv<-function(x,p)write.table(x,p,sep='\t',quote=FALSE,row.names=FALSE)
save_atomic<-function(x,p){saveRDS(x,paste0(p,'.tmp'));stopifnot(file.rename(paste0(p,'.tmp'),p))}
normal_type<-function(x){x<-as.character(x);m<-c(Astro='AS',Microglia='MG',Neuron.Ex.Glu='NE',Neuron.In.GABA='NI',ODC='OD',OPC='OP');i<-match(x,names(m));x[!is.na(i)]<-m[i[!is.na(i)]];x}
TYPE6<-c('AS','MG','NE','NI','OD','OP')
mean_agg<-function(mat,cl){sizes<-tabulate(cl,nbins=max(cl));stopifnot(all(sizes>0));w<-sparseMatrix(i=seq_along(cl),j=cl,x=1/sizes[cl],dims=c(length(cl),length(sizes)));a<-as.matrix(mat %*% w);colnames(a)<-as.character(seq_along(sizes));a}
# Original r=0 cosine / standardized local perturbation equations.
score_block<-function(a,net){x<-a[net[,1],,drop=FALSE];y<-a[net[,2],,drop=FALSE];xx<-x*x;yy<-y*y;xy<-x*y;A<-rowSums(xy);B<-rowSums(xx);C<-rowSums(yy);d<-A/sqrt(B*C);d[is.na(d)]<-0;dp<-(A+xy)/sqrt((B+xx)*(C+yy));lls<-(dp-d)/((1-d*d)/(ncol(a)-1));lls[is.na(lls)]<-0;stopifnot(all(is.finite(d)),all(is.finite(lls)));list(gls=unname(d),raw=lls,weighted=lls*inferc.sigmoid(d,a=.5,b=10))}
validate_block<-function(a,net){i<-seq_len(min(20,nrow(net)));n<-net[i,,drop=FALSE];aa<-a[unique(as.vector(n)),,drop=FALSE];z<-score_block(a,n);o<-suppressMessages(inferloop.inferLoopSignal(aa,n,r=0));o<-o[,match(colnames(a),colnames(o)),drop=FALSE];stopifnot(isTRUE(all.equal(unname(z$raw),unname(o),tolerance=1e-9)));log_msg('Original LLS numerical check passed on ',length(i),' pairs')}
p_label<-function(p){if(p<2.2e-16)'P < 2.2e-16' else paste0('P = ',format.pval(p,digits=3,eps=2.2e-16))}
paired_row<-function(x,y,setting,comparison){stopifnot(length(x)==6,length(y)==6,all(is.finite(x)),all(is.finite(y)));t<-t.test(x,y,paired=TRUE,alternative='two.sided');data.frame(setting=setting,comparison=comparison,n_pairs=6,test='two-sided paired Student t-test',mean_a=mean(x),mean_b=mean(y),mean_difference=mean(x-y),t=unname(t$statistic),df=unname(t$parameter),p=t$p.value,ci_low=t$conf.int[1],ci_high=t$conf.int[2])}
