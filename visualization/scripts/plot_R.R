# Draw supplied statistics only. No differential-expression or enrichment inference.
a<-commandArgs(trailingOnly=TRUE); stopifnot(length(a)>=3)
inp<-a[1]; out<-a[2]; cfg<-jsonlite::fromJSON(a[3]); demo<-'--demo'%in%a
if(basename(normalizePath(inp))=='demo'&&!demo) stop('Demo requires --demo')
f<-a[grepl('^--formats=',a)]; formats<-if(length(f)) strsplit(sub('^--formats=','',f[1]),',')[[1]] else c('pdf','svg','png')
dir.create(out,recursive=TRUE,showWarnings=FALSE); library(ggplot2)
main<-cfg$model$SpatialCapacity; ink<-cfg$ink
made<-character(); skipped<-character()
theme_set(theme_classic(base_size=7,base_family='sans')+theme(axis.line=element_line(linewidth=.25),axis.ticks=element_line(linewidth=.25),legend.key.size=grid::unit(3,'mm'),legend.text=element_text(size=6),plot.caption=element_text(size=5,colour='grey45'),strip.background=element_blank()))
readtab<-function(n,cols){p<-file.path(inp,paste0(n,'.csv')); if(!file.exists(p)){skipped<<-c(skipped,n);return(NULL)}; x<-read.csv(p,check.names=FALSE); if(!all(cols%in%names(x))||!nrow(x))stop(p,': missing columns or empty'); x}
open_device<-function(path,ext,w,h){if(ext=='pdf') grDevices::cairo_pdf(path,width=w/25.4,height=h/25.4) else if(ext=='svg') svglite::svglite(path,width=w/25.4,height=h/25.4) else if(ext=='png') ragg::agg_png(path,width=w,height=h,units='mm',res=600) else if(ext=='tiff') ragg::agg_tiff(path,width=w,height=h,units='mm',res=600,compression='lzw') else stop('unsupported format')}
saveplot<-function(p,n,w=100,h=75){if(demo)p<-p+labs(caption='SYNTHETIC DEMO - NOT RESULTS'); for(ext in formats){open_device(file.path(out,paste0(n,'.',ext)),ext,w,h);print(p);dev.off()}; made<<-c(made,n)}
M<-readtab('metrics',c('dataset','sample','method','seed','ARI','NMI'))
if(!is.null(M)){
 if(anyDuplicated(M[c('dataset','sample','method','seed')]))stop('duplicate run keys')
 S<-aggregate(cbind(ARI,NMI)~dataset+sample+method,M,mean); S$method<-factor(S$method,levels=c(sort(setdiff(unique(S$method),'SpatialCapacity')),intersect('SpatialCapacity',unique(S$method))))
 mc<-setNames(rep('#B5BDC5',nlevels(S$method)),levels(S$method)); if('SpatialCapacity'%in%names(mc))mc['SpatialCapacity']<-main
 for(metric in c('ARI','NMI')){
 base<-ggplot(S,aes(method,.data[[metric]],fill=method))+scale_fill_manual(values=mc)+facet_wrap(~dataset)+theme(legend.position='none',axis.text.x=element_text(angle=35,hjust=1))+labs(x=NULL,y=metric)
 saveplot(base+geom_boxplot(width=.48,outlier.shape=NA)+ggbeeswarm::geom_quasirandom(width=.12,size=.8),paste0('r_box_',metric),150,80)
 saveplot(base+ggdist::stat_halfeye(adjust=.75,width=.55,justification=-.2,point_colour=NA)+geom_boxplot(width=.15,outlier.shape=NA)+geom_jitter(width=.07,size=.7)+coord_flip(),paste0('r_raincloud_',metric),150,80)
 }}
S<-readtab('spots',c('dataset','sample','reference','capacity'))
if(!is.null(S)) for(ds in unique(S$dataset)){
 x<-S[S$dataset==ds&!is.na(S$reference),]; x$reference<-factor(x$reference,levels=names(sort(tapply(x$capacity,x$reference,median,na.rm=TRUE))))
 p<-ggplot(x,aes(reference,capacity))+geom_violin(fill='#B8D4E9',linewidth=.25,scale='width')+geom_boxplot(width=.12,outlier.shape=NA,fill='white')+theme(axis.text.x=element_text(angle=90,vjust=.5,hjust=1,size=5))+labs(x='Reference domain',y='Allocated dimension'); saveplot(p,paste0('r_capacity_violin_',ds),180,75)
}
D<-readtab('markers',c('domain','gene','mean_expression','fraction'))
if(!is.null(D)){
 stopifnot(!anyDuplicated(D[c('domain','gene')]),all(D$fraction>=0&D$fraction<=1)); p<-ggplot(D,aes(gene,domain,size=fraction,colour=mean_expression))+geom_point()+scale_size_area(max_size=3,limits=c(0,1),labels=scales::label_percent())+scale_colour_viridis_c()+theme(axis.text.x=element_text(angle=90,vjust=.5,hjust=1))+labs(x=NULL,y=NULL,colour='Mean expression',size='Fraction');saveplot(p,'r_marker_dot',150,120)
 mat<-xtabs(mean_expression~gene+domain,D); if(any(xtabs(~gene+domain,D)==0)){skipped<-c(skipped,'marker heatmap: incomplete matrix')}else{
 z<-t(scale(t(mat)));z[!is.finite(z)]<-0;col<-circlize::colorRamp2(c(-2,0,2),c('#2166AC','#F7F7F7','#B2182B'))
 for(ext in formats){open_device(file.path(out,paste0('r_marker_heatmap.',ext)),ext,150,105);ComplexHeatmap::draw(ComplexHeatmap::Heatmap(z,name='Row z-score',col=col,row_names_gp=grid::gpar(fontsize=6),column_names_gp=grid::gpar(fontsize=5),column_title=if(demo)'SYNTHETIC DEMO - NOT RESULTS' else NULL));dev.off()};made<-c(made,'r_marker_heatmap')
 }}
V<-readtab('de',c('gene','log2FC','padj'))
if(!is.null(V)){
 stopifnot(all(V$padj>=0&V$padj<=1));V$mlog<- -log10(pmax(V$padj,.Machine$double.xmin)); V$status<-ifelse(V$padj<.05&V$log2FC>=1,'Up',ifelse(V$padj<.05&V$log2FC<= -1,'Down','Other')); L<-head(subset(V[order(V$padj),],status!='Other'),8)
 p<-ggplot(V,aes(log2FC,mlog,colour=status))+geom_point(size=.9,alpha=.8)+geom_vline(xintercept=c(-1,1),linetype=2,linewidth=.25)+geom_hline(yintercept=-log10(.05),linetype=2,linewidth=.25)+scale_colour_manual(values=c(Up='#B2182B',Down='#2166AC',Other='#B5BDC5'))+ggrepel::geom_text_repel(data=L,aes(label=gene),size=2,show.legend=FALSE)+labs(x='log2 fold change',y='-log10 adjusted P',colour=NULL);saveplot(p,'r_volcano',100,85)
}
F<-readtab('enrichment',c('term','gene_ratio','count','padj'))
if(!is.null(F)){
 stopifnot(all(F$padj>=0&F$padj<=1&F$gene_ratio>=0&F$gene_ratio<=1));F<-head(F[order(F$padj),],20);F$term<-factor(F$term,levels=rev(unique(F$term)));F$significance<- -log10(pmax(F$padj,.Machine$double.xmin));p<-ggplot(F,aes(gene_ratio,term,colour=significance,size=count))+geom_point()+scale_colour_viridis_c()+scale_size_area(max_size=5)+labs(x='Gene ratio',y=NULL,colour='-log10 FDR',size='Genes');saveplot(p,'r_enrichment',150,100)
}
T<-readtab('transitions',c('reference','predicted','count'))
if(!is.null(T)){
 p<-ggplot(T,aes(axis1=reference,axis2=predicted,y=count))+ggalluvial::geom_alluvium(aes(fill=reference),alpha=.55)+ggalluvial::geom_stratum(width=.22,fill='#E4E7EA')+ggalluvial::stat_stratum(geom='text',aes(label=after_stat(stratum)),size=1.8)+scale_x_discrete(limits=c('Reference','Prediction'))+theme(legend.position='none')+labs(x=NULL,y='Spots');saveplot(p,'r_alluvial',150,110)
 for(ext in formats){open_device(file.path(out,paste0('r_chord.',ext)),ext,150,150);circlize::chordDiagram(T[,c('reference','predicted','count')],transparency=.5);if(demo)title('SYNTHETIC DEMO - NOT RESULTS');circlize::circos.clear();dev.off()};made<-c(made,'r_chord')
}
U<-readtab('gene_sets',c('gene','set'))
if(!is.null(U)){U<-unique(U); mat<-as.data.frame.matrix(table(U$gene,U$set)>0);mat[]<-lapply(mat,as.logical);saveplot(ComplexUpset::upset(mat,colnames(mat),name='Gene sets',min_size=1),'r_upset',160,110)}
jsonlite::write_json(list(demo=demo,produced=made,skipped=skipped),file.path(out,'r_manifest.json'),pretty=TRUE,auto_unbox=TRUE);cat('R:',length(made),'panels\n')
