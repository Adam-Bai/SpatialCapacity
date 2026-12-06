# Advanced R panels; supplied results only.
a<-commandArgs(trailingOnly=TRUE);stopifnot(length(a)>=3)
inp<-a[1];out<-a[2];cfg<-jsonlite::fromJSON(a[3]);demo<-'--demo'%in%a
if(basename(normalizePath(inp))%in%c('demo','demo_v2')&&!demo)stop('Demo flag required')
f<-a[grepl('^--formats=',a)];formats<-if(length(f))strsplit(sub('^--formats=','',f[1]),',')[[1]] else 'pdf'
dir.create(out,recursive=TRUE,showWarnings=FALSE);library(ggplot2)
theme_set(theme_classic(base_size=7)+theme(axis.line=element_line(linewidth=.25),axis.ticks=element_line(linewidth=.25),legend.text=element_text(size=6),plot.caption=element_text(size=5,colour='grey45')))
made<-character();skipped<-character()
readtab<-function(n,cols){p<-file.path(inp,paste0(n,'.csv'));if(!file.exists(p)){skipped<<-c(skipped,n);return(NULL)};x<-read.csv(p,check.names=FALSE);if(!all(cols%in%names(x))||!nrow(x))stop(p,': missing columns or empty');x}
device<-function(path,e,w,h){if(e=='pdf')cairo_pdf(path,width=w/25.4,height=h/25.4) else if(e=='svg')svglite::svglite(path,width=w/25.4,height=h/25.4) else if(e=='png')ragg::agg_png(path,width=w,height=h,units='mm',res=600) else if(e=='tiff')ragg::agg_tiff(path,width=w,height=h,units='mm',res=600,compression='lzw') else stop('unsupported format')}
saveplot<-function(p,n,w=120,h=85){if(demo)p<-p+labs(caption='SYNTHETIC DEMO - NOT RESULTS');for(e in formats){device(file.path(out,paste0(n,'.',e)),e,w,h);print(p);dev.off()};made<<-c(made,n)}
M<-readtab('markers',c('domain','gene','mean_expression','fraction'))
A<-readtab('domain_annotations',c('domain','capacity','n','family'))
if(!is.null(M)&&!is.null(A)){
 stopifnot(!anyDuplicated(M[c('domain','gene')]),!anyDuplicated(A$domain),all(is.finite(A$capacity)),all(A$n>=0))
 if(any(xtabs(~gene+domain,M)==0))stop('Incomplete marker matrix')
 m<-xtabs(mean_expression~gene+domain,M);i<-match(colnames(m),A$domain);if(anyNA(i))stop('Missing domain annotation')
 z<-t(scale(t(m)));z[!is.finite(z)]<-0;ann<-A[i,]
 fam<-sort(unique(as.character(ann$family)));pal<-setNames(grDevices::hcl.colors(length(fam),'Dark 3'),fam)
 ha<-ComplexHeatmap::HeatmapAnnotation(Capacity=ComplexHeatmap::anno_barplot(ann$capacity,gp=grid::gpar(fill=cfg$model$SpatialCapacity,col=NA)),Spots=ComplexHeatmap::anno_barplot(ann$n,gp=grid::gpar(fill='#A6ADB4',col=NA)),Family=as.character(ann$family),col=list(Family=pal))
 for(e in formats){device(file.path(out,paste0('r_annotated_heatmap.',e)),e,165,125);ComplexHeatmap::draw(ComplexHeatmap::Heatmap(z,name='Row z-score',top_annotation=ha,col=circlize::colorRamp2(c(-2,0,2),c('#2166AC','#F7F7F7','#B2182B')),row_names_gp=grid::gpar(fontsize=6),column_names_gp=grid::gpar(fontsize=5),column_title=if(demo)'SYNTHETIC DEMO - NOT RESULTS' else NULL));dev.off()};made<-c(made,'r_annotated_heatmap')
 for(e in formats){device(file.path(out,paste0('r_circular_heatmap.',e)),e,150,150);circlize::circos.clear();circlize::circos.heatmap(z,col=circlize::colorRamp2(c(-2,0,2),c('#2166AC','#F7F7F7','#B2182B')),rownames.side='outside',cluster=FALSE);if(demo)title('SYNTHETIC DEMO - NOT RESULTS');circlize::circos.clear();dev.off()};made<-c(made,'r_circular_heatmap')
}
D<-readtab('pathway_scores',c('term','unit','score'))
if(!is.null(D)){
 stopifnot(!anyDuplicated(D[c('term','unit')]),all(is.finite(D$score)))
 p<-ggplot(D,aes(score,term,fill=term))+ggdist::stat_halfeye(adjust=.8,width=.75,justification=-.15,point_colour=NA,alpha=.7)+geom_point(position=position_jitter(height=.09,width=0,seed=42),size=.6)+theme(legend.position='none')+labs(x='Supplied pathway score',y=NULL);saveplot(p,'r_pathway_distributions',150,110)
}
C<-readtab('correlations',c('feature_a','feature_b','r'))
if(!is.null(C)){
 stopifnot(!anyDuplicated(C[c('feature_a','feature_b')]),all(is.finite(C$r)),all(abs(C$r)<=1))
 p<-ggplot(C,aes(feature_a,feature_b,fill=r))+geom_tile()+scale_fill_gradient2(low='#2166AC',mid='#F7F7F7',high='#B2182B',limits=c(-1,1))+coord_equal()+theme(axis.text.x=element_text(angle=90,hjust=1,vjust=.5))+labs(x=NULL,y=NULL);saveplot(p,'r_correlation',120,110)
}
jsonlite::write_json(list(demo=demo,produced=made,skipped=skipped),file.path(out,'r_advanced_manifest.json'),pretty=TRUE,auto_unbox=TRUE)
cat('Advanced R:',length(made),'panels\n')
