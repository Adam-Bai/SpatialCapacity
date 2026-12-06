options(repos=c(CRAN='https://cloud.r-project.org'),timeout=1800)
lib<-Sys.getenv('R_LIBS_USER'); if(nzchar(lib)){dir.create(lib,recursive=TRUE,showWarnings=FALSE); .libPaths(c(lib,.libPaths()))}
cran<-c('BiocManager','ggplot2','ggdist','ggbeeswarm','patchwork','circlize','ggalluvial','ComplexUpset','scales','jsonlite','ragg','svglite','ggrepel')
bioc<-c('ComplexHeatmap','EnhancedVolcano','clusterProfiler','enrichplot','limma','edgeR','org.Hs.eg.db','org.Mm.eg.db')
missing<-function(x) x[!vapply(x,requireNamespace,logical(1),quietly=TRUE)]
if(length(missing(cran))) install.packages(missing(cran),Ncpus=4)
if(length(missing(bioc))) BiocManager::install(missing(bioc),ask=FALSE,update=FALSE,Ncpus=4)
stopifnot(length(missing(c(cran,bioc)))==0)
