result_dir <- Sys.getenv("RESULT_DIR","outputs")
figure_dir <- Sys.getenv("FIGURE_DIR",file.path(result_dir,"figures"))
dir.create(figure_dir,recursive=TRUE,showWarnings=FALSE)
get_table <- function(nm) read.csv(file.path(result_dir,paste0(nm,".csv")),stringsAsFactors=FALSE)
blue <- "#315E80"; orange <- "#C16C36"; grey <- "#C9D0D5"
with_png <- function(name,fun,width=1800,height=1200) {
  png(file.path(figure_dir,paste0(name,".png")),width=width,height=height,res=180)
  on.exit(dev.off(),add=TRUE)
  fun()
}
blank <- function(msg) { plot.new(); text(.5,.5,msg) }
diverging <- colorRampPalette(c("#315E80","#F5F5F5","#B94E35"))(101)
heat <- function(mat,title,zlim=NULL,signed=TRUE) {
  # Explicit cells: NA means not evaluable, rather than zero.
  if(!nrow(mat)||!ncol(mat)||!any(is.finite(mat))) return(blank("No evaluable results"))
  if(is.null(zlim)) {
    m<-max(abs(mat),na.rm=TRUE); if(m==0) m<-1
    zlim<-if(signed) c(-m,m) else c(0,m)
  }
  nr<-nrow(mat); nc<-ncol(mat)
  plot(NA,xlim=c(.5,nc+.5),ylim=c(nr+.5,.5),axes=FALSE,xlab="",ylab="",main=title)
  colors<-if(signed) diverging else colorRampPalette(c("#F5F5F5",blue))(101)
  for(i in seq_len(nr)) for(j in seq_len(nc)) {
    v<-mat[i,j]
    clr<-if(is.finite(v)) colors[1+round(100*min(1,max(0,(v-zlim[1])/diff(zlim))))] else "grey82"
    rect(j-.5,i-.5,j+.5,i+.5,col=clr,border="white")
    if(nr<=8)text(j,i,if(is.finite(v))sprintf("%.2f",v) else "NA",cex=.75)
  }
  axis(1,at=seq_len(nc),labels=colnames(mat),las=2,cex.axis=.75)
  axis(2,at=seq_len(nr),labels=rownames(mat),las=2,cex.axis=.65)
  box()
  mtext(sprintf("Color scale: %.2f to %.2f",zlim[1],zlim[2]),side=3,line=.15,cex=.7)
}

s<-get_table("differential_summary")
with_png("differential_counts",function() {
  par(mfrow=c(1,2),mar=c(5,4,3,1))
  for(type in c("RNA","Metabolite feature")) {
    d<-s[s$modality==type,]
    a<-rbind(d$down,d$up)
    barplot(a,beside=FALSE,col=c(blue,orange),names.arg=paste0("T",1:4),
            ylab="Strict differential entities",main=type,ylim=c(0,max(1,colSums(a))*1.25))
    legend("topright",c("Down","Up"),fill=c(blue,orange),bty="n",cex=.85)
  }
},width=2000)

with_png("T1_volcano",function() {
  par(mfrow=c(1,2),mar=c(5,4,3,1))
  for(f in c("RNA_contrast_1","MET_contrast_1")) {
    d<-get_table(f)
    th<-if(f=="RNA_contrast_1")1 else log2(1.2)
    plot(d$log2fc,-log10(pmax(d$padj,1e-300)),pch=16,cex=.5,
      col=ifelse(d$strict,ifelse(d$log2fc>0,orange,blue),grey),
      xlab="log2 fold change",ylab="-log10 adjusted P",
      main=if(f=="RNA_contrast_1")"RNA T1 vs C1" else "Metabolite features T1 vs C1")
    abline(v=c(-th,th),h=-log10(.05),lty=3,col="grey35")
  }
},width=2000)

with_png("cross_contrast_overlap",function() {
  j<-get_table("jaccard")
  par(mfrow=c(1,2),mar=c(6,6,4,1))
  cp<-paste0("T",1:4,"_vs_C",1:4)
  for(type in c("RNA","Metabolite feature")) {
    z<-j[j$modality==type,]
    mat<-matrix(z$jaccard[match(as.vector(outer(cp,cp,paste)),paste(z$comparison_a,z$comparison_b))],
                nrow=4,dimnames=list(cp,cp))
    heat(mat,paste(type,"Jaccard"),c(0,1),FALSE)
  }
},width=2000)

with_png("T1_priority_effects",function() {
  par(mfrow=c(1,2),mar=c(5,5,3,1))
  for(f in c("RNA_cross_comparison","MET_feature_cross_comparison")) {
    z<-get_table(f); isrna<-f=="RNA_cross_comparison"
    lim<-max(abs(z$log2fc_1),z$max_other_abs_lfc)
    plot(z$max_other_abs_lfc,abs(z$log2fc_1),pch=16,cex=.5,
         col=ifelse(z$T1_priority_strict,orange,grey),xlim=c(0,lim),ylim=c(0,lim),
         xlab="Largest |log2FC| in T2-T4",ylab="|T1 log2FC|",
         main=if(isrna)"RNA priority" else "Metabolite feature priority")
    abline(a=if(isrna).5 else log2(1.2),b=1,lty=2,col=blue)
    if(!isrna)abline(a=0,b=1.3,lty=3,col="grey35")
    legend("topleft","Strict T1 priority",pch=16,col=orange,bty="n",cex=.8)
  }
},width=2000)

g<-get_table("GSEA_all")
with_png("GSEA_NES_heatmap",function() {
  cp<-paste0("T",1:4,"_vs_C",1:4)
  paths<-sort(unique(g$pathway_id))
  lim<-max(1,abs(g$NES),na.rm=TRUE)
  par(mfrow=c(1,2),mar=c(6,6,4,1))
  for(type in c("RNA","MET")) {
    z<-g[g$modality==type,]
    mat<-matrix(z$NES[match(as.vector(outer(paths,cp,paste)),paste(z$pathway_id,z$contrast))],
                nrow=length(paths),dimnames=list(paths,cp))
    heat(mat,paste(type,"GSEA NES"),c(-lim,lim),TRUE)
  }
},width=2000,height=1750)

with_png("marker_sensitivity",function() {
  d<-get_table("RNA_sensitivity_scores")
  par(mar=c(7,5,3,1))
  labs<-sort(unique(d$sample_id))
  mat<-sapply(labs,function(n) d$z[match(paste(c("composition_marker","reference_marker"),n),
                                         paste(d$marker_class,d$sample_id))])
  barplot(mat,beside=TRUE,col=c(orange,blue),names.arg=labs,las=2,ylab="Mean gene-standardized log intensity",
          main="Simulated composition marker panel",ylim=range(c(0,mat))*1.2)
  legend("topright",c("Composition marker","Reference marker"),fill=c(orange,blue),bty="n",cex=.8)
})

with_png("integrated_pathways",function() {
  x<-get_table("ranked_paths")
  par(mfrow=c(2,2),mar=c(4.5,4.5,3,1))
  for(cp in unique(x$contrast)) {
    z<-x[x$contrast==cp & is.finite(x$RNA_NES)&is.finite(x$MET_NES),]
    if(!nrow(z)){blank(paste(cp,"not evaluable"));next}
    lim<-max(1,abs(z$RNA_NES),abs(z$MET_NES))*1.13
    plot(z$RNA_NES,z$MET_NES,pch=16,col=ifelse(z$both_supported,orange,grey),
         xlab="RNA NES",ylab="Compound NES",main=cp,xlim=c(-lim,lim),ylim=c(-lim,lim))
    abline(h=0,v=0,lty=3,col="grey55")
    text(z$RNA_NES[z$both_supported],z$MET_NES[z$both_supported],z$pathway_id[z$both_supported],
         pos=3,cex=.6)
  }
},width=1800,height=1700)

with_png("threshold_sensitivity",function() {
  d<-get_table("metabolite_threshold_sensitivity")
  par(mfrow=c(2,2),mar=c(4.5,4.5,3,1))
  for(cp in unique(d$comparison)) {
    z<-d[d$comparison==cp & d$vip_cut==1,]
    ymax<-max(1,z$count)*1.15
    plot(NA,xlim=c(1.2,1.5),ylim=c(0,ymax),xlab="Fold-change cutoff",
         ylab="Exploratory candidates",main=cp)
    for(j in 1:2) {
      p<-c(.05,.10)[j]; a<-z[z$p_cut==p,]; a<-a[order(a$fc_cut),]
      lines(a$fc_cut,a$count,type="b",col=c(blue,orange)[j],pch=j+15)
    }
    legend("topright",c("P < 0.05","P < 0.10"),col=c(blue,orange),lty=1,pch=16:17,bty="n",cex=.8)
  }
},width=1800,height=1700)
