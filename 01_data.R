comparisons <- paste0("T",1:4,"_vs_C",1:4)
FDR <- .05
RNA_EFFECT <- 1
MET_EFFECT <- log2(1.2)
RNA_DELTA <- .5
MET_DELTA <- log2(1.2)
DOMINANCE <- 1.3
STABILITY <- .75

read_input <- function(name) read.csv(file.path("data",name), stringsAsFactors=FALSE,
                                      check.names=FALSE, na.strings=c("NA"))
write_table <- function(x,name,out) {
  write.csv(x,file.path(out,paste0(name,".csv")),row.names=FALSE,na="")
}

read_contrast <- function(path,id,modality,k) {
  d <- read_input(path)
  req <- c(id,"log2fc","se","statistic","pvalue","padj")
  stopifnot(all(req %in% names(d)), !anyNA(d[id]), !anyDuplicated(d[[id]]),
            all(nzchar(d[[id]])),all(is.finite(as.matrix(d[req[-1]]))),
            all(d$se > 0),all(d$pvalue >= 0 & d$pvalue <= 1),
            all(d$padj >= 0 & d$padj <= 1))
  stopifnot(isTRUE(all.equal(d$statistic,d$log2fc/d$se,tolerance=1e-9)),
            isTRUE(all.equal(d$pvalue,2*pnorm(-abs(d$statistic)),tolerance=1e-9)),
            isTRUE(all.equal(d$padj,p.adjust(d$pvalue,"BH"),tolerance=1e-9)))
  t <- grep(paste0("^",modality,"_T",k,"_"),names(d),value=TRUE)
  ctl <- grep(paste0("^",modality,"_C",k,"_"),names(d),value=TRUE)
  stopifnot(length(t)>=2,length(ctl)>=2,all(is.finite(as.matrix(d[c(t,ctl)]))),
            isTRUE(all.equal(d$log2fc,rowMeans(d[t])-rowMeans(d[ctl]),tolerance=1e-9)))
  # Proportion of treatment-control pairs agreeing with the estimated direction.
  pair_differences <- lapply(t,function(tcol) lapply(ctl,function(ccol) d[[tcol]]-d[[ccol]]))
  dd <- do.call(cbind,unlist(pair_differences,recursive=FALSE))
  d$stability <- rowMeans(sign(dd)==sign(d$log2fc) & sign(d$log2fc)!=0)
  d
}

read_all <- function() {
  rna <- setNames(lapply(1:4,function(k)
    read_contrast(sprintf("rna_%d.csv",k),"gene_id","RNA",k)),comparisons)
  met <- setNames(lapply(1:4,function(k)
    read_contrast(sprintf("metabolites_%d.csv",k),"feature_id","MET",k)),comparisons)
  for (d in met) stopifnot(all(is.finite(d$vip_proxy)),all(d$vip_proxy>=0))
  for (d in rna) stopifnot(setequal(d$gene_id,rna[[1]]$gene_id))
  for (d in met) stopifnot(setequal(d$feature_id,met[[1]]$feature_id))
  p <- read_input("pathway_catalog.csv")
  g <- read_input("gene_pathways.csv")
  c <- read_input("compound_pathways.csv")
  a <- read_input("feature_annotation.csv")
  marker <- read_input("marker_panel.csv")
  reactions <- read_input("reaction_catalog.csv")
  stopifnot(!anyDuplicated(p$pathway_id),!anyDuplicated(a$feature_id),
            !anyNA(a$feature_id),!anyDuplicated(marker$gene_id),
            all(a$annotation_quality>=0 & a$annotation_quality<=1),
            setequal(a$feature_id,met[[1]]$feature_id),
            all(g$gene_id %in% rna[[1]]$gene_id),all(g$pathway_id %in% p$pathway_id),
            all(c$pathway_id %in% p$pathway_id),
            all(marker$gene_id %in% rna[[1]]$gene_id),
            !anyDuplicated(reactions$reaction_id),
            all(paste(reactions$gene_id,reactions$pathway_id) %in% paste(g$gene_id,g$pathway_id)),
            all(paste(reactions$compound_id,reactions$pathway_id) %in% paste(c$compound_id,c$pathway_id)))
  a$compound_ids[is.na(a$compound_ids)] <- ""
  unique_map <- nzchar(a$compound_ids) & !grepl(";",a$compound_ids,fixed=TRUE)
  a$mapping_status <- ifelse(!nzchar(a$compound_ids),"unmapped",
                           ifelse(unique_map,"unique","ambiguous"))
  rep <- a[unique_map,]
  # Pick a representative independent of outcome and contrast.
  rep <- rep[order(rep$compound_ids,-rep$annotation_quality,rep$feature_id),]
  rep <- rep[!duplicated(rep$compound_ids),]
  names(rep)[names(rep)=="compound_ids"] <- "compound_id"
  stopifnot(!anyDuplicated(rep$compound_id),!anyDuplicated(rep$feature_id))
  compounds <- lapply(met,function(d) {
    x <- d[match(rep$feature_id,d$feature_id),]
    stopifnot(identical(x$feature_id,rep$feature_id))
    x$compound_id <- rep$compound_id
    x$feature_padj <- x$padj
    x$padj <- p.adjust(x$pvalue,"BH")
    x
  })
  list(rna=rna,met=met,compounds=compounds,pathways=p,gmap=unique(g),cmap=unique(c),
       annotation=a,representatives=rep,marker=marker,reactions=reactions)
}
