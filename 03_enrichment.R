# All enrichment uses the fixed fictional annotation catalogue.
# Restrict to tested entities represented in the catalogue, then handle
# every eligible pathway, including zero-hit pathways.
make_sets <- function(map,id,universe) {
  m <- map[map[[id]] %in% universe,]
  split(m[[id]],m$pathway_id)
}

ora <- function(selected,universe,sets,modality,contrast,analysis,min_size=5L) {
  universe <- unique(universe)
  selected <- intersect(unique(selected),universe)
  sets <- lapply(sets,function(x) intersect(unique(x),universe))
  sizes <- lengths(sets)
  sets <- sets[sizes>=min_size & sizes<=500L & sizes<length(universe)]
  stopifnot(length(sets)>0,length(universe)>0)
  out <- do.call(rbind,lapply(names(sets),function(p) {
    s <- sets[[p]]
    k <- length(intersect(s,selected))
    N <- length(universe); n <- length(selected); m <- length(s)
    data.frame(modality=modality,contrast=contrast,analysis=analysis,pathway_id=p,
               universe_n=N,selected_n=n,pathway_n=m,hits=k,
               expected=n*m/N,fold_enrichment=if(n>0) k/(n*m/N) else NA_real_,
               pvalue=phyper(k-1,m,N-m,n,lower.tail=FALSE))
  }))
  out$padj <- p.adjust(out$pvalue,"BH")
  out
}

gsea <- function(d,id,sets,modality,contrast,seed,min_size=5L) {
  # Standard fgsea preranked enrichment using simulated known-variance z scores.
  stats <- setNames(d$statistic,d[[id]])
  stats <- sort(stats[is.finite(stats)],decreasing=TRUE)
  sets <- lapply(sets,function(x) intersect(unique(x),names(stats)))
  sizes <- lengths(sets)
  sets <- sets[sizes>=min_size & sizes<=500L & sizes<length(stats)]
  stopifnot(length(sets)>0,!anyDuplicated(names(stats)))
  set.seed(seed)
  fit <- as.data.frame(fgsea::fgseaMultilevel(pathways=sets,stats=stats,
    minSize=min_size,maxSize=500L,eps=1e-10,nproc=1L))
  # Keep unevaluable terms visible instead of calling them nonsignificant.
  fit$leading_edge <- vapply(fit$leadingEdge,paste,collapse=";",FUN.VALUE=character(1))
  fit$leadingEdge <- NULL
  names(fit)[names(fit)=="pathway"] <- "pathway_id"
  fit <- merge(data.frame(pathway_id=names(sets)),fit,by="pathway_id",all.x=TRUE,sort=FALSE)
  fit$padj <- p.adjust(fit$pval,method="BH",n=length(sets))
  fit$status <- ifelse(is.finite(fit$pval) & is.finite(fit$NES),"OK","Not evaluable")
  cbind(modality=modality,contrast=contrast,fit)
}

run_enrichment <- function(tables,cross,id,map,kind) {
  universe <- intersect(tables[[1]][[id]],map[[id]])
  sets <- make_sets(map,id,universe)
  minimum <- if(kind=="RNA") 5L else 3L
  o <- list(); g <- list()
  for (k in 1:4) {
    x <- tables[[k]]
    cp <- names(tables)[k]
    dk <- x[x[[id]] %in% universe,]
    o[[cp]] <- ora(x[[id]][x$strict],universe,sets,kind,cp,"Strict",minimum)
    if(kind!="RNA") o[[paste0(cp,"_candidate")]] <-
      ora(x[[id]][x$candidate],universe,sets,kind,cp,"Exploratory candidate",minimum)
    g[[cp]] <- gsea(dk,id,sets,kind,cp,26000L+k+(if(kind=="RNA") 0L else 100L),minimum)
  }
  for (nm in c("T1_prioritized","T1_priority_strict","T1_priority_strict_stable",
               if(kind!="RNA") "T1_priority_candidate_stable")) {
    o[[nm]] <- ora(cross$entity_id[cross[[nm]]],universe,sets,kind,"T1_vs_C1",nm,minimum)
  }
  list(ora=do.call(rbind,o),gsea=do.call(rbind,g),universe=universe,sets=sets)
}

marker_sensitivity <- function(d,cross,marker,map) {
  tcols <- grep("^RNA_T1_",names(d),value=TRUE)
  ccols <- grep("^RNA_C1_",names(d),value=TRUE)
  selected <- cross$entity_id[cross$T1_priority_strict]
  excluded <- marker$gene_id[marker$marker_class=="composition_marker"]
  dd <- d[match(selected,d$gene_id),]
  # Descriptive leave-one-treatment-out log2FC. No re-estimated p-values.
  leave <- do.call(cbind,lapply(tcols,function(col) rowMeans(dd[setdiff(tcols,col)])-rowMeans(dd[ccols])))
  if(!length(selected)) leave <- matrix(numeric(),nrow=0,ncol=length(tcols))
  stable <- if(length(selected)) apply(leave,1,function(x) all(abs(x)>=RNA_EFFECT)) &
    apply(sign(leave)==sign(dd$log2fc),1,all) else logical()
  audit <- data.frame(gene_id=selected,log2fc=dd$log2fc,
                      composition_marker=selected %in% excluded,
                      stable_leave_one_treatment_out=stable)
  for(j in seq_along(tcols)) audit[[paste0("without_",tcols[j])]] <- leave[,j]
  universe <- intersect(d$gene_id,map$gene_id)
  keep <- setdiff(universe,excluded)
  out <- rbind(
    ora(selected,universe,make_sets(map,"gene_id",universe),"RNA","T1_vs_C1","Original priority set"),
    ora(setdiff(selected,excluded),keep,make_sets(map,"gene_id",keep),"RNA","T1_vs_C1","Exclude composition markers"),
    ora(setdiff(selected[stable],excluded),keep,make_sets(map,"gene_id",keep),"RNA","T1_vs_C1","Marker exclusion + leave-one sensitivity"))
  m <- d[match(marker$gene_id,d$gene_id),]
  expression <- as.matrix(m[c(tcols,ccols)])
  centered <- sweep(expression,1,rowMeans(expression),"-")
  scales <- apply(expression,1,sd)
  standardized <- centered / pmax(scales,1e-8)
  marker_long <- data.frame(gene_id=rep(marker$gene_id,times=ncol(expression)),
     marker_class=rep(marker$marker_class,times=ncol(expression)),
     sample_id=rep(colnames(expression),each=nrow(expression)),
     log_intensity=as.vector(expression),z=as.vector(standardized))
  scores <- aggregate(z~marker_class+sample_id,marker_long,mean)
  list(audit=audit,ora=out,marker_long=marker_long,scores=scores)
}
