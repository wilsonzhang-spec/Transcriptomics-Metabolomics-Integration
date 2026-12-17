screen <- function(d,kind) {
  lfc <- abs(d$log2fc)
  cut <- if (kind=="RNA") RNA_EFFECT else MET_EFFECT
  d$strict <- d$padj < FDR & lfc >= cut
  d$candidate <- if(kind=="RNA") d$strict else d$pvalue < .05 & lfc >= cut & d$vip_proxy >= 1
  d
}

cross_compare <- function(tables,id,kind) {
  ids <- tables[[1]][[id]]
  z <- data.frame(entity_id=ids)
  effects <- strict <- candidate <- matrix(NA,nrow=length(ids),ncol=4)
  for (k in 1:4) {
    x <- tables[[k]][match(ids,tables[[k]][[id]]),]
    stopifnot(identical(x[[id]],ids))
    effects[,k] <- x$log2fc; strict[,k] <- x$strict; candidate[,k] <- x$candidate
    for (v in c("log2fc","pvalue","padj","strict","candidate","stability"))
      z[[paste0(v,"_",k)]] <- x[[v]]
  }
  z$max_other_abs_lfc <- apply(abs(effects[,2:4,drop=FALSE]),1,max)
  z$delta <- abs(effects[,1])-z$max_other_abs_lfc
  z$dominance <- abs(effects[,1])/pmax(z$max_other_abs_lfc,1e-8)
  eligible <- z$delta >= (if(kind=="RNA") RNA_DELTA else MET_DELTA)
  if(kind!="RNA") eligible <- eligible & z$dominance >= DOMINANCE
  z$T1_only_strict <- strict[,1] & rowSums(strict[,2:4,drop=FALSE])==0
  z$T1_only_candidate <- candidate[,1] & rowSums(candidate[,2:4,drop=FALSE])==0
  z$T1_prioritized <- strict[,1] & eligible
  z$T1_priority_strict <- z$T1_only_strict & eligible
  z$T1_priority_candidate <- z$T1_only_candidate & eligible
  z$T1_priority_strict_stable <- z$T1_priority_strict & z$stability_1 >= STABILITY
  z$T1_priority_candidate_stable <- z$T1_priority_candidate & z$stability_1 >= STABILITY
  z
}

summary_differential <- function(tables,kind) {
  do.call(rbind,lapply(names(tables),function(cp) {
    x<-tables[[cp]]
    data.frame(modality=kind,comparison=cp,n=nrow(x),strict=sum(x$strict),
               up=sum(x$strict & x$log2fc>0),down=sum(x$strict & x$log2fc<0),
               candidate=sum(x$candidate))
  }))
}

jaccard <- function(tables,id,kind) {
  sets <- lapply(tables,function(d) d[[id]][d$strict])
  do.call(rbind,lapply(names(sets),function(a) do.call(rbind,lapply(names(sets),function(b) {
    denom <- length(union(sets[[a]],sets[[b]]))
    data.frame(modality=kind,comparison_a=a,comparison_b=b,
               jaccard=if(denom) length(intersect(sets[[a]],sets[[b]]))/denom else NA_real_)
  }))))
}

sensitivity_grid <- function(tables) {
  do.call(rbind,lapply(names(tables),function(cp) {
    x<-tables[[cp]]
    grid<-expand.grid(p_cut=c(.05,.10),fc_cut=c(1.2,1.3,1.5),vip_cut=c(1,1.2))
    grid$comparison<-cp
    grid$count<-mapply(function(p,f,v) sum(x$pvalue<p & abs(x$log2fc)>=log2(f) & x$vip_proxy>=v),
                      grid$p_cut,grid$fc_cut,grid$vip_cut)
    grid
  }))
}
