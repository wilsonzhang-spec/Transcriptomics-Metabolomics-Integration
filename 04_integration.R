integrate <- function(rna,met,rx,mx,catalog,reactions) {
  # Compare exact pathway identifiers, keeping separate modality-level evidence.
  a <- rna$gsea[c("contrast","pathway_id","NES","pval","padj","status")]
  b <- met$gsea[c("contrast","pathway_id","NES","pval","padj","status")]
  names(a)[-(1:2)] <- paste0("RNA_",names(a)[-(1:2)])
  names(b)[-(1:2)] <- paste0("MET_",names(b)[-(1:2)])
  joined <- merge(a,b,by=c("contrast","pathway_id"),all=TRUE)
  joined <- merge(joined,catalog,by="pathway_id",all.x=TRUE)
  joined$both_supported <- with(joined,!is.na(RNA_padj) & !is.na(MET_padj) &
    RNA_padj<FDR & MET_padj<FDR)
  joined$NES_sign_agreement <- with(joined,ifelse(is.finite(RNA_NES) & is.finite(MET_NES),
                                                 sign(RNA_NES)==sign(MET_NES),NA))
  # Theme convergence is a count of shared pathway evidence, not a new test.
  theme <- aggregate(both_supported~contrast+theme,joined,sum)
  names(theme)[3] <- "shared_supported_paths"
  # ORA integration: prioritized T1 genes and stable strict T1 compounds.
  ao <- rna$ora[rna$ora$analysis=="T1_priority_strict",c("pathway_id","hits","padj")]
  bo <- met$ora[met$ora$analysis=="T1_priority_strict_stable",c("pathway_id","hits","padj")]
  names(ao)[2:3] <- c("RNA_hits","RNA_padj")
  names(bo)[2:3] <- c("MET_hits","MET_padj")
  overlap <- merge(ao,bo,by="pathway_id",all=TRUE)
  overlap$both_supported <- with(overlap,!is.na(RNA_padj) & !is.na(MET_padj) &
                                   RNA_padj<FDR & MET_padj<FDR)
  overlap <- merge(overlap,catalog,by="pathway_id",all.x=TRUE)
  # Fixed reaction-catalogue links; no sample-level correlation or causal inference.
  rr <- rx[match(reactions$gene_id,rx$entity_id),]
  mm <- mx[match(reactions$compound_id,mx$entity_id),]
  linked <- cbind(reactions,RNA_log2fc=rr$log2fc_1,MET_log2fc=mm$log2fc_1,
    RNA_selected=rr$T1_priority_strict,MET_selected=mm$T1_priority_strict_stable)
  linked$both_selected <- with(linked,!is.na(RNA_selected)&!is.na(MET_selected)&RNA_selected&MET_selected)
  list(ranked_paths=joined,theme=theme,priority_paths=overlap,reaction_pairs=linked)
}
