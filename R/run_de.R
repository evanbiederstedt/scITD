

#' Plotting a version of loadings, restricted to genes that are also de per cell type
#'
#' @param container environment Project container that stores sub-containers
#' for each cell type as well as results and plots from all analyses
#' @param de_variable character The name of the metadata variable to use with DE.
#' Should be either a two-level factor of ones and zeros (uses t-test) or a numeric (uses lm).
#'
#' @return The project container with the de results included
#' @export
get_de_res <- function(container,de_variable) {
  container <- get_donor_meta(container,additional_meta = de_variable,only_analyzed = TRUE)
  d_meta <- container$donor_metadata
  
  # loop through cell types
  all_ct_res <- list()
  for (ct in container$experiment_params$ctypes_use) {
    pb <- container$scMinimal_ctype[[ct]]$pseudobulk

    # if variable is two-level factor do t.test
    if (is.factor(d_meta[,de_variable])) {
      if (length(levels(d_meta[,de_variable])==2)) {
        # run DE t-test
        ct_res <- sccore::plapply(1:ncol(pb),function(j) {
          tmp <- cbind.data.frame(pb[,j],d_meta[rownames(pb),de_variable])
          colnames(tmp) <- c('expr','meta')
          g1 <- tmp$expr[tmp$meta==0]
          g2 <- tmp$expr[tmp$meta==1]
          tres <- stats::wilcox.test(g1,g2)
          tres <- stats::t.test(g1,g2)
          tres_pval <- tres$p.value
          names(tres_pval) <- colnames(pb)[j]
          return(tres_pval)
        },mc.preschedule=TRUE,n.cores=container$experiment_params$ncores,progress=TRUE)
        all_ct_res[[ct]] <- ct_res
      }
    } else if (is.numeric(d_meta[,de_variable])) { # otherwise if variable is numeric do lm
      # run lm test
      ct_res <- sccore::plapply(1:ncol(pb),function(j) {
        if (all(pb[,j])==pb[1,j]) {
          myres <- NA
          names(myres) <- colnames(pb)[j]
          return(NA)
        }
        tmp <- cbind.data.frame(pb[,j],d_meta[rownames(pb),de_variable])
        colnames(tmp) <- c('expr','meta')
        lmres <- summary(lm(meta~expr,data=tmp))
        pval <- stats::pf(lmres$fstatistic[1],lmres$fstatistic[2],lmres$fstatistic[3],lower.tail=FALSE)
        names(pval) <- colnames(pb)[j]
        effect <- lmres$coefficients['expr','Estimate']
        names(effect) <- colnames(pb)[j]
        return(list(pval,effect))
      },mc.preschedule=TRUE,n.cores=container$experiment_params$ncores,progress=TRUE)
      all_ct_res[[ct]] <- ct_res
    } else {
      # otherwise return error
      stop('de variable is neither a numeric or two-variable factor')
    }
  }
  
  # splitting up the pvals and effects
  all_ct_pv <- list()
  all_ct_effect <- list()
  for (ct in names(all_ct_res)) {
    ct_pvals <- lapply(all_ct_res[[ct]],function(x){
      if (!is.na(x[1])) {
        return(x[[1]])
      } else {
        return(x)
      }
    })
    all_ct_pv[[ct]] <- unlist(ct_pvals)
    
    ct_effects <- lapply(all_ct_res[[ct]],function(x){
      if (!is.na(x[1])) {
        return(x[[2]])
      } else {
        return(x)
      }
    })
    all_ct_effect[[ct]] <- unlist(ct_effects)
  }
  
  # removing genes that are NA in any cell type
  ndx_rem <- c()
  for (ct in names(all_ct_res)) {
    ndx_rem <- c(ndx_rem,which(is.na(all_ct_pv[[ct]])))
  }
  ndx_rem <- unique(ndx_rem)
  ndx_keep <- c(1:length(all_ct_pv[[1]]))[!(c(1:length(all_ct_pv[[1]])) %in% ndx_rem)]
  for (ct in names(all_ct_res)) {
    all_ct_pv[[ct]] <- all_ct_pv[[ct]][ndx_keep]
    all_ct_effect[[ct]] <- all_ct_effect[[ct]][ndx_keep]
  }
  
  # need to correct pvalues
  all_ct_pv2 <- unlist(all_ct_pv)
  all_ct_pv2 <- p.adjust(all_ct_pv2,method='fdr')
  all_ct_pv2 <- matrix(all_ct_pv2,ncol=length(all_ct_pv),nrow=length(all_ct_pv[[1]]))
  colnames(all_ct_pv2) <- names(all_ct_pv)
  rownames(all_ct_pv2) <- names(all_ct_pv[[1]])
  
  # make effects also into matrix
  all_ct_effect2 <- unlist(all_ct_effect)
  all_ct_effect2 <- matrix(all_ct_effect2,ncol=length(all_ct_effect),nrow=length(all_ct_effect[[1]]))
  colnames(all_ct_effect2) <- names(all_ct_effect)
  rownames(all_ct_effect2) <- names(all_ct_effect[[1]])
  
  container$de_effects <- all_ct_effect2
  container$de_pvals <- all_ct_pv2
  
  return(container)
}

#' Plotting a version of loadings, restricted to genes that are also de per cell type
#'
#' @param container environment Project container that stores sub-containers
#' for each cell type as well as results and plots from all analyses
#' @param factor_select numeric The factor to plot
#' @param meta_var_name character The name of the metadata variable de was run on
#' 
#' @return The project container with a heatmap of loadings for one factor put in container$plots$all_lds_plots.
#' The legend for the heatmap is put in container$plots$all_legends. Use draw(<hmap obj>,annotation_legend_list = <hmap legend obj>)
#' to re-render the plot with legend.
#' @export
#'
#' @examples
#' test_container <- plot_loadings_annot(test_container, 1, display_genes=FALSE,
#' show_var_explained = TRUE)
plot_loadings_vs_de <- function(container, factor_select, meta_var_name) {
  factor_lds <- get_one_factor(container,factor_select = factor_select)[[2]]
  factor_pvals <- get_one_factor_gene_pvals(container,factor_select = factor_select)
  factor_lds[factor_pvals>.01] <- 0 # zeroing out loadings for non-significant genes
  
  if (is.null(container$de_pvals)) {
    stop("run get_de_res() first")
  }
  
  de_pvals <- container$de_pvals
  de_effects <- container$de_effects
  de_effects[de_pvals>.1] <- 0 # zeroing out effects for non-significant genes
  
  # now for a third heatmap zeroed out where gene is non-significant for either
  factor_lds <- factor_lds[rownames(de_pvals),colnames(de_pvals)]
  
  # removing genes non-significant in all matrices for all cell types
  sig_any1 <- rowSums(factor_lds>0)
  sig_any1 <- names(sig_any1)[sig_any1>0]
  sig_any2 <- rowSums(de_effects>0)
  sig_any2 <- names(sig_any2)[sig_any2>0]
  g_keep <- unique(c(sig_any1,sig_any2))
  
  factor_lds <- factor_lds[g_keep,]
  de_effects <- de_effects[g_keep,]
  de_pvals <- de_pvals[g_keep,]
  
  # clustering all hmaps the same way
  hres <- hclust(dist(factor_lds))
  factor_lds <- factor_lds[hres$order,]
  
  de_effects <- de_effects[rownames(factor_lds),colnames(factor_lds)]
  de_pvals <- de_pvals[rownames(factor_lds),colnames(factor_lds)]
  
  color_lim <- stats::quantile(as.matrix(abs(factor_lds)), c(.99))
  col_fun = colorRamp2(c(-color_lim, 0, color_lim), c("blue", "white", "red"))
  hm_lds <- Heatmap(factor_lds, show_row_dend = FALSE, show_column_dend = FALSE,
                    name = "loading", show_row_names = FALSE,
                    column_names_gp = gpar(fontsize = 12), cluster_columns = FALSE,
                    cluster_rows = FALSE,
                    row_names_side = "left", col=col_fun,
                    column_title = paste0('Factor ', factor_select,' loadings'),
                    column_title_gp = gpar(fontsize = 10, fontface = "bold"),
                    row_title_gp = gpar(fontsize = 10), border = TRUE,
                    show_heatmap_legend = TRUE)
  

  
  color_lim <- stats::quantile(as.matrix(abs(de_effects)), c(.99))
  col_fun2 = colorRamp2(c(-color_lim, 0, color_lim), c("blue", "white", "red"))
  hm_de <- Heatmap(de_effects, show_row_dend = FALSE, show_column_dend = FALSE,
                   name = "de effect", show_row_names = FALSE,
                   column_names_gp = gpar(fontsize = 12), cluster_columns = FALSE,
                   cluster_rows = FALSE,
                   row_names_side = "left", col=col_fun2,
                   column_title = paste0(meta_var_name,' DE effects'),
                   column_title_gp = gpar(fontsize = 10, fontface = "bold"),
                   row_title_gp = gpar(fontsize = 10), border = TRUE,
                   show_heatmap_legend = TRUE)
  
  
  factor_lds[de_pvals>.1] <- 0
  
  hm_lds2 <- Heatmap(factor_lds, show_row_dend = FALSE, show_column_dend = FALSE,
                    name = "loading", show_row_names = FALSE,
                    column_names_gp = gpar(fontsize = 12), cluster_columns = FALSE,
                    cluster_rows = FALSE,
                    row_names_side = "left", col=col_fun,
                    column_title = paste0('Factor ', factor_select,', ',meta_var_name,' DE intersection'),
                    column_title_gp = gpar(fontsize = 10, fontface = "bold"),
                    row_title_gp = gpar(fontsize = 10), border = TRUE,
                    show_heatmap_legend = TRUE)
  
  hm_all <- hm_lds + hm_de + hm_lds2
  container$hmap_comparison <- hm_all
  
  return(container)
}


