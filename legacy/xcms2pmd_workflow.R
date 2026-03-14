## Legacy script (kept for reference).
## Use the unified CLI entrypoint instead: `Rscript run_xcms2pmd.R --help`

xcms2pmd <- function(files_tbl) {
  files_ls <- files_tbl$sample_name
  message(">> Reading files ...")
  da_data <- try(MsExperiment::readMsExperiment(
    spectraFiles = files_ls,
    sampleData = files_tbl
  ))
  if (class(da_data) == "try-error") {
    stop("Error,Broken file!")
  }
  message(
    ">> Extracting m/z and rt informations,this is a slow step, please wait and rest for  1-2 hours ..."
  )
  da_data <- da_data %>%
    xcms::findChromPeaks(., param = xcms::CentWaveParam()) %>%
    xcms::groupChromPeaks(
      .,
      param = xcms::PeakDensityParam(
        sampleGroups = files_tbl$sample_group
      )
    ) %>%
    {
      temp <- .
      feature_matrix <- xcms::featureValues(temp)
      feature_defs <- xcms::featureDefinitions(temp)
      list(
        data = feature_matrix,
        group = files_tbl,
        mz = feature_defs$mzmed,
        rt = feature_defs$rtmed
      )
    }
  message("done!")
  class(da_data) <- "mzrt"
  message(">> Post-processing of m/z and rt data")
  da_data <- da_data %>%
    enviGCMS::getretcor() %>%
    enviGCMS::getimputation() %>%
    enviGCMS::getdoe() %>%
    enviGCMS::getfilter()
  message(">> Reactomic workflow begins ...")
  pmd <- pmd::getpaired(da_data)
  message(">> Plotrtg")
  print(pmd::plotrtg(pmd))
  sda <- pmd::getstd(pmd) %>%
    pmd::getsda()
  print(pmd::plotstdsda(sda))
  library(igraph)
  cdf <- sda$sda
  # get the PMDs and frequency
  pmds <- as.numeric(names(sort(table(cdf$diff2), decreasing = T)))
  freq <- sort(table(cdf$diff2), decreasing = T)
  message(">> Found pmds are: ")
  print(freq)
  # filter the frequency larger than 10 for demo
  message(">> Filter pmds with freq > 10")
  pmds <- pmds[freq > 10]
  cdf <- sda$sda[sda$sda$diff2 %in% pmds, ]
  g <- igraph::graph_from_data_frame(cdf, directed = F)
  l <- igraph::layout_with_fr(g)
  message(">> Plot all pmd networks")
  graph_ls <- list()
  for (i in 1:length(pmds)) {
    da_glynet <- igraph::delete_edges(g, which(E(g)$diff2 %in% pmds[1:i]))
    library(ggraph)
    # 计算节点度并添加到图中（使用igraph的degree函数）
    V(da_glynet)$degree <- degree(da_glynet)

    # 绘制网络图，节点颜色映射到度数
    graph_ls[[i]] <- ggraph(da_glynet, layout = "kk") +
      geom_edge_link(alpha = 0.6, colour = "grey") +
      geom_node_point(aes(colour = degree), size = 4, alpha = 0.8) + # 颜色基于度数
      scale_colour_gradient(low = "grey", high = "red", name = "Degree") + # 颜色渐变和图例标题
      theme_void() +
      labs(title = paste('Top', length(pmds) - i, 'high frequency PMDs'))
  }
  message(">> Get reactions ...")
  newpmd <- enviGCMS::getfilter(sda, rowindex = sda$stdmassindex) %>%
    pmd::getreact(., pmd = pmds)
  upmd <- aggregate(newpmd$pmddata, by = list(newpmd$pmd$diff2), sum)
  openxlsx::write.xlsx(upmd, "upmd.xlsx")
  message(">> Annotating reactions...")
  kegg_anno <- pmd::keggrall %>%
    dplyr::filter(round(pmd, 2) %in% upmd$Group.1)
  sda_anno <- pmd::sda %>%
    dplyr::filter(round(PMD, 2) %in% upmd$Group.1)
  omics_anno <- pmd::omics %>%
    dplyr::filter(round(pmd, 2) %in% upmd$Group.1)

  result_ls <- list(
    data = da_data,
    pmd = pmd,
    sda = sda,
    pmd_graph = graph_ls,
    pmd_agg = upmd,
    pmd_annotation = list(
      kegg = kegg_anno,
      sda = sda_anno,
      omics = omics_anno
    )
  )
  return(result_ls)
}
library(dplyr)
library(ggplot2)
library(ggraph)

da_tbl <- data.frame(
  sample_name = list.files(path = paste0(getwd(), "/DA"), full.names = T),
  sample_group = c(rep("control", 3), rep("KO", 3))
) %>%
  xcms2pmd()
pla_tbl <- data.frame(
  sample_name = list.files(path = paste0(getwd(), "/PLA"), full.names = T),
  sample_group = c(rep("control", 3), rep("KO", 3))
) %>%
  xcms2pmd()
