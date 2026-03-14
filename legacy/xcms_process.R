## Legacy script (kept for reference).
## Use the unified CLI entrypoint instead: `Rscript run_xcms2pmd.R --help`

library(xcms)
library(dplyr)

# 设置单核
register(SerialParam())
#扫描文件
files_ls <- list.files("d:/msdata/DA", full.names = T)

# 注意：xcms的底层使用MsExperiment  ::readMsExperiment读取rawdata
# 但是这一类读取的最低层均使用的是mzR包函数，举例如下：
# mzml_file <- mzR::openMSfile(files_ls[1])

for (i in 1:length(files_ls)) {
  message(">> Processing file: ", files_ls[i])
  da_data <- try(MsExperiment::readMsExperiment(
    spectraFiles = files_ls[i],
    sampleData = data.frame(
      sample_name = stringr::str_remove(basename(files_ls[i]), ".mzML"),
      sample_group = c(rep("Control", 2), rep("Expr", 3))[i]
    )
  ))
  if (class(da_data) == "try-error") {
    message(" Broken file!")
  }
}

# 除去不完整文件后重新处理
# 可见处理成功
files_ls <- files_ls[-2]
example_tbl <- data.frame(
  sample_name = files_ls,
  sample_group = c(rep("Control", 2), rep("Expr", 3))
)


example_result <- xcms2pmd(files_tbl = example_tbl)
class(example_result) <- "mzrt"
example_result <- example_result %>%
  enviGCMS::getimputation() %>%
  enviGCMS::getdoe() %>%
  enviGCMS::getfilter()
pmd <- pmd::getpaired(example_result)
pmd::plotrtg(pmd)
std <- pmd::getstd(pmd)
pmd::plotstd(std)
std2 <- pmd::globalstd(pmd, corcutoff = 0.9)
sda <- pmd::getsda(std)
pmd::plotstdsda(sda)
library(igraph)
cdf <- sda$sda
# get the PMDs and frequency
pmds <- as.numeric(names(sort(table(cdf$diff2), decreasing = T)))
freq <- sort(table(cdf$diff2), decreasing = T)
# filter the frequency larger than 10 for demo
pmds <- pmds[freq > 10]

cdf <- sda$sda[sda$sda$diff2 %in% pmds, ]
g <- igraph::graph_from_data_frame(cdf, directed = F)
l <- igraph::layout_with_fr(g)
for (i in 1:length(pmds)) {
  g2 <- igraph::delete_edges(g, which(E(g)$diff2 %in% pmds[1:i]))
  plot(
    g2,
    edge.width = 1,
    vertex.label = "",
    vertex.size = 1,
    layout = l,
    main = paste('Top', length(pmds) - i, 'high frequency PMDs')
  )
}
da_glynet <- igraph::delete_edges(g, which(E(g)$diff2 %in% pmds[1:8]))
library(ggraph)
# 计算节点度并添加到图中（使用igraph的degree函数）
V(da_glynet)$degree <- degree(da_glynet)

# 绘制网络图，节点颜色映射到度数
ggraph(da_glynet, layout = "kk") +
  geom_edge_link(alpha = 0.6, colour = "grey") +
  geom_node_point(aes(colour = degree), size = 4, alpha = 0.8) + # 颜色基于度数
  scale_colour_gradient(low = "grey", high = "red", name = "Degree") + # 颜色渐变和图例标题
  theme_void() +
  labs(title = "pmd=57.02")

newpmd <- enviGCMS::getfilter(sda, rowindex = sda$stdmassindex) %>%
  pmd::getreact(., pmd = pmds)
upmd <- aggregate(newpmd$pmddata, by = list(newpmd$pmd$diff2), sum)
openxlsx::write.xlsx(upmd, "upmd.xlsx")
kegg_anno <- pmd::keggrall %>%
  dplyr::filter(round(pmd, 2) %in% upmd$Group.1)
sda_anno <- pmd::sda %>%
  dplyr::filter(round(PMD, 2) %in% upmd$Group.1)
omics_anno <- pmd::omics %>%
  dplyr::filter(round(pmd, 2) %in% upmd$Group.1)
# 检查 pla文件夹
files_ls_pla <- list.files("d:/msdata/PLA", full.names = T)
for (i in 1:length(files_ls)) {
  message(">> Processing file: ", files_ls_pla[i])
  da_data <- try(MsExperiment::readMsExperiment(
    spectraFiles = files_ls_pla[i],
    sampleData = data.frame(
      sample_name = stringr::str_remove(basename(files_ls_pla[i]), ".mzML"),
      sample_group = c(rep("Control", 3), rep("Expr", 3))[i]
    )
  ))
  if (class(da_data) == "try-error") {
    message(" Broken file!")
  }
}
