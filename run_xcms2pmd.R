#!/usr/bin/env Rscript

parse_args <- function(argv) {
  out <- list(`_positional` = character())
  i <- 1
  while (i <= length(argv)) {
    a <- argv[[i]]
    if (!startsWith(a, "--")) {
      out$`_positional` <- c(out$`_positional`, a)
      i <- i + 1
      next
    }

    kv <- sub("^--", "", a)
    if (grepl("=", kv, fixed = TRUE)) {
      parts <- strsplit(kv, "=", fixed = TRUE)[[1]]
      key <- parts[[1]]
      val <- paste(parts[-1], collapse = "=")
      out[[key]] <- val
      i <- i + 1
      next
    }

    key <- kv
    if (i == length(argv) || startsWith(argv[[i + 1]], "--")) {
      out[[key]] <- TRUE
      i <- i + 1
      next
    }

    out[[key]] <- argv[[i + 1]]
    i <- i + 2
  }
  out
}

as_bool <- function(x, default = FALSE) {
  if (is.null(x)) return(default)
  if (is.logical(x)) return(isTRUE(x))
  v <- tolower(trimws(as.character(x)))
  if (v %in% c("1", "true", "t", "yes", "y", "on")) return(TRUE)
  if (v %in% c("0", "false", "f", "no", "n", "off")) return(FALSE)
  default
}

as_num <- function(x, default = NA_real_) {
  if (is.null(x)) return(default)
  suppressWarnings(as.numeric(x))
}

as_num_pair <- function(x, default = c(5, 20)) {
  if (is.null(x)) return(default)
  parts <- strsplit(as.character(x), ",", fixed = TRUE)[[1]]
  parts <- trimws(parts)
  if (length(parts) != 2) return(default)
  vals <- suppressWarnings(as.numeric(parts))
  if (any(!is.finite(vals))) return(default)
  vals
}

require_pkg <- function(pkg) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    stop(sprintf("Missing required R package: %s", pkg), call. = FALSE)
  }
}

read_samples <- function(path) {
  if (!file.exists(path)) stop(sprintf("Samples file not found: %s", path), call. = FALSE)

  ext <- tolower(tools::file_ext(path))
  if (ext %in% c("tsv", "txt")) {
    df <- utils::read.delim(path, stringsAsFactors = FALSE, check.names = FALSE)
  } else {
    df <- utils::read.csv(path, stringsAsFactors = FALSE, check.names = FALSE)
  }

  required_cols <- c("sample_name", "sample_group")
  missing_cols <- setdiff(required_cols, colnames(df))
  if (length(missing_cols) > 0) {
    stop(
      sprintf(
        "Samples file must contain columns: %s (missing: %s)",
        paste(required_cols, collapse = ", "),
        paste(missing_cols, collapse = ", ")
      ),
      call. = FALSE
    )
  }

  df$sample_name <- as.character(df$sample_name)
  df$sample_group <- as.character(df$sample_group)

  base_dir <- normalizePath(dirname(path), winslash = "/", mustWork = TRUE)
  is_abs <- grepl("^(/|[A-Za-z]:[/\\\\])", df$sample_name)
  df$sample_name[!is_abs] <- file.path(base_dir, df$sample_name[!is_abs])

  missing_files <- df$sample_name[!file.exists(df$sample_name)]
  if (length(missing_files) > 0) {
    stop(
      paste0(
        "These sample files do not exist:\n",
        paste("  -", missing_files, collapse = "\n")
      ),
      call. = FALSE
    )
  }

  df
}

register_parallel <- function(cores) {
  require_pkg("BiocParallel")
  cores <- as.integer(cores)
  if (!is.finite(cores) || cores < 1) cores <- 1L

  if (cores == 1L) {
    BiocParallel::register(BiocParallel::SerialParam())
    return(invisible(NULL))
  }

  sysname <- Sys.info()[["sysname"]]
  if (!is.null(sysname) && tolower(sysname) == "windows") {
    BiocParallel::register(BiocParallel::SnowParam(workers = cores))
  } else {
    BiocParallel::register(BiocParallel::MulticoreParam(workers = cores))
  }
  invisible(NULL)
}

xcms2pmd_run <- function(
    samples_tbl,
    cores = 1,
    retcor = TRUE,
    imputation = TRUE,
    doe = TRUE,
    filter = TRUE,
    centwave_ppm = 15,
    centwave_peakwidth = c(5, 20),
    centwave_snthresh = 10,
    peakdensity_bw = 5,
    peakdensity_minFraction = 0.5,
    min_pmd_freq = 10,
    pmds = NULL,
    network_plots = FALSE
) {
  require_pkg("MsExperiment")
  require_pkg("xcms")
  require_pkg("dplyr")
  require_pkg("enviGCMS")
  require_pkg("pmd")
  require_pkg("igraph")

  register_parallel(cores)

  files_ls <- samples_tbl$sample_name
  message(">> Reading files ...")
  da_data <- try(MsExperiment::readMsExperiment(
    spectraFiles = files_ls,
    sampleData = samples_tbl
  ))
  if (inherits(da_data, "try-error")) stop("Error reading spectra files (broken file?)", call. = FALSE)

  message(">> Extracting m/z and rt (xcms peak picking & grouping) ...")
  centwave <- xcms::CentWaveParam(
    ppm = as.numeric(centwave_ppm),
    peakwidth = centwave_peakwidth,
    snthresh = as.numeric(centwave_snthresh)
  )
  peakdensity <- xcms::PeakDensityParam(
    sampleGroups = samples_tbl$sample_group,
    bw = as.numeric(peakdensity_bw),
    minFraction = as.numeric(peakdensity_minFraction)
  )

  da_data <- da_data %>%
    xcms::findChromPeaks(param = centwave) %>%
    xcms::groupChromPeaks(param = peakdensity) %>%
    {
      temp <- .
      feature_matrix <- xcms::featureValues(temp)
      feature_defs <- xcms::featureDefinitions(temp)
      list(
        data = feature_matrix,
        group = samples_tbl,
        mz = feature_defs$mzmed,
        rt = feature_defs$rtmed
      )
    }

  class(da_data) <- "mzrt"

  message(">> Post-processing (enviGCMS) ...")
  if (isTRUE(retcor)) da_data <- enviGCMS::getretcor(da_data)
  if (isTRUE(imputation)) da_data <- enviGCMS::getimputation(da_data)
  if (isTRUE(doe)) da_data <- enviGCMS::getdoe(da_data)
  if (isTRUE(filter)) da_data <- enviGCMS::getfilter(da_data)

  message(">> Reactomics workflow (pmd) ...")
  pmd_obj <- pmd::getpaired(da_data)
  sda_obj <- pmd::getstd(pmd_obj) %>% pmd::getsda()

  cdf <- sda_obj$sda
  freq <- sort(table(cdf$diff2), decreasing = TRUE)

  if (is.null(pmds)) {
    pmds <- as.numeric(names(freq))
    pmds <- pmds[freq > as.numeric(min_pmd_freq)]
  } else {
    pmds <- as.numeric(strsplit(as.character(pmds), ",", fixed = TRUE)[[1]])
  }
  pmds <- pmds[is.finite(pmds)]

  cdf_f <- cdf[cdf$diff2 %in% pmds, , drop = FALSE]
  g <- igraph::graph_from_data_frame(cdf_f, directed = FALSE)

  graph_plots <- NULL
  if (isTRUE(network_plots)) {
    require_pkg("ggraph")
    require_pkg("ggplot2")
    graph_plots <- list()
    for (i in seq_along(pmds)) {
      da_glynet <- igraph::delete_edges(g, which(igraph::E(g)$diff2 %in% pmds[seq_len(i)]))
      igraph::V(da_glynet)$degree <- igraph::degree(da_glynet)
      graph_plots[[i]] <- ggraph::ggraph(da_glynet, layout = "kk") +
        ggraph::geom_edge_link(alpha = 0.6, colour = "grey") +
        ggraph::geom_node_point(ggplot2::aes(colour = degree), size = 2, alpha = 0.9) +
        ggplot2::scale_colour_gradient(low = "grey", high = "red", name = "Degree") +
        ggplot2::theme_void() +
        ggplot2::labs(title = paste("Top", length(pmds) - i, "high frequency PMDs"))
    }
  }

  message(">> Get reactions & annotations ...")
  newpmd <- enviGCMS::getfilter(sda_obj, rowindex = sda_obj$stdmassindex) %>%
    pmd::getreact(pmd = pmds)
  upmd <- aggregate(newpmd$pmddata, by = list(newpmd$pmd$diff2), sum)
  colnames(upmd) <- c("pmd", "count")

  kegg_anno <- pmd::keggrall %>% dplyr::filter(round(pmd, 2) %in% upmd$pmd)
  sda_anno <- pmd::sda %>% dplyr::filter(round(PMD, 2) %in% upmd$pmd)
  omics_anno <- pmd::omics %>% dplyr::filter(round(pmd, 2) %in% upmd$pmd)

  list(
    mzrt = da_data,
    pmd = pmd_obj,
    sda = sda_obj,
    pmd_freq = freq,
    pmds = pmds,
    pmd_graph = graph_plots,
    pmd_agg = upmd,
    pmd_annotation = list(
      kegg = kegg_anno,
      sda = sda_anno,
      omics = omics_anno
    )
  )
}

save_outputs <- function(result, outdir, plots = TRUE, network_plots = FALSE) {
  dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

  utils::write.csv(result$pmd_agg, file = file.path(outdir, "upmd.csv"), row.names = FALSE)

  if (requireNamespace("openxlsx", quietly = TRUE)) {
    openxlsx::write.xlsx(result$pmd_agg, file.path(outdir, "upmd.xlsx"))
  } else {
    message(">> openxlsx not installed; skipped writing upmd.xlsx (CSV written).")
  }

  utils::write.csv(result$pmd_annotation$kegg, file.path(outdir, "anno_kegg.csv"), row.names = FALSE)
  utils::write.csv(result$pmd_annotation$sda, file.path(outdir, "anno_sda.csv"), row.names = FALSE)
  utils::write.csv(result$pmd_annotation$omics, file.path(outdir, "anno_omics.csv"), row.names = FALSE)

  saveRDS(result, file.path(outdir, "result.rds"))

  if (isTRUE(plots)) {
    if (requireNamespace("ggplot2", quietly = TRUE)) {
      rtg_plot <- try(pmd::plotrtg(result$pmd), silent = TRUE)
      if (!inherits(rtg_plot, "try-error")) {
        ggplot2::ggsave(
          filename = file.path(outdir, "plot_rtg.pdf"),
          plot = rtg_plot,
          width = 10,
          height = 6
        )
      }

      sda_plot <- try(pmd::plotstdsda(result$sda), silent = TRUE)
      if (!inherits(sda_plot, "try-error")) {
        ggplot2::ggsave(
          filename = file.path(outdir, "plot_sda.png"),
          plot = sda_plot,
          width = 10,
          height = 7,
          dpi = 160
        )
      }

      if (isTRUE(network_plots) && !is.null(result$pmd_graph) && length(result$pmd_graph) > 0) {
        grDevices::pdf(file.path(outdir, "pmd_networks.pdf"), width = 10, height = 7)
        on.exit(grDevices::dev.off(), add = TRUE)
        for (p in result$pmd_graph) print(p)
      }
    } else {
      message(">> ggplot2 not installed; skipped plotting.")
    }
  }

  utils::writeLines(capture.output(sessionInfo()), con = file.path(outdir, "sessionInfo.txt"))
  invisible(outdir)
}

usage <- function() {
  cat(
    paste0(
      "Usage:\n",
      "  Rscript run_xcms2pmd.R --samples <samples.csv> [--outdir <dir>] [options]\n\n",
      "Required:\n",
      "  --samples                 CSV/TSV with columns: sample_name, sample_group\n\n",
      "Common options:\n",
      "  --outdir                  Output directory (default: localdata/out/<timestamp>)\n",
      "  --cores                   Parallel cores (default: 1)\n",
      "  --plots                   true/false (default: true)\n",
      "  --network_plots           true/false (default: false)\n",
      "  --min_pmd_freq            Minimum frequency cutoff (default: 10)\n",
      "  --pmds                    Comma list to override, e.g. 57.02,18.01\n\n",
      "xcms options:\n",
      "  --centwave_ppm            Default: 15\n",
      "  --centwave_peakwidth      Comma pair, e.g. 5,20 (default: 5,20)\n",
      "  --centwave_snthresh       Default: 10\n",
      "  --peakdensity_bw          Default: 5\n",
      "  --peakdensity_minFraction Default: 0.5\n\n",
      "Example:\n",
      "  Rscript run_xcms2pmd.R --samples localdata/samples.example.csv --outdir localdata/out/demo\n"
    )
  )
}

main <- function() {
  argv <- commandArgs(trailingOnly = TRUE)
  args <- parse_args(argv)

  if (as_bool(args$help, FALSE) || as_bool(args$h, FALSE)) {
    usage()
    return(invisible(NULL))
  }

  samples_path <- args$samples
  if (is.null(samples_path)) {
    usage()
    stop("\nMissing --samples", call. = FALSE)
  }

  outdir <- args$outdir
  if (is.null(outdir)) {
    outdir <- file.path("localdata", "out", format(Sys.time(), "%Y%m%d_%H%M%S"))
  }

  samples_tbl <- read_samples(samples_path)

  plots <- as_bool(args$plots, TRUE)
  network_plots <- as_bool(args$network_plots, FALSE)

  result <- xcms2pmd_run(
    samples_tbl = samples_tbl,
    cores = as.integer(as_num(args$cores, 1)),
    retcor = as_bool(args$retcor, TRUE),
    imputation = as_bool(args$imputation, TRUE),
    doe = as_bool(args$doe, TRUE),
    filter = as_bool(args$filter, TRUE),
    centwave_ppm = as_num(args$centwave_ppm, 15),
    centwave_peakwidth = as_num_pair(args$centwave_peakwidth, c(5, 20)),
    centwave_snthresh = as_num(args$centwave_snthresh, 10),
    peakdensity_bw = as_num(args$peakdensity_bw, 5),
    peakdensity_minFraction = as_num(args$peakdensity_minFraction, 0.5),
    min_pmd_freq = as.integer(as_num(args$min_pmd_freq, 10)),
    pmds = args$pmds,
    network_plots = network_plots
  )

  save_outputs(result, outdir = outdir, plots = plots, network_plots = network_plots)
  message(">> Done. Outputs written to: ", normalizePath(outdir, winslash = "/", mustWork = FALSE))
  invisible(NULL)
}

if (sys.nframe() == 0) {
  main()
}

