#!/usr/bin/env Rscript

options(stringsAsFactors = FALSE)

args <- commandArgs(trailingOnly = TRUE)
metadata_path <- if (length(args) >= 1 && nzchar(args[1])) args[1] else "metadata.csv"
output_root <- if (length(args) >= 2 && nzchar(args[2])) args[2] else "batch_output"

if (!file.exists(metadata_path)) {
  stop("Metadata file not found: ", metadata_path)
}

metadata_path <- normalizePath(metadata_path)
metadata_dir <- dirname(metadata_path)

resolve_relative_path <- function(path_value) {
  if (is.null(path_value) || is.na(path_value) || !nzchar(trimws(as.character(path_value)))) {
    stop("Empty file path provided in metadata")
  }
  candidate <- file.path(metadata_dir, path_value)
  if (file.exists(candidate)) {
    return(normalizePath(candidate))
  }
  if (file.exists(path_value)) {
    return(normalizePath(path_value))
  }
  stop("File not found (checked metadata directory and current working directory): ", path_value)
}

safe_id <- function(label, fallback) {
  if (is.null(label) || is.na(label) || !nzchar(label)) {
    label <- fallback
  }
  clean <- gsub("[^A-Za-z0-9_-]", "_", label)
  if (!nzchar(clean)) {
    clean <- fallback
  }
  clean
}

get_value <- function(record, columns, default, transform = identity) {
  for (col in columns) {
    if (!is.null(record[[col]])) {
      value <- record[[col]]
      if (is.character(value)) {
        value <- trimws(value)
      }
      if (!is.na(value) && !(is.character(value) && !nzchar(value))) {
        return(transform(value))
      }
    }
  }
  default
}

script_args <- commandArgs(trailingOnly = FALSE)
script_indicator <- "--file="
script_match <- grep(script_indicator, script_args)
if (length(script_match) > 0) {
  script_path <- normalizePath(sub(script_indicator, "", script_args[script_match[length(script_match)]]))
  script_dir <- dirname(script_path)
} else {
  script_dir <- getwd()
}

source(file.path(script_dir, "TIDE_functions.R"))
source(file.path(script_dir, "polypeakfunctions.R"))

metadata <- read.csv(metadata_path, check.names = FALSE)
required_columns <- c("control_path", "sample_path", "guide")
missing_columns <- setdiff(required_columns, names(metadata))
if (length(missing_columns) > 0) {
  stop("Metadata is missing required column(s): ", paste(missing_columns, collapse = ", "))
}

dir.create(output_root, showWarnings = FALSE, recursive = TRUE)

write_quality_plot <- function(path, tide_obj, quality_obj) {
  png(path, width = 1400, height = 600, res = 140)
  on.exit(dev.off(), add = TRUE)
  plot(quality_obj$percentage_mutation_sample,
       type = "h",
       col = "green3",
       xlim = c(tide_obj$seqstart, tide_obj$seqend),
       ylim = c(0, 100),
       xlab = "basepair",
       ylab = "% of aberrant sequences")
  lines(quality_obj$percentage_mutation_ctr, type = "h", col = "black")
  legend("topleft", legend = c("control sample", "test sample"), bty = "n", pch = 15, col = c(1, 3))
  rect(tide_obj$rg1, 110, tide_obj$rg2, 110, density = 1, xpd = TRUE, col = "grey", lwd = 6)
  text(tide_obj$rg1 + ((tide_obj$rg2 - tide_obj$rg1) / 2), 116, xpd = TRUE, col = "grey", labels = "region for decomposition")
  if (tide_obj$breaksite > 0) {
    abline(v = tide_obj$breaksite, lty = 5, lwd = 3, col = "blue")
    legend("topright", legend = paste0("expected cut at ", tide_obj$breaksite, " bp"), text.col = "blue", bty = "n")
  }
}

write_decomposition_plot <- function(path, d_obj) {
  png(path, width = 1400, height = 600, res = 140)
  on.exit(dev.off(), add = TRUE)
  heights <- d_obj$comper
  if (length(heights) == 0 || all(is.na(heights))) {
    heights <- rep(0, length(d_obj$shiftrange))
  }
  ylim_max <- max(heights, na.rm = TRUE)
  if (!is.finite(ylim_max)) {
    ylim_max <- 1
  }
  bp <- barplot(heights,
                col = d_obj$COL,
                border = d_obj$COL,
                names.arg = d_obj$shiftrange,
                ylim = c(0, ylim_max + 10),
                xlab = "<--deletion     insertion-->",
                ylab = "% of sequences",
                xaxt = "n")
  axis(1, at = bp, labels = d_obj$shiftrange, las = 2)
  sig <- d_obj$pv < d_obj$p.threshold
  text(bp[sig], (heights + 5)[sig], labels = round(heights, 1)[sig])
  legend("topright",
         legend = as.expression(c(bquote(p < .(d_obj$p.threshold)), bquote(p >= .(d_obj$p.threshold)))),
         title = as.expression(bquote(R^2 == .(round(d_obj$Rsq, 2)))),
         pch = 15,
         col = c("red", "black"),
         bty = "n")
    legend("topleft",
      legend = sprintf("total eff. = %.1f%%", d_obj$efficiency),
      bty = "n",
      text.col = "#333333")
}

write_insertion_plot <- function(path, insertion_obj, bases) {
  png(path, width = 600, height = 600, res = 140)
  on.exit(dev.off(), add = TRUE)
  row_idx <- which(as.numeric(rownames(insertion_obj$insertion.summary)) == 1)
  if (length(row_idx) == 0) {
    plot.new()
    text(0.5, 0.5, labels = "+1 insertion not detected")
    return(invisible())
  }
  bar_values <- matrix(as.vector(t(insertion_obj$insertion.summary)[, row_idx]), 4, 1)
  barplot(bar_values,
          col = c(3, 4, 1, 2),
          names.arg = "+1 insertion",
          width = 0.1,
          xlim = c(0, 1))
  legend("top", legend = bases[c(4, 3, 2, 1)], bty = "n", pch = 15, col = c(2, 1, 4, 3))
}

write_quality_tables <- function(dir_path, quality_obj) {
  quality_summary <- data.frame(
    metric = rownames(quality_obj$percentage_mutation),
    percentage = quality_obj$percentage_mutation$percentage,
    row.names = NULL
  )
  write.csv(quality_summary, file.path(dir_path, "quality_summary.csv"), row.names = FALSE)
  trace_df <- data.frame(
    basepair = seq_along(quality_obj$percentage_mutation_sample),
    control = round(quality_obj$percentage_mutation_ctr, 3),
    sample = round(quality_obj$percentage_mutation_sample, 3)
  )
  write.csv(trace_df, file.path(dir_path, "quality_trace.csv"), row.names = FALSE)
}

write_decomposition_table <- function(dir_path, d_obj) {
  decom_df <- data.frame(
    shift = rownames(d_obj$summary),
    d_obj$summary,
    row.names = NULL
  )
  write.csv(decom_df, file.path(dir_path, "indel_summary.csv"), row.names = FALSE)
}

write_insertion_table <- function(dir_path, insertion_obj) {
  if (is.null(insertion_obj)) {
    return(invisible())
  }
  insertion_df <- data.frame(
    shift = rownames(insertion_obj$insertion.summary),
    insertion_obj$insertion.summary,
    row.names = NULL
  )
  write.csv(insertion_df, file.path(dir_path, "insertion_summary.csv"), row.names = FALSE)
}

write_parameter_manifest <- function(dir_path, params) {
  manifest <- data.frame(
    parameter = names(params),
    value = unlist(params, use.names = FALSE),
    row.names = NULL
  )
  write.csv(manifest, file.path(dir_path, "run_parameters.csv"), row.names = FALSE)
}

process_row <- function(record, idx) {
  record_list <- as.list(record)
  output_id <- safe_id(get_value(record_list, c("output_id", "label", "sample_id"), NA_character_, as.character), sprintf("sample_%03d", idx))
  sample_dir <- file.path(output_root, output_id)
  dir.create(sample_dir, showWarnings = FALSE, recursive = TRUE)

  pipeline <- tryCatch({
    control_path <- resolve_relative_path(get_value(record_list, "control_path", NA_character_, as.character))
    sample_path <- resolve_relative_path(get_value(record_list, "sample_path", NA_character_, as.character))
    guide <- cleanstring(get_value(record_list, "guide", NA_character_, as.character))
    if (!nchar(guide)) {
      stop("Guide sequence is missing after cleaning")
    }
    seqstart <- get_value(record_list, "seqstart", 100, as.numeric)
    seqend <- get_value(record_list, "seqend", 700, as.numeric)
    maxshift <- get_value(record_list, "maxshift", 10, as.numeric)
    rg1 <- get_value(record_list, "rg1", NA, as.numeric)
    rg2 <- get_value(record_list, "rg2", NA, as.numeric)
    p_threshold <- get_value(record_list, c("p.threshold", "p_threshold"), 0.001, as.numeric)

    control <- patched.readsangerseq(control_path)
    sample <- patched.readsangerseq(sample_path)

    tide <- align(control = control,
                  sample = sample,
                  guide = guide,
                  seqstart = seqstart,
                  seqend = seqend,
                  maxshift = maxshift,
                  rg1 = rg1,
                  rg2 = rg2)

    quality_obj <- quality(tide)
    decomposition_obj <- decomposition(tide, p.threshold = p_threshold)
    insertion_obj <- tryCatch(insertion(tide, decomposition_obj), error = function(e) NULL)

    list(control_path = control_path,
         sample_path = sample_path,
         guide = guide,
         seqstart = seqstart,
         seqend = seqend,
         maxshift = maxshift,
         rg1 = rg1,
         rg2 = rg2,
         p_threshold = p_threshold,
         tide = tide,
         quality = quality_obj,
         decomposition = decomposition_obj,
         insertion = insertion_obj)
  }, error = function(e) {
    list(error = conditionMessage(e))
  })

  if (!is.null(pipeline$error)) {
    return(list(
      summary = data.frame(
        output_id = output_id,
        control_path = get_value(record_list, "control_path", NA_character_, as.character),
        sample_path = get_value(record_list, "sample_path", NA_character_, as.character),
        guide = get_value(record_list, "guide", NA_character_, as.character),
        seqstart = NA_real_,
        seqend = NA_real_,
        maxshift = NA_real_,
        p_threshold = NA_real_,
        rg1 = NA_real_,
        rg2 = NA_real_,
        overall_efficiency = NA_real_,
        rsq = NA_real_,
        status = "error",
        error = pipeline$error,
        stringsAsFactors = FALSE
      ),
      output_id = output_id
    ))
  }

  write_quality_plot(file.path(sample_dir, "quality_plot.png"), pipeline$tide, pipeline$quality)
  write_decomposition_plot(file.path(sample_dir, "decomposition_plot.png"), pipeline$decomposition)
  if (!is.null(pipeline$insertion)) {
    write_insertion_plot(file.path(sample_dir, "insertion_plot.png"), pipeline$insertion, pipeline$tide$B)
  }
  write_quality_tables(sample_dir, pipeline$quality)
  write_decomposition_table(sample_dir, pipeline$decomposition)
  write_insertion_table(sample_dir, pipeline$insertion)
  write_parameter_manifest(sample_dir, list(
    control_path = pipeline$control_path,
    sample_path = pipeline$sample_path,
    guide = pipeline$guide,
    seqstart = pipeline$seqstart,
    seqend = pipeline$seqend,
    maxshift = pipeline$maxshift,
    rg1 = pipeline$rg1,
    rg2 = pipeline$rg2,
    p_threshold = pipeline$p_threshold
  ))

  efficiency <- pipeline$decomposition$efficiency
  rsq <- pipeline$decomposition$Rsq

  list(
    summary = data.frame(
      output_id = output_id,
      control_path = pipeline$control_path,
      sample_path = pipeline$sample_path,
      guide = pipeline$guide,
      seqstart = pipeline$seqstart,
      seqend = pipeline$seqend,
      maxshift = pipeline$maxshift,
      p_threshold = pipeline$p_threshold,
      rg1 = pipeline$rg1,
      rg2 = pipeline$rg2,
      overall_efficiency = efficiency,
      rsq = rsq,
      status = "ok",
      error = "",
      stringsAsFactors = FALSE
    )
  )
}

results <- lapply(seq_len(nrow(metadata)), function(idx) {
  cat(sprintf("Processing row %d of %d...\n", idx, nrow(metadata)))
  process_row(metadata[idx, , drop = FALSE], idx)
})

summary_table <- do.call(rbind, lapply(results, `[[`, "summary"))
write.csv(summary_table, file.path(output_root, "batch_summary.csv"), row.names = FALSE)

efficiency_table <- data.frame(
  output_id = summary_table$output_id,
  total_efficiency = summary_table$overall_efficiency,
  stringsAsFactors = FALSE
)
write.csv(efficiency_table, file.path(output_root, "total_efficiency.csv"), row.names = FALSE)

cat("Batch processing complete. Summary written to:", file.path(output_root, "batch_summary.csv"), "\n")
