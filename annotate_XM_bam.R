#!/usr/bin/env Rscript

# Add Bismark-style XM:Z: / XG:Z: for WHAM read-level DNA methylation analysis
# Uses epialleleR::callMethylation() + reference (-g).
# Rscript annotate_XM_bam.R -i align.bam -o align.xm.bam -g genome.fa [-t 4] [-F]

# This helper script is optional and not part of the core WHAM workflow

usage <- function() {
	cat(
		"Usage: Rscript annotate_bsmap_bam.R -i IN.bam -o OUT.bam -g GENOME.fa [-t THREADS] [-F]\n",
		"\n",
		"  -i   Input BAM lacking XM tags\n",
		"  -o   Output BAM with Bismark-style XM/XG for WHAM\n",
		"  -g   Reference FASTA\n",
		"  -t   Threads (default: 4)\n",
		"  -F   Force callMethylation even if XM/XG already look WHAM-ready\n",
		"  -h   Help\n",
		sep = ""
	)
}

parse_args <- function(args) {
	opts <- list(
		input = NULL,
		output = NULL,
		genome = NULL,
		threads = 4L,
		force = FALSE
	)
	i <- 1L
	while (i <= length(args)) {
		a <- args[[i]]
		if (a %in% c("-h", "--help")) {
			usage()
			quit(status = 0)
		}
		if (a %in% c("-F", "--force")) {
			opts$force <- TRUE
			i <- i + 1L
			next
		}
		if (a == "-i" && i < length(args)) {
			opts$input <- args[[i + 1L]]
			i <- i + 2L
			next
		}
		if (a == "-o" && i < length(args)) {
			opts$output <- args[[i + 1L]]
			i <- i + 2L
			next
		}
		if (a == "-g" && i < length(args)) {
			opts$genome <- args[[i + 1L]]
			i <- i + 2L
			next
		}
		if (a == "-t" && i < length(args)) {
			opts$threads <- as.integer(args[[i + 1L]])
			i <- i + 2L
			next
		}
		stop("Unknown or incomplete argument: ", a, "\n", call. = FALSE)
	}
	if (is.null(opts$input) || is.null(opts$output)) {
		usage()
		stop("Missing required -i or -o", call. = FALSE)
	}
	if (!file.exists(opts$input)) {
		stop("Input BAM not found: ", opts$input, call. = FALSE)
	}}
	opts
}

tag_values <- function(tag_list) {
	if (length(tag_list) == 0L) {
		return(character(0))
	}
	vapply(tag_list, function(x) {
		if (is.null(x) || length(x) == 0L) {
			return(NA_character_)
		}
		as.character(x[[1L]])
	}, character(1))
}

sample_bam_tags <- function(bam_path, tags, max_records = 5000L) {
	if (!requireNamespace("Rsamtools", quietly = TRUE)) {
		return(NULL)
	}
	scans <- Rsamtools::scanBam(
		bam_path,
		param = Rsamtools::ScanBamParam(
			what = character(0),
			tag = tags
		),
		maxRecords = max_records
	)
	scans[[1L]]$tag
}

wham_ready_tags <- function(xm, xg) {
	xm <- xm[!is.na(xm) & nzchar(xm)]
	xg <- xg[!is.na(xg) & nzchar(xg)]
	any(grepl("[zZ]", xm, perl = TRUE)) && any(xg %in% c("CT", "GA"))
}

describe_tags <- function(tags) {
	if (is.null(tags)) {
		return(invisible(NULL))
	}
	xm <- tag_values(tags$XM)
	xg <- tag_values(tags$XG)
	if (wham_ready_tags(xm, xg)) {
		message("XM (CpG z/Z) and XG (CT/GA) present, WHAM-ready.")
	} else {
		message("Will run callMethylation.")
	}
	invisible(NULL)
}

copy_bam <- function(in_bam, out_bam) {
	if (!nzchar(Sys.which("samtools"))) {
		stop("samtools not on PATH; needed to copy BAM", call. = FALSE)
	}
	in_norm <- normalizePath(in_bam, mustWork = TRUE)
	out_norm <- normalizePath(out_bam, mustWork = FALSE)
	if (in_norm == out_norm) {
		message("Input and output are the same file; nothing to do.")
		return(invisible(NULL))
	}
	status <- system2(
		"samtools",
		c("view", "-b", "-h", "-o", out_bam, in_bam),
		stdout = FALSE,
		stderr = TRUE
	)
	if (!identical(status, 0L) && !identical(status, 0)) {
		stop("samtools view failed copying BAM", call. = FALSE)
	}
	invisible(NULL)
}

main <- function() {
	opts <- parse_args(commandArgs(trailingOnly = TRUE))
	message("Input:  ", opts$input)
	message("Output: ", opts$output)
	message("Threads: ", opts$threads)

	tags <- sample_bam_tags(opts$input, c("XM", "XG"))
	describe_tags(tags)

	already <- !is.null(tags) && wham_ready_tags(
		tag_values(tags$XM),
		tag_values(tags$XG)
	)

	if (already && !opts$force) {
		message("Skipping callMethylation; copying to -o ")
		copy_bam(opts$input, opts$output)
		message("Done. Index with: samtools index ", shQuote(opts$output))
		return(invisible(NULL))
	}

	if (is.null(opts$genome) || !nzchar(opts$genome) || !file.exists(opts$genome)) {
		stop(
			"-g GENOME.fa is required for callMethylation ",
			"(bisulfite mapping reference, same as alignment).",
			call. = FALSE
		)
	}
	message("Genome: ", opts$genome)

	ensure_call_methylation()

	stats <- epialleleR::callMethylation(
		input.bam.file = opts$input,
		output.bam.file = opts$output,
		genome = opts$genome,
		nthreads = opts$threads,
		verbose = TRUE
	)

	message("Reads processed: ", stats$nrecs)
	message("Reads with methylation calls: ", stats$ncalled)
	message("Done. Index with: samtools index ", shQuote(opts$output))
}

main()
