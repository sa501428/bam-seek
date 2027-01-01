#!/usr/bin/env Rscript

# Count variant evidence in indexed BAMs using samtools and base R.
# Batch jobs often run in the C locale, where R cannot write non-ASCII text.
if (.Platform$OS.type == "unix" && !l10n_info()[["UTF-8"]]) {
  for (locale in c("C.UTF-8", "en_US.UTF-8", "UTF-8")) {
    if (nzchar(suppressWarnings(Sys.setlocale("LC_CTYPE", locale)))) break
  }
}

metadata_fields <- c("gene", "transcript", "coding_change", "protein_change", "variant_type")
maximum_shift <- 1000
table_fields <- c(
  "bam", "bam_role", "variant_origin", "contig", "position", "ref", "alt", metadata_fields,
  "ref_reads", "alt_reads", "other_reads", "total_read_depth", "informative_read_depth", "read_vaf",
  "ref_forward_reads", "ref_reverse_reads", "alt_forward_reads", "alt_reverse_reads",
  "ref_molecules", "alt_molecules", "other_molecules", "total_molecule_depth",
  "informative_molecule_depth", "molecule_vaf", "overlapping_alignments", "filtered_alignments",
  "uncallable_alignments", "alt_reads_outside_vaf", "low_base_quality_alignments", "molecule_tag", "reads_missing_molecule_tag"
)

parse_variant <- function(line, allow_annotation = TRUE) {
  if (!nzchar(line)) stop("expected a genomic coordinate and explicit REF and ALT alleles")
  words <- strsplit(line, "[[:space:]]+")[[1L]]
  columns <- if (grepl("\t", line, fixed = TRUE)) trimws(strsplit(line, "\t", fixed = TRUE)[[1L]]) else words
  if (startsWith(toupper(columns[1L]), "IGV ")) {
    columns <- c("IGV", trimws(substring(columns[1L], 5L)), columns[-1L])
  }
  igv <- toupper(columns[1L]) == "IGV"
  report <- if (igv) columns[-1L] else columns

  variant <- function(contig, position, ref, alt, gene = "", transcript = "", coding_change = "",
                      protein_change = "", variant_type = "") {
    position <- gsub(",", "", position, fixed = TRUE)
    if (!grepl("^[0-9]+$", position) || as.numeric(position) <= 0 || as.numeric(position) >= 2^63 - 20000) {
      stop("expected a positive one-based position")
    }
    ref <- toupper(ref)
    alt <- toupper(alt)
    if (ref == alt || any(!grepl("^[ACGTN]{1,10000}$", c(ref, alt), perl = TRUE))) {
      stop("REF and ALT must be different A/C/G/T/N alleles")
    }
    list(contig = contig, position = as.numeric(position), ref = ref, alt = alt, gene = gene,
         transcript = transcript, coding_change = coding_change, protein_change = protein_change,
         variant_type = variant_type)
  }

  if (allow_annotation) {
    coding <- which(seq_along(report) >= 4L & startsWith(tolower(report), "c."))[1L]
    if (igv || (!is.na(coding) && grepl("^[0-9,]+$", report[2L]))) {
      if (is.na(coding) || coding < 5L) stop("expected IGV report columns with c. notation, REF, and ALT")
      types <- report[seq.int(4L, coding - 1L)]
      transcript <- ""
      if (grepl("^(ENST|ENSMUST|[NX][MR]_|LRG_)", types[1L], ignore.case = TRUE)) {
        transcript <- types[1L]
        types <- types[-1L]
      }
      alleles <- report[seq_along(report) > coding]
      protein <- ""
      if (length(alleles) && (!nzchar(alleles[1L]) || startsWith(tolower(alleles[1L]), "p."))) {
        protein <- alleles[1L]
        alleles <- alleles[-1L]
      }
      if (!length(types) || length(alleles) < 2L) stop("expected variant type, REF, and ALT in report row")
      return(variant(report[1L], report[2L], alleles[1L], alleles[2L], report[3L], transcript,
                     report[coding], protein, paste(types, collapse = " ")))
    }

    if (length(words) > 1L) {
      index <- 2L
      transcript <- ""
      if (grepl(":c.", words[index], fixed = TRUE)) {
        transcript <- sub(":c\\..*$", "", words[index])
        coding_change <- sub("^.*?:c\\.", "c.", words[index], perl = TRUE)
      } else {
        if (length(words) > 2L && startsWith(words[3L], "c.")) {
          transcript <- words[index]
          index <- index + 1L
        }
        coding_change <- words[index]
      }
      if (startsWith(coding_change, "c.")) {
        remaining <- words[seq_along(words) > index]
        protein <- ""
        if (length(remaining) && startsWith(remaining[1L], "p.")) {
          protein <- remaining[1L]
          remaining <- remaining[-1L]
        }
        result <- parse_variant(paste(remaining, collapse = " "), FALSE)
        result$gene <- words[1L]
        result$transcript <- transcript
        result$coding_change <- coding_change
        result$protein_change <- protein
        return(result)
      }
    }
  }

  pattern <- "^([^[:space:]:]+):(?:g\\.)?([0-9,]+)\\s*([A-Za-z]+)\\s*>\\s*([A-Za-z]+)$"
  match <- regmatches(line, regexec(pattern, line, perl = TRUE))[[1L]]
  if (length(match)) return(do.call(variant, as.list(match[-1L])))
  if (length(words) == 4L) return(do.call(variant, as.list(words)))
  if (length(words) >= 5L) return(do.call(variant, as.list(words[c(1L, 2L, 4L, 5L)])))
  stop("expected a genomic coordinate and explicit REF and ALT alleles")
}

contig_key <- function(contig) sub("^m$", "mt", sub("^chr", "", tolower(contig)))

# The same variant without the bases REF and ALT share at the end, then the start, keeping one of each.
trimmed <- function(query) {
  ref <- strsplit(query$ref, "", fixed = TRUE)[[1L]]
  alt <- strsplit(query$alt, "", fixed = TRUE)[[1L]]
  shared_run <- function(a, b) {
    size <- min(length(a), length(b)) - 1L
    differs <- which(head(a, size) != head(b, size))
    if (length(differs)) differs[1L] - 1L else size
  }
  tail_size <- shared_run(rev(ref), rev(alt))
  ref <- head(ref, length(ref) - tail_size)
  alt <- head(alt, length(alt) - tail_size)
  head_size <- shared_run(ref, alt)
  query$position <- query$position + head_size
  query$ref <- paste(ref[seq_along(ref) > head_size], collapse = "")
  query$alt <- paste(alt[seq_along(alt) > head_size], collapse = "")
  query
}

# Whether two trimmed alleles are one indel written at two positions of a repeat. That
# needs the reference between them to repeat the inserted or deleted sequence. The REF
# alleles give some of it: a base that breaks the repeat rules it out (returns "no"), a
# fully known stretch proves it ("proven"), otherwise "possible".
same_indel <- function(left, right) {
  if (right$position < left$position) {
    swap <- left
    left <- right
    right <- swap
  }
  shift <- right$position - left$position
  insertion <- nchar(left$alt) > nchar(left$ref)
  inserted_or_deleted <- function(item) {
    shorter <- if (insertion) item$ref else item$alt
    longer <- if (insertion) item$alt else item$ref
    if (nchar(shorter) != 1L || nchar(longer) < 2L || !startsWith(longer, shorter)) return(NULL)
    strsplit(longer, "", fixed = TRUE)[[1L]][-1L]
  }
  unit <- inserted_or_deleted(left)
  other_unit <- inserted_or_deleted(right)
  size <- length(unit)
  if (is.null(unit) || length(other_unit) != size || shift < 1 || shift > maximum_shift) return("no")
  repeated <- function(offsets) unit[offsets %% size + 1L]
  if (any(other_unit != repeated(shift + seq_len(size) - 1L))) return("no")
  bases <- rep.int(NA_character_, shift + if (insertion) 0L else size)
  # Offsets count from the first base after the left anchor.
  left_ref <- strsplit(left$ref, "", fixed = TRUE)[[1L]]
  right_ref <- strsplit(right$ref, "", fixed = TRUE)[[1L]]
  offsets <- c(seq_along(left_ref) - 2L, shift + seq_along(right_ref) - 2L)
  known <- c(left_ref, right_ref)
  inside <- offsets >= 0 & offsets < length(bases)
  if (any(known[inside] != repeated(offsets[inside]))) return("no")
  bases[offsets[inside] + 1L] <- known[inside]
  if (anyNA(bases)) "possible" else "proven"
}

sequence_match <- function(a, b) {
  if (contig_key(a$contig) != contig_key(b$contig)) return("no")
  if (a$position == b$position && a$ref == b$ref && a$alt == b$alt) return("proven")
  if (nchar(a$ref) == nchar(a$alt) || nchar(b$ref) == nchar(b$alt)) return("no")
  same_indel(a, b)
}

matching_annotation <- function(a, b) {
  names <- function(item) toupper(c(item$gene, item$coding_change, sub("[.].*$", "", item$transcript)))
  all(nzchar(names(a))) && all(names(a) == names(b))
}

classify_variants <- function(variants) {
  # Prefer the leftmost trimmed allele, then the least padded spelling.
  alleles <- lapply(variants, trimmed)
  field <- function(name) vapply(variants, `[[`, character(1L), name)
  first <- order(vapply(alleles, `[[`, numeric(1L), "position"), nchar(field("ref")),
                 vapply(variants, `[[`, numeric(1L), "position"), field("contig"), field("ref"), field("alt"),
                 method = "radix")
  queries <- variants[first]
  alleles <- alleles[first]

  # Retain every spelling. A middle one may prove two shifts even when
  # the endpoints alone cannot establish that the repeat is continuous.
  group <- seq_along(queries)
  for (i in seq_len(length(queries) - 1L)) {
    for (j in seq.int(i + 1L, length(queries))) {
      if (alleles[[j]]$position - alleles[[i]]$position > maximum_shift) break
      if (group[i] != group[j] && sequence_match(alleles[[i]], alleles[[j]]) == "proven") {
        group[group == max(group[i], group[j])] <- min(group[i], group[j])
      }
    }
  }

  merge_metadata <- function(target, source) {
    for (name in metadata_fields) {
      if (!nzchar(target[[name]])) target[[name]] <- source[[name]]
    }
    target
  }
  # The annotation known for each group, held by its leftmost spelling.
  known <- queries
  for (i in which(group != seq_along(group))) {
    known[[group[i]]] <- merge_metadata(known[[group[i]]], known[[i]])
  }

  # Only compare representatives across gaps in the known sequence.
  representatives <- integer()
  for (i in which(group == seq_along(group))) {
    matched <- FALSE
    for (j in representatives) {
      if (alleles[[i]]$position - alleles[[j]]$position <= maximum_shift &&
          matching_annotation(known[[j]], known[[i]]) &&
          sequence_match(alleles[[j]], alleles[[i]]) == "possible") {
        known[[j]] <- merge_metadata(known[[j]], known[[i]])
        group[group == i] <- j
        matched <- TRUE
        break
      }
    }
    if (!matched) representatives <- c(representatives, i)
  }

  # Show each group as the current list wrote it, so that a historical
  # spelling never replaces a current position or label.
  origins <- vapply(queries, `[[`, character(1L), "origin")
  members <- split(seq_along(queries), factor(group, levels = representatives))
  shown <- lapply(members, function(rows) {
    rows <- rows[order(origins[rows] != "current", rows)]
    target <- Reduce(merge_metadata, queries[rows])
    if (length(unique(origins[rows])) > 1L) target$origin <- "both"
    target
  })
  unname(shown[order(vapply(members, function(rows) min(first[rows]), numeric(1L)))])
}

load_variants <- function(current, historical) {
  variants <- list()
  skipped <- character()
  for (origin in c("current", "historical")) {
    path <- if (origin == "current") current else historical
    if (is.null(path)) next
    lines <- readLines(path, warn = FALSE, encoding = "UTF-8")
    for (number in seq_along(lines)) {
      if (!validUTF8(lines[number])) {
        # Text functions fail on such a line, so match its bytes. It spoils no other line.
        if (!grepl("^[[:space:]]*#|NOCALL", lines[number], ignore.case = TRUE, useBytes = TRUE)) {
          skipped <- c(skipped, sprintf("%s:%d: the line is not valid UTF-8 text", path, number))
        }
        next
      }
      line <- trimws(lines[number])
      upper <- toupper(line)
      if (!nzchar(line) || startsWith(line, "#") || grepl("NOCALL", upper, fixed = TRUE) ||
          upper %in% c("IGV", "ADD")) next
      query <- tryCatch(parse_variant(line), error = conditionMessage)
      if (is.character(query)) {
        skipped <- c(skipped, sprintf("%s:%d: %s", path, number, query))
        next
      }
      query$origin <- origin
      variants[[length(variants) + 1L]] <- query
    }
  }
  if (!length(variants)) stop(paste(c("no usable variants found in the input lists", skipped), collapse = "\n"))
  list(variants = classify_variants(variants), skipped = skipped)
}

# Condition for a variant that cannot be evaluated in one BAM; the rest of the report continues.
unusable_variant <- function(message) {
  stop(structure(class = c("unusable_variant", "error", "condition"), list(message = message, call = NULL)))
}

samtools_view <- function(samtools, workdir, bam, region = NULL) {
  diagnostics <- tempfile()
  on.exit(unlink(diagnostics, expand = FALSE))
  if (!is.null(workdir)) {
    previous <- setwd(workdir)
    on.exit(setwd(previous), add = TRUE)
  }
  args <- c("view", if (is.null(region)) "-H", "--", bam, region)
  output <- suppressWarnings(system2(samtools, shQuote(args), stdout = TRUE, stderr = diagnostics))
  status <- attr(output, "status")
  if (!is.null(status) && status != 0L) {
    details <- paste(readLines(diagnostics, warn = FALSE), collapse = "\n")
    stop(if (nzchar(details)) details else paste("samtools view exited with status", status))
  }
  # Tags and header comments may hold bytes that are not UTF-8 (Latin-1, say); show those
  # bytes as <xx> so every string R handles is valid. Alignment fields themselves are ASCII.
  iconv(output, "UTF-8", "UTF-8", sub = "byte")
}

# Calls action(view), where view(region) returns the lines of samtools view for this BAM.
with_samtools <- function(samtools, bam, action) {
  workdir <- NULL
  if (startsWith(bam, "https://")) {
    # samtools saves a remote index in its working directory and reuses it by file
    # name, so BAMs that share a name must not share a directory.
    workdir <- tempfile("bam-seek-")
    if (!dir.create(workdir)) stop("cannot create a temporary directory for the BAM index")
    on.exit(unlink(workdir, recursive = TRUE, expand = FALSE))
  }
  action(function(region = NULL) samtools_view(samtools, workdir, bam, region))
}

read_contigs <- function(view, bam) {
  if (grepl("://", bam, fixed = TRUE) && !startsWith(bam, "https://")) stop("BAM URLs must use HTTPS")
  header <- view()
  fields <- strsplit(header[startsWith(header, "@SQ\t")], "\t", fixed = TRUE)
  lengths <- vapply(fields, function(field) as.numeric(substring(field[startsWith(field, "LN:")], 4L)), numeric(1L))
  names(lengths) <- vapply(fields, function(field) substring(field[startsWith(field, "SN:")], 4L), character(1L))
  lengths
}

resolve_contig <- function(name, contigs, required = TRUE) {
  if (name %in% contigs) return(name)
  aliases <- contigs[contig_key(contigs) == contig_key(name)]
  if (length(aliases) != 1L) {
    if (required) unusable_variant(paste("contig is not present or is ambiguous in the alignment header:", name))
    return(NULL)
  }
  aliases
}

parse_alignment <- function(line) {
  fields <- strsplit(line, "\t", fixed = TRUE)[[1L]]
  start <- as.numeric(fields[4L]) - 1
  sequence <- if (fields[10L] == "*") character() else strsplit(toupper(fields[10L]), "", fixed = TRUE)[[1L]]
  quality <- if (fields[11L] == "*") rep.int(0L, length(sequence)) else utf8ToInt(fields[11L]) - 33L
  cigar <- regmatches(fields[6L], gregexpr("[0-9]+[MIDNSHP=X]", fields[6L]))[[1L]]
  ops <- substring(cigar, nchar(cigar))
  sizes <- as.integer(sub("[A-Z=]$", "", cigar))
  ref_sizes <- sizes * (ops %in% c("M", "=", "X", "D", "N"))
  read_sizes <- sizes * (ops %in% c("M", "=", "X", "I", "S"))
  ref_pos <- start + cumsum(ref_sizes) - ref_sizes
  read_pos <- cumsum(read_sizes) - read_sizes + 1L
  aligned <- which(ops %in% c("M", "=", "X"))
  offsets <- lapply(aligned, function(i) seq_len(max(0L, min(sizes[i], length(sequence) - read_pos[i] + 1L))) - 1L)
  positions <- unlist(Map(`+`, ref_pos[aligned], offsets), use.names = FALSE)
  indices <- unlist(Map(`+`, read_pos[aligned], offsets), use.names = FALSE)
  insertion_events <- which(ops == "I" & sizes > 0L)
  insertions <- insertion_events[read_pos[insertion_events] <= length(sequence) & ref_pos[insertion_events] > start]
  inserted <- lapply(insertions, function(i) {
    span <- seq.int(read_pos[i], min(length(sequence), read_pos[i] + sizes[i] - 1L))
    list(sequence = sequence[span], quality = quality[span])
  })
  deletion <- which(ops %in% c("D", "N"))
  indels <- which(ops %in% c("D", "N") | (ops == "I" & ref_pos > start))
  first <- which(ops != "H")[1L]
  mate <- as.numeric(fields[8L]) - 1
  tags <- fields[seq_along(fields) > 11L]
  list(name = fields[1L], flag = as.integer(fields[2L]), contig = fields[3L], start = start,
       end = start + max(1, sum(ref_sizes)), mapq = as.integer(fields[5L]),
       mate_start = if (fields[7L] %in% c("=", fields[3L]) && mate >= 0) mate else start,
       template_length = abs(as.numeric(fields[9L])), sequence = sequence, quality = quality,
       block_start = ref_pos[aligned], block_index = read_pos[aligned] - 1L,
       positions = positions, indices = indices, insertion_anchors = ref_pos[insertions] - 1,
       inserted = inserted, insertion_positions = ref_pos[insertion_events], insertion_sizes = sizes[insertion_events],
       delete_start = ref_pos[deletion], delete_end = ref_pos[deletion] + sizes[deletion],
       delete_op = ops[deletion], indel_op = ops[indels], indel_start = ref_pos[indels],
       indel_size = sizes[indels], indel_index = read_pos[indels] - 1L,
       leading_clip = if (!is.na(first) && ops[first] == "S") sizes[first] else 0,
       line = line, ops = ops, sizes = sizes, spliced = any(ops == "N"),
       tags = setNames(substring(tags, 6L), substring(tags, 1L, 2L)))
}

segment <- function(read, start, size) {
  indices <- read$indices[match(start + seq_len(size) - 1L, read$positions)]
  if (length(indices) != size || anyNA(indices)) return(list(sequence = "", quality = NA_real_))
  list(sequence = paste(read$sequence[indices], collapse = ""), quality = min(read$quality[indices]))
}

call <- function(allele, quality = 0) list(allele = allele, quality = quality)

# The read placed as if the introns beside the variant did not exist, so that the bases near it
# are those of the transcript. An intron over the variant stays: such a read does not show it.
without_introns <- function(read, query) {
  if (!read$spliced) return(read)
  fields <- strsplit(read$line, "\t", fixed = TRUE)[[1L]]
  start <- query$position - 1
  end <- start + nchar(query$ref) + startsWith(query$alt, query$ref)
  cigar <- regmatches(fields[6L], gregexpr("[0-9]+[MIDNSHP=X]", fields[6L]))[[1L]]
  ops <- substring(cigar, nchar(cigar))
  sizes <- as.numeric(sub("[A-Z=]$", "", cigar))
  after <- read$start + cumsum(sizes * (ops %in% c("M", "=", "X", "D", "N")))
  before <- ops == "N" & after <= start
  beyond <- ops == "N" & after - sizes >= end
  fields[4L] <- sprintf("%.0f", read$start + sum(sizes[before]) + 1)
  fields[6L] <- paste(cigar[!before & !beyond], collapse = "")
  parse_alignment(paste(fields, collapse = "\t"))
}

anchored <- function(query) startsWith(query$ref, query$alt) || startsWith(query$alt, query$ref)

# Whether bases may be the expected ones: they differ only where the quality is below the
# cutoff, and at least half of them pass it.
agrees <- function(actual, quality, expected, min_baseq) {
  if (length(actual) != length(expected)) return(FALSE)
  usable <- quality >= min_baseq
  sum(usable) * 2 >= length(expected) && all(actual[usable] == expected[usable])
}

# The quality on which a read's allele of a delins or a substitution of several bases is
# judged: the lowest of the bases beside it and of the bases that tell REF from ALT. Of more
# than three such bases only half must be good, or few reads would be left where qualities are
# low. REF and ALT are judged on the same number of bases: see call_cigar. Bases beyond the ends
# of the read do not count. junction is the zero-based index in the read of the base before the
# allele, and size the length of the allele.
complex_quality <- function(read, query, junction, size) {
  own <- seq_len(min(nchar(query$ref), nchar(query$alt)))
  if (nchar(query$ref) == nchar(query$alt)) {
    own <- own[strsplit(query$ref, "", fixed = TRUE)[[1L]] != strsplit(query$alt, "", fixed = TRUE)[[1L]]]
  }
  quality_at <- function(indices) read$quality[indices[indices >= 1 & indices <= length(read$sequence)]]
  own <- sort(quality_at(junction + 1 + own), decreasing = TRUE)
  beside <- quality_at(junction + 1 + c(0, size + 1))
  if (length(own)) beside <- c(beside, own[max(min(3L, length(own)), (length(own) + 1L) %/% 2L)])
  if (length(beside)) min(beside) else 0
}

# Compare the read between aligned flanks with REF and ALT. When the aligner
# shifts a gap, try the aligned positions beside gaps as alternative flanks.
# Each flank can move independently of the other. The bases between such flanks
# and the variant may include one mismatch, such as a nearby SNP; the variant's
# own bases may not. observed, an environment, receives the read's own bases in place of an
# ALT that changes the length by as much as the read does.
call_complex <- function(read, query, haplotypes, observed = NULL) {
  if (!length(read$indices)) return(call(""))
  window <- haplotypes$start
  start <- query$position - 1
  end <- start + nchar(query$ref)
  context <- function(from, to) haplotypes$reference[from - window + seq_len(to - from)]
  bases <- list(alt = strsplit(query$alt, "", fixed = TRUE)[[1L]], ref = strsplit(query$ref, "", fixed = TRUE)[[1L]])

  compare <- function(left, first, right, last, allow_reference, need_other) {
    if (is.na(first) || is.na(last) || last <= first) return(call(""))
    observed_change <- (last - first) - (right - left)
    alleles <- c(if (observed_change == haplotypes$change) "alt", if (observed_change == 0 && allow_reference) "ref")
    between <- read$sequence[first + seq_len(last - first - 1)]
    for (allele in alleles) {
      before <- start - left - 1
      own <- before + seq_along(bases[[allele]])
      if (sum(between[-own] != c(context(left + 1, start), context(end, right))) > 1L) next
      if (allele == "alt") {
        actual <- read_bases(read, first + own, haplotypes$min_baseq)
        if (!is.null(observed) && is.null(observed$bases)) observed$bases <- actual
        # ALT may not as well be another allele that as many reads carry.
        if (any(vapply(haplotypes$rivals, function(rival) agree(rival$own, actual$known), logical(1L)))) next
      }
      # A low-quality base that differs does not rule out either allele: complex_quality tells
      # whether enough others are good.
      if (agrees(between[own], read$quality[first + own], bases[[allele]], haplotypes$min_baseq)) {
        return(call(allele, complex_quality(read, query, first + before - 1, length(own))))
      }
    }
    if (need_other) call("other", min(read$quality[seq.int(first, last)])) else call("")
  }

  left <- start - 1
  right <- end
  flanks <- read$indices[match(c(left, right), read$positions)]
  called <- compare(left, flanks[1L], right, flanks[2L], TRUE, TRUE)
  if (called$allele == "alt") return(called)

  # Each gap by the aligned positions on either side of it, and its net length.
  deleted <- read$delete_op == "D"
  gap_left <- c(read$insertion_positions, read$delete_start[deleted]) - 1
  gap_right <- c(read$insertion_positions, read$delete_end[deleted])
  net <- c(read$insertion_sizes, (read$delete_start - read$delete_end)[deleted])
  distance <- pmax(left - gap_right, gap_left - right)
  shifted <- net == haplotypes$change & distance >= 0 & distance < 10
  reference_left <- min(left, gap_left[shifted])
  reference_right <- max(right, gap_right[shifted])
  # A nearby gap of the variant's net length must be included before accepting REF.
  if (called$allele == "ref" && (reference_left < left || reference_right > right)) called$allele <- "other"

  left_positions <- sort(unique(c(left, gap_left[gap_left >= window - 1 & gap_left < left])), decreasing = TRUE)
  right_positions <- sort(unique(c(right, gap_right[gap_right > right & gap_right <= window + length(haplotypes$reference)])))
  if (length(left_positions) == 1L && length(right_positions) == 1L) return(called)
  left_indices <- read$indices[match(left_positions, read$positions)]
  right_indices <- read$indices[match(right_positions, read$positions)]
  aligned_right <- which(!is.na(right_indices))
  for (i in which(!is.na(left_indices))) {
    for (j in aligned_right) {
      first_pos <- left_positions[i]
      last_pos <- right_positions[j]
      if (first_pos == left && last_pos == right) next
      allow_reference <- first_pos <= reference_left && last_pos >= reference_right
      widened <- compare(first_pos, left_indices[i], last_pos, right_indices[j],
                         allow_reference && called$allele != "ref", !nzchar(called$allele))
      if (widened$allele == "alt") return(widened)
      if (nzchar(widened$allele)) called <- widened
    }
  }
  called
}

# REF and ALT of an indel are judged on the qualities of the same number of bases, or
# low-quality reads would be lost from one allele more often than from the other and VAF
# would shift with the length of the indel: the last shared base, and the base that follows
# it in the read (the first inserted base, the base after the deletion, or the next
# reference base).
call_cigar <- function(read, query) {
  start <- query$position - 1
  ref <- query$ref
  alt <- query$alt
  ref_size <- nchar(ref)
  alt_size <- nchar(alt)
  anchor <- start + ref_size - 1
  first_base <- match(start, read$positions)
  deleted_at <- function(pos) any(read$delete_start <= pos & pos < read$delete_end)
  if (is.na(first_base) && !deleted_at(start)) return(call(""))
  first_quality <- if (is.na(first_base)) 0 else read$quality[read$indices[first_base]]
  bases <- segment(read, start, ref_size)
  inside <- which(read$insertion_anchors >= start & read$insertion_anchors <= anchor)
  inserted_quality <- if (length(inside)) min(vapply(read$inserted[inside], function(item) item$quality[1L], numeric(1L))) else Inf
  quality_at <- function(positions) {
    min(read$quality[read$indices[match(positions, read$positions, nomatch = 0L)]])
  }

  if (ref_size == alt_size) {
    # An insertion beside the base is another variant: the read still shows this one.
    if (!nzchar(bases$sequence)) return(call("other", first_quality))
    allele <- if (bases$sequence == alt) "alt" else if (bases$sequence == ref) "ref" else "other"
    return(call(allele, bases$quality))
  }

  if (alt_size > ref_size) {
    index <- match(anchor, read$insertion_anchors)
    insertion <- if (!is.na(index)) read$inserted[[index]]
    expected <- strsplit(substring(alt, ref_size + 1L), "", fixed = TRUE)[[1L]]
    # An insertion beside a deletion replaces bases: a delins, not this insertion.
    if (bases$sequence == ref && !deleted_at(anchor + 1)) {
      if (identical(insertion$sequence, expected)) return(call("alt", min(quality_at(anchor), insertion$quality[1L])))
      if (is.null(insertion)) {
        # REF support requires aligned bases on both sides of the junction.
        if (!(anchor + 1) %in% read$positions) return(call(""))
        return(call("ref", quality_at(c(anchor, anchor + 1))))
      }
    }
    quality <- if (bases$sequence == ref) bases$quality else first_quality
    if (!is.null(insertion)) {
      quality <- min(quality, insertion$quality[1L])
      if (length(insertion$sequence) == length(expected) && any(insertion$sequence != expected)) {
        # Low-quality bases alone cannot tell this insertion from ALT.
        quality <- min(quality, max(insertion$quality[insertion$sequence != expected]))
      }
    }
    return(call("other", quality))
  }

  prefix <- segment(read, start, alt_size)
  last_shared <- start + alt_size - 1
  deletion <- any(read$delete_start == last_shared + 1 & read$delete_end == anchor + 1 & read$delete_op == "D")
  if (prefix$sequence == alt && deletion && !is.finite(inserted_quality)) {
    return(call("alt", quality_at(c(last_shared, anchor + 1))))
  }
  if (bases$sequence == ref && !is.finite(inserted_quality)) {
    return(call("ref", quality_at(c(last_shared, last_shared + 1))))
  }
  quality <- if (bases$sequence == ref) bases$quality else if (prefix$sequence == alt) prefix$quality else first_quality
  call("other", min(quality, inserted_quality))
}

# Whether the read's insertion may as well be another one that at least as many reads carry,
# since they differ only where the read is low-quality.
may_be_rival <- function(read, haplotypes) {
  change <- haplotypes$change
  rivals <- Filter(function(rival) rival$as_common && rival$net == change, haplotypes$rivals)
  if (change < 0 || !length(rivals)) return(FALSE)
  for (event in indel_events(read, haplotypes)) {
    indices <- event$start + seq_along(event$known)
    if (event$net != change || !agree(event$known, haplotypes$alternate[indices])) next
    own <- with_event(haplotypes$reference, event$start, event$net, event$known)
    if (any(vapply(rivals, function(rival) agree(own, rival$bases), logical(1L)))) return(TRUE)
  }
  FALSE
}

# The ALT call of a read whose insertion differs from ALT only in low-quality bases, or
# NULL. It may not as well be another insertion that as many reads carry.
low_quality_alternate <- function(read, query, haplotypes) {
  change <- haplotypes$change
  start <- query$position - 1
  anchor <- start + nchar(query$ref) - 1
  index <- match(anchor, read$insertion_anchors)
  if (change < 0 || is.na(index) || any(read$delete_start <= anchor + 1 & anchor + 1 < read$delete_end) ||
      segment(read, start, nchar(query$ref))$sequence != query$ref) return(NULL)
  insertion <- read$inserted[[index]]
  expected <- haplotypes$alternate[haplotypes$anchor + 1L + seq_len(change)]
  if (!agrees(insertion$sequence, insertion$quality, expected, haplotypes$min_baseq) ||
      may_be_rival(read, haplotypes)) return(NULL)
  call("alt", min(read$quality[read$indices[match(anchor, read$positions)]], insertion$quality[1L]))
}

shifted_indel_call <- function(read, query, haplotypes) {
  # A repeat lets the same indel be written at several positions. Compare the read's
  # bases from its own placement to the submitted one with the ALT haplotype.
  start <- query$position - 1
  change <- haplotypes$change
  shared <- min(nchar(query$ref), nchar(query$alt))
  expected <- start + shared
  op <- if (change > 0) "I" else "D"
  unresolved <- NULL
  for (chosen in which(read$indel_op == op & read$indel_size == abs(change) & read$indel_start != expected)) {
    pos <- read$indel_start[chosen]
    low <- min(start, pos)
    high <- max(expected, pos) + max(0, -change)
    ends <- read$indel_start + ifelse(read$indel_op == "I", 0, read$indel_size)
    if (any((read$indel_start <= high & ends >= low)[-chosen])) next
    read_index <- read$indel_index[chosen]
    junction <- read_index + expected - pos
    first <- min(read_index, junction - shared)
    last <- max(read_index, junction) + max(0, change)
    offset <- haplotypes$anchor + 1 - junction
    if (first < 0 || last > length(read$sequence) || first + offset < 0 ||
        last + offset > length(haplotypes$alternate)) next
    indices <- first + seq_len(last - first)
    bases <- haplotypes$alternate[indices + offset]
    known <- bases != "N"
    if (any(read$sequence[indices][known] != bases[known])) next
    # The two bases that call_cigar would judge at the submitted placement.
    quality <- min(read$quality[c(junction, min(junction + 1, length(read$quality)))])
    if (all(known)) return(call("alt", quality))
    # Unknown reference bases: the read has some indel here, so it is not REF.
    if (is.null(unresolved)) unresolved <- call("other", quality)
  }
  unresolved
}

# The reference bases under each D operation, from the MD tag.
deleted_bases <- function(read) {
  none <- list(positions = numeric(), bases = character())
  deletions <- which(read$indel_op == "D")
  tag <- read$tags["MD"]
  if (!length(deletions) || is.na(tag)) return(none)
  runs <- substring(regmatches(tag, gregexpr("\\^[A-Za-z]*", tag))[[1L]], 2L)
  sizes <- read$indel_size[deletions]
  if (length(runs) != length(sizes) || any(nchar(runs) != sizes)) return(none)
  list(positions = unlist(Map(function(from, size) from + seq_len(size) - 1, read$indel_start[deletions], sizes)),
       bases = strsplit(toupper(paste(runs, collapse = "")), "", fixed = TRUE)[[1L]])
}

# Whether two sequences are the same as far as both are known.
agree <- function(left, right) length(left) == length(right) && all(left == right | left == "N" | right == "N")

# The read's bases at these indices twice: with N for those below the quality cutoff, and as read.
read_bases <- function(read, indices, min_baseq) {
  raw <- read$sequence[indices]
  raw[!raw %in% c("A", "C", "G", "T")] <- "N"
  known <- raw
  known[read$quality[indices] < min_baseq] <- "N"
  list(known = known, raw = raw)
}

half_known <- function(bases) sum(bases == "N") * 2 <= length(bases)

# Whether at least half of the bases that the read shows are known. A clipped read may end
# within an insertion.
half_shown_known <- function(known, raw) {
  shown <- raw != "N"
  !length(raw) || (any(shown) && half_known(known[shown]))
}

# ALT's own bases as the reads that agree with it spell them, from the offset from the start of
# those bases, known bases, raw bases and count of each. A base that is low-quality in every
# read is ALT's only if more than half of them still show it; otherwise it is another base that
# they show. An allele that no read shows is then not taken from reads that merely cannot rule
# it out.
spelled_alternate <- function(alternate, reads) {
  letters <- c("A", "C", "G", "T")
  shown <- matrix(0, length(alternate), length(letters))
  confirmed <- logical(length(alternate))
  for (read in reads) {
    position <- read$offset + seq_along(read$raw)
    inside <- position >= 1 & position <= length(alternate)
    confirmed[position[inside & read$known != "N"]] <- TRUE
    vote <- inside & read$known == "N" & read$raw != "N"
    slots <- cbind(position[vote], match(read$raw[vote], letters))
    shown[slots] <- shown[slots] + read$count
  }
  total <- rowSums(shown)
  own <- cbind(seq_along(alternate), match(alternate, letters))
  own_count <- ifelse(is.na(own[, 2L]), 0, shown[own])
  shown[own[!is.na(own[, 2L]), , drop = FALSE]] <- -1
  other <- max.col(shown, ties.method = "first")
  replaced <- !confirmed & total > 0 & own_count * 2 <= total
  alternate[replaced] <- letters[other[replaced]]
  alternate
}

# How many of the reads of ALT are not the same as another allele, counted no further than
# needed to compare them with that allele's own count.
tell_apart <- function(count, alternates, same) {
  alternate_count <- 0
  for (alternate in alternates) {
    if (alternate_count > count) break
    if (!same(alternate)) alternate_count <- alternate_count + alternate$count
  }
  alternate_count
}

# For a delins or a substitution of several bases, the other alleles that change the length as
# much and that at least as many reads spell out. Not every base of ALT needs a good quality, so a
# read of a similar allele could otherwise pass for ALT where they differ. As in rival_haplotypes,
# only reads that tell the two apart are compared.
rival_alleles <- function(reads, query, haplotypes) {
  alt <- strsplit(query$alt, "", fixed = TRUE)[[1L]]
  ref <- strsplit(query$ref, "", fixed = TRUE)[[1L]]
  alleles <- unlist(lapply(reads, function(read) {
    observed <- new.env()
    call_complex(read, query, haplotypes, observed)
    if (!is.null(observed$bases)) paste(c(observed$bases$known, "|", observed$bases$raw), collapse = "")
  }))
  if (!length(alleles)) return(list())
  counts <- table(alleles)
  alleles <- Map(function(event, count) {
    list(offset = 0, known = event[seq_along(alt)], raw = tail(event, length(alt)), count = count)
  }, strsplit(names(counts), "", fixed = TRUE), as.vector(counts))
  alternates <- others <- list()
  unknown <- vapply(alleles, function(allele) sum(allele$known == "N"), numeric(1L))
  for (allele in alleles[order(unknown, names(counts), method = "radix")]) {
    if (agree(allele$known, alt)) {
      alternates[[length(alternates) + 1L]] <- allele
    } else if (half_known(allele$known) && !agree(allele$known, ref)) {
      same <- which(vapply(others, function(other) agree(other$known, allele$known), logical(1L)))
      if (length(same)) {
        others[[same[1L]]]$count <- others[[same[1L]]]$count + allele$count
      } else {
        others[[length(others) + 1L]] <- allele
      }
    }
  }
  as_common <- function(other) {
    other$count >= tell_apart(other$count, alternates, function(alternate) agree(alternate$known, other$known))
  }
  rivals <- lapply(Filter(as_common, others), `[[`, "known")
  spelled <- spelled_alternate(alt, alternates)
  if (any(spelled != alt)) c(rivals, list(spelled)) else rivals
}

# The read's insertions and deletions, of any size: next to a duplication, even a read with one
# inserted base can fit ALT better than REF by chance. Each is given as the start of the read's
# bases there in the local reference with the event applied, the change in length, and those
# bases from read_bases. An insertion beside a deletion is one event: neither
# is ALT by itself. A repeat lets the aligner put an insertion elsewhere than the variant list
# does, so the bases of one as long as the variant's reach from the one place to the other,
# unless another gap lies between. Of those outside the insertion, a base that differs from the
# reference is a nearby variant and does not count, except to make up ALT.
indel_events <- function(read, haplotypes) {
  change <- haplotypes$change
  gaps <- which(read$indel_op != "N")
  if (!length(gaps)) return(list())
  position <- read$indel_start[gaps] - haplotypes$start
  index <- read$indel_index[gaps]
  size <- read$indel_size[gaps] * (read$indel_op[gaps] == "I")
  deleted <- read$indel_size[gaps] - size
  n <- length(gaps)
  first <- c(TRUE, position[-1L] != (position + deleted)[-n] | index[-1L] != (index + size)[-n])
  size <- as.vector(rowsum(size, cumsum(first)))
  deleted <- as.vector(rowsum(deleted, cumsum(first)))
  position <- position[first]
  index <- index[first]
  keep <- which(index + size <= length(read$sequence) & position > 0 & position < length(haplotypes$reference) - deleted)
  place <- haplotypes$anchor + 1
  lapply(keep, function(i) {
    net <- size[i] - deleted[i]
    offset <- position[i] - index[i]
    from <- position[i]
    to <- from + size[i]
    if (net == change && change > 0 &&
        !any((position <= max(from, place) & position + deleted >= min(from, place))[-i])) {
      from <- max(offset, min(from, place))
      to <- min(offset + length(read$sequence), max(to, place + change))
    }
    bases <- read_bases(read, from - offset + seq_len(to - from), haplotypes$min_baseq)
    if (net == change && change > 0 && !agree(bases$known, haplotypes$alternate[from + seq_len(to - from)])) {
      at <- from + seq_len(to - from) - 1
      outside <- which(at < position[i] | at >= position[i] + size[i])
      usual <- haplotypes$reference[at[outside] - change * (at[outside] >= position[i]) + 1]
      known <- usual != "N" & bases$known[outside] != "N"
      bases$known[outside[known]] <- usual[known]
    }
    c(list(start = from, net = net), bases)
  })
}

with_event <- function(reference, start, net, bases) {
  c(head(reference, start), bases, tail(reference, -(start + length(bases) - net)))
}

# Whether two events, with the local reference in which each is applied, are one.
same_event <- function(left, right) {
  if (left$net != right$net) return(FALSE)
  first <- min(left$start, right$start)
  indices <- first + seq_len(max(left$start + length(left$known), right$start + length(right$known)) - first)
  agree(left$bases[indices], right$bases[indices])
}

# The insertion of a read that fits ALT but whose own alignment does not show it, mostly
# because it is clipped there, as from indel_events. Bases beyond the read's end are N.
fitted_insertion <- function(read, haplotypes) {
  change <- haplotypes$change
  if (change < 1) return(list())
  site <- haplotypes$start + haplotypes$anchor + c(-25, change + 25)
  # Most reads align straight through the site and need no fit. A read of a duplication aligns
  # through the first copy, and is clipped only after it.
  if (all(site %in% read$positions) && !any(read$indel_start > site[1L] & read$indel_start <= site[2L])) return(list())
  fitted <- fit_indel(read, haplotypes)
  if (fitted$allele != "alt") return(list())
  indices <- haplotypes$anchor + seq_len(change) - fitted$offset + 1L
  inside <- indices >= 1L & indices <= length(read$sequence)
  known <- raw <- rep("N", change)
  bases <- read_bases(read, indices[inside], haplotypes$min_baseq)
  known[inside] <- bases$known
  raw[inside] <- bases$raw
  list(list(start = haplotypes$anchor + 1, net = change, known = known, raw = raw))
}

# REF and ALT with each insertion or deletion near the variant that enough reads carry not to be
# an error, its change in length, how far it moves the variant, and the start and end of the
# reference bases that it replaces. One at the place of a submitted insertion or deletion is
# another allele of it instead (see rival_haplotypes). first and last bound the submitted REF in
# the local reference.
neighbor_contexts <- function(reads, haplotypes, first, last, is_anchored) {
  events <- unlist(lapply(reads, function(read) {
    vapply(indel_events(read, haplotypes), function(event) {
      sprintf("%.0f|%.0f|%s|%s|", event$start, event$net, paste(event$known, collapse = ""), paste(event$raw, collapse = ""))
    }, character(1L))
  }))
  if (!length(events)) return(list())
  counts <- table(events)
  counts <- counts[counts >= 3L]
  if (!length(counts)) return(list())
  fields <- do.call(rbind, strsplit(names(counts), "|", fixed = TRUE))
  start <- as.numeric(fields[, 1L])
  net <- as.numeric(fields[, 2L])
  end <- start + nchar(fields[, 3L]) - net  # In the reference.
  # Only a neighbor within the compared bases can disturb the comparison.
  before <- end >= first - 60 & end <= first
  after <- start >= last + is_anchored & start <= last + 60
  read_start <- vapply(reads, `[[`, numeric(1L), "start") - haplotypes$start
  read_end <- vapply(reads, `[[`, numeric(1L), "end") - haplotypes$start
  contexts <- list()
  for (i in order(-as.vector(counts), start, net, fields[, 3L], fields[, 4L], method = "radix")) {
    if (grepl("N", fields[i, 3L], fixed = TRUE) || !(before[i] || after[i]) ||
        counts[[i]] * 20 < sum(read_start < start[i] & start[i] < read_end)) next
    bases <- strsplit(fields[i, 3L], "", fixed = TRUE)[[1L]]
    applied <- with_event(haplotypes$reference, start[i], net[i], bases)
    # Aligners write a delins as mismatches and an indel. That indel is part of ALT, from
    # which REF with it differs only in the replaced bases.
    if (!is_anchored && net[i] == haplotypes$change &&
        sum(applied != haplotypes$alternate & applied != "N" & haplotypes$alternate != "N") <=
          min(last - first, last - first + haplotypes$change)) next
    contexts[[length(contexts) + 1L]] <- list(
      reference = applied,
      alternate = with_event(haplotypes$alternate, start[i] + if (after[i]) haplotypes$change else 0, net[i], bases),
      net = net[i], moved = if (before[i]) net[i] else 0, start = start[i], end = end[i])
    if (length(contexts) == 4L) break
  }
  contexts
}

# The local reference with each other insertion or deletion that the reads carry, its net
# length, whether more reads, or at least as many, spell it out than ALT, and the start and
# number of its own bases. Neighboring
# duplications, say, can differ from each other by a single base, so a read of one fits the
# other far better than REF. Much rarer ones may be errors. ALT and a rival are compared by the
# reads that tell them apart: one that is low-quality where they differ supports neither.
rival_haplotypes <- function(reads, haplotypes) {
  change <- haplotypes$change
  alternate <- haplotypes$alternate
  events <- unlist(lapply(reads, function(read) {
    own <- indel_events(read, haplotypes)
    if (!length(own)) own <- fitted_insertion(read, haplotypes)
    vapply(own, function(event) {
      sprintf("%.0f|%.0f|%s|%s|", event$start, event$net, paste(event$known, collapse = ""), paste(event$raw, collapse = ""))
    }, character(1L))
  }))
  if (!length(events)) return(list())
  counts <- table(events)
  fields <- do.call(rbind, strsplit(names(counts), "|", fixed = TRUE))
  known <- strsplit(fields[, 3L], "", fixed = TRUE)
  raw <- strsplit(fields[, 4L], "", fixed = TRUE)
  start <- as.numeric(fields[, 1L])
  net <- as.numeric(fields[, 2L])
  unknown <- vapply(known, function(bases) sum(bases == "N"), numeric(1L))
  alternates <- others <- list()
  others_net <- numeric()
  # Take events with the best known bases first, so that they stand for the others.
  for (i in order(unknown, start, net, fields[, 3L], fields[, 4L], method = "radix")) {
    event <- list(start = start[i], net = net[i], known = known[[i]], raw = raw[[i]], count = counts[[i]],
                  bases = with_event(haplotypes$reference, start[i], net[i], known[[i]]))
    if (event$net == change && agree(event$bases, alternate)) {
      event$offset <- event$start - haplotypes$anchor - 1
      alternates[[length(alternates) + 1L]] <- event
      next
    }
    if (!half_shown_known(event$known, event$raw)) next
    same <- 0L
    for (j in which(others_net == event$net)) {
      if (same_event(others[[j]], event)) {
        same <- j
        break
      }
    }
    if (same) {
      others[[same]]$count <- others[[same]]$count + event$count
    } else {
      others[[length(others) + 1L]] <- event
      others_net <- c(others_net, event$net)
    }
  }
  commonest <- max(0, vapply(others, `[[`, numeric(1L), "count"))
  alternate_total <- sum(vapply(alternates, `[[`, numeric(1L), "count"))
  rivals <- lapply(others, function(event) {
    alternate_count <- tell_apart(event$count, alternates, function(alternate) same_event(alternate, event))
    # Many reads of ALT may be too poor to tell it from a rival that is as common.
    as_common <- event$count >= alternate_count
    # A single read that differs from better known ALT bases is ALT with an error.
    if (!as_common && event$count == 1 && change > 0 && event$net == change) return(NULL)
    if (event$count * 10 >= max(commonest, if (as_common) 0 else alternate_total)) {
      # What the reads do not show of an insertion at ALT's own place is taken from ALT.
      if (change > 0 && event$net == change && event$start == haplotypes$anchor + 1) {
        own <- event$start + seq_along(event$known)
        missing <- own[event$bases[own] == "N"]
        event$bases[missing] <- alternate[missing]
      }
      list(bases = event$bases, net = event$net, commoner = event$count > alternate_count, as_common = as_common,
           start = event$start, length = length(event$known))
    }
  })
  rivals <- Filter(Negate(is.null), rivals)
  if (change > 0) {
    own <- haplotypes$anchor + 1L + seq_len(change)
    shown <- spelled_alternate(alternate[own], alternates)
    if (any(shown != alternate[own])) {
      alternate[own] <- shown
      rivals <- c(rivals, list(list(bases = alternate, net = change, commoner = TRUE, as_common = TRUE,
                                    start = haplotypes$anchor + 1, length = change)))
    }
  }
  rivals
}

# Adds to each rival its own bases, and the sample's other contexts with it applied. REF and ALT
# are compared with and without a nearby insertion or deletion, so a read that carries a rival and
# that nearby one would otherwise fit ALT best, which differs from it by less. A rival and a
# nearby change that make up ALT together are ALT, as an aligner may split it.
place_rivals <- function(haplotypes) {
  alternates <- c(list(haplotypes$alternate), lapply(haplotypes$contexts, `[[`, "alternate"))
  lapply(haplotypes$rivals, function(rival) {
    rival$own <- rival$bases[rival$start + seq_len(rival$length)]
    end <- rival$start + rival$length - rival$net
    placed <- lapply(haplotypes$contexts, function(context) {
      if (context$net != 0 && context$start <= end && context$end >= rival$start) return(NULL)
      moved <- if (context$end <= rival$start) context$net else 0
      bases <- with_event(context$reference, rival$start + moved, rival$net, rival$own)
      if (any(vapply(alternates, agree, logical(1L), right = bases))) return(NULL)
      list(bases = bases, net = context$net)
    })
    rival$contexts <- Filter(Negate(is.null), placed)
    rival
  })
}

# How many reads show A, C, G and T (columns) at each reference position from start on. Soft-clipped
# bases never vote, nor do low-quality ones.
reference_votes <- function(reads, start, width, min_baseq) {
  bases <- c("A", "C", "G", "T")
  end <- start + width
  votes <- integer(width * length(bases))
  minimum_vote_quality <- max(10L, min_baseq)
  for (read in reads) {
    # In a read that writes its matches as '=', the bases spelled out are its mismatches.
    base <- if ("=" %in% read$sequence) rep.int(NA_integer_, length(read$indices)) else match(read$sequence[read$indices], bases)
    keep <- !is.na(base) & read$positions >= start & read$positions < end &
      read$quality[read$indices] >= minimum_vote_quality
    slots <- (base[keep] - 1L) * width + read$positions[keep] - start + 1L
    votes[slots] <- votes[slots] + 1L
    # When most reads carry a deletion, the bases it removes are known from them.
    deleted <- deleted_bases(read)
    base <- match(deleted$bases, bases)
    keep <- !is.na(base) & deleted$positions >= start & deleted$positions < end
    slots <- (base[keep] - 1L) * width + deleted$positions[keep] - start + 1L
    votes[slots] <- votes[slots] + 1L
  }
  matrix(votes, ncol = length(bases))
}

# The commonest base at each position of these votes, or N where no read shows one.
commonest_bases <- function(votes) {
  bases <- c("A", "C", "G", "T")[max.col(votes, ties.method = "first")]
  bases[rowSums(votes) == 0L] <- "N"
  bases
}

# The same insertion or deletion at the leftmost position that the reads' bases allow, or NULL if
# that is where it is. A repeat lets one indel be written at several positions, and a long
# duplication written at its right end is mostly clipped out of the reads near that position:
# they show it at its left end. The bases where most reads disagree with REF are left alone, and
# so is an indel beside an intron, whose other side is not next to it in the genome. The last
# base that REF and ALT share is not put on a nearby SNP.
leftmost_spelling <- function(query, reads, min_baseq) {
  insertion <- nchar(query$alt) > nchar(query$ref)
  shorter <- if (insertion) query$ref else query$alt
  longer <- if (insertion) query$alt else query$ref
  if (nchar(shorter) != 1L || nchar(longer) < 2L || !startsWith(longer, shorter)) return(NULL)
  position <- query$position - 1
  start <- max(0, position - 400)
  limit <- max(start, unlist(lapply(reads, function(read) {
    read$delete_end[read$delete_op == "N" & read$delete_end <= position]
  })))
  votes <- reference_votes(reads, start, position + 1 - start, min_baseq)
  shown <- commonest_bases(votes)
  clear <- do.call(pmax, lapply(1:4, function(i) votes[, i])) * 5 >= rowSums(votes) * 4
  if (!shown[position - start + 1] %in% c("N", shorter)) return(NULL)
  unit <- strsplit(longer, "", fixed = TRUE)[[1L]][-1L]
  base <- shorter
  leftmost <- NULL
  while (position > limit && base == unit[length(unit)] && shown[position - start] != "N") {
    unit <- c(base, unit[-length(unit)])
    base <- shown[position - start]
    position <- position - 1
    if (!clear[position - start + 1]) next
    leftmost <- query
    leftmost$position <- position + 1
    spelled <- paste(c(base, unit), collapse = "")
    leftmost$ref <- if (insertion) base else spelled
    leftmost$alt <- if (insertion) spelled else base
  }
  leftmost
}

# The local reference, built from aligned bases, and the same with ALT applied. contexts are other
# sequences that the sample shows around the variant, each with REF and with ALT: with a nearby
# insertion or deletion, or with an intron spliced out or retained. A read of either allele may
# come from any of them.
local_haplotypes <- function(query, reads, spliced_reads, min_baseq) {
  start <- query$position - 1
  ref <- strsplit(query$ref, "", fixed = TRUE)[[1L]]
  alt <- strsplit(query$alt, "", fixed = TRUE)[[1L]]
  if (length(ref) == 1L && length(alt) == 1L) return(NULL)
  window_start <- max(0, start - 400)
  width <- start + length(ref) + 400 - window_start
  index <- start - window_start
  applied <- function(sequence, allele) c(head(sequence, index), allele, tail(sequence, width - index - length(ref)))
  everything <- c(reads, spliced_reads)
  reference <- applied(commonest_bases(reference_votes(everything, window_start, width, min_baseq)), ref)
  haplotypes <- list(start = window_start, anchor = index + min(length(ref), length(alt)) - 1L,
                     change = length(alt) - length(ref), reference = reference, alternate = applied(reference, alt),
                     min_baseq = min_baseq, contexts = list(), rivals = list())
  haplotypes$contexts <- neighbor_contexts(everything, haplotypes, index, index + length(ref), anchored(query))
  haplotypes$rivals <- if (!anchored(query)) {
    lapply(rival_alleles(everything, query, haplotypes), function(allele) {
      list(bases = applied(reference, allele), net = haplotypes$change, commoner = TRUE, as_common = TRUE,
           start = index, length = length(allele))
    })
  } else {
    rival_haplotypes(everything, haplotypes)
  }
  # The commonest bases follow one form of a transcript. Reads of the other are compared with their own.
  for (own in if (length(reads) && length(spliced_reads)) list(reads, spliced_reads)) {
    form <- commonest_bases(reference_votes(own, window_start, width, min_baseq))
    # Reads that end at the exon's edge leave the bases beyond it unknown, which any read would fit.
    form[form == "N"] <- reference[form == "N"]
    form <- applied(form, ref)
    if (any(form != reference)) {
      haplotypes$contexts <- c(haplotypes$contexts, list(list(reference = form, alternate = applied(form, alt),
                                                              net = 0, moved = 0, start = 0, end = 0)))
    }
  }
  haplotypes$rivals <- place_rivals(haplotypes)
  haplotypes
}

# Whether the sample carries another insertion or deletion near the variant. An aligner may then
# write the two as one gap, which shows neither.
has_neighbor <- function(haplotypes) any(vapply(haplotypes$contexts, function(context) context$net != 0, logical(1L)))

# Compare the read's bases near the indel with REF, ALT and their rivals. Besides the call, gives
# the index in the haplotype of the called allele of the read's first base, and the number of
# mismatches with it.
fit_indel <- function(read, haplotypes, near = TRUE) {
  anchor <- haplotypes$anchor
  change <- haplotypes$change
  verdict <- function(allele, quality = 0, offset = 0, mismatches = 0) {
    c(call(allele, quality), offset = offset, mismatches = mismatches)
  }
  # Place the read by its bases at the site, which another gap before it has moved.
  # A gap of this indel's own size may be the indel, which the fit near it allows for.
  own <- read$indel_op == (if (change > 0) "I" else "D") & read$indel_size == abs(change)
  before <- read$indel_start <= haplotypes$start + anchor
  inserted <- read$indel_size * (read$indel_op == "I")
  moved <- before & !(near & own)
  expected <- read$start - read$leading_clip - haplotypes$start + sum((read$indel_size - 2 * inserted)[moved])
  if (near) {
    first <- max(0, anchor - 25 - expected)
    last <- min(length(read$sequence), anchor + abs(change) + 26 - expected)
  } else {
    # All the aligned bases around the site, as far as the read's first gap on each side.
    first <- max(read$leading_clip, -expected, (read$indel_index + inserted)[before])
    last <- min(max(read$indices, 0), length(haplotypes$reference) - expected, read$indel_index[!before])
  }
  if (last - first < 2) return(verdict(""))
  indices <- seq.int(first, last - 1)
  actual <- read$sequence[indices + 1L]
  usable <- actual %in% c("A", "C", "G", "T") & read$quality[indices + 1L] >= haplotypes$min_baseq

  best_fit <- function(haplotype, shifts) {
    best <- Inf
    placement <- 0
    for (jitter in -3:3) {
      for (shift in shifts) {
        offset <- expected + jitter + shift
        slots <- offset + indices + 1L
        inside <- usable & slots >= 1L & slots <= length(haplotype)
        bases <- haplotype[slots[inside]]
        known <- bases != "N"
        if (sum(known) * 2 < length(indices)) next
        mismatches <- sum(actual[inside][known] != bases[known])
        if (mismatches < best) {
          best <- mismatches
          placement <- offset
        }
      }
    }
    list(mismatches = best, offset = placement, haplotype = haplotype, moved = 0)
  }

  closest <- function(allele, shifts) {
    best <- best_fit(haplotypes[[allele]], shifts)
    for (context in haplotypes$contexts) {
      fit <- best_fit(context[[allele]], unique(c(shifts, shifts + context$net)))
      if (fit$mismatches < best$mismatches) {
        best <- fit
        best$moved <- context$moved
      }
    }
    best
  }

  ref_fit <- closest("reference", 0)
  alt_fit <- closest("alternate", unique(c(0, change)))
  # The two bases on either side of a junction, as in call_cigar. REF of a deletion and ALT of
  # an insertion have a second one, for a read that starts beyond the first. A read inside a
  # long allele reaches neither, so two bases from its middle stand for it.
  decided <- function(allele, fit, second_junction) {
    offset <- fit$offset - fit$moved
    index <- c(c(anchor, second_junction) - offset, first + (last - first) %/% 2 - 1)
    index <- index[index >= first & index + 1 < last][1L]
    verdict(allele, min(read$quality[index + 1:2]), offset, fit$mismatches)
  }

  if (min(ref_fit$mismatches, alt_fit$mismatches) > max(3, length(indices) %/% 10)) {
    return(verdict(if (near) "poor" else ""))
  }
  # Compare the same quality-qualified bases at both winning placements.
  if (alt_fit$mismatches < ref_fit$mismatches) {
    if (!is.finite(ref_fit$mismatches)) return(verdict(""))
    r <- ref_fit$offset + indices + 1L
    a <- alt_fit$offset + indices + 1L
    both <- usable & r >= 1L & r <= length(ref_fit$haplotype) & a >= 1L & a <= length(alt_fit$haplotype)
    ref <- ref_fit$haplotype[r[both]]
    alt <- alt_fit$haplotype[a[both]]
    known <- ref != "N" & alt != "N"
    advantage <- sum(((actual[both] != ref) - (actual[both] != alt))[known])
    if (advantage < 2L) return(if (near) fit_indel(read, haplotypes, near = FALSE) else verdict(""))
  }
  if (alt_fit$mismatches + 2 <= ref_fit$mismatches) {
    # Clipped bases that belong to neither allele, such as adapter, differ from both, and by chance
    # somewhat less from ALT.
    if (ref_fit$mismatches < 3 * alt_fit$mismatches) return(verdict(""))
    # The read must also fit ALT better than another indel that the sample carries. A read that
    # ends before the two differ fits both: it still supports ALT unless the other is commoner,
    # since a rarer one may be ALT itself with a sequencing error, or is an insertion of the same
    # length that is as common, as in may_be_rival.
    rival <- min(Inf, vapply(haplotypes$rivals, function(rival) {
      mismatches <- best_fit(rival$bases, c(0, rival$net))$mismatches
      for (context in rival$contexts) {
        shifts <- unique(c(0, rival$net, context$net, rival$net + context$net))
        mismatches <- min(mismatches, best_fit(context$bases, shifts)$mismatches)
      }
      possible <- rival$commoner || (rival$as_common && change > 0 && rival$net == change)
      if (possible || mismatches != alt_fit$mismatches) mismatches else Inf
    }, numeric(1L)))
    if (rival == alt_fit$mismatches) return(verdict(""))
    return(decided(if (alt_fit$mismatches < rival) "alt" else "other", alt_fit, anchor + max(0, change)))
  }
  if (ref_fit$mismatches < alt_fit$mismatches) return(decided("ref", ref_fit, anchor + max(0, -change)))
  # In a long repeat only bases farther away, where the read leaves it, can decide.
  if (near) fit_indel(read, haplotypes, near = FALSE) else verdict("")
}

# The reference interval whose bases decide a read's call: around the variant, and as
# far as a gap of its size that the aligner may have placed elsewhere.
needed_bases <- function(read, query) {
  margin <- 30
  start <- query$position - 1
  net <- nchar(query$alt) - nchar(query$ref)
  own <- read$indel_op == (if (net > 0) "I" else "D") & read$indel_size == abs(net)
  gap_start <- read$indel_start[own]
  gap_end <- gap_start + if (net > 0) 0 else abs(net)
  c(min(start - margin, gap_start - 1), max(start + max(nchar(query$ref), nchar(query$alt)) + margin, gap_end + 1))
}

# The call of a read that is clipped at, or ends within, a delins or a substitution of several
# bases. As in call_complex, the variant's own bases must match, and it is judged on the quality
# of the same bases. With exact, at most one base near the variant may differ. A read that ends
# within a substitution is not called: another one can share the bases it shows.
fit_complex <- function(read, query, haplotypes, exact = FALSE) {
  first <- query$position - 1 - haplotypes$start
  fitted <- fit_indel(read, haplotypes)
  if (!fitted$allele %in% c("ref", "alt") || (exact && fitted$mismatches > 1)) return(call(""))
  if (haplotypes$change == 0 &&
      (fitted$offset > first || fitted$offset + length(read$sequence) < first + nchar(query$ref))) return(call(""))
  if (fitted$allele == "alt") {
    slots <- first + seq_len(nchar(query$alt))
    indices <- slots - fitted$offset
    inside <- indices >= 1 & indices <= length(read$sequence)
    known <- read$quality[indices[inside]] >= haplotypes$min_baseq
    if (any(read$sequence[indices[inside]][known] != haplotypes$alternate[slots[inside]][known])) return(call(""))
  }
  call(fitted$allele, complex_quality(read, query, first - 1 - fitted$offset, nchar(query[[fitted$allele]])))
}

# Where REF differs from ALT and ALT from REF when both are aligned at their left ends, and the
# same at their right ends. No read may show the other allele's base, as just outside an
# amplicon: it counts as different.
distinguishing_sites <- function(haplotypes) {
  if (is.null(haplotypes)) return(NULL)
  differ <- function(left, right, shift) {
    positions <- seq_along(left)
    other <- right[ifelse(positions + shift >= 1, positions + shift, NA)]
    positions[which(left != other & left != "N")] - 1
  }
  reference <- haplotypes$reference
  alternate <- haplotypes$alternate
  list(left_reference = differ(reference, alternate, 0), left_alternate = differ(alternate, reference, 0),
       right_reference = differ(reference, alternate, haplotypes$change),
       right_alternate = differ(alternate, reference, -haplotypes$change))
}

# Whether reads start at primers rather than anywhere: at least 3 of them share the position of
# their first sequenced base, and so do one in 50 of all pairs of reads. Up to about 50 primers,
# or offsets of primers, reach that; random fragments share far fewer starts.
fixed_starts <- function(reads) {
  starts <- unlist(lapply(reads, function(read) {
    blocks <- length(read$block_start)
    if (!blocks) return(NULL)
    reverse <- bitwAnd(read$flag, 16L) != 0L
    start <- if (reverse) read$block_start[blocks] - read$block_index[blocks] + length(read$sequence)
             else read$block_start[1L] - read$block_index[1L]
    paste(reverse, sprintf("%.0f", start))
  }))
  counts <- if (length(starts)) as.numeric(table(starts)) else 0
  max(counts) >= 3 && sum(counts * (counts - 1)) * 50 >= length(starts) * (length(starts) - 1)
}

# Whether a read of either allele would be told apart from the other allele here. A long
# deletion leaves REF two junctions to show and ALT only one, and an insertion the reverse, so
# counting every read that shows its allele would favor one of them. A read counts for VAF only
# if the same read of the other allele would count too: one of the same length with the same
# first sequenced base or, for a pair from random fragments, from a fragment with the same start
# and length. Each needs two known bases that differ from the other allele, whether that is
# aligned with its left or its right end.
comparable <- function(read, allele, haplotypes, sites, fixed) {
  change <- haplotypes$change
  size <- length(read$sequence)
  usable <- read$sequence %in% c("A", "C", "G", "T", "=") & read$quality >= haplotypes$min_baseq
  before <- sum(read$block_start <= haplotypes$start + haplotypes$anchor)
  blocks <- intersect(c(before, before + 1L), seq_along(read$block_start))
  offsets <- read$block_start[blocks] - read$block_index[blocks] - haplotypes$start
  haplotype <- haplotypes$reference
  if (allele == "alt") {
    haplotype <- haplotypes$alternate
    offsets <- c(offsets, offsets + change)
  }
  offsets <- sort(unique(offsets))
  own <- offsets[1L]
  if (length(offsets) > 1L) {
    own <- offsets[which.max(vapply(offsets, function(offset) {
      first <- max(0, offset)
      last <- min(length(haplotype), offset + size)
      slots <- first + seq_len(max(0, last - first))
      sum(haplotype[slots] == read$sequence[slots - offset])
    }, numeric(1L)))]
  }
  # The first sequenced base of a reverse read is its last one here.
  moved <- if (bitwAnd(read$flag, 16L) != 0L && (fixed || bitwAnd(read$flag, 1L) == 0L)) change else 0
  in_reference <- if (allele == "ref") own else own - moved
  in_alternate <- if (allele == "ref") own + moved else own
  told_apart <- function(positions, offset) {
    indices <- positions - offset + 1
    sum(usable[indices[indices >= 1 & indices <= size]]) >= 2L
  }
  # At least half of the bases beside the variant where a read lies, on each side of it:
  # fit_indel cannot place a read that is clipped there otherwise.
  known_flanks <- function(haplotype, size_of_change, offset) {
    all(vapply(haplotypes$anchor + c(-24, 1 + size_of_change), function(start) {
      first <- max(0, offset, start)
      last <- min(length(haplotype), offset + size, start + 25)
      first >= last || sum(haplotype[first + seq_len(last - first)] == "N") * 2 <= last - first
    }, logical(1L)))
  }
  known_flanks(haplotypes$reference, max(0, -change), in_reference) &&
    known_flanks(haplotypes$alternate, max(0, change), in_alternate) &&
    told_apart(sites$left_reference, in_reference) && told_apart(sites$left_alternate, in_alternate) &&
    told_apart(sites$right_reference, in_reference) && told_apart(sites$right_alternate, in_alternate)
}

call_read <- function(read, query, haplotypes) {
  start <- query$position - 1
  end <- start + nchar(query$ref)
  required_end <- end + startsWith(query$alt, query$ref)
  if (any(read$delete_op == "N" & read$delete_start < required_end & read$delete_end > start)) return(call(""))
  # SAM SEQ '=' stands for the reference base at its aligned position. The variant supplies
  # REF, and other reads the bases around it, which can show an indel that is clipped or placed
  # elsewhere. Where they stay unknown near the variant, the read is not called: it could be an
  # ALT read that looks like REF. An exact ALT is not called either, or VAF would count only ALT reads.
  if ("=" %in% read$sequence) {
    known <- if (is.null(haplotypes)) strsplit(query$ref, "", fixed = TRUE)[[1L]] else haplotypes$reference
    known_start <- if (is.null(haplotypes)) start else haplotypes$start
    match_ref <- which(read$positions >= known_start & read$positions < known_start + length(known) &
                         read$sequence[read$indices] == "=")
    positions <- read$positions[match_ref]
    bases <- known[positions - known_start + 1L]
    needed <- needed_bases(read, query)
    if (any(bases == "N" & positions >= needed[1L] & positions < needed[2L] & (positions < start | positions >= end))) return(call(""))
    read$sequence[read$indices[match_ref]] <- bases
  }
  if (!is.null(haplotypes) && !anchored(query)) {
    called <- call_complex(read, query, haplotypes)
    if (!nzchar(called$allele)) return(fit_complex(read, query, haplotypes))
    if (called$allele == "other" && has_neighbor(haplotypes)) {
      fitted <- fit_complex(read, query, haplotypes, exact = TRUE)
      if (nzchar(fitted$allele)) return(fitted)
    }
    return(called)
  }
  cigar <- call_cigar(read, query)
  if (!is.null(haplotypes) && cigar$allele == "alt" && may_be_rival(read, haplotypes)) return(call(""))
  if (is.null(haplotypes) || cigar$allele == "alt") return(cigar)
  shifted <- shifted_indel_call(read, query, haplotypes)
  if (!is.null(shifted) && (shifted$allele == "alt" || cigar$allele == "ref")) {
    return(if (shifted$allele == "alt" && may_be_rival(read, haplotypes)) call("") else shifted)
  }
  if (cigar$allele == "other") {
    if (any(read$insertion_anchors >= start & read$insertion_anchors < end) ||
        any(read$delete_op == "D" & read$delete_start <= end & read$delete_end > start)) {
      rescued <- low_quality_alternate(read, query, haplotypes)
      if (!is.null(rescued)) return(rescued)
      if (!has_neighbor(haplotypes)) return(cigar)
      fitted <- fit_indel(read, haplotypes)
      return(if (fitted$allele %in% c("ref", "alt") && fitted$mismatches <= 1) fitted else cigar)
    }
  }
  fitted <- fit_indel(read, haplotypes)
  # A fitted reference cannot supply a missing insertion flank.
  if (fitted$allele == "poor" || (fitted$allele == "ref" && (haplotypes$change > 0 || cigar$allele == "ref"))) return(cigar)
  fitted
}

tag_value <- function(read, tag) {
  value <- read$tags[tag]
  if (is.na(value)) "" else unname(value)
}

# What the reads of one template share, or "" for an unnamed read.
template_key <- function(read) {
  if (!nzchar(read$name) || read$name == "*") return("")
  # Read names are unique only within a read group: merged BAMs can reuse them.
  paste0("pair|", read$name, " RG=", tag_value(read, "RG"))
}

# The tag without the strand of a duplex molecule: before duplex consensus, MI ends in /A or
# /B, and RX gives the two UMIs in opposite orders.
molecule_tag <- function(read, tag) {
  value <- tag_value(read, tag)
  if (tag == "MI" && grepl("./[AB]$", value, useBytes = TRUE)) return(sub("/[AB]$", "", value, useBytes = TRUE))
  if (tag == "RX" && grepl("^[^-]*-[^-]*$", value, useBytes = TRUE)) {
    halves <- c(sub("-.*$", "", value, useBytes = TRUE), sub("^.*-", "", value, useBytes = TRUE))
    return(paste(sort(halves, method = "radix"), collapse = "-"))
  }
  value
}

# The values of a tag for each template, joined where its reads disagree.
shared_tag <- function(reads, tag, templates) {
  values <- vapply(reads, molecule_tag, character(1L), tag = tag)
  keep <- nzchar(values) & nzchar(templates)
  known <- unique(data.frame(template = templates[keep], value = values[keep], stringsAsFactors = FALSE))
  known <- known[order(known$template, known$value, method = "radix"), ]
  repeated <- known$template %in% known$template[duplicated(known$template)]
  joined <- vapply(split(known$value[repeated], known$template[repeated]), paste, character(1L), collapse = "+")
  c(setNames(known$value, known$template)[!repeated], joined)
}

# Where a read says its fragment lies.
placement <- function(read) {
  sprintf("%s:%.0f|%.0f", read$contig, min(read$start, read$mate_start), read$template_length)
}

# The placement of each template: the first of its reads' answers, primary alignments before
# others, so that outdated mate fields or a supplementary alignment cannot split it.
shared_placement <- function(reads, templates) {
  extra <- vapply(reads, function(read) bitwAnd(read$flag, 256L + 2048L) != 0L, logical(1L))
  start <- vapply(reads, function(read) min(read$start, read$mate_start), numeric(1L))
  size <- vapply(reads, `[[`, numeric(1L), "template_length")
  first <- order(extra, start, size)
  first <- first[nzchar(templates[first]) & !duplicated(templates[first])]
  setNames(vapply(reads[first], placement, character(1L)), templates[first])
}

# What the reads of each template share, for molecule_key: the tags and the placement of each
# callable read.
shared_tags <- function(reads, tag, callable_reads) {
  templates <- vapply(reads, template_key, character(1L))
  own <- vapply(callable_reads, template_key, character(1L))
  shared <- lapply(setNames(nm = unique(c(tag, "CB"))), function(name) {
    values <- shared_tag(reads, name, templates)[own]
    alone <- is.na(values)
    values[alone] <- vapply(callable_reads[alone], molecule_tag, character(1L), tag = name)
    unname(values)
  })
  if (tag %in% c("RX", "UB")) {
    placements <- shared_placement(reads, templates)[own]
    unnamed <- is.na(placements)
    placements[unnamed] <- vapply(callable_reads[unnamed], placement, character(1L))
    shared$placement <- unname(placements)
  }
  shared
}

# A read without the tag takes the tag of its template, from shared, and mates that disagree
# count under both tags together. MI and a custom tag name the molecule by themselves, and so
# do the cell and UMI of CB and UB: the fragments of one tagged transcript start at different
# positions. RX, or UB without a CB, is a bare UMI that unrelated fragments can share, so it
# counts together with the position of the fragment.
molecule_key <- function(read, tag, index, shared) {
  template <- template_key(read)
  find <- function(name) shared[[name]][index]
  value <- if (nzchar(tag)) find(tag) else ""
  missing_tag <- nzchar(tag) && !nzchar(tag_value(read, tag))
  if (nzchar(value)) {
    cell <- if (tag == "UB") find("CB") else ""
    if (nzchar(cell)) {
      value <- paste(cell, value, sep = "|")
    } else if (tag %in% c("RX", "UB")) {
      value <- paste(value, shared$placement[index], sep = "|")
    }
    return(list(id = value, missing_tag = missing_tag, fallback = FALSE))
  }
  list(id = if (nzchar(template)) template else paste0("read|", index), missing_tag = missing_tag, fallback = nzchar(tag))
}

# The reads without the sequencing adapter in their clipped ends. Where a fragment is shorter
# than its two reads, each runs through it into adapter, and a few such bases can fit ALT by
# chance. The start of the forward read is then the end of the reverse one, which gives the
# length of the fragment whatever the adapter.
trim_adapters <- function(reads) {
  clip <- vapply(reads, function(read) {
    end <- if (bitwAnd(read$flag, 16L) != 0L) 1L else length(read$ops)
    # Paired, and neither unmapped, secondary nor supplementary.
    usable <- bitwAnd(read$flag, 1L + 4L + 256L + 2048L) == 1L && !read$name %in% c("", "*") && !"=" %in% read$sequence
    if (usable && length(read$ops) > 1L && read$ops[end] == "S") read$sizes[end] else 0L
  }, integer(1L))
  clipped <- which(clip > 0L)
  if (length(clipped) < 2L) return(reads)
  names <- vapply(reads[clipped], `[[`, character(1L), "name")
  reversed <- vapply(reads[clipped], function(read) bitwAnd(read$flag, 16L) != 0L, logical(1L))
  # The last read of each name in each direction, as the other versions take.
  forward <- clipped[!reversed & !duplicated(paste(names, reversed), fromLast = TRUE)]
  backward <- clipped[reversed & !duplicated(paste(names, reversed), fromLast = TRUE)]
  names <- vapply(reads, `[[`, character(1L), "name")
  mate <- backward[match(names[forward], names[backward])]
  for (i in which(!is.na(mate))) {
    pair <- c(forward[i], mate[i])
    sequences <- lapply(reads[pair], `[[`, "sequence")
    sizes <- lengths(sequences)
    # Overlaps shorter than 20 bases can be chance or a repeat. The first adapter bases may match
    # the reference and be aligned.
    shortest <- max(20, sizes - clip[pair] - 5)
    size <- min(sizes)
    while (size >= shortest) {
      if (sum(head(sequences[[1L]], size) != tail(sequences[[2L]], size)) * 10 <= size) {
        for (side in 1:2) {
          reads[[pair[side]]] <- without_clip(reads[[pair[side]]], min(clip[pair[side]], sizes[side] - size), leading = side == 2L)
        }
        break
      }
      size <- size - 1
    }
  }
  reads
}

# The read without this many of the soft-clipped bases at its start or end.
without_clip <- function(read, count, leading) {
  if (count == 0) return(read)
  fields <- strsplit(read$line, "\t", fixed = TRUE)[[1L]]
  end <- if (leading) 1L else length(read$ops)
  sizes <- read$sizes
  sizes[end] <- sizes[end] - count
  keep <- sizes > 0 | read$ops != "S"
  fields[6L] <- paste(paste0(sprintf("%.0f", sizes), read$ops)[keep], collapse = "")
  cut <- function(text) if (leading) substring(text, count + 1) else substring(text, 1, nchar(text) - count)
  fields[10L] <- cut(fields[10L])
  if (fields[11L] != "*") fields[11L] <- cut(fields[11L])
  parse_alignment(paste(fields, collapse = "\t"))
}

included_reads <- function(reads, options) {
  excluded <- sum(c(4L, 512L, if (!options$include_duplicates) 1024L, if (!options$include_secondary) 256L,
                    if (!options$include_supplementary) 2048L))
  vapply(reads, function(read) bitwAnd(read$flag, excluded) == 0L && read$mapq >= options$min_mapq, logical(1L))
}

count_variant <- function(reads, query, options) {
  count_fields <- setdiff(table_fields[seq.int(match("ref_reads", table_fields), length(table_fields))],
                          c("read_vaf", "molecule_vaf", "molecule_tag"))
  counts <- setNames(integer(length(count_fields)), count_fields)
  counts["overlapping_alignments"] <- length(reads)
  retained <- included_reads(reads, options)
  counts["filtered_alignments"] <- sum(!retained)
  reads <- reads[retained]
  placed <- lapply(reads, without_introns, query)
  # Reads that retain the introns beside the variant, and spliced ones.
  shown <- !vapply(placed, `[[`, logical(1L), "spliced")
  spliced <- vapply(reads, `[[`, logical(1L), "spliced")
  haplotypes <- local_haplotypes(query, placed[shown & !spliced], placed[shown & spliced], options$min_baseq)
  sites <- distinguishing_sites(haplotypes)
  fixed <- !is.null(sites) && fixed_starts(reads)
  calls <- character(length(reads))
  for (index in seq_along(reads)) {
    read <- placed[[index]]
    called <- call_read(read, query, haplotypes)
    allele <- called$allele
    if (!nzchar(allele)) {
      counts["uncallable_alignments"] <- counts["uncallable_alignments"] + 1L
    } else if (called$quality < options$min_baseq) {
      counts["low_base_quality_alignments"] <- counts["low_base_quality_alignments"] + 1L
    } else if (!is.null(sites) && allele != "other" && !comparable(read, allele, haplotypes, sites, fixed)) {
      counts["uncallable_alignments"] <- counts["uncallable_alignments"] + 1L
      if (allele == "alt") counts["alt_reads_outside_vaf"] <- counts["alt_reads_outside_vaf"] + 1L
    } else {
      calls[index] <- allele
      field <- paste0(allele, "_reads")
      counts[field] <- counts[field] + 1L
      if (allele != "other") {
        strand <- if (bitwAnd(read$flag, 16L) != 0L) "reverse" else "forward"
        field <- paste(allele, strand, "reads", sep = "_")
        counts[field] <- counts[field] + 1L
      }
    }
  }

  callable <- nzchar(calls)
  calls <- calls[callable]
  callable_reads <- reads[callable]
  tag <- options$molecule_tag
  if (tag == "read-name") {
    tag <- ""
  } else if (tag == "auto") {
    tag <- ""
    for (candidate in c("MI", "RX", "UB")) {
      tagged <- sum(nzchar(vapply(callable_reads, tag_value, character(1L), tag = candidate)))
      if (tagged > 0L && tagged * 10 >= length(calls) * 9) {
        tag <- candidate
        break
      }
    }
  }
  shared <- if (nzchar(tag)) shared_tags(reads, tag, callable_reads)
  keys <- lapply(seq_along(callable_reads), function(i) molecule_key(callable_reads[[i]], tag, i, shared))
  anonymous <- any(vapply(keys, function(key) startsWith(key$id, "read|"), logical(1L)))
  counts["reads_missing_molecule_tag"] <- sum(vapply(keys, `[[`, logical(1L), "missing_tag"))
  by_molecule <- split(calls, vapply(keys, `[[`, character(1L), "id"))
  for (molecule in by_molecule) {
    ref <- sum(molecule == "ref")
    alt <- sum(molecule == "alt")
    other <- sum(molecule == "other")
    # More than half of the molecule's reads must agree.
    allele <- if (ref > alt + other) "ref" else if (alt > ref + other) "alt" else "other"
    field <- paste0(allele, "_molecules")
    counts[field] <- counts[field] + 1L
  }
  vaf <- function(alt, depth) if (depth > 0L) sprintf("%.15g", alt / depth) else "NA"
  for (unit in c("read", "molecule")) {
    informative <- counts[[paste0("ref_", unit, "s")]] + counts[[paste0("alt_", unit, "s")]]
    counts[[paste0("informative_", unit, "_depth")]] <- informative
    counts[[paste0("total_", unit, "_depth")]] <- informative + counts[[paste0("other_", unit, "s")]]
  }
  c(as.list(counts),
    list(read_vaf = vaf(counts[["alt_reads"]], counts[["informative_read_depth"]]),
         molecule_vaf = vaf(counts[["alt_molecules"]], counts[["informative_molecule_depth"]]),
         molecule_tag = paste0(if (nzchar(tag)) tag else "paired fragments by read name",
                               if (any(vapply(keys, `[[`, logical(1L), "fallback"))) " + pair fallback" else "",
                               if (anonymous) " + unnamed reads counted individually" else "")))
}

natural_list <- function(items) {
  if (length(items) < 3L) return(paste(items, collapse = " and "))
  paste0(paste(head(items, -1L), collapse = ", "), ", and ", tail(items, 1L))
}

annotated_name <- function(query) {
  change <- if (nzchar(query$coding_change)) query$coding_change else query$protein_change
  name <- trimws(paste(query$gene, change))
  if (nzchar(name)) return(name)
  sprintf("%s:%.0f %s>%s", query$contig, query$position, query$ref, query$alt)
}

variant_label <- function(query) {
  name <- annotated_name(query)
  if (nzchar(query$coding_change) && nzchar(query$protein_change)) {
    return(sprintf("%s (%s)", name, query$protein_change))
  }
  name
}

evidence_item <- function(query, counts) {
  details <- if (nzchar(query$coding_change) && nzchar(query$protein_change)) query$protein_change
  alt <- counts$alt_reads
  details <- c(details, sprintf("%d/%d consensus reads", alt, counts$informative_read_depth))
  if (alt > 0L) {
    molecules <- counts$alt_molecules
    details <- c(details, paste(molecules, if (molecules == 1L) "molecule" else "molecules"))
  } else if (counts$alt_reads_outside_vaf > 0L) {
    # Such as a duplication about as long as the reads, which no read can show to be absent.
    outside <- counts$alt_reads_outside_vaf
    details <- c(details, paste(outside, "ALT", if (outside == 1L) "read" else "reads", "not comparable with REF"))
  }
  sprintf("%s (%s)", annotated_name(query), paste(details, collapse = ", "))
}

# OTHER reads support neither allele, so they cannot show that a variant is absent.
informative <- function(counts) !is.null(counts) && counts$informative_read_depth > 0L

alternate_seen <- function(counts) {
  counts$alt_reads > 0L || counts$alt_molecules > 0L || counts$alt_reads_outside_vaf > 0L
}

# Whether more reads show neither allele than show REF or ALT: a sign that the variant was written
# for another genome build, or with a wrong position or REF.
mostly_neither_allele <- function(counts) {
  counts$other_reads >= 3L && counts$other_reads > counts$informative_read_depth
}

historical_paragraph <- function(groups) {
  absent <- detected <- uncovered <- unsupported <- unevaluated <- character()
  for (group in groups) {
    query <- group$query
    counts <- group$counts
    if (is.null(counts)) {
      unevaluated <- c(unevaluated, variant_label(query))
    } else if (counts$total_read_depth == 0L && !alternate_seen(counts)) {
      uncovered <- c(uncovered, variant_label(query))
    } else if (alternate_seen(counts)) {
      detected <- c(detected, evidence_item(query, counts))
    } else if (!informative(counts)) {
      unsupported <- c(unsupported, variant_label(query))
    } else {
      absent <- c(absent, evidence_item(query, counts))
    }
  }

  mutations <- function(labels) paste(natural_list(labels), if (length(labels) > 1L) "mutations" else "mutation")
  pronoun <- function(labels) if (length(labels) > 1L) "they" else "it"
  sentences <- character()
  opening <- function(first, later) {
    if (length(sentences)) later else paste("On automated investigation in BAM-Seek,", first)
  }
  if (length(absent)) {
    sentences <- paste0("An automated investigation in BAM-Seek does NOT identify the previously reported ",
                        mutations(absent), ".")
  }
  if (length(detected)) {
    verb <- if (length(detected) > 1L) "have" else "has"
    sentences <- c(sentences, paste0(opening("the", "The"), " previously reported ", mutations(detected), " ", verb,
                                     " ALT evidence in the current sample."))
  }
  if (length(uncovered)) {
    sentences <- c(sentences, paste0(opening("no", "No"), " usable reads in the current sample cover the previously reported ",
                                     mutations(uncovered), ", so ", pronoun(uncovered), " could not be assessed."))
  }
  if (length(unsupported)) {
    sentences <- c(sentences, paste0(opening("the", "The"), " reads in the current sample support neither REF nor ALT ",
                                     "for the previously reported ", mutations(unsupported), ", so ",
                                     pronoun(unsupported), " could not be assessed."))
  }
  if (length(unevaluated)) {
    sentences <- c(sentences, paste0(opening("the", "The"), " previously reported ", mutations(unevaluated),
                                     " could not be evaluated in the current sample."))
  }
  paste0("Historical variants not currently called \u2014 ", paste(sentences, collapse = " "))
}

sum_counts <- function(samples, field) {
  sum(vapply(samples, function(sample) if (is.null(sample$counts)) 0 else as.numeric(sample$counts[[field]]), numeric(1L)))
}

sample_names <- function(samples) vapply(samples, `[[`, character(1L), "name")

partial_item <- function(query, previous) {
  assessed <- vapply(previous, function(sample) informative(sample$counts), logical(1L))
  sprintf("%s (0 ALT reads across %d of %d historical samples; %.0f total REF reads; not assessable in %s)",
          annotated_name(query), sum(assessed), length(previous), sum_counts(previous[assessed], "ref_reads"),
          natural_list(sample_names(previous[!assessed])))
}

unsupported_item <- function(query, previous) {
  details <- character()
  reads <- sum_counts(previous, "other_reads")
  if (reads > 0) details <- sprintf("%.0f %s supporting neither allele", reads, if (reads == 1) "read" else "reads")
  unevaluated <- Filter(function(sample) is.null(sample$counts), previous)
  if (length(unevaluated)) details <- c(details, paste("not evaluated in", natural_list(sample_names(unevaluated))))
  sprintf("%s (%s)", annotated_name(query), paste(details, collapse = "; "))
}

# The variants, with the position and alleles added to any name that several share, as when
# transcripts give different variants the same coding change.
distinct_names <- function(variants) {
  names <- toupper(vapply(variants, annotated_name, character(1L)))
  shared <- names %in% names[duplicated(names)]
  Map(function(query, shared) {
    fields <- c("coding_change", "protein_change", "gene")
    field <- fields[nzchar(unlist(query[fields]))][1L]
    if (shared && !is.na(field)) {
      query[[field]] <- sprintf("%s at %s:%.0f %s>%s", query[[field]], query$contig, query$position, query$ref, query$alt)
    }
    query
  }, variants, shared)
}

comparison_narrative <- function(variants, observations) {
  # Counts are NULL where a variant could not be evaluated in a BAM.
  variants <- distinct_names(variants)
  lost <- list()
  paragraphs <- detected <- absent <- partial <- uncovered <- unsupported <- unevaluated <- character()
  for (index in seq_along(variants)) {
    query <- variants[[index]]
    samples <- observations[[index]]
    current <- vapply(samples, `[[`, logical(1L), "current")
    if (query$origin == "historical") {
      for (sample in samples[current]) lost[[length(lost) + 1L]] <- list(query = query, counts = sample$counts)
    }
    if (query$origin != "current") next
    previous <- samples[!current]
    if (!length(previous)) next
    prior <- Filter(function(sample) !is.null(sample$counts) && alternate_seen(sample$counts), previous)
    assessed <- sum(vapply(previous, function(sample) informative(sample$counts), logical(1L)))
    no_reads <- function(sample) !is.null(sample$counts) && sample$counts$total_read_depth == 0L
    if (length(prior)) {
      supporting <- vapply(prior, function(sample) paste0(sample$name, ": ", evidence_item(query, sample$counts)),
                           character(1L))
      label <- if (length(supporting) == 1L) supporting else {
        paste0(annotated_name(query), " [", natural_list(supporting), "]")
      }
      detected <- c(detected, label)
    } else if (assessed == length(previous)) {
      samples_label <- if (assessed == 1L) "sample" else "samples"
      absent <- c(absent, sprintf("%s (0 ALT reads across %d historical %s; %.0f total REF reads)",
                                   annotated_name(query), assessed, samples_label, sum_counts(previous, "ref_reads")))
    } else if (assessed > 0L) {
      partial <- c(partial, partial_item(query, previous))
    } else if (all(vapply(previous, function(sample) is.null(sample$counts), logical(1L)))) {
      unevaluated <- c(unevaluated, unsupported_item(query, previous))
    } else if (all(vapply(previous, no_reads, logical(1L)))) {
      uncovered <- c(uncovered, variant_label(query))
    } else {
      unsupported <- c(unsupported, unsupported_item(query, previous))
    }
  }

  if (length(lost)) paragraphs <- c(paragraphs, historical_paragraph(lost))
  if (length(detected)) {
    # State the evidence only: no calling threshold or change in VAF is assessed here.
    paragraphs <- c(paragraphs, paste0(
      "Current variants with prior ALT evidence \u2014 An automated review in BAM-Seek of sequence reads from ",
      "previous samples from this patient finds prior ALT evidence for the ", natural_list(detected),
      if (length(detected) > 1L) " variants" else " variant", " reported in the current sample."
    ))
  }
  if (length(absent)) {
    paragraphs <- c(paragraphs, paste0(
      "No prior ALT reads observed \u2014 BAM-Seek found REF reads and no ALT reads in every historical sample for ",
      natural_list(absent), "."
    ))
  }
  if (length(partial)) {
    paragraphs <- c(paragraphs, paste0(
      "Incomplete historical evidence \u2014 BAM-Seek found no ALT reads in the assessable historical samples for ",
      natural_list(partial), "."
    ))
  }
  unassessable <- function(opening, labels) {
    if (!length(labels)) return(character())
    ending <- if (length(labels) > 1L) {
      " variants reported in the current sample, so whether they were present previously could not be assessed."
    } else {
      " variant reported in the current sample, so whether it was present previously could not be assessed."
    }
    paste0(opening, natural_list(labels), ending)
  }
  sentences <- c(
    unassessable("No usable reads in any previous sample from this patient cover the ", uncovered),
    unassessable("No read in the evaluated previous samples supports REF or ALT for the ", unsupported),
    unassessable("No previous sample could be evaluated for the ", unevaluated)
  )
  if (length(sentences)) {
    paragraphs <- c(paragraphs, paste("Not assessable in previous samples \u2014", paste(sentences, collapse = " ")))
  }
  # With no REF or ALT read at all, the paragraphs above say so.
  mismatched <- unlist(Map(function(query, samples) {
    odd <- Filter(function(sample) informative(sample$counts) && mostly_neither_allele(sample$counts), samples)
    vapply(odd, function(sample) {
      sprintf("%s in %s (%d of %d reads)", annotated_name(query), sample$name, sample$counts$other_reads, sample$counts$total_read_depth)
    }, character(1L))
  }, variants, observations), use.names = FALSE)
  if (length(mismatched)) {
    paragraphs <- c(paragraphs, paste0(
      "Check before use \u2014 Most reads match neither REF nor ALT for ", natural_list(mismatched),
      ". The genome build, position, or REF allele may be wrong, or the sample may carry another variant there."
    ))
  }
  if (!length(paragraphs)) return("No comparison-specific narrative was generated.")
  paste(paragraphs, collapse = "\n\n")
}

write_tsv_row <- function(fields, output) {
  quoted <- grepl("[\t\n\r\"]", fields)
  fields[quoted] <- paste0('"', gsub('"', '""', fields[quoted], fixed = TRUE), '"')
  writeLines(enc2utf8(paste(fields, collapse = "\t")), output, useBytes = TRUE)
}

# The file name of each BAM, with as many parent folders as it takes to tell different BAMs apart.
bam_labels <- function(bams) {
  paths <- lapply(bams, function(bam) {
    if (startsWith(bam, "https://")) {
      bam <- sub("[?#].*$", "", substring(bam, 9L))
      # Leave out a user name, password or port.
      host <- tolower(sub(":[0-9]*$", "", sub("^.*@", "", sub("/.*$", "", bam))))
      bam <- paste0(host, if (grepl("/", bam, fixed = TRUE)) sub("^[^/]*", "", bam))
    } else if (.Platform$OS.type == "windows") {
      bam <- chartr("\\", "/", bam)
    }
    parts <- strsplit(bam, "/", fixed = TRUE)[[1L]]
    keep <- nzchar(parts) & parts != "."
    keep[1L] <- parts[1L] != "."
    parts[keep]
  })
  vapply(paths, function(path) {
    others <- Filter(function(other) !identical(other, path), paths)
    for (size in seq_len(length(path) - 1L)) {
      if (!any(vapply(others, function(other) identical(tail(other, size), tail(path, size)), logical(1L)))) {
        return(paste(tail(path, size), collapse = "/"))
      }
    }
    paste(path, collapse = "/")
  }, character(1L))
}

read_variant_counts <- function(view, query, target, contig_length, options) {
  end <- query$position - 1L + nchar(query$ref)
  if (end > contig_length) unusable_variant("query is outside the contig bounds")
  # Padding must not change which reads are callable.
  query <- trimmed(query)
  nearby_reads <- function() {
    end <- min(contig_length, query$position - 1L + nchar(query$ref) + 8)
    region <- sprintf("{%s}:%.0f-%.0f", target, max(1, query$position - 8), end)
    trim_adapters(lapply(view(region), parse_alignment))
  }
  reads <- nearby_reads()
  for (move in seq_len(10L)) {
    # The reads at the new position may show that the repeat goes on.
    moved <- leftmost_spelling(query, reads[included_reads(reads, options)], options$min_baseq)
    if (is.null(moved)) break
    query <- moved
    reads <- nearby_reads()
  }
  count_variant(reads, query, options)
}

variant_row <- function(bam, current, query) {
  c(list(bam = bam, bam_role = if (current) "current" else "historical",
         variant_origin = query$origin, position = sprintf("%.0f", query$position)),
    query[c("contig", "ref", "alt", metadata_fields)])
}

evaluate_bam <- function(samtools, bam, label, current, variants, output, options) {
  # Each result is an observation. A skipped variant has a problem and no counts.
  tryCatch(with_samtools(samtools, bam, function(view) {
    contigs <- read_contigs(view, bam)
    lapply(variants, function(query) {
      counts <- tryCatch({
        target <- resolve_contig(query$contig, names(contigs))
        read_variant_counts(view, query, target, contigs[[target]], options)
      }, unusable_variant = conditionMessage)
      if (is.character(counts)) {
        return(list(name = label, current = current,
                    problem = paste0(label, ": ", variant_label(query), ": ", counts)))
      }
      row <- c(variant_row(bam, current, query), counts)
      write_tsv_row(unlist(row[table_fields]), output)
      list(name = label, current = current, counts = counts)
    })
  }), error = function(error) stop(paste0(label, ": ", conditionMessage(error)), call. = FALSE))
}

find_samtools <- function() {
  samtools <- unname(Sys.which("samtools"))
  if (!nzchar(samtools)) stop("samtools is required on PATH")
  normalizePath(samtools)
}

write_reports <- function(out_prefix, fields, write_counts) {
  counts_path <- paste0(out_prefix, ".tsv")
  narrative_path <- paste0(out_prefix, ".narrative.txt")
  stage <- paste0(out_prefix, ".bam-seek-tmp")
  if (!dir.create(stage, showWarnings = FALSE)) stop(paste("cannot create report staging directory:", stage))
  # Without expand = FALSE, a prefix with [, * or ? could match another report's directory.
  on.exit(unlink(stage, recursive = TRUE, expand = FALSE), add = TRUE)
  for (path in c(counts_path, narrative_path)) {
    link <- Sys.readlink(path)
    if (file.exists(path) || (!is.na(link) && nzchar(link))) stop(paste("report already exists:", path))
  }
  counts_temp <- file.path(stage, "counts")
  narrative_temp <- file.path(stage, "narrative")
  output <- file(counts_temp, open = "wb")
  narrative <- tryCatch({
    write_tsv_row(fields, output)
    write_counts(output)
  }, finally = close(output))

  output <- file(narrative_temp, open = "wb")
  tryCatch(writeLines(enc2utf8(narrative), output, useBytes = TRUE), finally = close(output))
  if (!file.rename(counts_temp, counts_path)) stop(paste("cannot publish counts:", counts_path))
  if (!file.rename(narrative_temp, narrative_path)) {
    unlink(counts_path, expand = FALSE)
    stop(paste("cannot publish narrative:", narrative_path))
  }
  cat("Counts: ", counts_path, "\nNarrative: ", narrative_path, "\n", sep = "")
}

run_report <- function(options) {
  samtools <- find_samtools()
  historical <- distinct_bams(options$current_bam, options$historical_bam)
  for (note in historical$notes) message("bam_seek_report.R: ", note)
  loaded <- load_variants(options$current_variants, options$historical_variants)
  variants <- loaded$variants
  skipped <- loaded$skipped
  write_reports(options$out_prefix, table_fields, function(output) {
    bams <- c(options$current_bam, historical$bams)
    labels <- bam_labels(bams)
    samples <- lapply(seq_along(bams), function(index) {
      evaluate_bam(samtools, bams[index], labels[index], !is.null(options$current_bam) && index == 1L, variants, output,
                   options)
    })
    results <- do.call(c, samples)
    skipped <<- c(skipped, unlist(lapply(results, `[[`, "problem")))
    observations <- lapply(seq_along(variants), function(index) lapply(samples, `[[`, index))
    if (all(vapply(results, function(result) is.null(result$counts), logical(1L)))) stop(paste(c("no variant could be evaluated", skipped), collapse = "\n"))
    narrative <- comparison_narrative(variants, observations)
    if (length(skipped)) {
      narrative <- paste0(narrative, "\n\n", paste(c("Not evaluated \u2014 these inputs were skipped:",
                                                    paste("-", skipped)), collapse = "\n"))
    }
    narrative
  })
  for (problem in skipped) message("bam_seek_report.R: skipped: ", problem)
}

filter_usage <- paste(
  "Filters:",
  "  --min-mapq INT            Minimum mapping quality (default 20)",
  "  --min-baseq INT           Minimum base quality (default 20)",
  "  --include-duplicates     Include duplicate alignments",
  "  --include-secondary      Include secondary alignments",
  "  --include-supplementary   Include supplementary alignments",
  "  --molecule-tag MODE       read-name (default), auto, or a two-character BAM tag",
  sep = "\n"
)

usage <- paste(
  "Usage: Rscript bam_seek_report.R --out-prefix PATH [--current-bam BAM] [--historical-bam BAM ...]",
  "                               [--current-variants FILE] [--historical-variants FILE]",
  "",
  "Provide at least one indexed BAM and one variant list. Use --bam as an alias",
  "for --historical-bam and --variants as an alias for --current-variants.",
  "Reports are written to PATH.tsv and PATH.narrative.txt.",
  "",
  filter_usage,
  sep = "\n"
)

# The historical BAMs to use, and a note on each one left out: the current BAM is only current, and a file
# counts once, also through a link or another spelling of its path.
distinct_bams <- function(current, historical) {
  historical <- as.character(historical)
  files <- normalizePath(historical, mustWork = FALSE)
  is_current <- files %in% normalizePath(as.character(current), mustWork = FALSE)
  again <- duplicated(files) & !is_current
  notes <- character(length(historical))
  notes[is_current] <- paste(historical[is_current], "is the current BAM, so it is not used as historical")
  notes[again] <- paste(historical[again], "is listed more than once, so it is used once")
  list(bams = historical[!is_current & !again], notes = notes[is_current | again])
}

parse_options <- function(args, variant_inputs = TRUE) {
  options <- list(min_mapq = 20L, min_baseq = 20L, include_duplicates = FALSE,
                  include_secondary = FALSE, include_supplementary = FALSE, molecule_tag = "read-name")
  value_flags <- c("--current-bam", "--historical-bam", "--out-prefix", "--min-mapq", "--min-baseq", "--molecule-tag")
  if (variant_inputs) value_flags <- c(value_flags, "--current-variants", "--historical-variants")
  i <- 1L
  while (i <= length(args)) {
    flag <- args[i]
    # Accept --flag=value as well as --flag value, as the Python scripts do.
    inline <- NULL
    if (grepl("^--[^=]+=", flag)) {
      inline <- sub("^[^=]*=", "", flag)
      flag <- sub("=.*$", "", flag)
    }
    if (flag == "--bam") flag <- "--historical-bam"
    if (flag == "--variants") flag <- "--current-variants"
    key <- gsub("-", "_", substring(flag, 3L), fixed = TRUE)
    if (flag %in% c("--include-duplicates", "--include-secondary", "--include-supplementary")) {
      if (!is.null(inline)) stop(paste(flag, "does not take a value"))
      options[[key]] <- TRUE
    } else if (flag %in% value_flags) {
      if (is.null(inline)) {
        i <- i + 1L
        if (i > length(args) || !nzchar(args[i]) || startsWith(args[i], "--")) stop(paste(flag, "requires a value"))
        value <- args[i]
      } else {
        if (!nzchar(inline)) stop(paste(flag, "requires a value"))
        value <- inline
      }
      if (flag == "--historical-bam") {
        options[[key]] <- c(options[[key]], value)
      } else if (flag %in% c("--min-mapq", "--min-baseq")) {
        number <- suppressWarnings(as.integer(value))
        if (!grepl("^[+-]?[0-9]+$", value) || is.na(number) || number < 0L || number > 255L) {
          stop(paste(flag, "requires an integer between 0 and 255"))
        }
        options[[key]] <- number
      } else {
        if (flag != "--molecule-tag" && !is.null(options[[key]])) stop(paste(flag, "may only be specified once"))
        options[[key]] <- value
      }
    } else {
      stop(paste("unknown argument:", flag))
    }
    i <- i + 1L
  }
  if (is.null(options$out_prefix)) stop("--out-prefix is required")
  if (is.null(options$current_bam) && is.null(options$historical_bam)) stop("provide at least one BAM")
  if (variant_inputs && is.null(options$current_variants) && is.null(options$historical_variants)) {
    stop("provide at least one variant list")
  }
  if (!options$molecule_tag %in% c("auto", "read-name") &&
      !grepl("^[A-Za-z][A-Za-z0-9]$", options$molecule_tag)) {
    stop("a selected BAM tag must contain exactly two valid tag characters")
  }
  options
}

main <- function(args = commandArgs(trailingOnly = TRUE)) {
  if (!length(args) || any(args %in% c("--help", "-h"))) {
    cat(usage, "\n", sep = "")
    return(if (length(args)) 0L else 2L)
  }
  # Usage errors exit with 2 and run errors with 1, like the Python scripts.
  options <- tryCatch(parse_options(args), error = function(error) error)
  if (inherits(options, "error")) {
    message("bam_seek_report.R: ", conditionMessage(options))
    return(2L)
  }
  tryCatch({
    run_report(options)
    0L
  }, error = function(error) {
    message("bam_seek_report.R: ", conditionMessage(error))
    1L
  })
}

if (sys.nframe() == 0L) quit(status = main())
