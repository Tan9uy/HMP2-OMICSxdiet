# Selected cohort functions from pierrebaumierresearch/HMP2-OMICSxdiet
# c472e69f6bba1ecb98fd1e1e79bfe4a4eeca867e. Extracted from 02, 03, 04 and 05.
# Changes: skip unrelated reference-cohort logic and return the input profiles,
# diet states and selected peak intensity in memory only for downstream analyses.
food_fields <- c(
  diet_whole_grains = "Whole grains (wheat, oats, brown rice, rye, quinoa, wheat bread, wheat pasta)",
  diet_vegetables = "Vegetables (salad, tomatoes, onions, greens, carrots, peppers, green beans, etc)",
  diet_fruit = "Fruits (no juice) (Apples, raisins, bananas, oranges, strawberries, blueberries",
  diet_red_meat = "Red meat (beef, hamburger, pork, lamb)"
)

food_answers <- c(
  "No, I did not consume these products in the last 7 days",
  "Within the past 4 to 7 days", "Within the past 2 to 3 days",
  "Yesterday, 1 to 2 times", "Yesterday, 3 or more times"
)

read_genus <- function(path, ids) {
  source <- read.delim(path, check.names = FALSE, quote = "", comment.char = "")
  genus <- grepl("(^|\\|)g__[^|]+$", source[[1L]])
  names <- source[[1L]][genus]
  columns <- match(paste0(ids, "_profile"), colnames(source))
  stopifnot(length(names) == 187L, !anyDuplicated(names), !anyNA(columns))
  matrix <- t(as.matrix(source[genus, columns, drop = FALSE]))
  storage.mode(matrix) <- "double"
  dimnames(matrix) <- list(ids, names)
  stopifnot(all(is.finite(matrix)), all(matrix >= 0))
  matrix
}

# Read the hash-pinned sparse BIOM 1.0 source in chunks. Parsing the full JSON
# array at once would create millions of temporary R objects.
read_metabolomics <- function(path, ids, feature_row = NULL) {
  con <- gzfile(path, "rb")
  on.exit(close(con), add = TRUE)
  chunk_size <- 4L * 1024L^2L
  read_chunk <- function() rawToChar(readBin(con, "raw", n = chunk_size))
  first <- read_chunk()
  marker <- '"data": ['
  start <- regexpr(marker, first, fixed = TRUE)[1L]
  stopifnot(start > 0L)
  prefix <- paste0(substr(first, 1L, start - 1L), '"data": []')
  header <- jsonlite::fromJSON(paste0(prefix, "}"), simplifyVector = FALSE)
  stopifnot(identical(header$matrix_type, "sparse"),
            identical(unlist(header$shape), c(81867L, 546L)))
  selected_rows <- seq_len(81867L)
  if (!is.null(feature_row)) {
    stopifnot(is.numeric(feature_row), length(feature_row) >= 1L, all(feature_row %in% selected_rows), !anyDuplicated(feature_row))
    selected_rows <- feature_row
  }
  # Linear index matches source order, with samples along the first dimension.
  values <- matrix(0, nrow = 546L, ncol = length(selected_rows))
  buffer <- substr(first, start + nchar(marker), nchar(first))
  last_position <- 0
  entries <- 0
  repeat {
    end <- regexpr("]]", buffer, fixed = TRUE)[1L]
    if (end > 0L) {
      boundary <- end
    } else {
      separators <- gregexpr("],", buffer, fixed = TRUE)[[1L]]
      boundary <- tail(separators, 1L)
      if (boundary < 1L) stop("Truncated or malformed BIOM data")
    }
    tokens <- chartr("[],", "   ", substr(buffer, 1L, boundary))
    triplets <- scan(text = tokens, what = double(), quiet = TRUE)
    stopifnot(length(triplets) > 0L, length(triplets) %% 3L == 0L)
    i <- seq.int(1L, length(triplets), by = 3L)
    feature_index <- triplets[i]
    sample_index <- triplets[i + 1L]
    intensity <- triplets[i + 2L]
    stopifnot(all(feature_index == trunc(feature_index) & feature_index >= 0 & feature_index < 81867L),
              all(sample_index == trunc(sample_index) & sample_index >= 0 & sample_index < 546L),
              all(is.finite(intensity) & intensity >= 0))
    positions <- feature_index * 546L + sample_index + 1L
    stopifnot(positions[1L] > last_position, !is.unsorted(positions, strictly = TRUE))
    if (is.null(feature_row)) {
      values[positions] <- intensity
    } else {
      target <- match(feature_index + 1L, feature_row)
      keep <- !is.na(target)
      values[cbind(sample_index[keep] + 1L, target[keep])] <- intensity[keep]
    }
    last_position <- tail(positions, 1L)
    entries <- entries + length(positions)
    if (end > 0L) break
    next_chunk <- read_chunk()
    if (!nzchar(next_chunk)) stop("Missing BIOM data terminator")
    buffer <- paste0(substr(buffer, boundary + 2L, nchar(buffer)), next_chunk)
  }

  suffix <- substr(buffer, end + 2L, nchar(buffer))
  repeat {
    part <- read_chunk()
    if (!nzchar(part)) break
    suffix <- paste0(suffix, part)
  }
  metadata <- jsonlite::fromJSON(paste0(prefix, suffix))
  stopifnot(nrow(metadata$columns) == 546L, nrow(metadata$rows) == 81867L,
            !anyDuplicated(metadata$columns$id), !anyDuplicated(metadata$rows$id))
  selected <- match(ids, metadata$columns$id)
  stopifnot(!anyNA(selected), entries == 27348904)
  matrix <- values[selected, , drop = FALSE]
  features <- metadata$rows[selected_rows, , drop = FALSE]
  dimnames(matrix) <- list(ids, features$id)
  list(intensity = matrix, features = features)
}
