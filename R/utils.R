# Shared argument checks.
check_seed <- function(seed, example = 20261211) {
  if (is.null(seed) || !is.numeric(seed) || length(seed) != 1 ||
    is.na(seed) || seed != round(seed))
    stop("Set `seed` to a whole number (for example seed = ", example,
      ") so that the result can be reproduced.", call. = FALSE)
  invisible(seed)
}

check_R <- function(R) {
  if (!is.numeric(R) || length(R) != 1 || is.na(R) || R < 2 || R != round(R))
    stop("`R` must be a whole number of at least 2.", call. = FALSE)
  invisible(R)
}

check_threshold <- function(threshold) {
  if (!(identical(threshold, "data") || (is.numeric(threshold) &&
    length(threshold) == 1 && !is.na(threshold) && threshold > 0 &&
    threshold < 1)))
    stop("`threshold` must be \"data\" or a number between 0 and 1.",
      call. = FALSE)
  invisible(threshold)
}

check_cores <- function(cores) {
  if (!is.numeric(cores) || length(cores) != 1 || is.na(cores) || cores < 1)
    stop("`cores` must be a whole number of at least 1.", call. = FALSE)
  invisible(cores)
}
