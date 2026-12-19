## Group by family among children with observed age-11 outcomes.
family_folds <- function(family, observed, seed) {
    stopifnot(length(family) == length(observed), !anyNA(family),
              !anyNA(observed), sum(observed) >= 5L)

    set.seed(seed + 1L)

    obs <- unname(which(observed))
    n <- length(obs)
    # Keep the original five fold sizes for the 452 assessed children.
    target <- if (n == 452L) c(90L, 90L, 90L, 90L, 92L) else
        n %/% 5L + as.integer(seq_len(5L) > 5L - n %% 5L)
    idx <- match(family[obs], unique(family[obs]))
    size <- tabulate(idx)
    single <- which(size == 1L)
    multi <- which(size > 1L)
    ns <- length(single)
    if (max(size) > max(target))
        stop("A family exceeds the largest fold.", call. = FALSE)

    # Sample intact families, weighting each allocation by the number of
    # ways to fill the remaining places with single children.
    balanced <- ns %/% 5L + as.integer(seq_len(5L) <= ns %% 5L)
    log_bound <- sum(lfactorial(balanced))
    for (attempt in seq_len(10000L)) {
        proposal <- sample.int(5L, length(multi), replace = TRUE)
        slots <- target - tabulate(rep(proposal, times = size[multi]), nbins = 5L)
        if (any(slots < 0L) ||
            log(stats::runif(1L)) > log_bound - sum(lfactorial(slots))) next
        labels <- integer(length(size))
        labels[multi] <- proposal
        labels[single] <- rep(seq_len(5L), times = slots)[sample.int(ns)]
        folds <- lapply(seq_len(5L), function(i) {
            test <- obs[labels[idx] == i]
            excluded <- family %in% family[test]
            donors <- which(!excluded)
            train <- donors[observed[donors]]
            list(train = train, test = test, donors = donors)
        })
        for (f in folds) {
            stopifnot(!any(family[f$test] %in% family[f$donors]))
        }
        stopifnot(identical(sort(unlist(lapply(folds, "[[", "test"))), obs))
        return(folds)
    }
    stop("Unable to allocate intact families within the requested fold sizes.")
}
