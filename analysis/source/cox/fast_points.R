# Fixed survival experiment, lambda = 2000, abundance = 0.05, intensity proportional
# to x^2. Reproduce spatstat's 128 x 128 pixel envelope and RNG order directly.
.fast_x2 <- function(a, side = 1) {
    top <- a * (255 / 256)^2
    lmax <- top + 0.05 * (top - a * (1 / 256)^2)
    n <- rpois(1L, lmax * side^2)
    x <- runif(n, 0, side)
    y <- runif(n, 0, side)
    keep <- runif(n) <= a * (x / side)^2 / lmax
    list(x = x[keep], y = y[keep])
}

fast_points <- function(seed, group) {
    set.seed(seed)
    if (group == "null") {
        bg <- .fast_x2(5700)
        target <- .fast_x2(300)
        n0 <- length(bg$x)
        order <- sample.int(n0 + length(target$x))
        return(list(x = c(bg$x, target$x)[order], y = c(bg$y, target$y)[order],
                    immune = order > n0))
    }
    if (group != "clust") stop("Expected group 'null' or 'clust'.")
    cells <- .fast_x2(60, 10)
    x <- cells$x
    y <- cells$y
    n <- length(x)
    # scSpatialSIM uses the observed coordinates in [0,10]^2. Its fixed
    # sd.x and sd.y consume no RNG draws. The off-diagonal is a covariance.
    cx <- runif(25L, 0, 10)
    cy <- runif(25L, 0, 10)
    v <- (10 * .105)^2
    rho <- runif(25L, -v, v)
    d2 <- rep.int(Inf, n)
    for (j in seq_len(25L)) {
        inv <- solve(matrix(c(v, rho[j], rho[j], v), 2L, 2L))
        dx <- x - cx[j]
        dy <- y - cy[j]
        z <- (dx * inv[1L, 1L] + dy * inv[2L, 1L]) * dx +
             (dx * inv[1L, 2L] + dy * inv[2L, 2L]) * dy
        d2 <- pmin.int(d2, z)
    }
    # max(exp(-z)) = exp(-min(z)). The scaling uses all realized cells.
    field <- 0.9 * exp(-d2)
    p <- (field - min(field)) / (max(field) - min(field))
    immune <- rbinom(n, 1L, p) == 1L
    if (mean(immune) > .05) {
        excess <- round((mean(immune) - .05) * n)
        candidates <- which(immune)
        immune[candidates[sample.int(length(candidates), excess)]] <- FALSE
    }
    list(x = x / 10, y = y / 10, immune = immune)
}
