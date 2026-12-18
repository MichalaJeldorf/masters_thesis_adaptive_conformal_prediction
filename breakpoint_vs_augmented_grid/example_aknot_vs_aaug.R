## Example with 11 calib obs

# Breakpoint grid

print(exp(2.5 * 0.7) / (exp(2.5 * 0.7) + 4 * exp(0.25 * 0.7) + 6 * exp(3 * 0.7))) # estimated miscoverage rate when a=0.7
print((4 * exp(0.25 * 0.95)) / (4 * exp(0.25 * 0.95) + 6 * exp(3 * 0.95))) # estimated miscoverage rate when a=0.7

# Full grid

target_alpha <- 0.1

T_event <- c(0.2, rep(0.85, 4), rep(0.95, 6))
C_cens <- c(0.7, rep(1, 10))
lambda <- c(2.5, rep(0.25, 4), rep(3, 6))

alpha_hat <- function(a) {
    vapply(a, function(x) {
        weight <- exp(lambda * x)

        retained <- C_cens >= x
        miscovered <- (T_event < x) & retained

        den <- sum(weight[retained])

        if (den == 0) {
            return(1)
        }

        sum(weight[miscovered]) / den
    }, numeric(1))
}

alpha_interior <- function(a) {
    1 / (1 + 4 * exp(-2.25 * a) + 6 * exp(0.5 * a)) # for a \in (0.2,0.7)
}

alpha_interior_prime <- function(a) {
    (9 * exp(-2.25 * a) - 3 * exp(0.5 * a)) /
        (1 + 4 * exp(-2.25 * a) + 6 * exp(0.5 * a))^2 # for a \in (0.2,0.7)
}

a_star <- uniroot(
    function(a) alpha_interior_prime(a) - 0,
    interval = c(0.2, 0.7),
    tol = 1e-13
)$root # the a that solves alpha_interior_prime = 0

print(a_star)

N_astar <- (9 * exp(-2.25 * a_star) - 3 * exp(0.5 * a_star)) # = 0

print(N_astar)

alpha_at_star <- alpha_hat(a_star)

print(alpha_at_star)

first_crossing <- uniroot(
    function(a) alpha_interior(a) - target_alpha,
    interval = c(0.2, a_star),
    tol = 1e-13
)$root # the a that solves estimated miscoverage rate = alpha

print(first_crossing)
