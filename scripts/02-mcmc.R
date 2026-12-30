# Markov chain Monte Carlo (MCMC) methods | Olivier Gimenez
# Run sections in order. Optional examples are commented out.

# Setup ----
blue <- "#33658A"
red <- "#C94326"
green <- "#147C75"
cols <- c(blue, red, green, "#804988")
plot_style <- function() {
  par(mar = c(3.6, 4, 1, 1), mgp = c(2.2, 0.6, 0),
      las = 1, bty = "l", col.axis = blue, col.lab = blue)
}

# Where did 20 and 39 come from? ----
y <- 19
n <- 57
a <- 1 + y
b <- 1 + n - y
c(mean = a / (a + b), qbeta(c(.025, .975), a, b))

# Let's put the denominator back ----
num <- function(theta) {
  dbinom(y, n, theta) * dbeta(theta, 1, 1)
}
den <- integrate(num, 0, 1)$value
den

# Does numerical integration work? ----
par(mfrow = c(1, 1))
grid <- seq(0, 1, length.out = 501)
plot_style()
plot(grid, dbeta(grid, a, b), type = "l", lwd = 3,
     col = blue, xlab = "Winter survival probability", ylab = "Density")
j <- seq(1, length(grid), by = 10)
points(grid[j], num(grid[j]) / den, col = red, pch = 1, lwd = 2)
legend("topright", c("Exact beta density", "Numerical solution"),
       col = c(blue, red), lty = c(1, NA), pch = c(NA, 1),
       lwd = 2, bty = "n")

# Could we get away with a sample? ----
set.seed(666)
direct <- rbeta(1000, a, b)
mean(direct)
quantile(direct, c(.025, .975))

# Turn a question into a count ----
sum(direct > .5)
mean(direct > .5)
pbeta(.5, a, b, lower.tail = FALSE)

# Watch a Monte Carlo estimate settle down ----
par(mfrow = c(1, 1))
plot_style()
m <- seq_along(direct)
plot(m, cumsum(direct) / m, type = "l", col = blue,
     xlab = "Independent draws", ylab = "Running mean", lwd = 2)
abline(h = a/(a+b), col = red, lty = 2, lwd = 2)

# Two paths to sunshine ----
P <- matrix(c(.8, .2, .9, .1), 2, byrow = TRUE)
P %*% P

# How long does today's weather matter? ----
par(mfrow = c(1, 1))
plot_style()
sun <- matrix(NA_real_, 7, 2)
M <- diag(2)
for (i in 1:7) {
  sun[i, ] <- M[, 1]
  M <- M %*% P
}
matplot(0:6, sun, type = "b", pch = c(16, 1), col = cols[1:2],
        lwd = 2, xlab = "Days ahead", ylab = "Probability of sunshine")
abline(h = 9/11, col = green, lty = 3)
legend("bottomright", c("Sunny today", "Rainy today"),
       col = cols[1:2], pch = c(16, 1), lty = 1:2, bty = "n")

# A walk through the posterior ----
par(mfrow = c(1, 1))
plot_style()
plot(grid, dbeta(grid, a, b), type = "l", lwd = 3, col = blue,
     xlim = c(.05, .65), xlab = "Winter survival probability",
     ylab = "Posterior density")
x <- c(.20, .30, .58)
points(x, dbeta(x, a, b), pch = 19, col = c(blue, green, red), cex = 1.4)
text(x, dbeta(x, a, b), c("Current", "A", "B"), pos = 3)

# Keep survival between zero and one ----
qlogis(.2)
plogis(qlogis(.2))

# Propose a move in R ----
move <- function(x, away = 1) {
  logitx <- qlogis(x)
  plogis(logitx + rnorm(1, 0, away))
}

# Write the target in R ----
posterior <- function(x, p) {
  dbinom(x, n, p, log = TRUE) +
    dbeta(p, 1, 1, log = TRUE)
}

# One step of the algorithm ----
step_once <- function(current, away) {
  candidate <- move(current, away)
  log_R <- posterior(y, candidate) - posterior(y, current)
  if (runif(1) < exp(log_R)) candidate else current
}

# Repeat and store ----
metropolis <- function(steps, inits = .5, away = 1) {
  stopifnot(steps >= 2, inits > 0, inits < 1, away > 0)
  theta <- numeric(steps)
  theta[1] <- inits
  for (i in 2:steps) {
    theta[i] <- step_once(theta[i - 1], away)
  }
  theta
}

# Our first chain ----
set.seed(666)
first <- metropolis(100, inits = .2)
round(first[1:8], 3)

# Our first chain ----
par(mfrow = c(1, 1))
plot_style()
plot(first, type = "o", pch = 16, cex = .5, col = blue,
     xlab = "Iteration", ylab = "Winter survival")

# How much of the start should we discard? ----
par(mfrow = c(1, 1))
set.seed(42)
cold <- metropolis(300, .99, .35)
plot_style()
plot(cold, type = "l", col = blue, lwd = 1.6, ylim = c(0, 1),
     xlab = "Iteration", ylab = "Winter survival")
abline(h = a/(a+b), col = red, lty = 2)

# Four chains, four starting values ----
set.seed(1234)
starts <- c(.01, .2, .8, .99)
chains <- sapply(starts, function(p) {
  metropolis(6000, inits = p, away = .6)
})
dim(chains)

# Do they explore the same region? ----
par(mfrow = c(1, 1))
plot_style()
par(mfrow = c(1, 2))
for (idx in list(1:100, 5501:5600)) {
  matplot(idx, chains[idx, ], type = "l", col = cols, lty = 1,
          ylim = c(0, 1), xlab = "Iteration", ylab = "Survival")
}

# Burn-in and sampling ----
keep <- chains[1001:6000, ]
round(colMeans(keep), 3)

# Check the chains in R ----
# # Rows are iterations, columns are chains
# posterior::rhat(keep)
# posterior::ess_bulk(keep)
# posterior::ess_tail(keep)

# Try three proposal scales ----
set.seed(666)
scales <- c(.1, 1, 10)
walks <- sapply(scales, function(s) {
  metropolis(3500, inits = .1, away = s)[501:3500]
})
round(colMeans(diff(walks) != 0), 2)

# Which chain mixes best? ----
par(mfrow = c(1, 1))
panel <- function() {
  plot_style()
  par(mfrow = c(1, 3), mar = c(3.7, 3.4, 3.8, .6), cex = .9)
}
panel()
for (i in 1:3) {
  plot(walks[1:300, i], type = "l", col = cols[i],
       ylim = c(.1, .6), xlab = "Iteration", ylab = "Survival",
       main = paste("Proposal SD", scales[i]))
}

# How long does a chain remember? ----
panel()
for (i in 1:3) {
  acf(walks[, i], lag.max = 40, ylim = c(-.15, 1), ci = 0,
      col = cols[i], lwd = 2, main = paste("Proposal SD", scales[i]))
}

# Estimate precision with batches ----
batch_se <- function(x) {
  means <- colMeans(matrix(x, nrow = 100))
  sd(means) / sqrt(length(means))
}
se <- apply(walks, 2, batch_se)
round(rbind(scale = scales, MCSE = se,
            ESS = apply(walks, 2, var) / se^2), 4)

# Did we recover the right distribution? ----
par(mfrow = c(1, 1))
plot_style()
hist(as.vector(keep), breaks = 45, probability = TRUE,
     col = "#B7DADB", border = "white", main = "", xlim = c(0, .7),
     xlab = "Winter survival probability", ylab = "Density")
lines(grid, dbeta(grid, a, b), col = red, lwd = 3)
legend("topright", "Exact posterior", col = red, lty = 1, lwd = 3, bty = "n")

# Check more than the mean ----
summ <- function(x) {
  c(mean(x), quantile(x, c(.025, .975)), mean(x > .5))
}
exact <- c(a/(a+b), qbeta(c(.025, .975), a, b),
           pbeta(.5, a, b, lower.tail = FALSE))
tab <- rbind(Exact = exact, Direct = summ(direct),
             MCMC = summ(keep))
colnames(tab) <- c("Mean", "2.5%", "97.5%", "Pr(>0.5)")
round(tab, 4)

# Two kinds of uncertainty ----
c(posterior_sd = sd(keep),
  mcse_mean = sd(colMeans(keep)) / sqrt(ncol(keep)))
