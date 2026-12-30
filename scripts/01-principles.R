# The Bayesian approach | Olivier Gimenez
# Run sections in order. Optional examples are commented out.

# Setup ----
n <- 57
y <- 19
grid <- seq(0, 1, length.out = 1201)
blue <- "#33658A"
red <- "#C94326"
green <- "#147C75"
plot_style <- function() {
  par(mar = c(3.6, 4, 1, 1), mgp = c(2.2, 0.6, 0),
      las = 1, bty = "l", col.axis = blue, col.lab = blue)
}

# Back to the Lez ----
n <- 57  # tagged at the start of winter
y <- 19  # known to be alive in spring
y / n

# What does the model predict? ----
par(mfrow = c(1, 1))
plot_style()
par(mfrow = c(2, 3), mar = c(2.6, 2.8, 2, 0.5), cex = 0.86)
for (N in c(1, n)) for (p in c(.2, .5, .8)) {
  k <- 0:N
  plot(k, dbinom(k, N, p), type = "h", col = blue,
       lwd = if (N == 1) 9 else 2, xlab = "", ylab = "",
       xaxt = "n", xlim = c(-.1, N + .1),
       ylim = c(0, if (N == 1) 1 else .15),
       main = bquote(n == .(N) ~ "," ~ theta == .(p)))
  axis(1, if (N == 1) 0:1 else seq(0, 50, 10))
}

# One function in R, two questions ----
dbinom(x = c(15, 19, 28), size = n, prob = 0.5)

# One function in R, two questions ----
dbinom(x = y, size = n, prob = c(0.2, 1/3, 0.5))

# Same expression, different horizontal axis ----
par(mfrow = c(1, 1))
plot_style()
par(mfrow = c(1, 2))
k <- 0:n
plot(k, dbinom(k, n, .5), type = "h", lwd = 2, col = blue,
     xlab = "Survivors", ylab = "Probability")
points(y, dbinom(y, n, .5), col = red, pch = 19)
plot(grid, dbinom(y, n, grid), type = "l", lwd = 3, col = blue,
     xlab = "Survival probability", ylab = "Likelihood")
points(.5, dbinom(y, n, .5), col = red, pch = 19)

# Find the peak in R ----
grid <- seq(0, 1, length.out = 1201)
likelihood <- dbinom(y, n, grid)
grid[which.max(likelihood)]

# Find the peak in R ----
fit <- optimize(function(p) dbinom(y, n, p),
                interval = c(0, 1), maximum = TRUE)
fit$maximum

# You may have fitted this model before ----
fit <- glm(cbind(y, n - y) ~ 1, family = binomial())
coef(fit)
plogis(coef(fit))

# Six possible priors for survival ----
par(mfrow = c(1, 1))
plot_style()
par(mfrow = c(2, 3), mar = c(2.5, 2.5, 2, .5), cex = .85)
x <- grid[grid > 0 & grid < 1]
for (ab in list(c(1,1), c(2,1), c(1,2), c(2,2),
                c(10,10), c(.8,.8))) {
  plot(x, dbeta(x, ab[1], ab[2]), type = "l", lwd = 3,
       col = green, xlab = "", ylab = "", ylim = c(0, 4),
       main = sprintf("Beta(%g, %g)", ab[1], ab[2]))
}

# Where did the likelihood peak go? ----
par(mfrow = c(1, 1))
plot_style()
plot(grid, dbeta(grid, 20, 39), type = "l", col = blue,
     lwd = 3, xlab = "Winter survival probability", ylab = "Density")
abline(h = 1, col = green, lty = 2, lwd = 2)
abline(v = y/n, col = red, lty = 3, lwd = 2)
legend("topright", c("Posterior", "Uniform prior", "MLE"),
       col = c(blue, green, red), lty = 1:3, lwd = 2, bty = "n")

# Back to our bet ----
pbeta(0.5, 20, 39)
qbeta(c(0.025, 0.975), 20, 39)

# Same proportion, different evidence ----
par(mfrow = c(1, 1))
plot_style()
plot(grid, dbeta(grid, 20, 39), type = "l", lwd = 3, col = blue,
     xlab = "Winter survival probability", ylab = "Posterior density")
lines(grid, dbeta(grid, 2, 3), col = red, lty = 2, lwd = 3)
abline(v = .5, lty = 3)
legend("topright", c("19 out of 57", "1 out of 3"),
       lty = 1:2, col = c(blue, red), lwd = 3, bty = "n")

# Your turn in R ----
# a <- 10
# b <- 10
# (a + y) / (a + b + n)
# pbeta(0.5, a + y, b + n - y)
