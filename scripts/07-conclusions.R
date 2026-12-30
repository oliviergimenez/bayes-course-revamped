# Conclusions | Olivier Gimenez
# Run sections in order. Optional examples are commented out.

# From a count to a probability ----
a <- 1 + 19
b <- 1 + 38
pbeta(0.40, a, b, lower.tail = FALSE)
qbeta(c(0.025, 0.975), a, b)

# How would you say it in a meeting? ----
par(mar = c(4, 4, 1, 1), las = 1, bty = "l")
x <- seq(0, 0.7, length.out = 701)
y <- dbeta(x, a, b)
plot(x, y, type = "l", lwd = 3, col = "#33658A",
     xlab = "Winter survival probability", ylab = "Posterior density")
i <- x >= 0.4
polygon(c(0.4, x[i], 0.7), c(0, y[i], 0),
        col = "#C94326", border = NA)
abline(v = 0.4, lty = 2)
text(0.54, max(y)*0.45, "16% above 0.40", col = "#AE381E")

# Two different probabilities ----
a / (a + b)

# How much did the prior matter? ----
above <- function(alpha, beta) {
  pbeta(0.4, alpha + 19, beta + 38,
        lower.tail = FALSE)
}
c(uniform = above(1, 1), alternative = above(6, 4))
