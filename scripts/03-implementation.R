# Practical implementation with JAGS and brms | Olivier Gimenez
# Run sections in order. Optional examples are commented out.

# Setup ----
blue <- "#33658A"
red <- "#C94326"
green <- "#147C75"
cols <- c(blue, red, green)
plot_style <- function() {
  par(mar = c(3.6, 4, 1, 1), mgp = c(2.2, 0.6, 0),
      las = 1, bty = "l", col.axis = blue, col.lab = blue)
}

# Before we start ----
# install.packages(c("rjags", "coda", "posterior", "brms"))

# Before we start ----
library(rjags)
library(brms)

# Write down the model first ----
dat <- data.frame(y = 19L, n = 57L)
dat

# Our benchmark ----
exact <- c(mean = 20/59,
           qbeta(c(.025, .975), 20, 39),
           below = pbeta(.5, 20, 39))
round(exact, 4)

# Translate one line at a time ----
model <- "model {
  y ~ dbin(theta, n)
  theta ~ dbeta(1, 1)
}"

# Where should the chains start? ----
initial <- function(p, seed) {
  list(theta = p, .RNG.name = "base::Mersenne-Twister",
       .RNG.seed = seed)
}
inits <- list(initial(.1, 101), initial(.5, 202),
              initial(.9, 303))

# Compile and adapt ----
con <- textConnection(model)
jm <- jags.model(con, data = as.list(dat),
                 inits = inits, n.chains = 3,
                 n.adapt = 1000, quiet = TRUE)
close(con)

# Burn in, then monitor ----
update(jm, n.iter = 300, progress.bar = "none")
out <- coda.samples(jm, variable.names = "theta",
                    n.iter = 1700, thin = 1,
                    progress.bar = "none")

# What's inside the output? ----
class(out)
length(out)
dim(out[[1]])
head(as.numeric(out[[1]][, "theta"]), 4)

# Keep the chains separate ----
theta_j <- sapply(out, function(chain) {
  as.numeric(chain[, "theta"])
})
dim(theta_j)
round(colMeans(theta_j), 3)

# Where would you look for trouble? ----
par(mfrow = c(1, 1))
plot_style()
par(mfrow = c(1, 2))
matplot(theta_j[1:150, ], type = "l", lty = 1, col = cols,
        xlab = "Retained iteration", ylab = "Survival")
dens <- lapply(1:3, function(i) density(theta_j[,i], from = .1, to = .6))
matplot(dens[[1]]$x, sapply(dens, function(d) d$y),
        type = "l", col = cols, lty = 1:3, lwd = 2,
        xlab = "Survival", ylab = "Density")

# Check the diagnostics ----
diagnose <- function(x) {
  c(Rhat = posterior::rhat(x),
    bulk = posterior::ess_bulk(x),
    tail = posterior::ess_tail(x))
}
round(diagnose(theta_j), 3)

# Now combine the draws ----
describe_theta <- function(x) {
  c(mean = mean(x), quantile(x, c(.025, .975)),
    below = mean(x < .5))
}
draws_j <- as.vector(theta_j)
round(rbind(Exact = exact,
            JAGS = describe_theta(draws_j)), 4)

# A visual check against the exact answer ----
par(mfrow = c(1, 1))
plot_style()
hist(draws_j, probability = TRUE, breaks = 35, main = "",
     border = "white", col = "#B7DADB", xlim = c(.05, .65),
     xlab = "Winter survival probability", ylab = "Density")
curve(dbeta(x, 20, 39), add = TRUE, lwd = 3, col = red)
legend("topright", "Exact posterior", col = red, lwd = 3, bty = "n")

# Transform each draw ----
lambda <- -1 / log(draws_j)
head(cbind(theta = draws_j, lambda), 3)
mean(lambda)
quantile(lambda, c(.025, .975))

# Does the order matter? ----
c(transform_the_mean = -1 / log(mean(draws_j)),
  mean_of_transforms = mean(-1 / log(draws_j)))

# What happens to the uncertainty? ----
par(mfrow = c(1, 1))
plot_style()
par(mfrow = c(1,2))
hist(draws_j, col = blue, border = "white", main = "",
     breaks = 30, xlab = "Survival", ylab = "Draws")
hist(lambda, col = green, border = "white", main = "",
     breaks = 30, xlab = "Mean lifetime (winter units)", ylab = "Draws")

# Your turn. Ask JAGS to do it ----
# model2 <- "model {
#   y ~ dbin(theta, n)
#   theta ~ dbeta(1, 1)
#   lambda <- -1 / log(theta)
# }"

# Start with a familiar formula ----
fit_glm <- glm(cbind(y, n - y) ~ 1, data = dat,
               family = binomial())
coef(fit_glm)
plogis(coef(fit_glm))

# Try it with simulated prior draws ----
set.seed(666)
p1 <- plogis(rlogis(10000, 0, 1))
p2 <- plogis(rnorm(10000, 0, 1.5))

# Try it with simulated prior draws ----
par(mfrow = c(1, 1))
plot_style()
par(mfrow = c(1,2), mar = c(3.6, 3.8, 3.5, 1))
for (i in 1:2) {
  hist(list(p1,p2)[[i]], breaks = seq(0,1,.05), probability = TRUE,
       border = "white", col = cols[i], ylim = c(0, 1.5),
       main = c("Logistic(0, 1)", "Normal(0, 1.5 SD)")[i],
       xlab = "Survival", ylab = "Density")
  abline(h = 1, lty = 2)
}

# Fit the model with Stan ----
fit_b <- brm(
  y | trials(n) ~ 1, data = dat,
  family = binomial("logit"),
  prior = prior(logistic(0, 1), class = "Intercept"),
  chains = 3, iter = 2000, warmup = 300,
  seed = 666, refresh = 0
)

# What did we actually fit? ----
# prior_summary(fit_b)
# summary(fit_b)

# Recover the chains ----
arr <- posterior::as_draws_array(fit_b)
beta <- arr[, , "b_Intercept", drop = TRUE]
theta_b <- plogis(as.matrix(beta))
dim(theta_b)
round(diagnose(theta_b), 3)

# Look beyond R-hat ----
nuts <- nuts_params(fit_b)
sum(nuts$Value[nuts$Parameter == "divergent__"])

# Do both programs agree? ----
draws_b <- as.vector(theta_b)
comparison <- rbind(Exact = exact,
                    JAGS = describe_theta(draws_j),
                    brms = describe_theta(draws_b))
colnames(comparison) <- c("Mean", "2.5%", "97.5%", "P(<0.5)")
round(comparison, 4)

# Compare the whole distribution ----
par(mfrow = c(1, 1))
plot_style()
curve(dbeta(x, 20, 39), from = .1, to = .6, lwd = 3,
      xlab = "Winter survival probability", ylab = "Density",
      ylim = c(0, 7.5))
lines(density(draws_j), col = blue, lty = 2, lwd = 3)
lines(density(draws_b), col = red, lty = 3, lwd = 3)
legend("topright", c("Exact", "JAGS", "brms"),
       col = c("black", blue, red), lty = 1:3, lwd = 3, bty = "n")

# Your turn. Change the prior ----
# fit_normal <- update(
#   fit_b, prior = prior(normal(0, 1.5), class = "Intercept"),
#   seed = 666, refresh = 0
# )
# prior_summary(fit_normal)

# Look at the data first ----
par(mfrow = c(1, 1))
nbchicks <- c(151,105,73,107,113,87,77,108,118,122,112,120,122,89,69,71,
              53,41,53,31,35,14,18)

nbpairs <- c(173,164,103,113,122,112,98,121,132,136,133,137,145,117,
             90,80,67,54,58,39,42,23,23)

temp <- c(15.1,13.3,15.3,13.3,14.6,15.6,13.1,13.1,15.0,11.7,15.3,14.4,
          14.4,12.7,11.7,11.9,15.9,13.4,14.0,13.9,12.9,15.1,13.0)

rain <- c(67,52,88,61,32,36,72,43,92,32,86,28,57,55,66,26,28,96,48,90,86,
           78,87)

plot_style()
par(mfrow = c(1,2))
for (i in 1:2) {
  plot(list(temp,rain)[[i]], nbchicks/nbpairs,
       xlab = c("Temperature", "Rainfall")[i],
       ylab = "Proportion successful", pch = 21,
       cex = sqrt(nbpairs/40), bg = "#A6D7CF", col = blue)
}

# Prepare the covariates ----
storks <- list(N = length(nbpairs), y = nbchicks,
               n = nbpairs, Tz = as.numeric(scale(temp)),
               Rz = as.numeric(scale(rain)))
stopifnot(all(storks$y <= storks$n))

# Extend the JAGS model ----
reg <- "model {
  for (i in 1:N) {
    y[i] ~ dbin(p[i], n[i])
    logit(p[i]) <- a + bT * Tz[i] + bR * Rz[i]
  }
  a  ~ dnorm(0, tau)
  bT ~ dnorm(0, tau)
  bR ~ dnorm(0, tau)
  tau <- 1 / (1.5 * 1.5)
}"

# Sample the regression coefficients ----
seeds <- lapply(inits, function(x) x[c(".RNG.name",
                                       ".RNG.seed")])
con <- textConnection(reg)
js <- jags.model(con, storks, inits = seeds,
                 n.chains = 3, quiet = TRUE)
close(con)
update(js, 1000, progress.bar = "none")
coefs <- coda.samples(js, c("a", "bT", "bR"),
                      4000, progress.bar = "none")

# Check each coefficient ----
by_chain <- function(name) {
  sapply(coefs, function(x) as.numeric(x[, name]))
}
round(sapply(c("a", "bT", "bR"), function(name) {
  diagnose(by_chain(name))
}), 2)

# Check each coefficient ----
# coda::traceplot(coefs)

# What's the probability of a negative slope? ----
d <- as.matrix(coefs)
round(colMeans(d[, c("bT", "bR")] < 0), 3)
round(apply(d, 2, quantile, c(.025, .5, .975)), 3)

# Translate log odds into breeding success ----
p_avg <- plogis(d[, "a"])
p_wet <- plogis(d[, "a"] + d[, "bR"])
change <- 100 * (p_wet - p_avg)
round(quantile(change, c(.025, .5, .975)), 1)

# What would you tell a colleague? ----
par(mfrow = c(1, 1))
plot_style()
hist(change, breaks = 45, col = blue, border = "white",
     xlab = "Change in breeding success (percentage points)",
     xlim = range(change, 0), main = "", ylab = "Draws")
abline(v = 0, lwd = 2, col = red, lty = 2)

# Your turn. Fit the stork model in brms ----
# birds <- as.data.frame(storks[c("y", "n", "Tz", "Rz")])
# fit_storks <- brm(
#   y | trials(n) ~ Tz + Rz, data = birds,
#   family = binomial(),
#   prior = c(prior(normal(0, 1.5), class = "Intercept"),
#             prior(normal(0, 1.5), class = "b")),
#   chains = 3, seed = 666, refresh = 0
# )
