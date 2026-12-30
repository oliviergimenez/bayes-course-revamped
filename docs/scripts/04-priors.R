# Prior distributions | Olivier Gimenez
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

# How strong is “almost all”? ----
a <- c(1, 5, 20)
b <- c(1, 5, 1)
labels_ab <- sprintf("Beta(%d, %d)", a, b)
round(cbind(mean = a/(a+b),
            above_90 = pbeta(.9, a, b, lower.tail = FALSE)), 3)

# Check your answers in R ----
update_beta <- function(y, n) {
  A <- a + y
  B <- b + n - y
  data.frame(prior = labels_ab, A, B,
             mean = round(A/(A+B), 3),
             below_half = round(pbeta(.5, A, B), 4))
}
update_beta(2, 6)

# Now use the full sample ----
update_beta(19, 57)

# Six analyses in one figure ----
par(mfrow = c(1, 1))
plot_style()
par(mfrow = c(2,3), mar = c(2.2,2.6,2.2,.5),
    mgp = c(1.3,.4,0), cex = .75)
grid <- seq(0, 1, length.out = 501)
for (n in c(6,57)) for (i in seq_along(a)) {
  y <- n/3
  pre <- dbeta(grid, a[i], b[i])
  post <- dbeta(grid, a[i]+y, b[i]+n-y)
  plot(grid, post, type = "l", lwd = 2.5, col = blue,
       xlab = "", ylab = "", ylim = c(0, max(pre,post)*1.04))
  title(paste0(y, "/", n, "   ", labels_ab[i]), line = .4)
  lines(grid, pre, col = red, lty = 2, lwd = 2)
  abline(v = 1/3, lty = 3)
}

# How quickly does the prior lose weight? ----
par(mfrow = c(1, 1))
plot_style()
sizes <- 1:150
weights <- sapply(a+b, function(k) k/(k+sizes))
matplot(sizes, weights, type = "l", col = cols, lty = 1:3, lwd = 3,
        xlab = "Number of coypus monitored", ylab = "Prior weight")
abline(v = c(6,57), lty = 3)
legend("topright", labels_ab, lty = 1:3, lwd = 3, col = cols, bty = "n")

# Your turn. A different baseline ----
# for (k in c(.5, 2)) {
#   print(qbeta(c(.025, .5, .975), 19+k, 38+k))
# }

# Seven years of observations ----
# Gilbert Marzolin's dipper data, 1981-1987.
# Source: oliviergimenez/bayesian-stats-with-R, slides/dat/dipper.dat
histories <- c(
  "0000001","0000010","0000011","0000100","0000110","0000111",
  "0001000","0001001","0001011","0001100","0001110","0001111",
  "0010000","0010110","0011000","0011100","0011110","0011111",
  "0100000","0110000","0110110","0111000","0111100","0111110",
  "0111111","1000000","1010000","1100000","1101110","1111000",
  "1111100","1111110")
freq <- c(39,23,23,16,9,16,16,2,1,11,7,8,29,1,12,6,
          2,2,29,11,1,2,3,1,2,9,2,6,1,2,1,1)
birds <- t(vapply(strsplit(rep(histories, freq), ""),
                  as.integer, integer(7)))
# Integrate the constant CJS likelihood over detection p.
# chi[k] is the probability of never being seen in k remaining years.
cjs <- function(K, m = 500) {
  h <- birds[, seq_len(K)]
  h <- h[rowSums(h[, 1:(K-1), drop = FALSE]) > 0, ]
  first <- max.col(h, ties.method = "first")
  last <- max.col(h, ties.method = "last")
  seen <- sum(h) - nrow(h)
  span <- sum(last - first)
  phi <- (seq_len(m) - .5) / m
  p <- phi
  ll <- vapply(phi, function(f) {
    logL <- span*log(f) + seen*log(p) + (span-seen)*log1p(-p)
    chi <- 1
    for (k in 1:(K-1)) {
      chi <- 1 - f + f*(1-p)*chi
      logL <- logL + sum(last == K-k)*log(chi)
    }
    logL
  }, numeric(m))
  marginal <- colSums(exp(ll - max(ll)))
  w <- cbind(uniform = marginal,
             external = marginal * dnorm(phi, .57, .075))
  w <- sweep(w, 2, colSums(w), "/")
  t(apply(w, 2, function(v) {
    q <- sapply(c(.025,.975), function(u) phi[which(cumsum(v)>=u)[1]])
    c(mean = sum(phi*v), lower = q[1], upper = q[2])
  }))
}
dip <- rbind(cjs(7), cjs(3))
rownames(dip) <- c("7 yr, uniform", "7 yr, external",
                   "3 yr, uniform", "3 yr, external")

# Seven years of observations ----
round(dip[1:2, ], 3)

# What if we'd stopped in 1983? ----
round(dip[3:4, ], 3)
width <- dip[, "upper"] - dip[, "lower"]
round(100 * (1 - width[4]/width[3]), 1)

# The same prior in two studies ----
par(mfrow = c(1, 1))
plot_style()
par(mar = c(3.6, 8, 1, 1))
pos <- c(5,4,2,1)
cc <- c(blue,red,blue,red)
plot(dip[,1], pos, xlim = c(.4,1), ylim = c(.5,5.5), yaxt = "n",
     xlab = "Annual apparent survival", ylab = "", pch = 19,
     col = cc, cex = 1.4)
axis(2, at = pos, labels = rownames(dip), tick = FALSE, cex.axis = .85)
segments(dip[,2], pos, dip[,3], pos, col = cc, lwd = 3)
abline(v = .57, lty = 3)

# A normal distribution for a probability? ----
mu <- .57
sigma <- .075
outside <- function(m, s) {
  pnorm(0, m, s) + pnorm(1, m, s, lower.tail = FALSE)
}
outside(mu, sigma)
outside(.95, sigma)

# From two moments to two shapes ----
beta_shapes <- function(m, s) {
  stopifnot(m > 0, m < 1, s > 0, s^2 < m*(1-m))
  k <- m*(1-m)/s^2 - 1
  c(a = m*k, b = (1-m)*k)
}
ab <- beta_shapes(mu, sigma)
round(ab, 2)

# Did we get what we asked for? ----
set.seed(666)
phi <- rbeta(50000, ab[1], ab[2])
round(c(mean = mean(phi), sd = sd(phi)), 3)
quantile(phi, c(.025, .975))

# Same moments, slightly different shapes ----
par(mfrow = c(1, 1))
plot_style()
curve(dbeta(x, ab[1], ab[2]), .25,.88, col = blue, lwd = 3,
      xlab = "Annual survival", ylab = "Prior density")
curve(dnorm(x, mu, sigma), add = TRUE, col = red, lty = 2, lwd = 3)
legend("topright", c("Beta", "Normal"), col = cols, lty = 1:2,
       lwd = 3, bty = "n")

# Translate the interval into a normal prior ----
lo <- -.15
hi <- .25
m <- (lo + hi)/2
s <- (hi - lo)/(2*qnorm(.90))
c(mean = m, sd = s)
pnorm(hi, m, s) - pnorm(lo, m, s)

# Ask the expert a second question ----
par(mfrow = c(1, 1))
plot_style()
xx <- seq(m-4*s, m+4*s, length.out=601)
yy <- dnorm(xx,m,s)
plot(xx,yy,type="n",xlab="Effect of body mass on log odds",ylab="Density")
sel <- xx>=lo & xx<=hi
polygon(c(lo,xx[sel],hi),c(0,yy[sel],0), col="#A6D7CF",border=NA)
lines(xx,yy,col=blue,lwd=3)
abline(v=0,col=red,lty=2,lwd=2)
text(.07,1.1,"80%")

# Check by simulation ----
set.seed(123)
B <- 50000
wide <- plogis(rnorm(B, 0, 10))
weak <- plogis(rnorm(B, 0, 1.5))
flat <- plogis(rlogis(B, 0, 1))
extreme <- function(x) mean(x < .01 | x > .99)
round(sapply(list(wide, weak, flat), extreme), 3)

# Three priors on the same survival scale ----
par(mfrow = c(1, 1))
panel <- function() {
  plot_style()
  par(mfrow = c(1,3), mar = c(3.6,3.8,3.4,.6), cex=.9)
}
panel()
names_p <- c("Normal SD 10", "Normal SD 1.5", "Logistic scale 1")
ps <- list(wide, weak, flat)
for (i in 1:3) {
  hist(ps[[i]], probability = TRUE, breaks = seq(0,1,.05),
       xlab = "Survival", ylab = "Density", col = cols[i],
       main = names_p[i], border = "white")
  abline(h = 1,lty = 2)
}

# Why do the extremes pile up? ----
par(mfrow = c(1, 1))
plot_style()
curve(plogis(x), -20, 20, lwd = 3, col = blue,
      xlab = "Log odds", ylab = "Survival")
abline(v = qlogis(c(.01,.99)), col = red, lty = 2)
points(c(-10,0,10),plogis(c(-10,0,10)),pch = 19,col = green)

# From probabilities to animals ----
counts <- lapply(ps, function(p) rbinom(B, 57, p))
all_or_none <- function(y) mean(y == 0 | y == 57)
round(sapply(counts, all_or_none), 3)

# What would we see in the field? ----
panel()
for (i in 1:3) {
  freq_y <- tabulate(counts[[i]]+1, nbins = 58)/B
  plot(0:57, freq_y, ylim=c(0,max(freq_y)), type="h", lwd=2, col=cols[i],
       xlab="Survivors out of 57",ylab="Probability",
       main=names_p[i])
}

# A quick check we can do by hand ----
c(exact = 2/58, simulated = all_or_none(counts[[3]]))

# Your turn. Bring back the storks ----
# intercept <- rnorm(B, 0, 1.5)
# slope <- rnorm(B, 0, 1.5)
# p_dry <- plogis(intercept - 2*slope)
# p_wet <- plogis(intercept + 2*slope)
# mean(abs(p_wet - p_dry) > .8)
