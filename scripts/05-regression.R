# Regression and model comparison | Olivier Gimenez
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

# Build a population in R ----
set.seed(666)
n <- 100
x <- rnorm(n)
y <- 0.1 + x + rnorm(n, sd = 0.5)
dat <- data.frame(x, y)
head(dat, 3)

# Before fitting anything ----
par(mfrow = c(1, 1))
scatter <- function() {
  plot_style()
  plot(dat$x, dat$y, pch = 16, col = blue,
       xlab = "Moisture index", ylab = "Growth index")
}
scatter()

# A line and a cloud of observations ----
scatter()
abline(.1, 1, col = red, lwd = 3)
abline(.1 - 1.96*.5, 1, lty = 2, col = green, lwd = 2)
abline(.1 + 1.96*.5, 1, lty = 2, col = green, lwd = 2)

# Draw 100 possible regression lines ----
par(mfrow = c(1, 1))
set.seed(51)
plot_style()
par(mfrow = c(1,2), mar = c(3.5,4,3.5,.7), cex = .9)
for (s in c(100,1.5)) {
  cf <- matrix(rnorm(200, sd = s), 2)
  plot(c(-2,2), c(-6,6), type="n", xlab="Moisture", ylab="Mean growth",
       main=paste("Coefficient SD",s))
  for (j in 1:100) abline(cf[1,j], cf[2,j], col="#33658A70")
  abline(h=0, lty=2)
}

# How much scatter do we expect? ----
qexp(c(.5, .95), rate = 1)
pexp(2, rate = 1, lower.tail = FALSE)

# A prior predictive check at a wet site ----
set.seed(52)
B <- 10000
b0 <- rnorm(B, 0, 1.5)
b1 <- rnorm(B, 0, 1.5)
s <- rexp(B, 1)
wet <- rnorm(B, b0 + 2*b1, s)
quantile(wet, c(.025, .5, .975))

# Why write the intercept explicitly? ----
library(brms)
pri <- c(prior(normal(0, 1.5), class = "b"),
         prior(exponential(1), class = "sigma"))

# Fit the regression ----
fit_x <- brm(
  y ~ 0 + Intercept + x, data = dat,
  family = gaussian(), prior = pri,
  chains = 3, iter = 2000, warmup = 1000,
  seed = 666, refresh = 0
)

# Did the sampler behave? ----
check_fit <- function(fit) {
  draws <- posterior::as_draws_array(fit)
  pars <- grep("^(b_|sigma$)", dimnames(draws)[[3]])
  t(sapply(pars, function(j) {
    z <- draws[, , j, drop = TRUE]
    c(Rhat = posterior::rhat(z),
      bulk = posterior::ess_bulk(z),
      tail = posterior::ess_tail(z))
  }))
}
round(check_fit(fit_x), 3)

# What did we learn about the slope? ----
post <- as.data.frame(fit_x)
summary3 <- function(z) {
  c(mean = mean(z), quantile(z, c(.025, .975)))
}
vars <- c("b_Intercept", "b_x", "sigma")
round(t(sapply(post[vars], summary3)), 3)
mean(post$b_x > .8)

# Translate the likelihood ----
library(rjags)
model <- "model {
  for (i in 1:n) {
    mu[i] <- b0 + b1 * x[i]
    y[i] ~ dnorm(mu[i], tau)
  }
  b0 ~ dnorm(0, 1 / pow(1.5, 2))
  b1 ~ dnorm(0, 1 / pow(1.5, 2))
  sigma ~ dexp(1)
  tau <- 1 / pow(sigma, 2)
}"

# Compile and sample ----
init <- lapply(1:3, function(j) {
  list(b0 = j-2, b1 = j-2, sigma = j/2,
       .RNG.name = "base::Mersenne-Twister",
       .RNG.seed = 666+j)
})
con <- textConnection(model)
jm <- jags.model(con, data = list(n=n, x=x, y=y),
                 inits = init, n.chains = 3, quiet = TRUE)
close(con)
update(jm, 1000, progress.bar = "none")
out <- coda.samples(jm, c("b0","b1","sigma"), 1000,
                    progress.bar = "none")

# Were the results reproducible across samplers? ----
j <- as.matrix(out)
j <- j[, c("b0","b1","sigma")]
jcheck <- sapply(colnames(j), function(v) {
  posterior::rhat(sapply(out, function(m) m[, v]))
})
round(jcheck, 3)
round(t(apply(j, 2, summary3)), 3)

# What would we get with maximum likelihood? ----
ols <- lm(y ~ x, data = dat)
sigma_ml <- sqrt(mean(resid(ols)^2))
est <- rbind(Truth = c(.1, 1, .5),
             ML = c(unname(coef(ols)), sigma_ml),
             JAGS = unname(colMeans(j)),
             brms = unname(colMeans(post[vars])))
colnames(est) <- c("Intercept", "Slope", "Residual SD")
round(est, 3)

# Compare intervals as well as estimates ----
par(mfrow = c(1, 1))
plot_style()
par(mfrow=c(1,2), mar=c(3.6,4.4,3.5,1), cex=.9)
for (k in 1:2) {
  ci <- rbind(confint(ols)[k,], quantile(j[,k], c(.025,.975)),
              quantile(post[[vars[k]]], c(.025,.975)))
  plot(est[2:4,k], 3:1, xlim=range(ci,est[1,k]), ylim=c(.5,3.5),
       yaxt="n", xlab="Estimate", ylab="", col=cols,pch=19,
       main=colnames(est)[k])
  axis(2,at=3:1,labels=c("ML","JAGS","brms"),tick=FALSE)
  segments(ci[,1],3:1,ci[,2],3:1,col=cols,lwd=2)
  abline(v=est[1,k],lty=3)
}

# One line per posterior draw ----
scatter()
set.seed(53)
for (i in sample(nrow(post), 75)) {
  abline(post$b_Intercept[i], post$b_x[i], col="#147C7525")
}
abline(.1, 1, col=red,lwd=2,lty=2)
abline(v=1,lty=3)

# From a line to a plant ----
set.seed(54)
mu1 <- post$b_Intercept + post$b_x
new1 <- rnorm(length(mu1), mu1, post$sigma)
round(rbind(Mean = summary3(mu1),
            New_plant = summary3(new1)), 3)

# Let brms do the work ----
newdat <- data.frame(x = seq(-2, 2, length.out = 81))
mu <- posterior_epred(fit_x, newdata = newdat)
pred <- posterior_predict(fit_x, newdata = newdat)
dim(pred)

# Which band would you show a field team? ----
scatter()
band <- function(z, colour) {
  q <- apply(z, 2, quantile, c(.025, .975))
  polygon(c(newdat$x,rev(newdat$x)),c(q[1,],rev(q[2,])),
          border=NA,col=colour)
}
band(pred,"#33658A37")
band(mu,"#147C75A0")
lines(newdat$x,colMeans(mu),col=green,lwd=2)
points(x,y,pch=16,cex=.65,col=blue)
legend("topleft",c("New plant","Mean growth"),
       fill=c("#CFDDE5","#58A79F"),bty="n",cex=.85)

# Could our model have generated these data? ----
set.seed(55)
rep_x <- posterior_predict(fit_x)
dim(rep_x)

# Compare the distributions ----
par(mfrow = c(1, 1))
overlay <- function(reps) {
  plot_style()
  plot(density(y),type="n",xlim=c(-4,4),ylim=c(0,.52),
       xlab="Growth index",ylab="Density")
  for (i in 1:40) lines(density(reps[i,]),col="#33658A50")
  lines(density(y),col=red,lwd=3)
}
overlay(rep_x)

# Choose a statistic to check ----
mean_check <- function(reps) {
  mean(rowMeans(reps) >= mean(y))
}
mean_check(rep_x)

# A deliberate competitor ----
fit_0 <- brm(
  y ~ 0 + Intercept, data = dat,
  family = gaussian(), prior = pri,
  chains = 3, iter = 2000, warmup = 1000,
  seed = 666, refresh = 0
)

# Can you spot the missing predictor? ----
set.seed(56)
rep_0 <- posterior_predict(fit_0)
overlay(rep_0)

# Ask a harder question ----
checks <- function(z) {
  c(mean_check = mean_check(z),
    cor_check = mean(drop(cor(x, t(z))) >= cor(x,y)))
}
round(rbind(Moisture = checks(rep_x),
            Intercept = checks(rep_0)), 3)

# Same average, very different pattern ----
par(mfrow = c(1, 1))
plot_style()
par(mfrow=c(1,2),mar=c(3.5,3.6,3.5,.5),cex=.9)
for (i in 1:2) {
  z <- list(rep_x, rep_0)[[i]]
  hist(drop(cor(x,t(z))), breaks=25, main=c("With moisture","Intercept only")[i],
       xlim=if (i==1) c(.72,1) else c(-.45,1),col=blue,border="white",
       xlab="Correlation",ylab="Replicates")
  abline(v=cor(x,y),lwd=3,col=red)
}

# A familiar starting point ----
ols0 <- lm(y ~ 1, data = dat)
AIC(ols, ols0)

# Calculate DIC from the JAGS draws ----
deviance_at <- function(v) {
  mu <- v[1] + v[2]*x
  -2 * sum(dnorm(y, mu, v[3], log = TRUE))
}
Dbar <- mean(apply(j, 1, deviance_at))
Dhat <- deviance_at(colMeans(j))
pD <- Dbar - Dhat
round(c(pD = pD, DIC = Dhat + 2*pD), 2)

# Keep one log likelihood per plant ----
ll <- log_lik(fit_x)
ll0 <- log_lik(fit_0)
dim(ll)
round(ll[1:3, 1:4], 2)

# Try it on the first plant ----
z <- ll[, 1]
c(log_mean_density = log(mean(exp(z))),
  mean_log_density = mean(z),
  penalty = var(z))

# WAIC for both models ----
wx <- loo::waic(ll)
w0 <- loo::waic(ll0)
waic_row <- function(w) {
  c(WAIC = w$estimates["waic", "Estimate"],
    flagged = sum(w$pointwise[, "p_waic"] > .4))
}
rbind(moisture = waic_row(wx), intercept = waic_row(w0))

# Why score a whole distribution? ----
dnorm(1, mean = 1, sd = c(.5, 2), log = TRUE)
dnorm(3, mean = 1, sd = c(.5, 2), log = TRUE)

# Fit once, assess each omission ----
lx <- loo(fit_x)
l0 <- loo(fit_0)
loo_row <- function(obj) {
  c(elpd = obj$estimates["elpd_loo", "Estimate"],
    LOOIC = obj$estimates["looic", "Estimate"],
    max_k = max(loo::pareto_k_values(obj)))
}
round(rbind(moisture = loo_row(lx),
            intercept = loo_row(l0)), 2)

# Look at all the Pareto k values ----
par(mfrow = c(1, 1))
plot_style()
ks <- cbind(loo::pareto_k_values(lx),loo::pareto_k_values(l0))
threshold <- min(1 - 1/log10(nrow(ll)), .7)
matplot(ks, pch=c(16,1),col=cols[1:2],cex=.8,ylim=range(ks,.8),
        xlab="Plant",ylab="Pareto k")
abline(h=threshold,lty=2,lwd=2)
legend("topright", c("Moisture","Intercept only"),col=cols[1:2],
       pch=c(16,1),bty="n",horiz=TRUE,cex=.8)

# What if a plant exceeds the threshold? ----
# loo::pareto_k_ids(lx)
# loo(fit_x, reloo = TRUE)
# kfold(fit_x, K = 10)

# Read the comparison in pairs ----
cmp <- loo::loo_compare(list(moisture = lx,
                             intercept = l0))
print(cmp)

# Which plants benefit most? ----
par(mfrow = c(1, 1))
delta <- lx$pointwise[,"elpd_loo"] - l0$pointwise[,"elpd_loo"]
plot_style()
plot(x,delta,pch=16,col=ifelse(delta>0,blue,red),
     xlab="Moisture index",ylab="Gain in log score")
abline(h=0,lty=2)

# Reconstruct the paired standard error ----
gain <- lx$pointwise[, "elpd_loo"] -
        l0$pointwise[, "elpd_loo"]
round(c(gain = sum(gain),
        se = sqrt(length(gain) * var(gain))), 2)

# Your turn. Make the comparison harder ----
# weak <- transform(dat, y = y - .9*x)
# weak_x <- update(fit_x, newdata = weak, seed = 666)
# weak_0 <- update(fit_0, newdata = weak, seed = 666)
# loo::loo_compare(loo(weak_x), loo(weak_0))
