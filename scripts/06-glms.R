# Generalized linear (mixed) models | Olivier Gimenez
# Run sections in order. Optional examples are commented out.
# Optional plant exercise: save the linked CSV in dat/ under your working directory.

# Setup ----
blue <- "#33658A"
red <- "#C94326"
green <- "#147C75"
cols <- c(blue, red, green)
plot_style <- function() {
  par(mar = c(3.6, 4, 1, 1), mgp = c(2.2, 0.6, 0),
      las = 1, bty = "l", col.axis = blue, col.lab = blue)
}

# From probability to log odds and back ----
par(mfrow = c(1, 1))
plot_style()
par(mfrow=c(1,2), mar=c(3.6,3.8,3.2,.7),cex=.9)
curve(qlogis(x),.002,.998,xlab="Probability",ylab="Log odds",
      col=blue,lwd=3,main="Link")
abline(h=0,v=.5,lty=3)
curve(plogis(x),-6,6,xlab="Log odds",ylab="Probability",
      col=green,lwd=3,main="Inverse link")
abline(h=.5,v=0,lty=3)

# What does a one-unit change mean? ----
p <- c(.05, .25, .50, .75, .95)
after <- plogis(qlogis(p) + 1)
round(cbind(before = p, after, change = after - p), 3)

# Back to our 57 coypus ----
set.seed(123)
survival <- c(rep(1, 19), rep(0, 38))
mass <- rnorm(57, 5, 1)
animals <- data.frame(survival, mass, mass5 = mass - 5)
range(mass)

# Why keep the individual records? ----
par(mfrow = c(1, 1))
plot_style()
set.seed(22)
plot(mass, jitter(survival, amount=.035), pch=16, col=blue,
     xlab="Mass (kg)", ylab="Winter survival", yaxt="n")
axis(2, at=0:1, labels=c("0","1"))
abline(v=5,lty=3)

# Fit the wrong model on purpose ----
line <- lm(survival ~ mass5, data = animals)
logit_fit <- glm(survival ~ mass5, data = animals,
                 family = binomial())
test <- data.frame(mass5 = c(0, 5, 20))
cbind(kg = test$mass5 + 5,
      line = predict(line, test),
      logit = predict(logit_fit, test, type = "response"))

# A legal probability can still be a bad prediction ----
par(mfrow = c(1, 1))
plot_style()
kg <- seq(0, 25, length.out=250)
nd <- data.frame(mass5=kg-5)
plot(kg,predict(line,nd),type="n",ylim=c(-.1,1.5),
     xlab="Mass (kg)",ylab="Predicted survival")
rect(min(mass),-.15,max(mass),1.6,col="#D8E9E8",border=NA)
abline(h=c(0,1),lty=3)
lines(kg,predict(line,nd),col=red,lwd=3)
lines(kg,predict(logit_fit,nd,type="response"),col=blue,lwd=3)
legend("topleft", c("Linear","Logistic"), col=c(red,blue),lwd=3,bty="n")

# A Bayesian logistic regression ----
library(brms)
binary <- brm(survival ~ mass5, data = animals,
              family = bernoulli(),
              prior = c(prior(normal(0, 1.5), class = "b"),
                        prior(normal(0, 1.5), class = "Intercept")),
              chains = 3, iter = 2000, warmup = 1000,
              seed = 666, refresh = 0)

# Is heavier better? ----
round(fixef(binary), 3)
b <- as.data.frame(binary)
mean(b$b_mass5 > 0)

# Odds or probabilities? ----
summ <- function(z) {
  c(mean = mean(z), quantile(z, c(.025,.975)))
}
round(summ(exp(b$b_mass5)), 3)

# Compare two animals ----
p5 <- plogis(b$b_Intercept)
p6 <- plogis(b$b_Intercept + b$b_mass5)
round(rbind(kg5 = summ(p5), kg6 = summ(p6),
            points = summ(100*(p6-p5))), 3)

# The divide-by-four rule ----
round(mean(b$b_mass5)/4, 3)

# Where does the approximation work? ----
par(mfrow = c(1, 1))
plot_style()
curve(plogis(x),-5,5,ylim=c(0,1),col=blue,lwd=3,
      xlab="Centred predictor (illustrative slope of 1)",
      ylab="Probability")
abline(.5,.25,col=red,lwd=2,lty=2)
points(0,.5,pch=19)
legend("topleft",c("Logistic curve","Tangent at zero"),
       col=c(blue,red),lty=1:2,lwd=2,bty="n")

# Put the uncertainty back ----
par(mfrow = c(1, 1))
xx <- seq(min(mass),max(mass),length.out=100)
prob <- posterior_epred(binary,newdata=data.frame(mass5=xx-5))
q <- apply(prob,2,quantile,c(.025,.975))
plot_style()
plot(xx,colMeans(prob),type="n",ylim=c(0,1),xlab="Mass (kg)",
     ylab="Survival probability")
polygon(c(xx,rev(xx)),c(q[1,],rev(q[2,])),col="#C9E4E2",border=NA)
lines(xx,colMeans(prob),col=green,lwd=3)
points(mass,survival,pch=16,col=blue,cex=.7)

# Recreate the field design ----
set.seed(123)
sizes <- c(10,10,10,3,2,10,10,3,10,10)
simulate_line <- function(j) {
  u <- rnorm(1, 0, .3)
  t <- runif(1, 18, 22) + runif(1, -.2, .2)*seq_len(sizes[j])
  y <- rpois(length(t), exp(u + .2*t))
  data.frame(id = j, point = seq_along(t), temp = t, count = y)
}
d <- do.call(rbind, lapply(1:10, simulate_line))
d$id <- factor(d$id)
d$x <- as.numeric(scale(d$temp))

# Ten transects, 78 counts ----
par(mfrow = c(1, 1))
plot_style()
pal <- hcl.colors(50,"YlOrRd",rev=TRUE)
shade <- function(v) pal[cut(v,breaks=50,labels=FALSE)]
plot(d$point,as.integer(d$id),type="n",ylim=c(10.5,.5),yaxt="n",
     xlab="Point along transect",ylab="Transect")
axis(2,at=1:10)
segments(1,1:10,sizes,1:10,col="grey70",lwd=2)
points(d$point,as.integer(d$id),pch=21,bg=shade(d$temp),
       cex=sqrt(d$count/16),col="#304456")

# What do we know because we simulated the data? ----
100 * (exp(.2)-1)

# Why standardise temperature? ----
centre <- mean(d$temp)
spread <- sd(d$temp)
round(c(centre = centre, spread = spread), 3)

# Look at the observations first ----
par(mfrow = c(1, 1))
site_col <- hcl.colors(10,"Dark 3")
plot_style()
plot(d$temp,d$count,pch=19,col=site_col[d$id],xlab="Temperature (°C)",
     ylab="Coypus counted")

# Complete pooling ----
all_fit <- glm(count ~ x, data = d, family = poisson())
round(coef(all_fit), 3)

# No pooling of intercepts ----
separate <- glm(count ~ 0 + id + x, data = d,
                family = poisson())
round(coef(separate), 3)

# Two slopes from the same data ----
slopes <- c(complete = unname(coef(all_fit)["x"]),
            separate = unname(coef(separate)["x"]))
round(100 * (exp(slopes/spread) - 1), 1)

# The brms formula ----
mix <- brm(count ~ x + (1 | id), data = d,
           family = poisson(),
           prior = c(prior(normal(0, 1.5), class = "Intercept"),
                     prior(normal(0, 1.5), class = "b"),
                     prior(exponential(1), class = "sd")),
           chains = 3, iter = 3000, warmup = 1000,
           control = list(adapt_delta = .97),
           seed = 666, refresh = 0)

# Read the output on the model scale ----
post <- as.data.frame(mix)
key <- c("b_Intercept", "b_x", "sd_id__Intercept")
round(t(sapply(post[key], summ)), 3)

# Check the chains ----
diagnostics <- function(fit, pars) {
  arr <- posterior::as_draws_array(fit)
  t(sapply(pars, function(v) {
    z <- arr[, , v, drop = TRUE]
    c(Rhat = posterior::rhat(z),
      bulk = posterior::ess_bulk(z),
      tail = posterior::ess_tail(z))
  }))
}
round(diagnostics(mix, key), 3)

# What about the transect SD? ----
par(mfrow = c(1, 1))
plot_style()
par(mfrow=c(1,2), mar=c(3.6,4,1,.6),cex=.9)
tr <- posterior::as_draws_array(mix)[,,"sd_id__Intercept",drop=TRUE]
matplot(tr, type="l", lty=1, col=cols, xlab="Iteration",ylab="Transect SD")
hist(post$sd_id__Intercept,breaks=35,col=blue,border="white",
     xlab="Transect SD",main="",ylab="Draws")
abline(v=.3,col=red,lty=2,lwd=3)

# Return to degrees Celsius ----
per_degree <- post$b_x / spread
at_zero <- post$b_Intercept - per_degree * centre
round(rbind(slope = summ(per_degree),
            intercept = summ(at_zero)), 3)

# Report a result a colleague can use ----
pct <- 100 * (exp(per_degree) - 1)
round(summ(pct), 1)
mean(pct > 10)

# Compare the three fitted relationships ----
at_mean <- data.frame(id = levels(d$id), x = 0)
comp <- predict(all_fit, at_mean, type = "response")
sep <- predict(separate, at_mean, type = "response")
part <- colMeans(posterior_epred(mix, newdata = at_mean))
round(cbind(points = sizes, comp, sep, part)[c(1,5,8), ], 1)

# Ten fitted lines or just one? ----
par(mfrow = c(1, 1))
plot_style()
par(mfrow=c(1,3), mar=c(3.7,3.8,3.3,.5), cex=.9)
g <- expand.grid(temp=seq(18,22,length.out=30),id=levels(d$id))
g$x <- (g$temp-centre)/spread
curves <- cbind(predict(all_fit,g,type="response"),
                predict(separate,g,type="response"),
                colMeans(posterior_epred(mix,newdata=g)))
for (k in 1:3) {
  plot(d$temp,d$count,col=site_col[d$id],pch=16,cex=.65,
       ylim=range(curves,d$count),xlab="Temperature (°C)",
       ylab="Count",main=c("Complete","Separate","Partial")[k])
  for (h in 1:10) {
    ix <- g$id == h
    lines(g$temp[ix],curves[ix,k],col=site_col[h],lwd=1.5)
  }
}

# Follow a transect across the models ----
par(mfrow = c(1, 1))
plot_style()
plot(sep,1:10, xlim=range(comp,sep,part)+c(-3,3), yaxt="n", ylim=c(.5,11.8),
     xlab="Expected count at mean temperature",ylab="Transect",type="n")
axis(2,at=1:10)
abline(v=comp[1],lty=2,col=red,lwd=2)
segments(sep,1:10,part,1:10,col="grey50",lwd=2)
points(sep,1:10,pch=1,cex=1.2,col=blue)
points(part,1:10,pch=19,col=green)
legend("top",legend=c("Complete","Separate","Partial"),lty=c(2,NA,NA),
       pch=c(NA,1,19),col=c(red,blue,green),horiz=TRUE,bty="n",cex=.82)

# Isolate the shrinkage ----
offset_term <- mean(post$b_x) * d$x
unpooled <- glm(count ~ 0 + id + offset(offset_term),
                family = poisson(), data = d)
partial_log <- colMeans(posterior_linpred(
  mix, newdata = at_mean, transform = FALSE))

# How far does each estimate move? ----
par(mfrow = c(1, 1))
plot_style()
u0 <- unname(coef(unpooled))
plot(u0, partial_log, xlim=range(u0)+c(-.06,.06),
     ylim=range(u0)+c(-.06,.06),pch=19,cex=1.1,
     col=ifelse(sizes<10,red,blue),xlab="Separate log intercept, fixed slope",
     ylab="Partial pooling")
abline(0,1,lty=2)
abline(h=mean(post$b_Intercept),col=green,lty=3,lwd=2)
text(u0,partial_log,labels=1:10,pos=3,cex=.75)

# The typical transect and the population mean ----
typical <- exp(post$b_Intercept)
average <- typical * exp(post$sd_id__Intercept^2 / 2)
round(rbind(typical = summ(typical),
            population = summ(average)), 1)

# Predict a count on a new transect ----
set.seed(602)
new_u <- rnorm(nrow(post), 0, post$sd_id__Intercept)
new_mean <- exp(post$b_Intercept + new_u)
new_count <- rpois(length(new_mean), new_mean)
round(rbind(new_mean = summ(new_mean),
            new_count = summ(new_count)), 1)

# Two loops, two levels ----
library(rjags)
code <- "model {
  for (i in 1:N) {
    count[i] ~ dpois(lambda[i])
    log(lambda[i]) <- alpha[id[i]] + b*x[i]
  }
  for (k in 1:J) {
    alpha[k] ~ dnorm(a, pow(s, -2))
  }
  a ~ dnorm(0, 1 / pow(1.5, 2))
  b ~ dnorm(0, 1 / pow(1.5, 2))
  s ~ dexp(1)
}"

# Prepare the indices ----
inputs <- list(N = nrow(d), J = nlevels(d$id),
               count = d$count, x = d$x, id = as.integer(d$id))
initial <- lapply(1:3, function(k) {
  list(a = 3 + .5*k, b = .1*k, s = .1*k,
       alpha = rep(3 + .5*k, inputs$J),
       .RNG.name = "base::Mersenne-Twister",
       .RNG.seed = 123+k)
})

# Fit the model ----
con <- textConnection(code)
jm <- jags.model(con, inputs, inits = initial,
                 n.chains = 3, quiet = TRUE)
close(con)
update(jm, 3000, progress.bar = "none")
out <- coda.samples(jm, c("a","b","s"), 15000,
                    progress.bar = "none")

# Check the JAGS draws ----
jdiag <- function(v) {
  z <- sapply(out, function(m) as.numeric(m[,v]))
  c(Rhat = posterior::rhat(z),
    bulk = posterior::ess_bulk(z),
    tail = posterior::ess_tail(z))
}
round(t(sapply(c("a","b","s"), jdiag)), 3)

# A frequentist comparison ----
freq <- lme4::glmer(count ~ x + (1 | id), data = d,
                    family = poisson())
lme4::fixef(freq)
lme4::VarCorr(freq)

# Compare on a common scale ----
jdraw <- as.matrix(out)
est <- rbind(
  truth = c(.2*centre, .2*spread, .3),
  brms = colMeans(post[key]),
  JAGS = colMeans(jdraw[,c("a","b","s")]),
  glmer = c(lme4::fixef(freq),
            sqrt(lme4::VarCorr(freq)$id[1,1])))
colnames(est) <- c("Intercept", "Slope_per_SD", "SD")
round(est, 3)

# Can the GLMM reproduce our data? ----
set.seed(601)
rep_y <- posterior_predict(mix, ndraws = 1000)
stat <- function(y) {
  groups <- split(y, d$id)
  c(between = sd(sapply(groups, mean)),
    within = mean(sapply(groups, sd)))
}
rep_stats <- apply(rep_y, 1, stat)
round(cbind(observed = stat(d$count),
            t(apply(rep_stats, 1, quantile, c(.025,.975)))), 2)

# Remove temperature but keep the grouping ----
nullfit <- brm(count ~ 1 + (1 | id), data = d,
           family = poisson(),
           prior = c(prior(normal(0, 1.5), class = "Intercept"),
                     prior(exponential(1), class = "sd")),
           chains = 3, iter = 3000, warmup = 1000,
           control = list(adapt_delta = .97),
           seed = 666, refresh = 0)

# Check both samplers before comparing ----
divergences <- function(fit) {
  z <- nuts_params(fit)
  sum(z$Value[z$Parameter == "divergent__"])
}
sapply(list(binary = binary, temp = mix, null = nullfit),
       divergences)
round(diagnostics(nullfit, key[c(1,3)]), 3)

# Leave out one point at a time ----
lt <- loo(mix)
l0 <- loo(nullfit)
max_k <- function(z) max(loo::pareto_k_values(z))
round(c(temp = max_k(lt), null = max_k(l0)), 2)
cmp <- loo::loo_compare(list(temp = lt, null = l0))
print(cmp)

# Now leave out an entire transect ----
# folds <- as.integer(d$id)
# cv_temp <- kfold(mix, K = 10, folds = folds,
#                  save_fits = TRUE)
# cv_null <- kfold(nullfit, K = 10, folds = folds,
#                  save_fits = TRUE)

# Seeds and biomass ----
# plants <- read.csv("dat/VMG.csv", sep = ";")
# head(plants, 3)
# any(plants$NGrTotest %% 1 != 0)

# From transects to species ----
# plants$Sp <- factor(plants$Sp)
# plants$z <- as.numeric(scale(log(plants$Vm)))
# m1 <- lm(log(NGrTotest) ~ z, data = plants)
# m2 <- lm(log(NGrTotest) ~ 0 + Sp + z, data = plants)
# m3 <- lme4::lmer(log(NGrTotest) ~ z + (1 | Sp),
#                  data = plants)

# One step further. Let the slopes vary ----
# m4 <- brm(log(NGrTotest) ~ z + (1 + z | Sp),
#           data = plants, family = gaussian(),
#           chains = 3, seed = 666)
