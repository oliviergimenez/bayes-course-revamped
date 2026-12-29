# Bayesian statistics with R

Open this directory as a Quarto project. The nine lectures follow the original course order. The combined JAGS/brms lecture, standalone brms introduction and alternative first lecture are listed separately in index.qmd. Practicals remain on the original website.

## Rendering

Use a recent Quarto CLI (configuration checked with 1.7.32), R and the packages below. Install JAGS before R2jags. The brms lectures require a working Stan toolchain and a C++ compiler. PDF output requires XeLaTeX, for example via Quarto TinyTeX.

```r
install.packages(c("knitr", "rmarkdown", "tidyverse", "reshape2", "here",
  "R2jags", "coda", "lme4", "brms", "posterior", "broom", "forecast",
  "lattice", "patchwork", "wesanderson"))
```

From this directory, start with a single lecture.

```sh
quarto render slides/likelihood.qmd --to revealjs
quarto render slides/likelihood.qmd --to mpe-beamer
```

Run `quarto render` for the whole site. Open `_site/index.html`. The initial render may take time because it fits the models. Use `quarto render slides/mixedmodels.qmd` to refresh that lecture after changing its data. Run each document with its own directory as the working directory (Quarto default).

## Editing

The shared settings are in slides/_metadata.yml. Figures, input tables and model files are under slides/img, slides/dat and slides/code. Some chunks rewrite the model files. Six intentionally incomplete model excerpts are display-only code fences.

The HTML structure was checked using a temporary copy with R chunks shown as static code. R syntax was checked separately. Numerical results, plot sizes and PDF layout still need a full render with the statistical dependencies.

Course by Olivier Gimenez, https://github.com/oliviergimenez/bayesian-stats-with-R
Design adapted from Marie-Pierre Etienne’s template, https://github.com/oliviergimenez/bayes-course-revamped
