# Project: Bayesian statistics with R

## Purpose

An introductory Bayesian statistics course for Master's students in ecology.

## Language and audience

- All teaching materials must be written in English.
- Communicate with the user in French by default; write code comments in English.
- Students have basic knowledge of probability, statistics and R.
- Introduce mathematical concepts progressively.
- Favor ecological examples and intuitive explanations.

## Technical framework

- Quarto website hosted on GitHub Pages.
- Reveal.js slides.
- Preserve the existing theme, navigation and visual identity.
- Use JAGS and brms for practical examples.
- Use reproducible R code.
- Interactive applications must work without a server.
- Preserve the existing project structure, website output directory and publishing workflow.

## Pedagogical approach

- Connect statistical concepts to ecological questions.
- Balance mathematical formalization, intuition and practical implementation.
- Include conceptual quizzes and interactive demonstrations where useful.
- Avoid unnecessary mathematical complexity.
- Distinguish ecological processes from observation processes and state model assumptions explicitly.
- Justify prior distributions and use prior and posterior predictive checks where appropriate.
- Quantify uncertainty and distinguish statistical significance from ecological relevance.

## R programming

- Prefer readable, modular and reproducible code with minimal dependencies.
- Use tidyverse and ggplot2 when appropriate, or base R when simpler.
- Use relative paths and here() where appropriate.
- Set random seeds for simulations and test computationally expensive examples on small cases first.
- Explain non-obvious programming choices.

## Validation

- Check LaTeX rendering.
- Check that slides render as slides, not ordinary HTML documents.
- Test R code before proposing changes.
- Check parameter identifiability, convergence, effective sample sizes and numerical stability where relevant.
- Use simulations to check parameter recovery when developing methodological examples.
- Never fabricate references, results or software capabilities.
- Do not change scientific content or statistical models without explaining and justifying the change.
- Preserve existing content and user modifications.

## File management and approvals

- Inspect the project before making substantial changes.
- Never overwrite raw data.
- Do not commit or push without explicit approval.
- Do not install packages or modify system settings without approval.
- Do not start expensive computations without approval.
- Do not transmit confidential or unpublished data to external services without approval.
