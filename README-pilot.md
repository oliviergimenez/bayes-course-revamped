# Pilote interactif — cours 4 : Prior distributions

Version préparée à partir de la branche `main` du dépôt
https://github.com/oliviergimenez/bayes-course-revamped

Aucun changement n'a été envoyé sur GitHub.

## Installation

1. Faire une branche de test locale dans le dépôt existant (par exemple `git switch -c interactive-pilot`).
2. Copier `_quarto.yml`, `slides/04-priors.qmd` et le nouveau dossier
   `interactive/` à la racine du dépôt, en respectant les chemins.
   Le fichier `_quarto.yml` remplace la version téléchargée ; si vous l'avez
   modifié depuis, reportez seulement les deux ajouts indiqués ci-dessous.
   Ne pas remplacer le dépôt entier par cette archive.
3. Depuis la racine du projet, en utilisant le même Quarto et les mêmes
   packages R que pour le cours existant :

   ```bash
   quarto render slides/04-priors.qmd --to revealjs
   quarto render interactive/index.qmd --to html
   quarto preview
   ```

   Ouvrir le menu "Interactive lab", puis la lecture 4 et tester les nouvelles
   diapos. Le premier lancement de webR peut prendre plusieurs secondes.
4. Si tout fonctionne, reconstruire le site (cela régénérera notamment le PDF
   de la lecture si l'extension Beamer et LaTeX sont déjà installés) :

   ```bash
   quarto render
   ```

   En cas de cache inattendu, relancer le rendu ciblé. Inspecter le dossier
   `docs/` et le diff Git avant de publier comme d'habitude.

### Les deux ajouts à _quarto.yml

Dans `project.render`, ajouter `interactive/index.qmd`. Dans `website.navbar.left`,
avant "Book", ajouter :

```yaml
- text: "Interactive lab"
  icon: sliders
  href: interactive/index.qmd
```

### Technologies et extensions

Aucune extension Quarto supplémentaire n'est nécessaire pour ce pilote.
Les diapos conservent leurs formats revealjs et mpe-beamer, ainsi que
`slides/_metadata.yml` et `slides/bayes.css` intacts dans votre dépôt.
Les widgets sont des fragments QMD réutilisables inclus via le shortcode
natif Quarto `include`, avec du CSS limité à leurs composants.

- Explorateur : HTML, SVG et JavaScript, sans serveur ni téléchargement
  de bibliothèque supplémentaire. Les densités Beta sont normalisées
  analytiquement pour des paramètres entiers positifs (1–40 pour le prior).
  La likelihood redimensionnée est la densité Beta(y+1,n-y+1).
- Quiz : HTML/JavaScript, réponse immédiate, sans collecte des réponses.
- Exercice : véritable R dans le navigateur grâce à webR v0.5.7,
  importé dynamiquement à la demande depuis le CDN. Le mode PostMessage
  ne requiert pas les en-têtes HTTP d'isolation cross-origin de GitHub Pages.
  La connexion au CDN est nécessaire ; en cas d'échec, le code reste
  utilisable dans RStudio. Le résultat doit être un vecteur de trois
  nombres (mean, lower, upper) ; ce n'est pas une console R générale.
  Ce mode webR ne permet pas l'interruption d'un calcul infini.
- Les PDF Beamer disposent d'alternatives statiques intégrées : pistes de
  discussion, questions et solutions. Le HTML est interactif.
- Les widgets sont dimensionnés pour le format Reveal.js actuel (1050 × 700),
  mais le rendu exact doit être vérifié une fois compilé.

Documentation technique :
- https://quarto.org/docs/authoring/includes.html
- https://quarto.org/docs/authoring/conditional.html
- https://docs.r-wasm.org/webr/latest/downloading.html
- https://docs.r-wasm.org/webr/latest/communication.html
- https://docs.r-wasm.org/webr/latest/evaluating.html

## Aperçu

`preview.html` dans l'archive est un aperçu autonome des widgets, utile
pour manipuler l'explorateur et les quiz sans rendre Quarto. Ce n'est pas
le site Quarto compilé. Pour webR, utiliser le site servi en HTTP(S), via
`quarto preview`, plutôt que file://.

## Vérifications faites avant livraison

- Sources originales lues via GitHub ; tous les contenus pédagogiques
  existants sont conservés verbatim.
- YAML analysé et chemins des inclusions vérifiés.
- Syntaxe de tous les scripts vérifiée par Node, et comportements
  de l'explorateur et des trois quiz testés dans un DOM simulé.
- Valeurs attendues de l'exercice vérifiées indépendamment :
  Beta(24,43), mean 0.35821, intervalle central [0.24868, 0.47576].
- Quarto, R et navigateur local exécutable indisponibles dans
  l'environnement de préparation. Le rendu HTML/PDF réel et
  l'initialisation du moteur webR depuis le CDN n'ont pas été testés.
  Tester ces deux points sur le Mac avant de publier.

## Sources servant de base

- `_quarto.yml` : blob 1d18cea8ad2fd88aaa5af349b598fce9560fae76
- `slides/04-priors.qmd` : blob bc07bd3e4b7f8d8cadbfc65b8bdf3a5408b44601
