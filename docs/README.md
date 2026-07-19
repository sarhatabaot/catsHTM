# catsHTM-py docs

The documentation site — [Eleventy](https://www.11ty.dev/) + Liquid templates,
styled with [CUBE CSS](https://cubecss.com/) (cascade layers: tokens →
composition → utility → block → exception), with static search by
[Pagefind](https://pagefind.app/).

Pagefind indexes the built HTML after each Eleventy build (via an
`eleventy.after` hook) and writes its bundle to `_site/pagefind/`; the search box
lives in the site header. Only `<main data-pagefind-body>` is indexed.

## Develop

Node ≥ 24 (see `.nvmrc`).

```sh
cd docs
npm install
npm run serve      # live preview at http://localhost:8080
npm run build      # write the static site to _site/
```

## Structure

```text
src/
  _includes/base.liquid   # base layout
  _data/site.json         # title + nav
  assets/css/             # CUBE CSS (main.css imports the layers)
  *.md                    # one page each
```

## Deploy

Pushed changes under `docs/` trigger `.github/workflows/docs.yml`, which builds
with `PATH_PREFIX=/catsHTM/` and deploys to GitHub Pages. This needs repo
**Settings → Pages → Source = GitHub Actions** to be enabled once.
