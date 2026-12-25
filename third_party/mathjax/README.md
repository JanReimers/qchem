# MathJax 3.2.2 (bundled): the Doxygen pages draw their formulas with it, offline

Two files of the npm package `mathjax` 3.2.2, unmodified.  License: Apache-2.0 (`LICENSE`).  Bundled 2026-12-24 (user: "Yes, go ahead and
bundle the SVG version.").

| file | bytes | sha256 |
|---|---|---|
| `es5/tex-svg.js` | 2108580 | d4295dc33744836935c1399feece5159577b34c5c8ffb9f1c6324cd82e03a882 |
| `LICENSE` | 11358 | cfc7749b96f63bd31c3c42b5c471bf756814053e847c10f3eb003417bc523d30 |

- **Source**: https://registry.npmjs.org/mathjax/-/mathjax-3.2.2.tgz, integrity
  `sha512-Bt+SSVU8eBG27zChVewOicYs7Xsdt40qm4+UpHyX7k0/O9NliPc+x77k1/FEsPsjKPZGJvtRZM1vO+geW0OhGw==`.
- **How it is used**: the `Doxyfile` copies `tex-svg.js` in beside the pages (`HTML_EXTRA_FILES`, which drops the `es5/` folder), so the
  `html` folder stands alone: served as a site's root, opened from disk, or copied elsewhere.  Doxygen always appends `/es5/tex-svg.js` to
  `MATHJAX_RELPATH`; the `#` ending `"tex-svg.js#"` turns that into a URL fragment, which a browser ignores.
- **Commands that do NOT draw**: MathJax loads a few LaTeX commands from package files that are not bundled, so a formula in a doc comment
  must not use `\boldsymbol`, `\cancel`, `\color` / `\textcolor`, `\bbox`, `\enclose`, `\href`, `\ce`, `\bra` / `\ket` (write `\langle`,
  `\rangle`, `\mathbf`), or the `CD` and `prooftree` environments.  No formula used one on 2026-12-24 (2533 checked).
- **To move the version**: check the new license first (CLAUDE.md, a dependency's pin move), check the tarball against the registry's
  integrity hash, replace both files and this table.
