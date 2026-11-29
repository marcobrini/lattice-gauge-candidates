# Paper D — AI contributions and verification history

29 November 2026 candidate edition. This curator edition derives from the v21 manuscripts via the staged journal layouts. 3DA-QUASAR ran the discovery campaign. Marco initiated the separate v1–v21 manuscript preparation and reviews.

AI-generated candidate mathematical preprint, pending independent human mathematical verification.
Marco Brini developed 3DA-QUASAR, supervised and facilitated the research, and privately funded
it. The table records contributions during research and manuscript preparation. OpenAI models were
used through Codex.

| Model | Provider | Contribution recorded in v21 |
| --- | --- | --- |
| Claude Opus 5 | Anthropic | gap criterion, plaquette spectrum and Hessian lower bound |
| Claude Opus 5.5 | Anthropic | two-sided Hessian bound, parity and manuscript audit |
| GPT-6 | OpenAI | check of the criterion; proof repair; localisation bound |
| GPT-5 | OpenAI | weighted form of the criterion |
| GPT-6 Astra | OpenAI | audit of the norm bound and the parity obstruction |
| Gemini 4 Argon | Google | replay of the numerical checks |
| Claude Fable 5.2 | Anthropic | selection and scope; first draft; final audit |
| GPT-6.2 Astra | OpenAI | direction of the manuscript; adversarial review |
| GPT-6.2 Sol | OpenAI | manuscript drafting and bibliography verification |
| Gemini 4 Neon | Google | audit and revision; verification gate |
| Gemini 4 Hydrogen | Google | audit of the manuscript |
| DeepSeek 4.1 Flash | DeepSeek | clean rebuild and rerun of the checks |

## Session evidence and scope

- **Claude Opus 5 (Anthropic)** developed the compact-product signed conditional-gap
  formulation and its Wilson application and investigated the one-plaquette spectrum in
  `ym124`, `ym134` and `ym135`. **Claude Opus 5.5 (Anthropic)** developed the later face,
  14β, odd-torus parity and Bessel-ceiling arguments and the
  Bhattacharjee–Bhattacharya comparison in `ym1915`, `ym1926`, `ym1930` and `ym4257`.
  The v9 disclosure grouped these under Claude Opus 5. The later four headers record
  Claude Opus 5.5 as served. The early headers name Claude Opus 5.
- **GPT-6 (OpenAI)** checked `ym124` and `ym134`, repaired the zonal-trial proof and
  derived the gradient-localisation bound in `ym129`, `ym142` and `ym190`. **GPT-5
  (OpenAI)** developed the weighted signed one-form criterion in `ym187`. **GPT-6 Astra
  (OpenAI)** audited the norm, parity and normalisation comparisons in `ym1997`,
  `ym1998` and `ym4266`. **Gemini 4 Argon Medium (Google)** replayed registered checks
  in `ym4253` and `ym4261`. **Gemini 4 Argon High (Google)** checked `ym4257` and a
  pinned external PDF hash in `ym4260`. That last session's standalone new claims were
  excluded.
- **Claude Fable 5.2 (Anthropic)** curated the results, wrote the initial draft and led the
  final audit. **GPT-6.2 Astra (OpenAI)** directed completion, prepared portable sources,
  coordinated modular checks and reviewed the manuscript adversarially. **GPT-6.2 Sol
  (OpenAI)** completed the manuscript and wrote out the compact-product Bochner and weighted
  Poisson proof, the single-link von Mises–Fisher ground-state proof and the exact rational
  enclosure of the variational ceiling. It checked the BB normalisation, face phases,
  outward root bounds and primary bibliography, and audited the modular queue.
- **Gemini 4 Neon (Google)** audited the mathematics, rational checks and citations, verified
  published JFA 243 Remark 3, added the one-parameter corner-weight comparison and wrote
  the discriminating `-O`-safe verification gate. **Claude Opus 5.5 (Anthropic)** investigated
  the failure conditions for Theorem `thm:parity`(c), checked the variational ceiling's
  scope and assessed submission policy. **Gemini 4 Hydrogen (Google)** read the closure
  changes and checked the attribution. **DeepSeek 4.1 Flash (DeepSeek)** rebuilt cold,
  replayed the gate and checked diagnostic mutations. **GPT-6.2 Sol (OpenAI)** checked the
  mathematical corrections, the package and pdfLaTeX compilation.

## Corrections carried by v21

- **v2–v4.** The v2 audit fixed the undefined plaquette base point, the omitted
  positive-dimensional factor hypothesis, the BBLR locator for the 2/9 bound and the KSR
  even-side scope. It checked the one-parameter comparison of corner weights that yields
  14β at weight 1/2. v3 confirmed the published Otto–Reznikoff remark and
  added the explicit verification gate and mutation checks. v4 corrected the journal
  page references for Otto–Reznikoff's theorem and remark.
- **v5–v9.** Recast “exact reach 3/14” as the limit of the separate uniform bounds,
  separated the configuration-dependent variational ceiling for the original link variables,
  distinguished KSR Corollary 3(a) from the sketch in 3(b), stated the curvature convention
  on S³, and made the sign-swap and even-side obstructions precise. The gate covers
  all five listed torus shapes. The v9 record corrects the Lanczos description to Ritz
  estimates with a 150-step cap, plus a one-vector residual for each seeded field.
- **v9 → v10 → v11 → v12.** v10 distinguished the sharp off-diagonal bound in dimension
  four from non-attainment of 2(2d−1)β on odd-dimensional finite tori, proved
  continuity of conditional gaps by density ratios and defined the reach. It clarified
  the plaquette eigenspaces, centre negation and enclosure notation, and gave the three
  scoped ranges from BBLR. It corrected attribution of the signed criterion to Helffer
  via Ledoux. v11 made the d ≥ 3 condition explicit. v12 clarified that the reproduction
  guide documents three exploratory scripts across seven runs. Those scripts print
  diagnostics and exit zero. The separate canonical gate discriminates pass from failure.
- **v15–v18.** The bibliography added Wilson, Helffer, NumPy and the Ledoux DOI and fixed
  Menz's journal item and the KSR revision locator. The verifiers' `-O` scope and the
  Opus 5 versus 5.5 attribution were corrected. The final v16–v18 reads retained the
  explicit proof of the compact-factor criterion, single-link gap and rational ceiling
  with their stated scopes.
- **v19–v21.** The archival byline added Marco Brini's role, affiliation, ORCID and
  correspondence. v20 passed the build but required wording changes. v21 revised model
  roles, the development/supervision/funding statement and the description of quota gates.
  The v21 changes were verified by GPT-6.2 Sol.

`BB`, `BBLR`, `KSR` and `Mih` are unrefereed 2026 preprints used for contextual
comparison. The v21 locators are a pinned BB GitHub PDF (SHA-256 prefix
`f550d37ac3880113`), BBLR Hexagon 2610.00341v7, a pinned KSR author PDF (prefix
`7a8f502948287d71`), and Mih arXiv:2611.11534v1 (title-page label V5). The BB single-link
bound has a self-contained proof in Paper D. The comparisons retain the distinctions between
the full and off-diagonal Hessians and between gauge-fixed and original variables.
