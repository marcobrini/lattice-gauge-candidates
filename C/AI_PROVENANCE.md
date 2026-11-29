# Paper C — AI contributions and verification history

29 November 2026 candidate edition. This curator edition derives from the v21 manuscripts via the staged journal layouts. 3DA-QUASAR ran the discovery campaign. Marco initiated the separate v1–v21 manuscript preparation and reviews.

AI-generated candidate mathematical preprint, pending independent human mathematical verification.
Marco Brini developed 3DA-QUASAR, supervised and facilitated the research, and privately funded
it. The table records contributions during research and manuscript preparation. OpenAI models were
used through Codex.

| Model | Provider | Contribution recorded in v21 |
| --- | --- | --- |
| Claude Opus 5.5 | Anthropic | uniform flatness, witnesses, double flux, general-L sheet index and manuscript audit |
| GPT-6 Astra | OpenAI | side-three flatness, O(L) sheet-index estimate, interval audit and hardening |
| GPT-5.6 Sol | OpenAI | diagonalisation of the central-sheet Hessian; side-three index |
| Claude Fable 5.1 | Anthropic | abelian radius and checks of side-three flatness, witness certificates and sheet asymptotics |
| Gemini 3.8 Flash | Google | check of the side-three theorem |
| Gemini 4 Argon | Google | replay of the certificates |
| Claude Fable 5.2 | Anthropic | selection and scope; a complete draft; final audit |
| GPT-6.2 Astra | OpenAI | commission and direction of the manuscript; adversarial review |
| GPT-6.2 Sol | OpenAI | manuscript drafting, verifier patch and bibliography verification |
| Gemini 4 Neon | Google | audit and revision; hardened witness verifier |
| Gemini 4 Hydrogen | Google | audit of the manuscript |
| DeepSeek 4.1 Flash | DeepSeek | clean rebuild and rerun of the checks |

## Session evidence and scope

- **Claude Opus 5.5 (Anthropic)** worked on ordered-ribbon transport, uniform SU(N) flatness
  including the two-dimensional reduction, three-dimensional irreducible witnesses, double
  flux, the central-sheet index and verification of `ym1994`. Sessions `ym688`, `ym1706`,
  `ym1866`, `ym1892`, `ym1909`, `ym1925` and `ym2014` ran through the Claude Opus
  5 route and record Claude Opus 5.5 as served.
- **GPT-6 Astra (OpenAI)** derived the side-three quaternion flatness result and the
  large-side sheet-index estimate and audited or hardened interval calculations in
  `ym656`, `ym1718`, `ym1994`, `ym2000` and `ym2123`. **GPT-5.6 Sol (OpenAI)** worked
  out the diagonalisation and negative-mode structure of the central-sheet Hessian in
  `ym584`. **Claude Fable 5.1 (Anthropic)** checked side-three flatness, witness
  certificates and sheet asymptotics in `ym658`, `ym679`, `ym2042` and `ym2327`.
  `ym679` also derived the exact abelian radius 2π/L², an omission in the v9
  credit that the final verification corrected. **Gemini 3.8 Flash High (Google)**
  cross-checked `ym656` in `ym784`. **Gemini 4 Argon Medium (Google)** replayed
  certificates in `ym4253` and `ym4261`.
- **Claude Fable 5.2 (Anthropic)** scoped and selected the results, wrote a complete earlier
  manuscript from the paper's source material and led the final internal review. **GPT-6.2
  Astra (OpenAI)** commissioned and directed the manuscript, organised modular checks,
  prepared portable sources and reviewed the work adversarially. **GPT-6.2 Sol (OpenAI)**
  wrote the manuscript that became the paper, built the fixed-trial double-flux archive,
  identified the binary64 diagonal-subtraction cancellation, tested an exact-rational outward
  rounding patch, corrected Appendix A's domain guards, and verified primary bibliography
  and queue records. The v15–v18 attribution distinguishes the complete earlier draft
  from the manuscript carried to v21.
- **Gemini 4 Neon (Google)** audited the mathematics, numerical checks and sources line
  by line, replayed a full 36-by-36 double-flux cover and a 972-by-972 side-three Hessian,
  added the continuum-to-lattice parallel-transport argument and hardened the witness
  verifier, explicit certificate gate and negative controls. **Claude Opus 5.5 (Anthropic)**
  checked mathematical and computational details, including the continuum comparison,
  and assessed submission policy. **DeepSeek 4.1 Flash (DeepSeek)** independently
  identified a rounding-edge issue and exercised the build, verifier and mutation controls.
- **Claude Fable 5.2 (Anthropic)** led the v9 referee reads and re-derivations. **GPT-6.2
  Sol (OpenAI)** checked the corrected text, package and pdfLaTeX build. **Gemini 4
  Hydrogen (Google)** read the changed passages and checked the final attribution.
  **DeepSeek 4.1 Flash (DeepSeek)** ran the clean verification battery, including the
  full reproduction guide at v15.

## Corrections carried by v21

- **v2–v4.** The prose had described stronger outward rounding than the legacy checker
  implemented. The v2 audit flagged uninflated Gershgorin row sums, round-to-nearest
  gradient conversion and missing margin reporting. It also corrected the derivative of
  the exponential to left trivialisation, added bootstrapping domain guards and clarified
  the significance of continuum stability. v3 added the parallel-transport bridge, an
  outward exact-rational rounding path, explicit certificate gating and negative tests. A
  further check found that a failed certificate could still report a certified angle. v4
  separated conditional and certified angles, with the latter null on failure, and aligned
  margin constants, self-test dimensions and the Bałaban bibliography record.
- **v5–v9.** The hardened verifier makes `certificate_ok` enforce all printed gradient,
  norm, transversality and irreducibility thresholds. A perturbed seed became a pinned
  rejection control. The text distinguished inner matrix sizes from the doubled arguments
  to `gam_up`, the a-posteriori and fixed-ball angle bounds and the underlying binary64
  assumptions. The continuum conventions and left and right inverse-velocity formulas
  were made explicit. The long double-flux intervals and the failed coarser-grid control
  remain in the supplement.
- **v9 → v10 → v11.** v10 states the archived 9/(10N³) coefficient for N ≥ 3,
  above the tabulated entries at N = 4, 5, 6, describes the tail routine as implemented,
  states the Hessian-product formula for arbitrary backgrounds and limits the shifted
  matrix claim to nonsingularity and sign counts. It supplies Newton–Kantorovich
  definitions and trust assumptions and distinguishes the legacy exact rational check
  that uses Python assertions from the hardened `-O`-safe controls. v11 fixed a wording
  point. v12–v14 did not change that mathematical text.
- **v15–v18.** The bibliography added Ortega, mpmath, NumPy and Gerschgorin, and corrected
  the Feehan, Bachas–Dashen, Ilgenfritz and Forcrand–García Pérez–Stamatescu records.
  Attribution restored the contribution of `ym679` and corrected the distinction between
  the complete Claude Fable 5.2 draft and the GPT-6.2 Sol manuscript. v17 removed a
  badness-10000 bibliography box with a named Math-Net link.
- **v19–v21.** The archival byline added a role table and Marco Brini's contribution and
  contact. v20 passed the builds but was held for wording, including the Paper C ORCID
  line break. v21 revised the role cells and title footnote, and boxed the ORCID link.
  GPT-6.2 Sol checked the v21 replacements.

The full intervals are carried forward with their original hashes. The fast deposit check
exercises the certificate's mutation controls and verifies file identity. Read the guide for the
full replay and runtime assumptions. Historical comparisons with Bachas–Dashen and Bałaban
remain incomplete at full-text level.
