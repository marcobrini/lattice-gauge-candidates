# Paper A — AI contributions and verification history

29 November 2026 candidate edition. This curator edition derives from the v21 manuscripts via the staged journal layouts. 3DA-QUASAR ran the discovery campaign. Marco initiated the separate v1–v21 manuscript preparation and reviews.

AI-generated candidate mathematical preprint, pending independent human mathematical verification.
Marco Brini developed 3DA-QUASAR, supervised and facilitated the research, and privately funded
it. The table records contributions during research and manuscript preparation. OpenAI models were
used through Codex.

| Model | Provider | Contribution recorded in v21 |
| --- | --- | --- |
| Claude Opus 5.5 | Anthropic | leading quartic asymptotics, Hessian and non-toral bounds, and manuscript audit |
| GPT-6 Astra | OpenAI | non-toral orbits, integrability, exact cochains and dominated convergence, plus a leading-term check |
| Gemini 4 Argon | Google | replay of the exact-arithmetic checks |
| Claude Fable 5.2 | Anthropic | selection and scope; first draft; final audit |
| GPT-6.2 Astra | OpenAI | direction of the manuscript; adversarial review |
| GPT-6.2 Sol | OpenAI | manuscript revision and completion, plus bibliography verification |
| Gemini 4 Neon | Google | manuscript audit and revision, and hardening the exact-arithmetic scripts |
| Gemini 4 Hydrogen | Google | audit of the manuscript |
| DeepSeek 4.1 Flash | DeepSeek | clean rebuild and rerun of the checks |

## Session evidence and scope

- **Claude Opus 5.5 (Anthropic)** developed the leading quartic asymptotics and the bounds at the
  normal Hessian and non-toral flat strata in `ym2096`, `ym2102` and `ym2161`. The route was
  labelled Claude Opus 5 when those sessions ran. The headers record Claude Opus 5.5 as served.
- **GPT-6 Astra (OpenAI)** worked on non-toral flat orbits, root-wall integrability, the exact
  cochain primitive, finite-cover dominated convergence and cross-provider verification in
  `ym2075`, `ym2076`, `ym2121`, `ym2165` and `ym2176`. **Gemini 4 Argon Medium (Google)**
  independently replayed the exact-arithmetic checks in `ym4253`. Those scripts check the
  recorded integer cochains, rational margins and root-subsystem enumeration.
- **Claude Fable 5.2 (Anthropic)** selected and scoped the results. Its first complete draft
  supplied the commutator factorisation, Koszul complex and chord-kernel proofs and the initial
  Haar/Gaussian prefactor formula. **GPT-6.2 Sol (OpenAI)** revised and completed that draft,
  added the Lie-algebra Weyl Jacobian derivation, audited the source-to-manuscript correspondence,
  checked primary bibliography sources and audited the modular verification queue. The v9
  disclosure had credited the original drafting proofs to GPT-6.2 Sol. The v15–v18 attribution
  review restored the distinction between the initial draft and the completed version.
- **GPT-6.2 Astra (OpenAI)** directed completion, prepared portable source packaging, reviewed
  the manuscript adversarially and coordinated the modular checks. **Gemini 4 Neon (Google)**
  audited the mathematics, computation and references line by line, independently checked the
  quartic scaling at side 2 in dimension 3, added the self-contained centre and non-toral finiteness
  arguments, revised the manuscript and hardened the checkers under `python3 -O`.
  **Claude Opus 5.5 (Anthropic)** checked the primary Borel–Friedman–Morgan (BFM) locators
  and the self-contained centre and finiteness arguments, and assessed venue policy.
- **Claude Fable 5.2 (Anthropic)** led the fresh v9 referee reads and re-derivations, including
  the explicit group-volume calculation. **GPT-6.2 Sol (OpenAI)** checked the corrections,
  replayed the package and compiled with pdfLaTeX. **Gemini 4 Hydrogen (Google)** read the changed
  passages and later checked the attribution. **DeepSeek 4.1 Flash (DeepSeek)** rebuilt cold,
  replayed the verification battery and tested its mutation controls.

## Corrections carried by v21

- **v2–v4.** The v2 audit corrected BFM's cited subitems to Lemma 2.1.1(3) and (5), identified
  Bonzom–Smerlak's cited sections as preprint sections, supplied the Kac–Smilga volume credit
  and fixed the missing identity in the trace formula. v3 added self-contained trivial-centre
  and non-toral finiteness arguments and hardened the exact scripts against mutation.
  Subsequent review found that the output flag could still target reference data. v4 added
  immutable-reference checks and exclusive creation, with rejection tests for path aliases.
- **v5–v9.** The revisions clarified the odd-dimensional centre argument, the non-optimality
  of the $(3d-7)/2$ tail rate and the orbit dependence of the lower-bound constant. They
  numbered the smooth-cutoff corollary, added the Macdonald volume and scalar-factorisation
  note, stated the rational margin check's input exponents and exercised output races and
  aliases in a disposable copy.
- **v9 → v10 → v11.** The fresh v9 audit made the prefactor explicit, including
  `volG₂ = 36864 sqrt(3) pi^8 / 5` in the chosen metric, corrected earlier SU(2) convergence
  attribution, separated overloaded notation, clarified the separation and reflection
  arguments and regenerated the stale `exact_cochains.out`. v11 wrote out an inequality in
  Lemma 17 and retained the exact-arithmetic evidence. The subsequent v12–v14 checks corrected
  the verification record and build documentation.
- **v15–v18.** The citation pass added Wilson, Krauth–Staudacher and DOI locators. v16 made
  explicit that the SU(2) range follows from the exact evaluation in Krauth–Staudacher
  equation (2), distinguished that from the finite-cutoff bounds, and added the Bourbaki
  citation. The draft and audit attribution was reconciled against served-model records.
- **v19–v21.** v19 introduced the model-role table and Marco Brini's contribution. v20 added
  his affiliation, ORCID and correspondence address and completed the data, funding and
  competing-interest declarations. The v20 check passed the builds but required changes to
  the role wording and the description of quota gates. v21 applied those edits and was
  checked by GPT-6.2 Sol. The frozen title footnote and correspondence are carried here.

The internal model checks have limited scope. An exhaustive priority comparison with prior
G₂ toron and matrix-integral work, including the relation to the full fixed-lattice result,
remains open.
