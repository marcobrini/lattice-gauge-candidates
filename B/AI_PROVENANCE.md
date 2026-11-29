# Paper B — AI contributions and verification history

29 November 2026 candidate edition. This curator edition derives from the v21 manuscripts via the staged journal layouts. 3DA-QUASAR ran the discovery campaign. Marco initiated the separate v1–v21 manuscript preparation and reviews.

AI-generated candidate mathematical preprint, pending independent human mathematical verification.
Marco Brini developed 3DA-QUASAR, supervised and facilitated the research, and privately funded
it. The table records contributions during research and manuscript preparation. OpenAI models were
used through Codex.

| Model | Provider | Contribution recorded in v21 |
| --- | --- | --- |
| Claude Fable 5.2 | Anthropic | the projective-plane example and its mechanism; initial drafts; final audit |
| Gemini 4 Argon | Google | monotonicity lemma; three-face and branched examples; review |
| Claude Opus 5.5 | Anthropic | branched-sign and positivity questions; corrections; audit |
| Gemini 3.8 Flash | Google | first cross-provider read and conditional reduction for unbranched SO(3) |
| GPT-6.2 Astra | OpenAI | direction of the manuscript; adversarial review |
| GPT-6.2 Sol | OpenAI | manuscript revision and completion, plus bibliography verification |
| Gemini 4 Neon | Google | audit and revision of the manuscript; numerical replay |
| Gemini 4 Hydrogen | Google | audit of the manuscript |
| DeepSeek 4.1 Flash | DeepSeek | clean rebuild and rerun of the checks |

## Session evidence and scope

- **Claude Fable 5.2 (Anthropic)** originated the 32-square cubical projective plane in
  `ym3960` and the SU(2) negative-covariance mechanism. The route was labelled Claude Fable
  5.1 and served Claude Fable 5.2. A separate Claude Fable 5.2 run (`ym3963`) checked the
  topology and dual graph with independent code and scoped the Witten and branched-sign
  comparisons. That check was within the same model family.
- **Gemini 3.8 Flash High (Google)** gave an early cross-provider read and a conditional
  reduction for the unbranched SO(3) case in `ym3966`. Its §3.2 Monte Carlo branching claim
  was refuted and dropped. **Gemini 4 Argon High (Google)** reviewed `ym3960`, `ym3963`
  and `ym3968` in `ym3967` and `ym3972`, supplied the exact 6j refutation and a
  Bessel-ratio derivative identity, and checked the corrected SO(3) root estimates and scope.
  **Claude Opus 5.5 (Anthropic)** independently refuted the claim, posed the branch-sign and
  SO(3) TP₂ questions, and corrected the `ym3970` crossing values and representation
  multiplicity scope in `ym3968`, `ym3971` and `ym3974`. Those sessions used the Claude
  Opus 5 route and record Claude Opus 5.5 as served.
- **Gemini 4 Argon Medium (Google)** supplied the Riccati nullcline proof, abstract three-face
  examples, the disk attachment and 40-square branched SO(3) example, and reconciled and
  replayed corrected numerical checks in `ym3970`, `ym3973`, `ym3975`, `ym4253` and
  `ym4261`.
- **Claude Fable 5.2 (Anthropic)** selected the results, wrote two initial drafts with the
  Haar-sewing rules and first expositions of the SU(3) and killed-chain computations, and
  led the final internal audit. **GPT-6.2 Sol (OpenAI)** completed the manuscript from the
  second draft, supplying the disk-sewing lemma, separate-coupling analyticity, the
  noncollision-path proof and the SU(3) alternating-tensor derivation. Its source audit
  raised the real-versus-complex irreducibility issue for the Z/3Z example. It also reviewed
  the primary bibliography and modular queue. The historical Seiler note distinguishes
  the 1978 Osterwalder–Seiler chapter from Seiler's 1982 book. Both remain background
  comparators. The paper cites the 1979 Brydges–Fröhlich–Seiler article (`BFS79`).
- **GPT-6.2 Astra (OpenAI)** directed completion, packaged portable sources, coordinated
  modular checks and reviewed the manuscript adversarially. **Gemini 4 Neon (Google)**
  audited the text, topology, numerics and bibliography, verified the disk vertex links,
  wrote the standalone 80-digit replay and hardened archive checks under `python3 -O`.
  **Claude Opus 5.5 (Anthropic)** checked Drouffe–Zuber, Karlin–McGregor and Turán/Amos
  locators and comparisons, tested the archive tolerance and assessed submission policy.
- **Claude Fable 5.2 (Anthropic)** led the fresh v9 referee reads. **GPT-6.2 Sol (OpenAI)**,
  **Gemini 4 Hydrogen (Google)** and **DeepSeek 4.1 Flash (DeepSeek)** checked the v10 and
  v11 changes through mathematical or closure reads, a cold PDF build and the verifier
  and mutation battery. Gemini 4 Hydrogen also checked the final attribution.

## Corrections carried by v21

- **v2–v4.** v2 restored small positive equal-coupling qualifiers and distinguished the two
  different three-face complexes. The audit found a missing numerical replay and a wrong
  location for the SU(2) crossing in the description. The 80-digit computation, explicit
  eight-square disk vertex-link check, Bryant locators and Tomboulis–Yaffe DOI closed those
  gaps. v3 corrected the Drouffe–Zuber source comparison and the complex-irreducibility
  wording and hardened archive hashes and mutation controls, including under `-O`.
- **v5–v9.** The branch theorem specifies self-dual complex unitary representations and the
  quaternionic zero case. The disk lemma states its measurability and irreducibility
  assumptions. The SO(3) statement defines the surface class and its exponent
  `chi(Sigma) - |Sigma|`. The scientific text distinguishes truncated-series crossing
  estimates from exact sign statements. The bibliography resolved two
  colliding citation keys. An alternate Migdal translation scan was added then removed in
  v10, retaining the journal archive.
- **v9 → v10 → v11.** v10 quoted Tomboulis–Yaffe directly, refined the Drouffe–Zuber and
  Witten claims, stated the Theorem 2 hypotheses and positivity weight explicitly, and
  clarified the pair-of-faces scope and the second SU(3) word list. It added
  `verify_tables.py` to compare the printed coordinate tables with the bundled data.
  Claude Fable 5.2's v10 edits also introduced two incorrect sentences. One called the
  analytic extension of `I_n/I_1` entire. Its singularity at zero is removable, and poles
  can occur elsewhere. The other assigned covariance signs relative to rounded crossing
  values. v11 gives the removable-singularity statement and describes only the negative-to-positive
  sign change of the computed covariance at each crossing. Two rounded values lie slightly
  above the higher-precision estimates. v11 also displayed the SO(3) integral to remove a pdfLaTeX
  overfull line. Subsequent v12–v14 corrections recorded both errors and the review scope.
- **v15–v18.** Added Wilson, Griffiths, Kelly–Sherman, mpmath and missing identifiers. The
  final attribution review fixed the served model for `ym3960`, credited the two initial
  Claude Fable 5.2 drafts and specified that GPT-6.2 Sol completed the second draft.
- **v19–v21.** v19 introduced the model-role table and the human contribution statement.
  v20 added the archival correspondence and completed the data, funding and competing-interest
  declarations. Its build passed and its wording check required corrections. v21 revised
  two model-role cells in this paper, revised the human contribution and narrowed the title
  footnote description of quota gates. GPT-6.2 Sol checked the v21 changes.

The numerical check compares high-precision estimates and pinned archives. It establishes neither
global sign intervals nor uniqueness of crossings. The Seiler and Rusakov historical comparisons
are open, as is an exhaustive comparison with related Bessel-inequality literature.
