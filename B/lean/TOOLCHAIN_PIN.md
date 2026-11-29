# Lean 4 toolchain and replay

- Lean toolchain `leanprover/lean4:v4.34.1`.
- Mathlib pin `d13f23b723b8a846827a245b89c10fc7d3f11612`, recorded under tag `v4.34.1`.
- The transitive revisions below are from the same Lake manifest as the original run.

| Package | Full commit |
| --- | --- |
| mathlib | `d13f23b723b8a846827a245b89c10fc7d3f11612` |
| plausible | `118aa17ee84656b8bd727fef7c458ee8c833385c` |
| LeanSearchClient | `ddf04cf3949fa556442341e87d47f9f6e6074707` |
| importGraph | `e928b72544873815af278d38681b31c0293588e3` |
| proofwidgets | `106ff4fafc74ef4ac99d81dbf3ab399118f497a5` |
| aesop | `355695d523e41d0554926416cba2a2b3544fbbc9` |
| Qq | `6a489d9af5d0c47e5b259e2e8bcdfc1811b5a259` |
| batteries | `f2effa3d803fda822b1f97b806c47cf2adfbcbc2` |
| Cli | `e92c9f15fdfacc8536f31cfb3b7ad26c3c8cd204` |

## Replay this probe

From this directory record its absolute path with `pack_dir=$(pwd -P)`. In a prepared Mathlib workspace at the pins above, run `lake env lean "$pack_dir/ProbeB.lean"`. See [the scope](PROVED_VS_UNPROVED_SCOPE.md).
