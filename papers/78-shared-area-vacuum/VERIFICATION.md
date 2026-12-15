# Scope and verification

The 15 December 2026 revision of [Paper 78](manuscript.pdf) is the 43-page overview of the shared-area proposal. Its [LaTeX source](main.tex) includes the bibliography. The [checksums](SHA256SUMS) identify the released source, PDF, build script and paper guides. To reproduce the document, run `./build.sh` with pdfLaTeX in this directory. The script replaces the local PDF, so retain the distributed file separately for byte comparison.

## Scientific checks for the reader

- **Clock and radiation.** Compare matched proper frequencies and aligned hard axes. Track the chosen channel, the accepted band and the branching weights through both measurements.
- **Scattering.** Compare the neutral vector used as a probe with the internal index field. The logarithmic ratio $15/19$ tests specified crossed terms. The first iteration does not establish crossing of an unrestricted theory.
- **Clocks and causal response.** Identify which gravitational branch supplies each clock and whether a material-coordinate operation is available to the proposed physical observer.
- **Recovery.** The initial code, the accessible exterior fields and the treatment of support and recoil are part of the experiment. The proposed collection-time bound for the two-field model is conditional on those inputs.

The 12 December editorial reviews and the 14 December build comparisons belong to earlier editions. The [SAQG review guide](https://github.com/g3173028019-beep/SAQG/blob/main/docs/REVIEW.md) describes checks on the current material. The accompanying [Lean statements](https://github.com/g3173028019-beep/SAQG/tree/main/formal) have their own hypotheses. Compilation, internal derivation checks and formal verification of individual statements do not establish general quantum gravity or external peer review.

[Reading guide](README.md) · [Research workflow and credit](../../DECLARATIONS.md)
