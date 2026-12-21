# Initial free-energy cost of a phase bit in locally thermal qubit pairs

> **Paper (PDF):** [paper.pdf — 2026-12-21 version](https://github.com/pengdexin/Initial-free-energy-cost-of-a-phase-bit-in-locally-thermal-qubit-pairs/releases/download/2026-12-21/paper.pdf)

Theory and reproducible calculations for the free-energy cost of storing a phase bit in locally thermal qubit pairs, including separability constraints, finite-length bounds, and dephasing limits.

## Overview

This repository contains the reproducibility materials for the study:

> **Initial free-energy cost of a phase bit in locally thermal qubit pairs**

The manuscript PDF is available in [Releases](https://github.com/pengdexin/Initial-free-energy-cost-of-a-phase-bit-in-locally-thermal-qubit-pairs/releases/tag/2026-12-21).

The work considers a register of resonant qubit pairs that stores a classical bit in the relative phase of single excitations while every individual qubit remains in a fixed local Gibbs state.

The main questions are:

- What excess free energy must be present before encoding the phase bit?
- How does the answer depend on the allowed decoding error?
- What changes when the preparation is fully separable?
- How do finite register lengths affect the cost?
- How does differential dephasing between the two qubits in each pair limit storage?

The analysis uses a fixed pairwise analyzer and optimizes the classical processing of its measurement record.

## Main results

For ideal storage:

- The unrestricted minimum approaches the binary information cost, $\ln 2$, at high reliability.
- Fully separable preparations have a different asymptotic cost density at the fastest achievable error exponent.
- The separability constrained cost density approaches $u \ln 2$, where $u = 2q(1-q)$ is the thermal probability that a pair contains a single excitation.
- A finite-length analysis gives explicit bounds and numerical checks for the transition between unrestricted and separable preparations.

For independent differential dephasing with retained contrast $r$, the asymptotic unrestricted cost per unit of log-error suppression is

$$
\frac{1 - r^{2}}{r^{2}}
$$

## Repository layout

- `src/` — calculation and numerical scripts
- `reference/` — reference material

## License

Released under the [MIT license](LICENSE).
