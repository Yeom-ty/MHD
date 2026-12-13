# MHD research archive

Research drafts and reproducibility materials — 2026-12-13, R3-01.

## Manuscripts

1. **Global strong solutions for three-dimensional periodic viscous–resistive MHD under sufficiently strong constant background magnetic fields of arbitrary direction.** [Original proof draft](original/mhd_dynamics/01_periodic_strong_field.md). Both viscosity and magnetic diffusivity must be positive; the theorem gives a sufficient field threshold, not unconditional three-dimensional MHD regularity.
2. **Nonlinear energy stability near equal-period closed magnetic field lines.** [Original proof draft](original/mhd_geometry/01_closed_tube.md) and [non-axisymmetric Landreman equilibrium application](original/mhd_geometry/02_landreman.md). The estimate concerns volume-preserving isotopic deformations in the frozen-in magnetic class; it is not a global smooth-existence theorem or a stability theorem for arbitrary magnetic topology.

## Reproduction and verification

- [Original source SHA-256 manifest](original/MANIFEST.sha256) (nine MHD source files).
- [Exact arithmetic audit](check.py) and [local verification log](verification.log).
- [Partial Lean formalization and outstanding obligations](FORMALIZATION.md).
- [Lean build workflow](.github/workflows/lean.yml).

Run `python -m pip install sympy` and `python check.py` to reproduce the arithmetic checks. For the Lean starter, see FORMALIZATION.md. The original nine MHD files were also checked against their Git blob hashes after upload.

## Research status and disclosure

The original proof drafts were generated using Codex, with ChatGPT-assisted mathematical review and arithmetic checks, under the account owner's research direction. They have not undergone independent expert peer review; novelty and priority remain under investigation. The computational certificates verify specified finite identities and bounds, not the entire analytical proofs. The Lean starter formalizes selected scalar and arithmetic lemmas, not the complete PDE or geometric theorems; its remote kernel build has not yet been confirmed.

This archive records research in progress. No claim of peer-reviewed publication, unconditional MHD regularity, or complete formal verification is made.

No additional license has been selected; public visibility alone does not imply an open-source license.
