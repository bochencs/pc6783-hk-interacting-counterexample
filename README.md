# A nonpolar zero set of an interacting fermionic ground-state density

`main.pdf` is the proof; `main.tex` is its source. The answer to the
universal positivity question is **no** for general symmetric pair
distributions. The example has two spinless fermions in dimension four,
Dirichlet conditions on a product of annuli, and zero external potential.
The interaction is infinitesimally form bounded, not a translation-invariant
pair force. The ordered sum contributes `2w`.

The wavefunction has exactly two nodal regions exchanged by particle swap.
Section 3 proves that a finite positive measure on its nodes makes the
zero-energy eigenstate a simple fermionic ground state. The coupling is
specified by a finite variational expression, not a numerical estimate.
Section 4 gives the density and a second external potential directly.
The result does not address positivity for Coulomb interactions.

## Checks

- `python3 verify.py` uses only the standard library. It checks the local
  equation by Cartesian finite differences, the angular identifications,
  exchange, nodes, normalization and density. These numerical checks do
  not prove the distributional or spectral statements.
- Run `pdflatex -halt-on-error main.tex` twice to rebuild the paper.
- `shasum -a 256 -c SHA256SUMS` checks the distributed files before rebuilding.
