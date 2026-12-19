# When Poncini and Rasmussen's zero-fugacity degree conjecture holds. Extending the spectral results of Morin-Duchesne and Gainutdinov et al.

Haobo Ma and Wenlin Zhang. Licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).

Build `note.tex` using Tectonic 0.17.0 (`tectonic note.tex`) or run `pdflatex note.tex` twice. The bibliography is in the source.

Run `python3 spectral_check.py` to compute the degrees for widths 2–18 using integer cyclotomic residues. Run `python3 verify.py` with Python 3.9 or newer to check the annihilators and modular independence certificates for widths 2–10 in the full diagram algebra. Coefficients in `certificates.json` are in ascending degree. The corresponding outputs are `spectral_checks.txt` and `checks.txt`.

Theorem 1 gives the full-algebra minimal polynomial and exactly classifies the widths satisfying the conjecture. Corollary 3 gives a sharp upper bound for each odd prime divisor and characterizes equality. Corollary 4 gives the width-nine degree and the finite prefix. The [Lean declaration PonciniRasmussenMinpolyRefutation.result](https://github.com/the-omega-institute/trureturing/blob/c61e9bbe3d61227859b1c0d85bf2434bee23a2db/D5/S3/StatisticalMechanics/VertexModels/PonciniRasmussenMinpolyRefutation.lean) proves the refutation using a degree-57 annihilator at width nine. The general formula and equality classification have written proofs in the note. Morin-Duchesne, [arXiv:1109.6397v1](https://arxiv.org/abs/1109.6397v1), p. 9 after Eq. (10), gives the cancellation at width nine. Gainutdinov et al., [arXiv:1505.02104v3](https://arxiv.org/abs/1505.02104v3), Sect. 4.1, p. 7, footnote 3, reported the width-nine spectral count in 2015.
