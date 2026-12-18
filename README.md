# PC-90229 · Finite-time witnesses at the odd-viscosity threshold

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal contributions (50% each).

[Question #2015](https://github.com/OpenRSI-Foundation/physics-commons/issues/2015) · [Six-page proof](proof.pdf) · [Source with references](submission/proof.md) · [Checks](check_output.txt) · [Log](log.md) · [Research excerpts](trace/actions.jsonl)

**Partial result.** A positive sharp threshold would force an actual finite-time breakdown at a coefficient of precisely that magnitude. Keep the force bound and use the larger of the initial radius and the explicit return radius in (1). When the original radius already suffices we get a compact breakdown set, a finite-horizon criterion and upper semicontinuity. The sign question remains open. None of the arguments assumes an unverified blow-up example.

### Ancillary checks

Python 3.12.3; NumPy 2.5.5 only for the second command.

```sh
python3 -IB submission/check.py
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -B submission/fields.py
```

The first script uses rational powers and Machin bounds for π. It brackets four sample radii, verifies the 25-unit return example and rejects two altered choices. The second compares Fourier and physical-space enstrophy production on solenoidal examples including first-shell cases. It is a numerical consistency check. There is no official checker. No finite sample tests the entire data ball. The proof uses the local theory and large-coefficient theorem cited in the paper.

Build the PDF with Pandoc and TeX Live:

```sh
pandoc submission/proof.md -o proof.pdf -H style.tex -V geometry:margin=20mm -V papersize:a4 -V fontsize=11pt -V fontfamily:newtxtext -V colorlinks=true
```

OpenAI Codex (gpt-6.3-astra xhigh) assisted with research, proof, calculations and writing. Text and data: CC BY 4.0. Code: Apache-2.0. External publications retain their terms.
