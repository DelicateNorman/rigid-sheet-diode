# Can rigid sheets beat the steady diode limit?

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), 50% each as proposers including equal supervision and computational resources. 19 December 2026 UTC.

[17-page note for review](proof.pdf) · [source](proof.md) · [research log](log.md) · [34 selected research tool events](trace.jsonl)

[Sungwoo Kang, p. 4](https://zenodo.org/records/24810603/files/child_main.pdf#page=4) asks about the long-time Child-Langmuir bound for rigid charge sheets. We prove it for all equal sizes and several other classes, give a general factor of 1.177031, and reduce possible violations to finite certificates. Arbitrary variable sizes remain open to us. The last fluid results concern a different equation.

![Three launches and the clipping test](sheets.png)

## Reproduction

Tested in CPython 3.12.3 with SymPy 1.14.0, NumPy 2.5.5 and SciPy 1.18.1. Keep assertions on.

```sh
python -B verify.py
python -B verify.py 128 0:2/3 7/10:1/2 7/5:1/3
OPENBLAS_NUM_THREADS=1 python -B audit.py
```

- [Exact checks](check_output.txt). The optional arguments are the number of subdivisions per interlaunch gap and a list of rational time:charge pairs in §1 units, at maximum voltage. The example gives **strictly feasible only**. Only **COUNTEREXAMPLE** certifies both strict feasibility and excess above 3/2. An inconclusive run does not prove infeasibility. The tests include an overloaded block with a large nominal excess and a feasible case with too little resolution.
- [Numerical checks](audit_output.txt). An event calculation, direct integration, 8192 clipping tests, pulse patterns and a separate fluid quadrature. The searches test candidate examples, not the infinite-time claim.
- Rebuild the figure and PDF with Matplotlib 3.11.2, Pandoc, pdfLaTeX and the packages in [layout.tex](layout.tex):

```sh
python -B figure.py
pandoc proof.md -o proof.pdf -H layout.tex --pdf-engine=pdflatex -V geometry:margin=0.91in -V papersize:a4 -V fontsize=11pt -V colorlinks=true -V fontfamily=newtxtext
```

OpenAI Codex (gpt-6.3-astra xhigh) assisted research, derivation, code and writing. Original text and data: [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code: [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0). Source excerpts retain their original attribution.
