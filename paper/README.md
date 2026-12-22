# Five nights or eight?

[Read the preprint](five-nights.pdf) · [Editable source](main.tex) · [Claim index](PROOF.md) · [Study guide](../README.md)

**Preprint, 22 December 2026.** This paper awaits review by outside
researchers and may be revised.

Three possible orbits lead to two places next year. A fixed choice
of nights has to cover both ways in which an orbit can hide. An
adaptive choice can use the first measurements to decide what to
read next. In this example the minimum cost is **five instead of
eight distinct readings**.

The preprint settles a question left open by the
[earlier note](https://github.com/chris-hadad/gaia-hidden-lenses/tree/cac3baead2f1928603e0ff22a41f2406897d9c10).
Five still suffice when every night can be arbitrarily brighter
than the assumed minimum. The noise must stay fixed. The trick is
to add the **same random offset** to both scores before rounding
each night. One can then bound the effect of brighter light even
when it changes the next choice. Start with the worked example in Section 3.
The old rule used another cutoff and another rounding scheme.

The result needs three specified possibilities, a fixed background,
independent Gaussian pixel errors, accurate registration and equal
costs in an archive. The paper gives an explicit small allowance
for perturbations. It makes no claim of discovery, real survey
coverage, optimal order at a telescope or saving actual observing
time. See [credit and AI assistance](../AI-ASSISTANCE.md).

## Run the checks

Start at the **repository root**. No installation, download or network
is part of the scripts. Use Python 3.12 or newer with NumPy for the
certificates and SciPy for the separate numerical checks. The tested
versions were Python 3.14.8, NumPy 2.4.3 and SciPy 1.17.1. The short
input and figure checks use just the standard library.

~~~sh
python3 -BS -W error paper/inputs.py
python3 -BS -W error paper/plot.py --check
python3 -B -W error paper/test_paper.py
python3 -B -W error paper/floor.py
python3 -B -W error paper/certificate.py
python3 -B -W error paper/crosscheck.py
python3 -B -W error paper/cross_floor.py
~~~

Allow 1 GiB of memory and several minutes, longer under contention.
The tests check ties, order, missing probability, boundary conditions
and deliberate failures. Expect the floor calculation to report three
success integers greater than 99011005, 80313005 and 80140005,
respectively. The longer certificate also checks four readings, both
fixed comparisons, the earlier controller and three failure cases.
The last two programs use different numerical methods. A failure in
any program calls for investigation before relying on the result.
Keep [the original reproducibility checks](../checks/README.md)
with this edition.

## Build the PDF

Start in a new directory containing only [main.tex](main.tex) and
[calendar.tex](calendar.tex). The bibliography and all math are
editable. The figure uses LaTeX drawing commands. The script
[plot.py](plot.py) also prints its source when run without options.
No external figures, shell escape, bibliography manager, source
archives or previous build files are needed.

~~~sh
export TZ=UTC SOURCE_DATE_EPOCH=1797897600 FORCE_SOURCE_DATE=1
for pass in 1 2 3 4 5
do
    pdflatex -halt-on-error -interaction=nonstopmode -no-shell-escape -recorder -jobname=main main.tex || exit 1
done
~~~

Use a recent pdfLaTeX with tagging support. The verified build uses
TeX Live 2026, Latin Modern, AMS, booktabs, geometry, microtype,
xcolor, etoolbox and hyperref. The file `main.pdf` is the reading copy under
its build name. Check for stable references and PDF hashes on the
last passes. Different toolchains may give different bytes. The
tagged file includes a description of the figure. Text extraction
can change the order of mathematical symbols. Use the editable
source for exact formulas. No accessibility certification is claimed.
