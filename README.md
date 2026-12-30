# Commuting families of Hadamard matrices 6: extremal tori

**T. Banica and S. Pineda Montoya** (2026)

[Paper (PDF, 40 pages)](154.pdf) · [LaTeX source](154.tex) · [Code and reference files](code154/)

[Hexagon 2612.11667](https://hexagonmath.org/2612.11667v1) · [Zenodo 10.5281/zenodo.25772835](https://doi.org/10.5281/zenodo.25772835)

## How many extremal tori pass through the same matrix?

At order 16 the maximal affine dimension is 10. A single real Hadamard matrix lies on [at least four inequivalent tori](154.pdf#page=11) of that dimension. One way to distinguish them is to count how many rows each phase meets.

For a fixed partition into four blocks, the enumeration yields [12,835 labelled supports in 13 orbits](154.pdf#page=36). Each orbit gives a continuum of inequivalent tori.

There is also a rigidity result. At a Hermitian point up to a scalar, equality in the dimension bound forces the tangent space to determine a [unique affine torus](154.pdf#page=17) containing the connected component.

## Reproducing the calculations

Use Python 3.10 or later with the standard library. Keep Python assertions enabled. The directory called `code6-5-6` in the paper is [code154/](code154/) here.

Start in the repository root. The loop compares each run with its reference file and writes new output to `.out` files. A successful comparison produces no differences.

```sh
cd code154
for name in swaps rigidity rigidity25 tripartite partitions orbits
do
    python3 -B "$name.py" > "$name.out" || exit 1
    diff -u "$name.txt" "$name.out" || exit 1
done
```

[swaps.py](code154/swaps.py) checks the eight choices of swaps and the four row profiles at a common real point. The two rigidity programs check the integer restrictions at orders 16 and 25. [tripartite.py](code154/tripartite.py) treats the tripartite construction. The last two programs enumerate supports and group them into orbits. The [orbit table](code154/orbits.txt) gives 13 orbits with 12,835 labelled supports in total.

## Building the paper

Run `pdflatex 154.tex` three times from the repository root to resolve the contents and cross-references. The [computational section](154.pdf#page=39) describes how the programs relate to the proofs.
