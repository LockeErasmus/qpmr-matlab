# Quasi-Polynomial Mapping based Rootfinder: QPmR V3

This repository containts QPmR V3 for MATLAB. QPmR computes zeros of 
quasi-polynomials in a rectangular region of the complex plane. It combines
contour mapping of zero-level curves, quad-tree subdivision of the search
region and Newton refinement.

The algorithm is implemented in the same fashion as
[V2 version](https://control.fs.cvut.cz/en/qpmr/) and is syntax backward 
compatible. It keeps the legacy positional
arguments from the older QPmR releases, while adding name-value options for
new solver control. 
This means that you can replace your old `QPmR.m` file with the one
located at `src/QPmR.m` and just run your old code.

https://github.com/user-attachments/assets/1f3c3ab8-cc7f-4891-972c-2919379521e9

## Implemented Features

- Matrix-vector input for quasi-polynomials with polynomial coefficients and delays.
- Function-handle input for general analytic functions.
- Optional automatic region estimation in matrix-vector mode when `Region = []`.
- Adaptive tree search with `BFS` or `DFS` traversal.
- Newton refinement of contour-intersection guesses.
- multiplicity heuristic
- visualization of the spectrum and delay-distribution diagram.

## Quick Start

Copy `QPmR.m` file located at `src/QPmR.m` into your project (next to script you intend to run) and use the function `QPmR`.

For instance

```matlab
P = [1 0;
	 0 1];
D = [0; 1];
Region = [];

[R, Y] = QPmR(Region, P, D);
```

Example function-handle usage:

```matlab
Fun = @(s) s + exp(-s);
Region = [-3 3 0 10];
[R, Y] = QPmR(Region, Fun);
```

### Note on legacy Positional Arguments

The original QPmR V2 positional arguments are still supported:

- `e` - target accuracy. If `e = -1`, the default is chosen automatically.
- `ds` - grid step. If `ds = -1`, the step is chosen automatically.
- `gr` - visualization flag. Use `gr = 1` to enable plots.

For instance, the following syntax for also plotting the results is valid

```matlab
[R, Y] = QPmR(Region, P, D, -1, -1, 1);
```

### Name-Value Options

You can control V3 specific behaviour via name-value options.

| Option | Default | Meaning |
| --- | --- | --- |
| `powerOrder` | `'descending'` | Coefficient order in `P`; use `'ascending'` for `[a0 a1 ...]`. |
| `verbose` | `false` | Print progress information. |
| `maxGridSize` | `64e6` | Grid memory threshold in bytes. |
| `useNewtonMethod` | `true` | Enable Newton refinement. |
| `newtonMethodMaxIter` | `20` | Maximum Newton iterations. |
| `newtonMethodTol` | `1e-6` | Newton stopping tolerance. |
| `useMultiplicityHeuristic` | `false` | Estimate root multiplicities from clustered roots. |
| `searchMaxNodes` | `100` | Maximum number of search-tree nodes. |
| `searchStrategy` | `'BFS'` | Tree traversal strategy, either `'BFS'` or `'DFS'`. |

## Examples

See the scripts in [examples/](examples/). We recommend starting with these 3
examples:

- [examples/example01.m](examples/example01.m) - Simple example where roots can be analyticaly validated
- [examples/example02.m](examples/example02.m) - Complex retarded example
- [examples/example03.m](examples/example03.m) - Complex neutral example

## Acknowledgments

This work was supported by the European Union under the project Robotics and Advanced Industrial Production, reg. no. CZ.02.01.01/00/22_008/0004590; by the project 24-10301S of the Czech Science Foundation.

## License

This package is available under [GNU GPLv3 license](./LICENSE).

## How to cite?

In published work relying on the use of `QPmR v3 algorithm`, we kindly ask authors to refer to the following [article](https://doi.org/10.1016/j.jocs.2026.103023).

```bibtex
@article{peichl2026qpmr,
author = {Peichl, Adam and Vyhl{\'\i}dal, Tom{\'a}{\v{s}}},
title = {QPmR V3: An enhanced implementation of a quasi-polynomial mapping-based root-finder},
journal = {Journal of Computational Science},
volume = {102},
pages = {103023},
year = {2027},
issn = {1877-7503},
doi = {10.1016/j.jocs.2026.103023},
url = {https://www.sciencedirect.com/science/article/pii/S1877750326002413}
}
```
