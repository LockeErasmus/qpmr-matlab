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

<table>
	<tr>
		<td align="center" width="50%">
			<a href="docs/maps.png">
				<img src="docs/maps.png" alt="QPmR maps" width="100%" />
			</a>
		</td>
		<td align="center" width="50%">
			<a href="docs/region_heuristic.png">
				<img src="docs/region_heuristic.png" alt="QPmR region heuristic" width="100%" />
			</a>
		</td>
	</tr>
</table>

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
- [examples/example02.m](examples/example02.m) - Complex neutral example

## Credits

This project is based on ... TODO 
