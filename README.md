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

## Syntax

```matlab
[R, Y] = QPmR(Region, P, D)
[R, Y] = QPmR(Region, Fun)
[R, Y] = QPmR(Region, P, D, e, ds, gr)
[R, Y] = QPmR(Region, Fun, e, ds, gr)
[R, Y] = QPmR(..., 'Name', Value, ...)
```

`Region` must be a real vector with four elements:

```matlab
Region = [real_min real_max imag_min imag_max]
```

To invoke region heuristic, just pass `Region=[]`.

## Input Formats

### Matrix-vector mode

Use this mode for quasi-polynomials of the form

```matlab
Q(s) = sum_k p_k(s) * exp(-D(k) * s)
```

where:

- `P` is an `N x M` matrix of polynomial coefficients.
- `D` is an `N x 1` vector of delays.
- Each row of `P` corresponds to one delay term.
- By default, coefficients are ordered from highest power to constant term.
- Set `'powerOrder', 'ascending'` if the coefficients are stored as `[a0 a1 ... a_n]`.
- Delays should be nonnegative and at least one delay should be `0`.

If `Region` is empty in matrix-vector mode, QPmR estimates a search region automatically.

### Function-handle mode

Use this mode for a callable MATLAB function `Fun` that evaluates the target function. In this mode `Region` must be provided explicitly.

## Quick Start

```matlab
P = [1 0;
	 0 1];
D = [0; 1];
Region = [];

[R, Y] = QPmR(Region, P, D, 'verbose', true);
```

Example function-handle usage:

```matlab
Fun = @(s) s + exp(-s);
[R, Y] = QPmR([-3 3 0 10]);
```

## Legacy Positional Arguments

The original QPmR positional arguments are still supported:

- `e` - target accuracy. If `e = -1`, the default is chosen automatically.
- `ds` - grid step. If `ds = -1`, the step is chosen automatically.
- `gr` - visualization flag. Use `gr = 1` to enable plots.

## Name-Value Options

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
