# CS:APP Performance Lab

This repository contains a customized version of the CS:APP Performance Lab focused on optimizing two image-processing kernels:

- `bilateral`: a bilateral filter on RGB images
- `blur`: a 5x5 box blur on RGB images

The benchmark harness checks correctness, measures cycles per element (CPE), and reports speedup against baseline reference values.


## What the Lab Measures

Each kernel processes a square `dim x dim` image stored as a 1D array of:

```c
typedef struct {
  unsigned short red;
  unsigned short green;
  unsigned short blue;
} pixel;
```

The driver tests dimensions:

- `64`
- `128`
- `256`
- `512`
- `1024`

It also validates an odd-sized case (`96 x 96`) to ensure boundary handling is correct and not accidentally specialized only for powers of two.

### Bilateral Filter

The bilateral filter combines:

- a spatial Gaussian weight based on pixel distance
- a range Gaussian weight based on RGB similarity

This preserves edges better than a plain blur because nearby pixels with very different colors receive smaller weights.

Current parameters in [`csapp-performance-lab/kernels.c`]:

- radius: `2`
- spatial sigma (`sigma_s`): `2.0`
- range sigma (`sigma_r`): `50000.0`
- boundary rule: mirror padding

### Box Blur

The blur kernel computes the average color over a `5 x 5` neighborhood:

- radius: `2`
- boundary rule: mirror padding

## Optimized Implementations

Both naive and optimized versions are registered with the driver so they can be checked and benchmarked side by side.

### Optimized `bilateral`

The optimized bilateral implementation keeps the same output as the naive reference but reduces constant overhead by:

- precomputing mirrored row/column indices for boundary handling
- precomputing the fixed `5 x 5` spatial Gaussian weights once per run
- building a lookup table for range weights
- manually unrolling the `5 x 5` neighborhood accumulation
- reusing row pointers to avoid repeated index arithmetic

This version is still a direct neighborhood evaluation, but it removes a large amount of repeated work inside the hot loop.

### Optimized `blur`

The optimized blur uses a two-stage sliding-window approach:

1. Compute horizontal `5`-pixel running sums for every row.
2. Reuse those partial sums vertically to produce final `5 x 5` averages.

Key ideas:

- mirrored index map reused for borders
- temporary row-sum buffers for `R`, `G`, and `B`
- vertical column accumulators updated incrementally
- fallback to `naive_blur` if workspace allocation fails

This removes most redundant additions and behaves much more like a separable running-sum filter than the naive nested-loop version.

## Building

From the repository root:

```bash
make driver
```
The build produces:

- `driver`: benchmark executable
- object files for the driver and support modules

To clean build artifacts:

```bash
make clean
```

## Running

Run the full benchmark suite:

```bash
./driver
```

### Useful Driver Flags

The driver supports these options:

- `-h`: print help
- `-g`: autograder mode; benchmarks only `bilateral()` and `blur()`
- `-d <file>`: dump registered benchmark names
- `-f <file>`: run only benchmark names listed in a dump file
- `-q`: quit after dumping benchmark names
- `-s <seed>`: set random seed
- `-t`: skip the team-name check


## Results


Best geometric-mean speedups:

- `bilateral`: `4.5x`
- `blur`: `8.3x`

Observed best versions:

- `bilateral: My optimized version`
- `blur: My optimized version`

Condensed results:

| Kernel | Version | Mean Speedup |
| --- | --- | ---: |
| Bilateral | naive baseline | 1.0x |
| Bilateral | optimized | 4.5x |
| Blur | naive baseline | 1.0x |
| Blur | optimized | 8.3x |

These speedup ratios are designed to be machine-independent in the practical sense that they normalize performance against the naive implementation from the same run. Raw CPE values vary across CPUs, cache hierarchies, and compiler environments, but the ratios remain meaningful because they answer the same question on every machine: how much faster is the optimized kernel than its naive counterpart under identical local conditions.


## Correctness Checks

Before timing a kernel, the driver verifies that:

- the source image was not modified
- the produced output matches the reference computation
- border behavior works for both power-of-two and odd dimensions

If a kernel is incorrect, the driver prints a representative failing pixel and stops benchmarking that version.

## Portability Notes

The Makefile includes platform detection for Linux, macOS, and Windows-style environments, but the timing backend in [`csapp-performance-lab/clock.c`](csapp-performance-lab/clock.c) is primarily implemented for:

- x86 / x86_64 via `rdtsc`
- Alpha

In practice, this repository is currently best treated as a Linux x86_64 project unless the timing layer is extended for other architectures.

## Customization

If you want to experiment further, the main places to modify are:

- [`csapp-performance-lab/kernels.c`](csapp-performance-lab/kernels.c) to change algorithms
- [`csapp-performance-lab/driver.c`](csapp-performance-lab/driver.c) if you want different test dimensions or reporting behavior

## Summary

This project is a benchmarking lab for low-level image-kernel optimization. It demonstrates how much performance can be recovered from the same computation by reducing repeated indexing, precomputing stable values, reusing memory intelligently, and replacing naive neighborhood scans with sliding-window style accumulation where possible.
