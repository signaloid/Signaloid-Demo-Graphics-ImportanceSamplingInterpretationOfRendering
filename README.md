[<img src="https://assets.signaloid.io/add-to-signaloid-cloud-logo-dark-latest.png#gh-dark-mode-only" alt="[Add to signaloid.io]" height="30">](https://signaloid.io/repositories?connect=https://github.com/signaloid/Signaloid-Demo-Graphics-ImportanceSamplingInterpretationOfRendering#gh-dark-mode-only)
[<img src="https://assets.signaloid.io/add-to-signaloid-cloud-logo-light-latest.png#gh-light-mode-only" alt="[Add to signaloid.io]" height="30">](https://signaloid.io/repositories?connect=https://github.com/signaloid/Signaloid-Demo-Graphics-ImportanceSamplingInterpretationOfRendering#gh-light-mode-only)


# Importance Sampling for the Rendering Equation

This demo estimates a lighting integral that appears in the [rendering
equation](https://en.wikipedia.org/wiki/Rendering_equation), which describes the
outgoing radiance at a surface point as emission plus reflected light:

$$L_o(p, \omega_o) = L_e(p, \omega_o) + \int_{\Omega} f_r(p, \omega, \omega_o) L_i(p, \omega) \cos\theta d\omega$$

The variables:

- $\omega$ is the incoming light direction at the shading point $p$, a unit vector pointing
  into the upper hemisphere $\Omega$.
- $\omega_o$ is the outgoing direction (the direction we are viewing from).
- $\theta$ is the polar angle between $\omega$ and the surface normal $n$, so
  $\cos\theta = n \cdot \omega$.
- $d\omega = \sin\theta d\theta d\phi$ is the differential **solid angle** on the unit
  hemisphere; the hemisphere has total measure $\int_\Omega d\omega = 2\pi$ sr.
- $f_r = \rho/\pi$ is the Lambertian BRDF. $\rho$ is the surface albedo.
- $L_e$ is the emitted radiance from $p$ itself.
- $L_i(p, \omega)$ is the incoming radiance from direction $\omega$. In this scene it is
  non-zero only when the ray from $p$ in direction $\omega$ hits the area light.

This demo's surface does not emit ($L_e = 0$) so the outgoing radiance reduces to the
lighting integral

$$L = \int_{\Omega} f_r L_i(p, \omega) \cos\theta d\omega$$

which the demo estimates three different ways. Each way is an instance of
*importance sampling*: rewriting the integral as an expectation under a chosen
proposal distribution $q(\omega)$ and estimating that expectation. The three choices
of $q$ (uniform on the hemisphere, cosine-weighted, and direct on the light) give
estimators with the **same mean** ($L$) but variances that differ by ~2000×. The
point of the demo is to show that variance reduction, both as a Monte Carlo loop on
a CPU and as single-shot distributional execution on the [Signaloid UxHw
acceleration platform](https://signaloid.com/technology).

## Background

### The scene

The scene is intentionally minimal. It is a horizontal Lambertian patch at the origin
(albedo 0.8) with a rectangular area light above it (height 3.0, side 2.0, radiance
10.0). With that geometry $L_i$ is zero on almost every direction in $\Omega$. Light
only "comes from" a small solid angle around the source. That sparsity is what makes
the choice of proposal matter.

### Importance sampling

Let $f(\omega) = f_r \cdot L_i(\omega) \cdot \cos\theta$ be the integrand. For any
probability density $q(\omega)$ on $\Omega$ that is non-zero wherever $f$ is, we can
rewrite the integral as an expectation:

$$L = \int_\Omega \frac{f(\omega)}{q(\omega)} q(\omega) d\omega = \mathbb{E}_{\omega \sim q}\left[\frac{f(\omega)}{q(\omega)}\right]$$

The $1/q$ correction keeps the estimator unbiased no matter which $q$ we pick. The
Monte Carlo estimator with $N$ i.i.d. samples $\omega_i \sim q$ is

$$\hat L_N = \frac{1}{N} \sum_{i=1}^N \frac{f(\omega_i)}{q(\omega_i)}$$

with variance $\tfrac{1}{N}\mathrm{Var}_q(f/q)$. The variance is zero when
$q \propto f$ and grows when $q$ misses where $f$ has mass. That is the lever the
three strategies pull.

### The three strategies (the three `-S` outputs)

| `-S` | Proposal $q(\omega)$ | Why this $q$ | Variance |
|------|----------------------|--------------|----------|
| 0 | $q_{\text{uni}} = 1/(2\pi)$ | Uniform on the hemisphere, the baseline | High: most samples miss the light, so $f = 0$ on most draws |
| 1 | $q_{\cos} = \cos\theta/\pi$ | Cancels the $\cos\theta$ in the integrand: $f/q_{\cos} = \rho L_i$ | Lower: cosine factor removed, but $L_i$ is still zero on most directions |
| 2 | $q_{\text{light}}(\omega) = \|y-p\|^2/(A\cos\theta_y)$ | Sample $y$ uniformly on the light's area $A$, then convert the area-domain density $1/A$ to a solid-angle density via the Jacobian | Lowest: every sample hits the light, so $L_i \ne 0$ on every draw |

### What `outputVariables[i]` is (and what its moments mean)

In code, `outputVariables[i]` holds the single-sample IS estimator for strategy `i`:

$$\frac{Y(f(\omega))}{q_i(\omega)} \quad \text{where} \quad \omega = \mathrm{sample}_{q_i}(u_1, u_2)$$

$Y(\cdot)$ is Rec. 709 luminance (the RGB-to-scalar projection in `vec3Luminance`)
and $u_1, u_2 \sim \mathrm{Uniform}[0,1]$. The same scalar takes on different roles
in the two execution modes:

- **Native Monte Carlo** (`-M N`, for example $N = 10000$): each iteration draws fresh
  $u_1, u_2$ from a PRNG, `outputVariables[i]` is *one sample* from the estimator's
  distribution, and the demo averages $N$ samples to estimate $L$ and reports their
  sample variance.
- **Single-shot UxHw®** (the default when running on the Signaloid UxHw
  acceleration platform): $u_1, u_2$ are themselves
  $\mathrm{Uniform}[0,1]$ **distributions**, the runtime lifts the whole scalar
  arithmetic chain to distributional arithmetic, and `outputVariables[i]` ends up
  being the *full distribution* of $Y(f)/q_i$ over $(u_1, u_2)$. Then
  `UxHwDoubleNthMoment(outputVariables[i], 1)` equals $L$ (the radiance) and
  `UxHwDoubleNthMoment(outputVariables[i], 2)` is the per-sample variance, both
  computed from the distribution rather than estimated from a finite sample.

In both modes the three traced variables `outputVariables[0:2]` share the same
expected value ($L$) and differ only in variance. That is the variance-reduction
story, computed three ways.

## Getting started

### Cloning the repository

Clone the repository with its submodules:
```sh
git clone --recursive git@github.com:signaloid/Signaloid-Demo-Graphics-ImportanceSamplingInterpretationOfRendering.git
```

If you forgot to clone with `--recursive`, fetch the submodules with:
```sh
git submodule update --init
```

## Running on Signaloid Cloud Developer Platform

To run this application on the [Signaloid Cloud Developer Platform](https://signaloid.io), you need a Signaloid account. You can sign up using [this link](https://get.signaloid.io).

Once you have an account, click the "add to signaloid.io" button at the top of this README to connect this repository to the platform and run the application.

### Choosing a core

The default core, a C0Pro Rome core at precision 32 with dependency tracking `None`, gives accurate results for every output. These results were checked against a native Monte Carlo reference with 1,000,000 samples:

| Core type | Outputs it supports |
|---|---|
| Mercury | All, at precision 32 or more. |
| Rome (dependency tracking `None` or `Basic`) | All, at precision 32 or more. At precision 32 the means of all three outputs are within 0.2 percent of Monte Carlo, the variances of `-S 0` and `-S 1` within 0.2 percent, and the variance of `-S 2` within 0.5 percent. |
| Athens (dependency tracking `None` or `Basic`) | All, with the same accuracy as Rome. |
| Europa, Jupiter | Not evaluated. |

Mercury, Rome and Athens give the same results for this demo. At precision 16 the variance of `-S 2` is about 2 percent low. These checks use the default inputs. If you fix one input with `-f` or `-s`, or read the inputs from a file, use a precision of 128 or more for `-S 0` and `-S 1`.

## Running locally

You can compile and run this application locally as a native Monte Carlo implementation. The native build uses the GNU Scientific Library (GSL) to draw the input samples.

### Prerequisites

The native build needs GNU Make, a C compiler, and GSL.

On macOS, install the Xcode Command Line Tools and then install GSL with [Homebrew](https://brew.sh):
```bash
xcode-select --install
brew install gsl
```

On Linux (Debian/Ubuntu):
```bash
sudo apt-get install -y build-essential libgsl-dev
```

### Compilation and execution

From the repository root:
```bash
make local-build
./demo-native-mc -S 0 -M 10000      # Uniform hemisphere, 10000 Monte Carlo iterations
./demo-native-mc -S 1 -M 10000      # Cosine-weighted, 10000 Monte Carlo iterations
./demo-native-mc -S 2 -M 10000      # Light sampling, 10000 Monte Carlo iterations
./demo-native-mc -S 3               # All outputs, single-shot
make local-run-all                  # The first three commands above
```

In Monte Carlo mode the demo also writes the samples to `data.out`. The first line is the run time in microseconds and each following line is one sample.

## Command-line options

| Short | Long | Type | Default | Description |
|-------|------|------|---------|-------------|
| `-i` | `--input` | string | - | Path to an input CSV file with `u1` and `u2` columns (not valid with `-M`) |
| `-o` | `--output` | string | - | Path to output CSV file (ignored with `-M`) |
| `-S` | `--select-output` | int | 3 | Output to compute, see the table below |
| `-M` | `--multiple-executions` | int | 1 | Number of Monte Carlo iterations (only needed for local execution) |
| `-T` | `--time` | flag | false | Print the CPU time |
| `-j` | `--json` | flag | false | Print the output in JSON format |
| `-h` | `--help` | flag | false | Print the help message |
| `-f` | `--first-input-variable` | double | Uniform(0, 1) | Fix $u_1$ to a value in $[0, 1]$ |
| `-s` | `--second-input-variable` | double | Uniform(0, 1) | Fix $u_2$ to a value in $[0, 1]$ |

## Outputs

| `-S` | Output | Sampling strategy |
|------|--------|-------------------|
| 0 | Uniform hemisphere radiance | Uniform hemisphere sampling (1/2π PDF) |
| 1 | Cosine-weighted radiance | Cosine-weighted hemisphere sampling (cosθ/π PDF) |
| 2 | Light sampling radiance | Direct light area sampling |
| 3 | All outputs | Computes all three (not valid with `-M`) |

## Repository structure

```
src/
  main.c                      Entry point, input file reading, output printing
  kernel.c/h                  Scene set-up, shared vector math, input set-up, UxHw and Monte Carlo kernels
  rendering-monte-carlo.c     Monte Carlo estimators (estimateRadianceMonteCarlo)
  rendering-uxhw.c            UxHw estimators (estimateRadianceUxHw)
  utilities.c/h               Demo command-line options
  common.c/h                  -> submodules/common/ (shared command-line and I/O code)
  uxhw.c/h                    -> submodules/compat/ (UxHw API for native execution)
  config.mk                   Source file list for the Signaloid build
Makefile                      Native Monte Carlo build (make local-build)
signaloid.yaml                Signaloid core and traced variable configuration
```

## References

1. Kajiya, J. T. (1986). "The Rendering Equation." _ACM SIGGRAPH Computer Graphics_, 20(4), 143-150.
2. Veach, E. (1997). "Robust Monte Carlo Methods for Light Transport Simulation." PhD Thesis, Stanford University.
3. Pharr, M., Jakob, W., and Humphreys, G. (2016). "Physically Based Rendering: From Theory to Implementation" (3rd ed.). MIT Press.
4. Owen, A. B. (2013). "Monte Carlo Theory, Methods and Examples." Chapter 9: Importance Sampling.
5. [Signaloid Developer Documentation](https://docs.signaloid.io)
6. [UxHw API Reference](https://docs.signaloid.io/docs/uxhw-api/)
