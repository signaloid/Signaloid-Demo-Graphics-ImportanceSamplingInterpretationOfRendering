# Source code

## main.c
Entry point. Parses the command line (and reads the input CSV file, if given)
into the `KernelParameters`, runs the UxHw or Monte Carlo kernel, and prints
the outputs.

## kernel.c/h
Kernels and shared math. Owns the static scene (a horizontal Lambertian
patch with a rectangular area light above it), the Vec3 operations, and the
orthonormal-basis helper. `calculateOutputUxHw()` sets the two uniform inputs
and evaluates `estimateRadianceUxHw` once; `calculateOutputMonteCarlo()` does
the same with `estimateRadianceMonteCarlo` in the Monte Carlo loop. Both take
the `KernelParameters` declared in `kernel.h`.

## rendering-monte-carlo.c
Monte Carlo kernel. Implements the three importance-sampling estimators
(uniform hemisphere, cosine-weighted, light) using plain branched math —
data-dependent guards are kept as ordinary `if` statements since each MC
iteration sees scalar samples. Exposes `estimateRadianceMonteCarlo()`.

## rendering-uxhw.c
UxHw single-shot kernel. Exposes `estimateRadianceUxHw()`. When the light
is a rectangle centred above the shading point and facing it (the built-in
scene), each estimator is evaluated in closed form, with each input used
once (the two hemisphere estimators only with the default uniform inputs):
the uniform estimator as an exact hit probability mixed with the inverse
conditional distribution of the hit cosine, the cosine-weighted estimator
as two point masses with the rectangle's form factor as weight, and the
light-sampling estimator as `scale * area * height^2 / (height^2 + a^2 +
b^2)^2`, evaluated per joint value of `u1` and `u2` with
`UxHwDoublePropagateFunction`. Otherwise (other scenes, or hemisphere
estimators with inputs set by `-f`, `-s` or `-i`) it lifts the branched
per-sample estimator of `rendering-monte-carlo.c` to the joint distribution
of the two inputs with `UxHwDoublePropagateFunction`, so that the ray-miss
and small-pdf branches and the integrand / pdf ratio are evaluated per
joint input value.

## utilities.c/h
These contain utility methods for parsing, setting, and reporting
the usage of demo-specific command-line arguments of C/C++ demo applications.
These methods call similar methods from `common.c` for handling
command-line arguments common to all of our C/C++ demo applications.

## common.c/h
These contain utility methods for parsing, setting, and reporting
the usage of command-line arguments common to all of our C/C++ demo applications,
as well as other methods that we commonly use across our
C/C++ demo applications, e.g., standard methods for I/O handling. These
source files are symlinks to the original files contained in the repository
[Signaloid-Demo-CommonUtilityRoutines](https://github.com/signaloid/Signaloid-Demo-CommonUtilityRoutines)
which is included as a submodule in `submodules/common`.

## uxhw.c/h
These contain methods that implement the probabilistic versions of the methods
in the UxHw API (e.g., `UxHwDoubleGaussDist`) and uses the GNU Scientific Library (GSL)
random number generators to achieve that. This allows building our C/C++ demo applications
natively (i.e., on conventional architectures) and running native Monte Carlo evaluations
of our C/C++ demo applications without modifying the source code.
These source files are symlinks to the original files and are contained in the repository
[Signaloid-Demo-UxHwCompatibilityForNativeExecution](https://github.com/signaloid/Signaloid-Demo-UxHwCompatibilityForNativeExecution)
which is included as a submodule in `submodules/compat`.

## config.mk
Signaloid cores use this file to identify the source codes they will use when
building the C/C++ demo application.

# To Build Natively on Non-Signaloid Platforms

From the repository root, run `make local-build`. The main
[README](../README.md#running-locally) lists the prerequisites.
