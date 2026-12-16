/*
 *	Copyright (c) 2023-2026, Signaloid.
 *
 *	Permission is hereby granted, free of charge, to any person obtaining a copy
 *	of this software and associated documentation files (the "Software"), to deal
 *	in the Software without restriction, including without limitation the rights
 *	to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
 *	copies of the Software, and to permit persons to whom the Software is
 *	furnished to do so, subject to the following conditions:
 *
 *	The above copyright notice and this permission notice shall be included in all
 *	copies or substantial portions of the Software.
 *
 *	THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
 *	IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
 *	FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
 *	AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
 *	LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
 *	OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
 *	SOFTWARE.
 */

#pragma once

#include <stdlib.h>
#include <stdbool.h>

typedef enum
{
	kInputDistributionIndexU1 = 0,
	kInputDistributionIndexU2,
	kInputDistributionIndexMax,
} InputDistributionIndex;

typedef enum
{
	kOutputDistributionIndexUniformRadiance = 0,
	kOutputDistributionIndexCosineRadiance,
	kOutputDistributionIndexLightRadiance,
	kOutputDistributionIndexMax,
} OutputDistributionIndex;

/**
 *	@brief	Inputs consumed by the kernels. The caller populates it from the
 *		command-line arguments (and, when input from file is enabled, from
 *		the input CSV file), so the kernels do not depend on the demo's
 *		`CommandLineArguments`.
 */
typedef struct
{
	double  inputVariables[kInputDistributionIndexMax];     /* Fixed values of `u1` and `u2`, or the distributions read from the input file. */
	bool    isInputVariableSet[kInputDistributionIndexMax]; /* Whether each input was fixed on the command line. */
	bool    isInputFromFileEnabled;                         /* Whether `inputVariables` holds the distributions read from the input file. */
} KernelParameters;

/*
 *	Scaled-integer configuration constants. Decimals are encoded as
 *	scaled/divisor pairs since C99 enums only admit integral values.
 */
typedef enum
{
	kConfigScaleFactor                      = 100,
	kConfigLightSizeScaled                  = 200,
	kConfigLightHeightScaled                = 300,
	kConfigLightRadianceScaled              = 1000,
	kConfigAlbedoScaled                     = 80,
	kConfigEpsilonExponent                  = 10,
	kConfigLuminanceRedScaled               = 2126,
	kConfigLuminanceGreenScaled             = 7152,
	kConfigLuminanceBlueScaled              = 722,
	kConfigLuminanceScaleFactor             = 10000,
	kConfigOrthonormalBasisThresholdScaled  = 9,
	kConfigOrthonormalBasisThresholdDivisor = 10,
	kConfigLightSampleOffsetScaled          = 5,
	kConfigLightSampleOffsetDivisor         = 10
} ConfigConstants;

typedef struct
{
	double  x;
	double  y;
	double  z;
} Vec3;

typedef struct
{
	Vec3    center;
	Vec3    normal;
	Vec3    radiance;
	double  width;
	double  height;
} AreaLight;

typedef struct
{
	Vec3    position;
	Vec3    normal;
	Vec3    albedo;
} ShadingPoint;

/*
 *	Shared math helpers implemented in kernel.c and consumed by both
 *	rendering-monte-carlo.c and rendering-uxhw.c.
 */
double
getEpsilon(void);

Vec3
vec3Add(Vec3 * a, Vec3 * b);

Vec3
vec3Sub(Vec3 * a, Vec3 * b);

Vec3
vec3Scale(Vec3 * v, double s);

Vec3
vec3Multiply(Vec3 * a, Vec3 * b);

double
vec3Dot(Vec3 * a, Vec3 * b);

Vec3
vec3Normalize(Vec3 v);

double
vec3Luminance(Vec3 rgb);

void
createOrthonormalBasis(Vec3 * normal, Vec3 * tangent, Vec3 * bitangent);

Vec3
localToWorld(Vec3 * local, Vec3 * tangent, Vec3 * bitangent, Vec3 * normal);

/**
 *	@brief	UxHw calculation kernel. Sets `u1` and `u2` (from `parameters`,
 *		or as uniform distributions on [0, 1] when not fixed) and evaluates
 *		the selected importance-sampling estimator(s) once, using
 *		distributional arithmetic.
 *
 *	@param	parameters	: The kernel inputs.
 *	@param	outputSelect	: Output to compute, or `kOutputDistributionIndexMax` for all outputs.
 *	@param	outputVariables	: Array of size `kOutputDistributionIndexMax` to fill.
 */
void
calculateOutputUxHw(
	const KernelParameters *    parameters,
	size_t                      outputSelect,
	double *                    outputVariables);

/**
 *	@brief	Monte Carlo calculation kernel. Runs `numberOfMonteCarloIterations`
 *		iterations, each drawing `u1` and `u2` (unless fixed in
 *		`parameters`) and evaluating the selected estimator, and stores
 *		each iteration's value in `monteCarloOutputSamples`.
 *
 *	@param	parameters			: The kernel inputs.
 *	@param	outputSelect			: Output to compute. Must be a single output.
 *	@param	numberOfMonteCarloIterations	: Number of Monte Carlo iterations to run.
 *	@param	outputVariables			: Array of size `kOutputDistributionIndexMax`. Receives the outputs of the last iteration.
 *	@param	monteCarloOutputSamples		: Array of `numberOfMonteCarloIterations` doubles, filled with samples.
 */
void
calculateOutputMonteCarlo(
	const KernelParameters *    parameters,
	size_t                      outputSelect,
	size_t                      numberOfMonteCarloIterations,
	double *                    outputVariables,
	double *                    monteCarloOutputSamples);

/*
 *	Per-sample estimators. Each computes the three importance-sampling
 *	estimators for one `(u1, u2)` draw and writes the selected one(s) into
 *	`outputVariables`. The Monte Carlo estimator uses plain branched math;
 *	the UxHw estimator uses closed forms for a light centred above the
 *	shading point (`areInputsUniform`: `u1` and `u2` are the uniform
 *	distributions on [0, 1], which the two hemisphere closed forms need),
 *	and otherwise lifts the Monte Carlo estimator to the joint
 *	distribution of `(u1, u2)` with `UxHwDoublePropagateFunction`.
 */
void
estimateRadianceMonteCarlo(
	ShadingPoint *  shadingPoint,
	AreaLight *     areaLight,
	size_t          outputSelect,
	double *        inputVariables,
	double *        outputVariables);

void
estimateRadianceUxHw(
	ShadingPoint *  shadingPoint,
	AreaLight *     areaLight,
	size_t          outputSelect,
	bool            areInputsUniform,
	double *        inputVariables,
	double *        outputVariables);
