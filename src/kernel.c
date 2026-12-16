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

/*
 *	Importance sampling for the rendering equation, kernels.
 *	Owns the scene state, the shared Vec3 / orthonormal-basis helpers, and
 *	the UxHw and Monte Carlo kernels, which call the mode-specific estimators.
 *
 *	Key references:
 *	    Kajiya (1986)         — rendering equation
 *	    Veach (1997)          — Monte Carlo light transport; light sampling
 *	    Pharr et al. (2016)   — Physically Based Rendering, Ch. 8, 13, 14
 *	    Owen (2013)           — importance sampling theory
 *	    Frisvad (2012)        — orthonormal basis from a unit vector
 *	    Lambert (1760)        — diffuse BRDF
 *	    ITU-R BT.709          — Rec. 709 luminance coefficients
 */

#include "kernel.h"
#include <math.h>
#include <stdbool.h>
#include <stdio.h>
#include <stdlib.h>
#include <uxhw.h>

/*
 *	Static scene: a horizontal Lambertian patch with a rectangular area light
 *	above it. Lazy-initialised on first call to a kernel.
 */
static ShadingPoint sceneShadingPoint;
static AreaLight    sceneAreaLight;
static bool         sceneInitialized = false;

double
getEpsilon(void)
{
	return pow(10.0, -(double) kConfigEpsilonExponent);
}

/*
 *	============================================================================
 *	Vec3 operations
 *	============================================================================
 */
Vec3
vec3Add(Vec3 * a, Vec3 * b)
{
	return (Vec3) { a->x + b->x, a->y + b->y, a->z + b->z };
}

Vec3
vec3Sub(Vec3 * a, Vec3 * b)
{
	return (Vec3) { a->x - b->x, a->y - b->y, a->z - b->z };
}

Vec3
vec3Scale(Vec3 * v, double s)
{
	return (Vec3) { v->x * s, v->y * s, v->z * s };
}

Vec3
vec3Multiply(Vec3 * a, Vec3 * b)
{
	return (Vec3) { a->x * b->x, a->y * b->y, a->z * b->z };
}

double
vec3Dot(Vec3 * a, Vec3 * b)
{
	return a->x * b->x + a->y * b->y + a->z * b->z;
}

Vec3
vec3Normalize(Vec3 v)
{
	double len = sqrt(vec3Dot(&v, &v));

	if (len < getEpsilon())
	{
		fprintf(
			stderr,
			"FATAL ERROR: vec3Normalize() called with zero-length vector (%.10e, %.10e, %.10e), length = %.10e\n",
			v.x, v.y, v.z, len
		);
		exit(EXIT_FAILURE);
	}

	return vec3Scale(&v, 1.0 / len);
}

/*
 *	Rec. 709 luminance: Y = 0.2126 R + 0.7152 G + 0.0722 B.
 */
double
vec3Luminance(Vec3 rgb)
{
	double  redCoeff    = (double) kConfigLuminanceRedScaled / (double) kConfigLuminanceScaleFactor;
	double  greenCoeff  = (double) kConfigLuminanceGreenScaled / (double) kConfigLuminanceScaleFactor;
	double  blueCoeff   = (double) kConfigLuminanceBlueScaled / (double) kConfigLuminanceScaleFactor;

	return redCoeff * rgb.x + greenCoeff * rgb.y + blueCoeff * rgb.z;
}

/*
 *	Build {tangent, bitangent, normal} orthonormal basis from a unit normal.
 *	Frisvad (2012). The `if` on `normal.x` is safe to keep as a hard branch:
 *	the only caller passes the static shading-point normal, which is
 *	non-distributional.
 */
void
createOrthonormalBasis(Vec3 * normal, Vec3 * tangent, Vec3 * bitangent)
{
	double threshold = (double) kConfigOrthonormalBasisThresholdScaled /
	                   (double) kConfigOrthonormalBasisThresholdDivisor;

	Vec3 reference;

	if (fabs(normal->x) > threshold)
	{
		reference = (Vec3) { 0.0, 1.0, 0.0 };
	}
	else
	{
		reference = (Vec3) { 1.0, 0.0, 0.0 };
	}

	double  dot     = vec3Dot(&reference, normal);
	Vec3    proj    = vec3Scale(normal, dot);

	*tangent = vec3Normalize(vec3Sub(&reference, &proj));

	bitangent->x    = normal->y * tangent->z - normal->z * tangent->y;
	bitangent->y    = normal->z * tangent->x - normal->x * tangent->z;
	bitangent->z    = normal->x * tangent->y - normal->y * tangent->x;

	return;
}

Vec3
localToWorld(Vec3 * local, Vec3 * tangent, Vec3 * bitangent, Vec3 * normal)
{
	return (Vec3) {
			   local->x * tangent->x + local->y * bitangent->x + local->z * normal->x,
			                       local->x * tangent->y + local->y * bitangent->y + local->z * normal->y,
			                       local->x * tangent->z + local->y * bitangent->z + local->z * normal->z
	};
}

/*
 *	============================================================================
 *	Scene initialisation
 *	============================================================================
 */
static void
initializeScene(void)
{
	if (sceneInitialized)
	{
		return;
	}

	double  albedoValue     = (double) kConfigAlbedoScaled / (double) kConfigScaleFactor;
	double  lightHeight     = (double) kConfigLightHeightScaled / (double) kConfigScaleFactor;
	double  lightSize       = (double) kConfigLightSizeScaled / (double) kConfigScaleFactor;
	double  lightRadiance   = (double) kConfigLightRadianceScaled / (double) kConfigScaleFactor;

	sceneShadingPoint.position  = (Vec3) { 0.0, 0.0, 0.0 };
	sceneShadingPoint.normal    = (Vec3) { 0.0, 1.0, 0.0 };
	sceneShadingPoint.albedo    = (Vec3) { albedoValue, albedoValue, albedoValue };

	sceneAreaLight.center   = (Vec3) { 0.0, lightHeight, 0.0 };
	sceneAreaLight.normal   = (Vec3) { 0.0, -1.0, 0.0 };
	sceneAreaLight.width    = lightSize;
	sceneAreaLight.height   = lightSize;
	sceneAreaLight.radiance = (Vec3) { lightRadiance, lightRadiance, lightRadiance };

	sceneInitialized = true;

	return;
}

/*
 *	============================================================================
 *	Inputs
 *	============================================================================
 */

/**
 *	@brief	Set `u1` and `u2` for one evaluation: the distributions read from
 *		the input file if input from file is enabled, otherwise the value
 *		fixed on the command line or a uniform distribution on [0, 1].
 *
 *	@param	parameters	: The kernel inputs.
 *	@param	inputVariables	: Array of size `kInputDistributionIndexMax` to fill.
 */
static void
setInputVariables(const KernelParameters * parameters, double * inputVariables)
{
	if (parameters->isInputFromFileEnabled)
	{
		inputVariables[kInputDistributionIndexU1]   = parameters->inputVariables[kInputDistributionIndexU1];
		inputVariables[kInputDistributionIndexU2]   = parameters->inputVariables[kInputDistributionIndexU2];

		return;
	}

	if (parameters->isInputVariableSet[kInputDistributionIndexU1])
	{
		inputVariables[kInputDistributionIndexU1] = parameters->inputVariables[kInputDistributionIndexU1];
	}
	else
	{
		inputVariables[kInputDistributionIndexU1] = UxHwDoubleUniformDist(0.0, 1.0);
	}

	if (parameters->isInputVariableSet[kInputDistributionIndexU2])
	{
		inputVariables[kInputDistributionIndexU2] = parameters->inputVariables[kInputDistributionIndexU2];
	}
	else
	{
		inputVariables[kInputDistributionIndexU2] = UxHwDoubleUniformDist(0.0, 1.0);
	}

	return;
}

/*
 *	============================================================================
 *	Kernels
 *	============================================================================
 */
void
calculateOutputUxHw(
	const KernelParameters *    parameters,
	size_t                      outputSelect,
	double *                    outputVariables)
{
	double inputVariables[kInputDistributionIndexMax];

	bool areInputsUniform = !parameters->isInputFromFileEnabled &&
	                        !parameters->isInputVariableSet[kInputDistributionIndexU1] &&
	                        !parameters->isInputVariableSet[kInputDistributionIndexU2];

	setInputVariables(parameters, inputVariables);
	initializeScene();
	estimateRadianceUxHw(
		&sceneShadingPoint,
		&sceneAreaLight,
		outputSelect,
		areInputsUniform,
		inputVariables,
		outputVariables
	);

	return;
}

void
calculateOutputMonteCarlo(
	const KernelParameters *    parameters,
	size_t                      outputSelect,
	size_t                      numberOfMonteCarloIterations,
	double *                    outputVariables,
	double *                    monteCarloOutputSamples)
{
	double inputVariables[kInputDistributionIndexMax];

	initializeScene();

	for (size_t ii = 0; ii < numberOfMonteCarloIterations; ii++)
	{
		setInputVariables(parameters, inputVariables);
		estimateRadianceMonteCarlo(
			&sceneShadingPoint,
			&sceneAreaLight,
			outputSelect,
			inputVariables,
			outputVariables
		);
		monteCarloOutputSamples[ii] = outputVariables[outputSelect];
	}

	return;
}
