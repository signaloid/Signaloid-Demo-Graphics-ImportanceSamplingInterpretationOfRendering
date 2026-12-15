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
 *	UxHw kernel: single-shot distributional evaluation.
 *
 *	Each estimator is a deterministic function g(u1, u2) of the two inputs,
 *	with data-dependent branches (the ray misses the light, the pdf is
 *	below epsilon). A branch on a distributional value cannot be written
 *	with a marginal probability: `UxHwDoubleMixture(A, 0, p)` with
 *	`p = P(pass)` mixes the whole distribution of `A` with zero instead of
 *	zeroing exactly the values of `A` that fail the test. The
 *	importance-sampling ratio integrand / pdf has the same problem, as its
 *	numerator and denominator are dependent functions of (u1, u2).
 *
 *	When the light is a rectangle centred above the shading point and
 *	facing it, as in the built-in scene, each estimator has a closed form
 *	in which every input is used once, and the kernel uses that form. In
 *	every other case (other geometry, inputs fixed on the command line or
 *	read from a file) the kernel lifts the branched per-sample estimator
 *	of the Monte Carlo kernel to the joint distribution of (u1, u2) with
 *	`UxHwDoublePropagateFunction`, so that the branches and the ratio are
 *	evaluated per joint value of the inputs.
 */

#include "kernel.h"
#include <math.h>
#include <stdbool.h>
#include <uxhw.h>

#ifndef M_PI
 #define M_PI 3.14159265358979323846
#endif

/*
 *	Output cardinality of `estimateRadianceSample` and
 *	`evaluateLightCentred`, each lifted by `UxHwDoublePropagateFunction`.
 */
typedef enum
{
	kRadianceSampleOutputCount = 1
} RadianceSampleConstants;

/*
 *	Input and output cardinalities of `invertHitCosineDistribution`, and
 *	the number of bisection steps it takes. Each step halves an interval
 *	inside [0, 1], so 64 steps reach the spacing of doubles.
 */
typedef enum
{
	kHitCosineInputCount        = 1,
	kHitCosineOutputCount       = 1,
	kHitCosineBisectionSteps    = 64
} HitCosineConstants;

/*
 *	A rectangular light centred above the shading point and facing it:
 *	its half extents along the light's two tangents, its height above the
 *	shading point, the azimuth of its corner measured from the width axis,
 *	and the probability that a uniform hemisphere direction hits it.
 */
typedef struct
{
	double  halfWidth;
	double  halfHeight;
	double  height;
	double  cornerAzimuth;
	double  uniformHitProbability;
} CentredLight;


/*
 *	Arguments passed through `UxHwDoublePropagateFunction` to
 *	`estimateRadianceSample`.
 */
typedef struct
{
	ShadingPoint *  shadingPoint;
	AreaLight *     areaLight;
	size_t          outputIndex;
} RadianceSampleArguments;

/**
 *	@brief	Evaluate one estimator of the Monte Carlo kernel for one scalar
 *		`(u1, u2)`, in the shape `UxHwDoublePropagateFunction` expects.
 *
 *	@param	args		: Pointer to a `RadianceSampleArguments`.
 *	@param	input		: The scalar `u1` and `u2`.
 *	@param	sizeOfInput	: `kInputDistributionIndexMax`.
 *	@param	output		: The selected estimator.
 *	@param	sizeOfOutput	: 1.
 */
static void
estimateRadianceSample(
	void *      args,
	double *    input,
	size_t      sizeOfInput,
	double *    output,
	size_t      sizeOfOutput)
{
	RadianceSampleArguments *   arguments = (RadianceSampleArguments *) args;
	double                      sampleOutputs[kOutputDistributionIndexMax] = { 0 };

	(void) sizeOfInput;
	(void) sizeOfOutput;

	estimateRadianceMonteCarlo(
		arguments->shadingPoint,
		arguments->areaLight,
		arguments->outputIndex,
		input,
		sampleOutputs
	);

	output[0] = sampleOutputs[arguments->outputIndex];

	return;
}

/*
 *	Generic estimator for any scene and any inputs: the Monte Carlo
 *	kernel's estimator `outputIndex`, lifted to the joint distribution of
 *	`u1` and `u2`.
 */
static double
estimateGeneric(ShadingPoint * shadingPoint, AreaLight * areaLight, size_t outputIndex, double * inputVariables)
{
	double                  output;
	RadianceSampleArguments arguments = {
		.shadingPoint   = shadingPoint,
		.areaLight      = areaLight,
		.outputIndex    = outputIndex
	};

	UxHwDoublePropagateFunction(
		estimateRadianceSample,
		&arguments,
		inputVariables,
		kInputDistributionIndexMax,
		&output,
		kRadianceSampleOutputCount
	);

	return output;
}

/*
 *	Closed forms for a centred light. Let psi be the azimuth of a direction
 *	folded into [0, pi/2] by the two mirror symmetries of the rectangle; a
 *	uniform azimuth on the full circle folds to a uniform psi whatever the
 *	rotation of the light in its plane. Up to the corner azimuth psiC, the
 *	ray leaves the rectangle through its side at halfWidth, beyond it
 *	through its side at halfHeight. A direction at polar angle theta hits
 *	the light if and only if cos(theta) >= c(psi), with
 *
 *	    c(psi) = height cos(psi) / sqrt(height^2 cos^2(psi) + halfWidth^2),   psi <= psiC,
 *	    c(psi) = height sin(psi) / sqrt(height^2 sin^2(psi) + halfHeight^2),  psi >  psiC.
 *
 *	c is smallest at the corner, so {psi : c(psi) <= v} is one interval
 *	around psiC.
 */

/*
 *	Integral of c over [0, psi] (both branches integrate to an arcsine).
 */
static double
integrateHitCosineBound(const CentredLight * centredLight, double psi)
{
	double  height          = centredLight->height;
	double  widthNorm       = sqrt(height * height + centredLight->halfWidth * centredLight->halfWidth);
	double  heightNorm      = sqrt(height * height + centredLight->halfHeight * centredLight->halfHeight);
	double  cornerAzimuth   = centredLight->cornerAzimuth;

	if (psi <= cornerAzimuth)
	{
		return asin(height * sin(psi) / widthNorm);
	}

	return asin(height * sin(cornerAzimuth) / widthNorm) +
	       asin(height * cos(cornerAzimuth) / heightNorm) -
	       asin(height * cos(psi) / heightNorm);
}

/*
 *	P(hit and cos(theta) <= v) for uniform hemisphere sampling, where
 *	cos(theta) = u1 is uniform on [0, 1] and independent of the azimuth:
 *	the average over psi of max(v - c(psi), 0).
 */
static double
hitCosineCumulative(const CentredLight * centredLight, double v)
{
	double  sinePart    = centredLight->height * sqrt(fmax(0.0, 1.0 - v * v));
	double  widthPart   = v * centredLight->halfWidth;
	double  heightPart  = v * centredLight->halfHeight;
	double  lowerPsi    = 0.0;
	double  upperPsi    = M_PI / 2.0;

	if (widthPart < sinePart)
	{
		lowerPsi = acos(widthPart / sinePart);
	}

	if (heightPart < sinePart)
	{
		upperPsi = asin(heightPart / sinePart);
	}

	lowerPsi    = fmin(lowerPsi, centredLight->cornerAzimuth);
	upperPsi    = fmax(upperPsi, centredLight->cornerAzimuth);

	return (2.0 / M_PI) * (v * (upperPsi - lowerPsi) -
	                       (integrateHitCosineBound(centredLight, upperPsi) -
	                        integrateHitCosineBound(centredLight, lowerPsi)));
}

/*
 *	Inverse of the distribution of cos(theta) among the uniform hemisphere
 *	directions that hit the light, by bisection on `hitCosineCumulative`.
 *	Written in the shape `UxHwDoublePropagateFunction` expects: a uniform
 *	input on [0, 1] maps to a cosine with that conditional distribution.
 */
static void
invertHitCosineDistribution(
	void *      args,
	double *    input,
	size_t      sizeOfInput,
	double *    output,
	size_t      sizeOfOutput)
{
	const CentredLight *    centredLight    = (const CentredLight *) args;
	double                  target          = input[0] * centredLight->uniformHitProbability;
	double                  cornerDistance  = sqrt(
		centredLight->height * centredLight->height +
		centredLight->halfWidth * centredLight->halfWidth +
		centredLight->halfHeight * centredLight->halfHeight
	);
	double  lower   = centredLight->height / cornerDistance;
	double  upper   = 1.0;

	(void) sizeOfInput;
	(void) sizeOfOutput;

	for (int step = 0; step < kHitCosineBisectionSteps; step++)
	{
		double middle = 0.5 * (lower + upper);

		if (hitCosineCumulative(centredLight, middle) < target)
		{
			lower = middle;
		}
		else
		{
			upper = middle;
		}
	}

	output[0] = 0.5 * (lower + upper);

	return;
}

/*
 *	Fill `centredLight` and return true if the light is a rectangle
 *	centred above the shading point and facing it, with its width and
 *	height along the x and z axes that `sampleLight` and
 *	`evaluateIntegrand` use. Only scalar scene data is tested here.
 */
static bool
getCentredLight(ShadingPoint * point, AreaLight * light, CentredLight * centredLight)
{
	double  tolerance   = getEpsilon();
	Vec3    toCenter    = vec3Sub(&light->center, &point->position);
	double  height      = vec3Dot(&toCenter, &point->normal);
	Vec3    axial       = vec3Scale(&point->normal, height);
	Vec3    offset      = vec3Sub(&toCenter, &axial);
	Vec3    normalSum   = vec3Add(&light->normal, &point->normal);

	if ((height < tolerance) ||
	    (vec3Dot(&offset, &offset) > tolerance * tolerance) ||
	    (vec3Dot(&normalSum, &normalSum) > tolerance * tolerance) ||
	    (fabs(point->normal.x) > tolerance) ||
	    (fabs(point->normal.z) > tolerance))
	{
		return false;
	}

	centredLight->halfWidth             = light->width / 2.0;
	centredLight->halfHeight            = light->height / 2.0;
	centredLight->height                = height;
	centredLight->cornerAzimuth         = atan2(centredLight->halfHeight, centredLight->halfWidth);
	centredLight->uniformHitProbability = 1.0 - (2.0 / M_PI) * integrateHitCosineBound(centredLight, M_PI / 2.0);

	return true;
}

/*
 *	Uniform hemisphere estimator for a centred light, which is
 *	2 pi * integrandScale * cos(theta) on a hit and 0 otherwise. The hit
 *	probability is exact, and the cosine on a hit comes from one uniform
 *	(`u1`) through the inverse of its conditional distribution, which a
 *	single-input `UxHwDoublePropagateFunction` evaluates exactly. Needs
 *	`u1` and `u2` uniform on [0, 1].
 */
static double
estimateUniformCentred(CentredLight * centredLight, double integrandScale, double u1)
{
	double hitCosine;

	UxHwDoublePropagateFunction(
		invertHitCosineDistribution,
		centredLight,
		&u1,
		kHitCosineInputCount,
		&hitCosine,
		kHitCosineOutputCount
	);

	return UxHwDoubleMixture(
		(2.0 * M_PI * integrandScale) * hitCosine,
		0.0,
		centredLight->uniformHitProbability
	);
}

/*
 *	Cosine-weighted estimator for a centred light. On a hit the cosine of
 *	the integrand cancels the cosine of the pdf, so the estimate is
 *	pi * integrandScale on a hit and 0 otherwise: two point masses. The hit
 *	probability is the unoccluded form factor of the rectangle seen from
 *	its axis (both azimuth branches integrate to an arctangent). Needs
 *	`u1` and `u2` uniform on [0, 1].
 */
static double
estimateCosineCentred(CentredLight * centredLight, double integrandScale)
{
	double  height          = centredLight->height;
	double  widthNorm       = sqrt(height * height + centredLight->halfWidth * centredLight->halfWidth);
	double  heightNorm      = sqrt(height * height + centredLight->halfHeight * centredLight->halfHeight);
	double  hitProbability  = (2.0 / M_PI) *
	                          (centredLight->halfWidth / widthNorm * atan(centredLight->halfHeight / widthNorm) +
	                           centredLight->halfHeight / heightNorm * atan(centredLight->halfWidth / heightNorm));

	return UxHwDoubleMixture(M_PI * integrandScale, 0.0, hitProbability);
}

/*
 *	Arguments passed through `UxHwDoublePropagateFunction` to
 *	`evaluateLightCentred`.
 */
typedef struct
{
	const CentredLight *    centredLight;
	double                  integrandScale;
} LightCentredArguments;

/*
 *	Light-sampling estimator for a centred light, for one scalar
 *	`(u1, u2)`, in the shape `UxHwDoublePropagateFunction` expects. With
 *	the light point at offsets a and b from the centre,
 *	distance^2 = height^2 + a^2 + b^2 and both cosines equal
 *	height / distance, so the estimate is
 *	integrandScale * area * height^2 / distance^4. Every guard is decided
 *	by the scalar geometry, so the expression holds for any inputs.
 */
static void
evaluateLightCentred(
	void *      args,
	double *    input,
	size_t      sizeOfInput,
	double *    output,
	size_t      sizeOfOutput)
{
	const LightCentredArguments *   arguments       = (const LightCentredArguments *) args;
	const CentredLight *            centredLight    = arguments->centredLight;
	double                          sampleOffset    = (double) kConfigLightSampleOffsetScaled /
	                                                  (double) kConfigLightSampleOffsetDivisor;
	double  width           = 2.0 * centredLight->halfWidth;
	double  lightHeight     = 2.0 * centredLight->halfHeight;
	double  heightSq        = centredLight->height * centredLight->height;
	double  offsetWidth     = (input[kInputDistributionIndexU1] - sampleOffset) * width;
	double  offsetHeight    = (input[kInputDistributionIndexU2] - sampleOffset) * lightHeight;
	double  distanceSq      = heightSq + offsetWidth * offsetWidth + offsetHeight * offsetHeight;

	(void) sizeOfInput;
	(void) sizeOfOutput;

	output[0] = (arguments->integrandScale * width * lightHeight * heightSq) / (distanceSq * distanceSq);

	return;
}

/*
 *	Light-sampling estimator for a centred light. The closed form is
 *	evaluated per joint value of `u1` and `u2` with one
 *	`UxHwDoublePropagateFunction` call, so the squares of the light
 *	offsets and of the distance are taken of scalar values.
 */
static double
estimateLightCentred(CentredLight * centredLight, double integrandScale, double * inputVariables)
{
	double                  output;
	LightCentredArguments   arguments = {
		.centredLight   = centredLight,
		.integrandScale = integrandScale
	};

	UxHwDoublePropagateFunction(
		evaluateLightCentred,
		&arguments,
		inputVariables,
		kInputDistributionIndexMax,
		&output,
		kRadianceSampleOutputCount
	);

	return output;
}

/*
 *	Dispatch each output to the closed form when the light is centred
 *	(and, for the two hemisphere estimators, the inputs are the uniform
 *	distributions on [0, 1]); otherwise to the generic lifted form.
 */
void
estimateRadianceUxHw(
	ShadingPoint *  shadingPoint,
	AreaLight *     areaLight,
	size_t          outputSelect,
	bool            areInputsUniform,
	double *        inputVariables,
	double *        outputVariables)
{
	bool            calculateAll    = (outputSelect == kOutputDistributionIndexMax);
	double          u1              = inputVariables[kInputDistributionIndexU1];
	Vec3            brdf            = vec3Scale(&shadingPoint->albedo, 1.0 / M_PI);
	Vec3            brdfRadiance    = vec3Multiply(&brdf, &areaLight->radiance);
	double          integrandScale  = vec3Luminance(brdfRadiance);
	CentredLight    centredLight;
	bool            isCentred               = getCentredLight(shadingPoint, areaLight, &centredLight);
	bool            isHemisphereClosedForm  = isCentred && areInputsUniform;

	if (calculateAll || outputSelect == kOutputDistributionIndexUniformRadiance)
	{
		if (isHemisphereClosedForm)
		{
			outputVariables[kOutputDistributionIndexUniformRadiance] =
				estimateUniformCentred(&centredLight, integrandScale, u1);
		}
		else
		{
			outputVariables[kOutputDistributionIndexUniformRadiance] =
				estimateGeneric(shadingPoint, areaLight, kOutputDistributionIndexUniformRadiance, inputVariables);
		}
	}

	if (calculateAll || outputSelect == kOutputDistributionIndexCosineRadiance)
	{
		if (isHemisphereClosedForm)
		{
			outputVariables[kOutputDistributionIndexCosineRadiance] =
				estimateCosineCentred(&centredLight, integrandScale);
		}
		else
		{
			outputVariables[kOutputDistributionIndexCosineRadiance] =
				estimateGeneric(shadingPoint, areaLight, kOutputDistributionIndexCosineRadiance, inputVariables);
		}
	}

	if (calculateAll || outputSelect == kOutputDistributionIndexLightRadiance)
	{
		if (isCentred)
		{
			outputVariables[kOutputDistributionIndexLightRadiance] =
				estimateLightCentred(&centredLight, integrandScale, inputVariables);
		}
		else
		{
			outputVariables[kOutputDistributionIndexLightRadiance] =
				estimateGeneric(shadingPoint, areaLight, kOutputDistributionIndexLightRadiance, inputVariables);
		}
	}

	return;
}
