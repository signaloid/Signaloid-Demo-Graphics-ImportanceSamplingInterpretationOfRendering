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
 *	Monte Carlo kernel: plain branched math. Each invocation produces one
 *	scalar sample of each of the three importance-sampling estimators from
 *	the (u1, u2) draw set up in main.c. Data-dependent guards are kept as
 *	`if` statements — in MC mode every quantity is a scalar sample, so the
 *	branches resolve normally and predicated form would only waste PRNG
 *	state via UxHwDoubleMixture's internal random() call.
 */

#include "kernel.h"
#include <math.h>
#include <stdbool.h>
#include <stdio.h>
#include <stdlib.h>

#ifndef M_PI
 #define M_PI 3.14159265358979323846
#endif

/*
 *	Uniform hemisphere sampling. p(omega) = 1 / (2 pi).
 *	Pharr et al. (2016), §13.6.1.
 */
static Vec3
sampleUniformHemisphere(Vec3 normal, double * outPdf, double u1, double u2)
{
	double  cosTheta    = u1;
	double  sinTheta    = sqrt(1.0 - cosTheta * cosTheta);
	double  phi         = 2.0 * M_PI * u2;

	Vec3 localDir = { sinTheta * cos(phi), sinTheta * sin(phi), cosTheta };

	Vec3    tangent;
	Vec3    bitangent;

	createOrthonormalBasis(&normal, &tangent, &bitangent);
	Vec3 worldDir = localToWorld(&localDir, &tangent, &bitangent, &normal);

	*outPdf = 1.0 / (2.0 * M_PI);

	return worldDir;
}

/*
 *	Cosine-weighted hemisphere sampling (Malley's method).
 *	p(omega) = cos(theta) / pi. Pharr et al. (2016), §13.6.2.
 */
static Vec3
sampleCosineHemisphere(Vec3 normal, double * outPdf, double u1, double u2)
{
	double  r   = sqrt(u1);
	double  phi = 2.0 * M_PI * u2;

	double  x   = r * cos(phi);
	double  y   = r * sin(phi);
	double  z   = sqrt(fmax(0.0, 1.0 - x * x - y * y));

	Vec3 localDir = { x, y, z };

	Vec3    tangent;
	Vec3    bitangent;

	createOrthonormalBasis(&normal, &tangent, &bitangent);
	Vec3 worldDir = localToWorld(&localDir, &tangent, &bitangent, &normal);

	double cosTheta = vec3Dot(&worldDir, &normal);

	if (cosTheta < getEpsilon())
	{
		*outPdf = 0.0;

		return (Vec3) { 0.0, 0.0, 0.0 };
	}

	*outPdf = cosTheta / M_PI;

	return worldDir;
}

/*
 *	Direct light-area sampling. p(omega) = distance^2 / (cos(theta_y) * area).
 *	Veach (1997), Ch. 9; Pharr et al. (2016), §14.2.
 */
static Vec3
sampleLight(Vec3 shadingPos, AreaLight * light, double * outPdf, double u1, double u2)
{
	double sampleOffset = (double) kConfigLightSampleOffsetScaled /
	                      (double) kConfigLightSampleOffsetDivisor;

	double  offsetU1    = u1 - sampleOffset;
	double  offsetU2    = u2 - sampleOffset;

	Vec3    lightTangent1   = (Vec3) { 1.0, 0.0, 0.0 };
	Vec3    lightTangent2   = (Vec3) { 0.0, 0.0, 1.0 };

	Vec3 lightPoint = light->center;

	{
		Vec3 lTangent2Scaled = vec3Scale(&lightTangent1, offsetU1 * light->width);
		lightPoint = vec3Add(&lightPoint, &lTangent2Scaled);
	}
	{
		Vec3 lTangent2Scaled = vec3Scale(&lightTangent2, offsetU2 * light->height);
		lightPoint = vec3Add(&lightPoint, &lTangent2Scaled);
	}

	Vec3    toLight     = vec3Sub(&lightPoint, &shadingPos);
	double  distanceSq  = vec3Dot(&toLight, &toLight);
	double  distance    = sqrt(distanceSq);

	if (distance < getEpsilon())
	{
		fprintf(
			stderr,
			"FATAL ERROR: sampleLight() called with shading point at "
			"distance %.10e from light (below epsilon = %.10e)\n",
			distance, getEpsilon()
		);
		exit(EXIT_FAILURE);
	}

	Vec3    direction           = vec3Scale(&toLight, 1.0 / distance);
	Vec3    reversedDirection   = vec3Scale(&direction, -1.0);

	double cosThetaLight = vec3Dot(&light->normal, &reversedDirection);

	if (cosThetaLight < getEpsilon())
	{
		*outPdf = 0.0;
	}
	else
	{
		double area = light->width * light->height;
		*outPdf = distanceSq / (cosThetaLight * area);
	}

	return direction;
}

/*
 *	Evaluate the rendering integrand f(omega) = f_r * L_i(omega) * cos(theta_i).
 *	Returns the zero vector when the ray points below the surface, away from
 *	the light's emitting side, or misses the light's bounds.
 */
static Vec3
evaluateIntegrand(ShadingPoint * point, Vec3 * direction, AreaLight * light)
{
	Vec3 zero = { 0.0, 0.0, 0.0 };

	double cosTheta = vec3Dot(&point->normal, direction);

	if (cosTheta <= 0.0)
	{
		return zero;
	}

	Vec3    reversedDirection   = vec3Scale(direction, -1.0);
	double  cosLight            = vec3Dot(&light->normal, &reversedDirection);

	if (cosLight <= 0.0)
	{
		return zero;
	}

	Vec3    toCenter    = vec3Sub(&light->center, &point->position);
	double  denom       = vec3Dot(direction, &light->normal);

	if (fabs(denom) < getEpsilon())
	{
		return zero;
	}

	double t = vec3Dot(&toCenter, &light->normal) / denom;

	if (t <= 0.0)
	{
		return zero;
	}

	Vec3    directionScaled = vec3Scale(direction, t);
	Vec3    hitPoint        = vec3Add(&point->position, &directionScaled);

	Vec3    localHit    = vec3Sub(&hitPoint, &light->center);
	double  halfWidth   = light->width / 2.0;
	double  halfHeight  = light->height / 2.0;

	if (fabs(localHit.x) > halfWidth || fabs(localHit.z) > halfHeight)
	{
		return zero;
	}

	Vec3    brdf        = vec3Scale(&point->albedo, 1.0 / M_PI);
	Vec3    integrand   = vec3Multiply(&brdf, &light->radiance);
	integrand = vec3Scale(&integrand, cosTheta);

	return integrand;
}

/*
 *	Single-sample importance-sampling estimator: luminance(f(omega)) / p(omega).
 */
static double
singleSampleEstimate(ShadingPoint * point, AreaLight * light, Vec3 * direction, double pdf)
{
	if (pdf < getEpsilon())
	{
		return 0.0;
	}

	double integrandLuminance = vec3Luminance(evaluateIntegrand(point, direction, light));

	if (integrandLuminance < getEpsilon())
	{
		return 0.0;
	}

	return integrandLuminance / pdf;
}

void
estimateRadianceMonteCarlo(
	ShadingPoint *  shadingPoint,
	AreaLight *     areaLight,
	size_t          outputSelect,
	double *        inputVariables,
	double *        outputVariables)
{
	bool    calculateAll    = (outputSelect == kOutputDistributionIndexMax);
	double  u1              = inputVariables[kInputDistributionIndexU1];
	double  u2              = inputVariables[kInputDistributionIndexU2];
	double  pdf;

	if (calculateAll || outputSelect == kOutputDistributionIndexUniformRadiance)
	{
		Vec3 direction = sampleUniformHemisphere(shadingPoint->normal, &pdf, u1, u2);
		outputVariables[kOutputDistributionIndexUniformRadiance] =
			singleSampleEstimate(shadingPoint, areaLight, &direction, pdf);
	}

	if (calculateAll || outputSelect == kOutputDistributionIndexCosineRadiance)
	{
		Vec3 direction = sampleCosineHemisphere(shadingPoint->normal, &pdf, u1, u2);
		outputVariables[kOutputDistributionIndexCosineRadiance] =
			singleSampleEstimate(shadingPoint, areaLight, &direction, pdf);
	}

	if (calculateAll || outputSelect == kOutputDistributionIndexLightRadiance)
	{
		Vec3 direction = sampleLight(shadingPoint->position, areaLight, &pdf, u1, u2);
		outputVariables[kOutputDistributionIndexLightRadiance] =
			singleSampleEstimate(shadingPoint, areaLight, &direction, pdf);
	}

	return;
}
