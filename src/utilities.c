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

#include <math.h>
#include <ctype.h>
#include <unistd.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <getopt.h>
#include <errno.h>
#include <uxhw.h>
#include <assert.h>
#include <stdbool.h>
#include "utilities.h"
#include "common.h"

/**
 *	@brief	Check that only whitespace is left in a parsed argument.
 *
 *	@param	rest	: The text after the parsed number.
 *	@return		: `true` if `rest` is empty or whitespace, else `false`.
 */
static bool
isOnlyWhitespace(const char *  rest)
{
	while (isspace((unsigned char) *rest))
	{
		rest++;
	}

	return (*rest == '\0');
}

/**
 *	@brief	Parse a whole command-line argument as a finite double.
 *
 *		`parseDoubleChecked()` from the common routines reads the number at
 *		the start of its argument, ignores the rest, and accepts "nan" and
 *		"inf". A command-line value must be one finite number, so here
 *		"0.05oops", "nan" and "inf" are errors. Surrounding whitespace is
 *		allowed.
 *
 *	@param	argument	: The argument.
 *	@param	value		: Receives the value. Left unchanged on error.
 *	@return			: `kCommonConstantReturnTypeSuccess` if successful, else `kCommonConstantReturnTypeError`.
 */
static CommonConstantReturnType
parseCommandLineDouble(const char *  argument, double *  value)
{
	char *  end     = NULL;
	double  parsed  = strtod(argument, &end);

	/*
	 *	`isfinite()` also rejects overflow, where `strtod()` returns HUGE_VAL.
	 *	Underflow gives the closest representable value, which is accepted.
	 */
	if ((end == argument) || !isfinite(parsed) || !isOnlyWhitespace(end))
	{
		return kCommonConstantReturnTypeError;
	}

	*value = parsed;

	return kCommonConstantReturnTypeSuccess;
}

void
printUsage(void)
{
	fprintf(stderr, "Rendering Importance Sampling: Demonstrates three Monte Carlo sampling strategies\n");
	fprintf(stderr, "for the rendering equation (uniform hemisphere, cosine-weighted, light sampling).\n");
	fprintf(stderr, "\n");
	printCommonUsage();
	fprintf(
		stderr,
		"	[-f, --first-input-variable <u1: double in [0,1] (Default: Uniform(0,1))>]\n"
		"	[-s, --second-input-variable <u2: double in [0,1] (Default: Uniform(0,1))>]\n"
	);
	fprintf(stderr, "\n");
	fprintf(stderr, "Output selection (-S):\n");
	fprintf(stderr, "	0: Uniform hemisphere sampling radiance\n");
	fprintf(stderr, "	1: Cosine-weighted sampling radiance\n");
	fprintf(stderr, "	2: Light sampling radiance\n");
	fprintf(stderr, "	3: All outputs (not valid with -M)\n");
	fprintf(stderr, "\n");

	return;
}

/**
 *	@brief	Set the default values for the command line arguments.
 *
 *	@param	arguments	: command line arguments pointer.
 *	@return			: `kCommonConstantReturnTypeSuccess` if successful, else `kCommonConstantReturnTypeError`.
 */
static CommonConstantReturnType
setDefaultCommandLineArguments(CommandLineArguments * arguments)
{
	if (arguments == NULL)
	{
		fprintf(stderr, "Error: The provided pointer to arguments is NULL.\n");

		return kCommonConstantReturnTypeError;
	}

	/*
	 *	Older GCC versions have a bug which gives a spurious warning for the C universal zero
	 *	initializer `{0}`. Any workaround makes the code less portable or prevents the common code
	 *	from adding new fields to the `CommonCommandLineArguments` struct. Therefore, we surpress
	 *	this warning.
	 *
	 *	See https://gcc.gnu.org/bugzilla/show_bug.cgi?id=53119.
	 */
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wmissing-braces"
	*arguments = (CommandLineArguments) {
		.common             = (CommonCommandLineArguments) { 0 },
		.kernelParameters   = (KernelParameters) { 0 },
	};
#pragma GCC diagnostic pop

	return kCommonConstantReturnTypeSuccess;
}

CommonConstantReturnType
getCommandLineArguments(int argc, char *  argv[], CommandLineArguments *  arguments)
{
	const char *    firstInputVariableArg   = NULL;
	const char *    secondInputVariableArg  = NULL;

	if (arguments == NULL)
	{
		fprintf(stderr, "Error: The provided pointer to arguments is NULL.\n");

		return kCommonConstantReturnTypeError;
	}

	if (setDefaultCommandLineArguments(arguments) != kCommonConstantReturnTypeSuccess)
	{
		return kCommonConstantReturnTypeError;
	}

	DemoOption options[] = {
		{ .opt = "f", .optAlternative = "first-input-variable",  .hasArg = true, .foundArg = &firstInputVariableArg,  .foundOpt = NULL },
		{ .opt = "s", .optAlternative = "second-input-variable", .hasArg = true, .foundArg = &secondInputVariableArg, .foundOpt = NULL },
		{ 0 },
	};

	if (parseArgs(argc, argv, &arguments->common, options) != kCommonConstantReturnTypeSuccess)
	{
		fprintf(stderr, "Error: Parsing command line arguments failed.\n");
		printUsage();

		return kCommonConstantReturnTypeError;
	}

	if (arguments->common.isHelpEnabled)
	{
		printUsage();

		exit(EXIT_SUCCESS);
	}

	/*
	 *	If no output is selected, set `outputSelect` to `kOutputDistributionIndexMax`.
	 *	This triggers the demo to compute all outputs.
	 */
	if (!arguments->common.isOutputSelected)
	{
		arguments->common.outputSelect = kOutputDistributionIndexMax;
	}

	/*
	 *	When `outputSelect` is set to `kOutputDistributionIndexMax`, we cannot be
	 *	in Monte Carlo mode.
	 */
	if (arguments->common.outputSelect == kOutputDistributionIndexMax)
	{
		if (arguments->common.isMonteCarloMode)
		{
			fprintf(stderr, "Error: Please select a single output when in Monte Carlo mode.\n");

			return kCommonConstantReturnTypeError;
		}
	}
	/*
	 *	Selected output can never be greater than `kOutputDistributionIndexMax`.
	 */
	else if (arguments->common.outputSelect > kOutputDistributionIndexMax)
	{
		fprintf(stderr, "Error: Wrong output selection.\n");

		return kCommonConstantReturnTypeError;
	}

	/*
	 *	Monte Carlo mode does not support input from file.
	 */
	if ((arguments->common.isMonteCarloMode) && (arguments->common.isInputFromFileEnabled))
	{
		fprintf(stderr, "Error: Monte Carlo mode does not support input from file.\n");

		return kCommonConstantReturnTypeError;
	}

	arguments->kernelParameters.isInputFromFileEnabled = arguments->common.isInputFromFileEnabled;

	if (arguments->common.isVerbose)
	{
		fprintf(stderr, "Warning: Verbose mode not supported. Continuing in non-verbose mode.\n");
	}

	if (firstInputVariableArg != NULL)
	{
		double firstInputVariable;

		if (parseCommandLineDouble(firstInputVariableArg, &firstInputVariable) != kCommonConstantReturnTypeSuccess)
		{
			fprintf(stderr, "Error: u1 must be a real number.\n");
			printUsage();

			return kCommonConstantReturnTypeError;
		}

		arguments->kernelParameters.inputVariables[kInputDistributionIndexU1]       = firstInputVariable;
		arguments->kernelParameters.isInputVariableSet[kInputDistributionIndexU1]   = true;
	}

	if (secondInputVariableArg != NULL)
	{
		double secondInputVariable;

		if (parseCommandLineDouble(secondInputVariableArg, &secondInputVariable) != kCommonConstantReturnTypeSuccess)
		{
			fprintf(stderr, "Error: u2 must be a real number.\n");
			printUsage();

			return kCommonConstantReturnTypeError;
		}

		arguments->kernelParameters.inputVariables[kInputDistributionIndexU2]       = secondInputVariable;
		arguments->kernelParameters.isInputVariableSet[kInputDistributionIndexU2]   = true;
	}

	return kCommonConstantReturnTypeSuccess;
}
