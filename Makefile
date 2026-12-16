#
#	Top-level Makefile for native Monte Carlo builds.
#
#	Copyright (c) 2023-2026, Signaloid.
#
#	Build the native Monte Carlo executable with:
#
#		make local-build
#
#	This builds the demo against the host toolchain and the UxHw
#	compatibility shim in `submodules/compat`, rather than against the
#	Signaloid cloud compiler.
#

#
#	Include `config.mk` first, so that the variables it sets cannot
#	overwrite the ones this Makefile defines below. `config.mk` is the
#	source list shared with the Signaloid cloud build.
#
include src/config.mk

CC		= gcc

#
#	Use `gnu11` rather than `c11`: the UxHw compatibility shim calls the
#	POSIX `random()` and `srandom()`, which a strict ISO C dialect does
#	not declare. Under `c11` they are implicitly declared as returning
#	`int`, while they in fact return `long`.
#
CFLAGS		= -std=gnu11 -O2 -Isrc/
LDFLAGS		=
LIBS		= -lgsl -lgslcblas -lm

#
#	Platform-specific paths (macOS with MacPorts or Homebrew).
#
UNAME := $(shell uname)
ifeq ($(UNAME), Darwin)
    ifneq ($(wildcard /opt/local/include/gsl),)
        CFLAGS  += -I/opt/local/include
        LDFLAGS += -L/opt/local/lib
    else ifneq ($(wildcard /opt/homebrew/include/gsl),)
        CFLAGS  += -I/opt/homebrew/include
        LDFLAGS += -L/opt/homebrew/lib
    else ifneq ($(wildcard /usr/local/include/gsl),)
        CFLAGS  += -I/usr/local/include
        LDFLAGS += -L/usr/local/lib
    endif
endif

BINARY		= demo-native-mc
SRC_DIR		= src

#
#	`config.mk` omits `uxhw.c`, because the Signaloid cloud compiler
#	provides the UxHw API natively. The native Monte Carlo build has to
#	compile the compatibility shim in explicitly.
#
PROJECT_C	= $(addprefix $(SRC_DIR)/,$(SOURCES)) $(SRC_DIR)/uxhw.c

PROJECT_C_OBJ	= $(PROJECT_C:.c=.o)

#
#	`-MMD -MP` makes the compiler write a `.d` file next to each object,
#	listing the headers that the object's source includes. The `-include`
#	at the end of this Makefile reads them, so that editing a header
#	rebuilds every object that uses it.
#
DEPFLAGS	= -MMD -MP
PROJECT_C_DEP	= $(PROJECT_C_OBJ:.o=.d)

$(SRC_DIR)/%.o: $(SRC_DIR)/%.c
	$(CC) $(CFLAGS) $(DEPFLAGS) -c $< -o $@

$(BINARY): $(PROJECT_C_OBJ)
	$(CC) $(LDFLAGS) -o $@ $(PROJECT_C_OBJ) $(LIBS)

.PHONY: local-build local-run local-run-all clean

local-build: $(BINARY)

MC_ITERATIONS	= 10000

local-run: $(BINARY)
	./$(BINARY) -S 3

local-run-all: $(BINARY)
	@echo ""
	@echo "=== Uniform Hemisphere Sampling (MC $(MC_ITERATIONS) iterations) ==="
	./$(BINARY) -M $(MC_ITERATIONS) -S 0
	@echo ""
	@echo "=== Cosine-Weighted Sampling (MC $(MC_ITERATIONS) iterations) ==="
	./$(BINARY) -M $(MC_ITERATIONS) -S 1
	@echo ""
	@echo "=== Light Sampling (MC $(MC_ITERATIONS) iterations) ==="
	./$(BINARY) -M $(MC_ITERATIONS) -S 2

clean:
	rm -f $(PROJECT_C_OBJ) $(PROJECT_C_DEP) $(BINARY) data.out

#
#	Header dependencies written by `-MMD -MP`, see `DEPFLAGS`. They do not
#	exist before the first build, hence `-include`. They come last, so that
#	none of their rules becomes the default target.
#
-include $(PROJECT_C_DEP)
