# Makefile for the reflood Fortran project.
#   make            build optimised executable (release)
#   make debug      build with run-time checks (-fcheck=all, backtrace, FPE traps)
#   make run        build and run
#   make test       build and run all tests in tests/
#   make test-debug clean, then build and run all tests with the debug flags
#   make clean      remove build products
# GNU make predefines FC=f77, so override it unless the user set FC explicitly.
ifeq ($(origin FC),default)
  FC := gfortran
endif
BUILD   := build
TARGET        := $(BUILD)/reflood
QUENCH_TARGET := $(BUILD)/reflood_quench

WARN    := -std=f2018 -Wall -Wextra -pedantic -Wconversion -Wimplicit-interface
# No FMA contraction: the energy-residual bound (docs/model.md) assumes one rounding per operation.
FP      := -ffp-contract=off
RELEASE := -O2 $(FP) $(WARN)
DEBUG   := -O0 -g $(FP) $(WARN) -fcheck=all -fbacktrace -ffpe-trap=invalid,zero,overflow

# Compilation order matters for modules: list dependencies first.
LIB := src/kinds.f90 src/analytical.f90 src/conduction.f90 src/energy_audit.f90 src/io.f90 src/fin1d.f90 src/fin1d_audit.f90 src/quench.f90
SRC := $(LIB) src/main.f90
OBJ := $(patsubst src/%.f90,$(BUILD)/%.o,$(SRC))

FFLAGS ?= $(RELEASE)

.PHONY: all debug run test test-debug quench clean
all: $(TARGET)

debug:
	$(MAKE) clean
	$(MAKE) FFLAGS="$(DEBUG)" all

$(TARGET): $(OBJ)
	$(FC) $(FFLAGS) -o $@ $^

$(BUILD)/%.o: src/%.f90 | $(BUILD)
	$(FC) $(FFLAGS) -J$(BUILD) -c $< -o $@

$(BUILD):
	mkdir -p $(BUILD)

# Explicit module dependencies
$(BUILD)/analytical.o $(BUILD)/conduction.o: $(BUILD)/kinds.o
$(BUILD)/energy_audit.o: $(BUILD)/conduction.o
$(BUILD)/io.o: $(BUILD)/conduction.o
$(BUILD)/fin1d.o: $(BUILD)/kinds.o $(BUILD)/energy_audit.o
$(BUILD)/fin1d_audit.o: $(BUILD)/kinds.o $(BUILD)/fin1d.o $(BUILD)/energy_audit.o
$(BUILD)/quench.o: $(BUILD)/kinds.o $(BUILD)/fin1d.o
$(BUILD)/main.o: $(BUILD)/io.o $(BUILD)/conduction.o $(BUILD)/energy_audit.o
$(BUILD)/main_quench.o: $(BUILD)/kinds.o $(BUILD)/fin1d.o $(BUILD)/fin1d_audit.o $(BUILD)/quench.o

# Tests: each tests/test_*.f90 is a program linked against the library objects.
LIBOBJ := $(patsubst src/%.f90,$(BUILD)/%.o,$(LIB))
TESTS  := $(patsubst tests/%.f90,$(BUILD)/%,$(wildcard tests/test_*.f90))

$(BUILD)/test_%: tests/test_%.f90 $(LIBOBJ)
	$(FC) $(FFLAGS) -J$(BUILD) -o $@ $< $(LIBOBJ)

test: $(TESTS)
	@for t in $(TESTS); do echo "== $$t"; ./$$t || exit 1; done

# Tests with run-time checks: library AND test programs are rebuilt with the
# debug flags (-fcheck=all, FPE traps), unlike `make debug test`, which would
# compile the test program with the release flags.
test-debug:
	$(MAKE) clean
	$(MAKE) FFLAGS="$(DEBUG)" test

quench: $(QUENCH_TARGET)

$(QUENCH_TARGET): $(BUILD)/main_quench.o $(LIBOBJ)
	$(FC) $(FFLAGS) -J$(BUILD) -o $@ $^

run: all
	./$(TARGET)

clean:
	rm -rf $(BUILD)
