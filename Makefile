# Makefile for the reflood Fortran project.
#   make            build optimised executable (release)
#   make debug      build with run-time checks (-fcheck=all, backtrace, FPE traps)
#   make run        build and run
#   make clean      remove build products
# GNU make predefines FC=f77, so override it unless the user set FC explicitly.
ifeq ($(origin FC),default)
  FC := gfortran
endif
BUILD   := build
TARGET  := $(BUILD)/reflood

WARN    := -std=f2018 -Wall -Wextra -pedantic -Wconversion -Wimplicit-interface
RELEASE := -O2 $(WARN)
DEBUG   := -O0 -g $(WARN) -fcheck=all -fbacktrace -ffpe-trap=invalid,zero,overflow

# Compilation order matters for modules: list dependencies first.
SRC := src/kinds.f90 src/main.f90
OBJ := $(patsubst src/%.f90,$(BUILD)/%.o,$(SRC))

FFLAGS ?= $(RELEASE)

.PHONY: all debug run clean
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

# Explicit module dependency
$(BUILD)/main.o: $(BUILD)/kinds.o

run: all
	./$(TARGET)

clean:
	rm -rf $(BUILD)
