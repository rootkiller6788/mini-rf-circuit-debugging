# Makefile ? mini-software-defined-radio-sdr-lab
# Builds the SDR library and runs tests.
#
# Usage:
#   make          ? build library and tests
#   make test     ? build and run tests
#   make examples ? build example programs
#   make clean    ? remove build artifacts

CC       := gcc
CFLAGS   := -std=c11 -Wall -Wextra -O2 -g
INC      := -Iinclude
LDFLAGS  := -lm

# Source files
SRC      := $(wildcard src/*.c)
OBJ      := $(SRC:.c=.o)

# Library
LIB      := libsdr.a

# Test files
TEST_SRC := $(wildcard tests/*.c)
TEST_BIN := $(TEST_SRC:.c=.test)

# Example files
EXAMPLE_SRC := $(wildcard examples/*.c)
EXAMPLE_BIN := $(EXAMPLE_SRC:.c=)

.PHONY: all test examples clean

all: $(LIB) test

# Build static library
$(LIB): $(OBJ)
	ar rcs $@ $^

# Compile C source files
src/%.o: src/%.c include/*.h
	$(CC) $(CFLAGS) $(INC) -c $< -o $@

# Build and run tests
test: $(TEST_BIN)
	@echo "=== Running Tests ==="
	@for t in $(TEST_BIN); do echo "--- $$t ---"; ./$$t && echo "PASS: $$t" || echo "FAIL: $$t"; done

tests/%.test: tests/%.c $(LIB)
	$(CC) $(CFLAGS) $(INC) $< -L. -lsdr $(LDFLAGS) -o $@

# Build examples
examples: $(EXAMPLE_BIN)

examples/%: examples/%.c $(LIB)
	$(CC) $(CFLAGS) $(INC) $< -L. -lsdr $(LDFLAGS) -o $@

# Clean build artifacts
clean:
	rm -f src/*.o $(LIB) tests/*.test examples/*.exe examples/fm_demod examples/bpsk_demod examples/spectrum_scan examples/ddc_chain_demo

# Help
help:
	@echo "Targets:"
	@echo "  make          ? build library + tests"
	@echo "  make test     ? run all tests"
	@echo "  make examples ? build example programs"
	@echo "  make clean    ? remove build artifacts"
