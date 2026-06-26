# Makefile for mini-antenna-vswr-return-loss-test
# Builds the VSWR/Return Loss measurement library and tests

CC       = gcc
CFLAGS   = -Wall -Wextra -O2 -std=c11 -Iinclude
LDFLAGS  = -lm
AR       = ar
ARFLAGS  = rcs

SRCDIR   = src
INCDIR   = include
TESTDIR  = tests
EXAMPLEDIR = examples
BUILDDIR = build

# Library sources
LIB_SRCS  = $(SRCDIR)/antenna_vswr.c             $(SRCDIR)/impedance.c             $(SRCDIR)/s_parameters.c             $(SRCDIR)/matching_network.c             $(SRCDIR)/smith_chart.c             $(SRCDIR)/transmission_line.c             $(SRCDIR)/calibration.c

LIB_OBJS  = $(LIB_SRCS:$(SRCDIR)/%.c=$(BUILDDIR)/%.o)
LIBNAME   = libantenna_vswr.a

# Test sources
TEST_SRCS = $(wildcard $(TESTDIR)/*.c)
TEST_BINS = $(TEST_SRCS:$(TESTDIR)/%.c=$(BUILDDIR)/test_%)

# Example sources
EXAMPLE_SRCS = $(wildcard $(EXAMPLEDIR)/*.c)
EXAMPLE_BINS = $(EXAMPLE_SRCS:$(EXAMPLEDIR)/%.c=$(BUILDDIR)/example_%)

.PHONY: all clean test examples lib

all: lib test examples

lib: $(BUILDDIR)/$(LIBNAME)

$(BUILDDIR):
	mkdir -p $(BUILDDIR)

$(BUILDDIR)/%.o: $(SRCDIR)/%.c | $(BUILDDIR)
	$(CC) $(CFLAGS) -c $< -o $@

$(BUILDDIR)/$(LIBNAME): $(LIB_OBJS)
	$(AR) $(ARFLAGS) $@ $^

# Test compilation
$(BUILDDIR)/test_%: $(TESTDIR)/%.c $(BUILDDIR)/$(LIBNAME) | $(BUILDDIR)
	$(CC) $(CFLAGS) $< -L$(BUILDDIR) -lantenna_vswr $(LDFLAGS) -o $@

# Example compilation
$(BUILDDIR)/example_%: $(EXAMPLEDIR)/%.c $(BUILDDIR)/$(LIBNAME) | $(BUILDDIR)
	$(CC) $(CFLAGS) $< -L$(BUILDDIR) -lantenna_vswr $(LDFLAGS) -o $@

test: $(TEST_BINS)
	@echo "Running tests..."
	@passed=0; failed=0; 	for t in $(TEST_BINS); do 		echo -n "$$t: "; 		if ./$$t > /dev/null 2>&1; then 			echo "PASS"; passed=$$((passed+1)); 		else 			echo "FAIL"; failed=$$((failed+1)); 		fi; 	done; 	echo "Results: $$passed passed, $$failed failed"; 	test $$failed -eq 0

examples: $(EXAMPLE_BINS)
	@echo "Running examples..."
	@for e in $(EXAMPLE_BINS); do 		echo "=== $$e ==="; 		./$$e; 		echo ""; 	done

clean:
	rm -rf $(BUILDDIR)

# Individual test targets
test_vswr: $(BUILDDIR)/test_antenna_vswr
	./$(BUILDDIR)/test_antenna_vswr

test_impedance: $(BUILDDIR)/test_impedance
	./$(BUILDDIR)/test_impedance

test_matching: $(BUILDDIR)/test_matching
	./$(BUILDDIR)/test_matching

# Quick check target
check: lib
	@echo "Library built successfully."
	@echo "Source lines (include + src): $$(find include src -name '*.h' -o -name '*.c' | xargs wc -l | tail -1)"
