# Makefile — SMA Connector Board Launch Library
# Reference: SKILL.md §五.1

CC       := gcc
CFLAGS   := -std=c11 -Wall -Wextra -O2 -g -fPIC
LDFLAGS  := -lm

# Directories
INCDIR   := include
SRCDIR   := src
TSTDIR   := tests
EXDIR    := examples
BNDIR    := benches

# Source files (excluding .lean)
SRCS     := $(wildcard $(SRCDIR)/*.c)
HDRS     := $(wildcard $(INCDIR)/*.h)
OBJS     := $(SRCS:.c=.o)

# Test files
TESTS    := $(wildcard $(TSTDIR)/*.c)
TESTBINS := $(TESTS:.c=)

# Example files
EXAMPLES := $(wildcard $(EXDIR)/*.c)
EXAMPLEBINS := $(EXAMPLES:.c=)

# Benchmarks
BENCHES  := $(wildcard $(BNDIR)/*.c)
BENCHBINS := $(BENCHES:.c=)

# Library
LIBNAME  := libsma_launch.a

.PHONY: all clean test examples linecount check

all: $(LIBNAME)

# === Library ===
$(LIBNAME): $(OBJS)
	ar rcs $@ $^

$(SRCDIR)/%.o: $(SRCDIR)/%.c $(HDRS)
	$(CC) $(CFLAGS) -I$(INCDIR) -c $< -o $@

# === Tests ===
test: $(LIBNAME) $(TESTBINS)
	@echo "=== Running tests ==="
	@passed=0; failed=0; \
	for t in $(TESTBINS); do \
		if ./$$t; then passed=$$((passed+1)); \
		else failed=$$((failed+1)); fi; \
	done; \
	echo "=== $$passed passed, $$failed failed ==="; \
	exit $$failed

$(TSTDIR)/%: $(TSTDIR)/%.c $(LIBNAME)
	$(CC) $(CFLAGS) -I$(INCDIR) $< -L. -lsma_launch $(LDFLAGS) -o $@

# Under mingw/msys, library naming may differ
$(TSTDIR)/%: $(TSTDIR)/%.c $(OBJS)
	$(CC) $(CFLAGS) -I$(INCDIR) $< $(OBJS) $(LDFLAGS) -o $@

# === Examples ===
examples: $(EXAMPLEBINS)
	@echo "=== Running examples ==="
	@for e in $(EXAMPLEBINS); do ./$$e; echo; done

$(EXDIR)/%: $(EXDIR)/%.c $(OBJS)
	$(CC) $(CFLAGS) -I$(INCDIR) $< $(OBJS) $(LDFLAGS) -o $@

# === Benchmarks ===
benches: $(BENCHBINS)
	@for b in $(BENCHBINS); do ./$$b; done

$(BNDIR)/%: $(BNDIR)/%.c $(OBJS)
	$(CC) $(CFLAGS) -I$(INCDIR) $< $(OBJS) $(LDFLAGS) -o $@

# === Line count ===
linecount:
	@echo "=== Line Count ==="
	@echo "Headers:"
	@wc -l $(INCDIR)/*.h 2>/dev/null || echo "  (no headers)"
	@echo "Sources:"
	@wc -l $(SRCDIR)/*.c $(SRCDIR)/*.lean 2>/dev/null || echo "  (no sources)"
	@echo "---"
	@total=$$(cat $(INCDIR)/*.h $(SRCDIR)/*.c $(SRCDIR)/*.lean 2>/dev/null | wc -l); \
	echo "Total (include/ + src/): $$total lines"; \
	if [ $$total -ge 3000 ]; then \
		echo "✓ Submodule line count ≥ 3000"; \
	else \
		echo "✗ Submodule line count < 3000 (need $$((3000 - $$total)) more)"; \
	fi

# === Safety check ===
check:
	@echo "=== Filler Detection (凑行数扫描) ==="
	@grep -rn "_fn[0-9]" $(SRCDIR)/*.c $(INCDIR)/*.h 2>/dev/null || true
	@grep -rn "_aux[0-9]" $(SRCDIR)/*.c $(INCDIR)/*.h 2>/dev/null || true
	@grep -rn "_ext[0-9]" $(SRCDIR)/*.c $(INCDIR)/*.h 2>/dev/null || true
	@echo "=== Stub Detection ==="
	@grep -rn "TODO\|FIXME\|placeholder\|stub" $(SRCDIR)/ $(INCDIR)/ $(TSTDIR)/ $(EXDIR)/ 2>/dev/null || true
	@echo "=== Lean Proof Check ==="
	@grep -rn "sorry" $(SRCDIR)/*.lean 2>/dev/null || true
	@echo "=== Done ==="

# === Clean ===
clean:
	rm -f $(OBJS) $(LIBNAME)
	rm -f $(TESTBINS) $(EXAMPLEBINS) $(BENCHBINS)
