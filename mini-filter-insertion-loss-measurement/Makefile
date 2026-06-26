CC = gcc
CFLAGS = -Wall -Wextra -std=c11 -Iinclude -O2 -g
LDFLAGS = -lm

SRCS = src/filter_il_defs.c src/filter_il_theory.c src/filter_il_measure.c \
       src/filter_il_calibrate.c src/filter_il_uncertainty.c src/filter_il_deembed.c
OBJS = $(SRCS:.c=.o)

TEST_SRCS = tests/test_filter_il.c
TEST_BINS = $(TEST_SRCS:.c=.exe)

EXAMPLE_SRCS = examples/example_simple_il.c examples/example_vna_calibration.c \
               examples/example_filter_characterize.c
EXAMPLE_BINS = $(EXAMPLE_SRCS:.c=.elf)

TARGET = libfilter_il.a

.PHONY: all clean test examples

all: $(TARGET) test

$(TARGET): $(OBJS)
	ar rcs $(TARGET) $(OBJS)

src/%.o: src/%.c include/*.h
	$(CC) $(CFLAGS) -c -o $@ $<

tests/%.exe: tests/%.c $(OBJS)
	$(CC) $(CFLAGS) -o $@ $< $(OBJS) $(LDFLAGS)

test: $(TEST_BINS)
	@echo "=== Running Filter IL Measurement Tests ==="
	./tests/test_filter_il.exe
	@echo "=== ALL TESTS PASSED ==="

examples/%.elf: examples/%.c $(OBJS)
	$(CC) $(CFLAGS) -o $@ $< $(OBJS) $(LDFLAGS)

examples: $(EXAMPLE_BINS)

clean:
	rm -f $(OBJS) $(TEST_BINS) $(TARGET) $(EXAMPLE_BINS)
