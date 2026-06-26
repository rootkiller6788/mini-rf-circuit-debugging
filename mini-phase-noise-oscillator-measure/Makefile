# Makefile for mini-phase-noise-oscillator-measure
# Phase Noise and Oscillator Measurement Module

CC = gcc
CFLAGS = -Wall -Wextra -std=c11 -O2 -g -I./include
LDFLAGS = -lm

SRC_DIR = src
INC_DIR = include
TST_DIR = tests
EXM_DIR = examples
BLD_DIR = build

SRCS = $(wildcard $(SRC_DIR)/*.c)
OBJS = $(patsubst $(SRC_DIR)/%.c,$(BLD_DIR)/%.o,$(SRCS))

TEST_SRC = $(TST_DIR)/test_phase_noise.c
TEST_BIN = $(BLD_DIR)/test_phase_noise

EXAMPLE_SRCS = $(wildcard $(EXM_DIR)/*.c)
EXAMPLE_BINS = $(patsubst $(EXM_DIR)/%.c,$(BLD_DIR)/%,$(EXAMPLE_SRCS))

.PHONY: all test clean examples

all: examples

$(BLD_DIR):
	mkdir -p $(BLD_DIR)

$(BLD_DIR)/%.o: $(SRC_DIR)/%.c | $(BLD_DIR)
	$(CC) $(CFLAGS) -c $< -o $@

$(TEST_BIN): $(OBJS) $(TEST_SRC) | $(BLD_DIR)
	$(CC) $(CFLAGS) -o $@ $(TEST_SRC) $(OBJS) $(LDFLAGS)

$(BLD_DIR)/%: $(EXM_DIR)/%.c $(OBJS) | $(BLD_DIR)
	$(CC) $(CFLAGS) -o $@ $< $(OBJS) $(LDFLAGS)

test: $(TEST_BIN)
	@echo ""
	./$(TEST_BIN)

examples: $(EXAMPLE_BINS)

clean:
	rm -rf $(BLD_DIR)

help:
	@echo "Targets:"
	@echo "  make          - Build and run all examples"
	@echo "  make test     - Build and run test suite"
	@echo "  make clean    - Remove build artifacts"
	@echo "  make help     - Show this help"
