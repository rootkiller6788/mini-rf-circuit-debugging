# Makefile for mini-rf-amplifier-bias-stability-measure
# L1-L9: RF amplifier bias stability measurement and analysis

CC = gcc
CFLAGS = -std=c11 -Wall -Wextra -O2 -g -I./include -D_USE_MATH_DEFINES
LDFLAGS = -lm

SRC = src/bias_core.c       src/stability_analysis.c       src/thermal_stability.c       src/bias_network_design.c       src/s_parameter_tools.c       src/measurement_system.c

OBJ = $(SRC:.c=.o)

TEST_SRC = tests/test_bias_core.c tests/test_stability.c
TEST_BIN = $(TEST_SRC:.c=.exe)

EXAMPLE_SRC = examples/example_class_a_bias.c               examples/example_stability_check.c               examples/example_thermal_comp.c
EXAMPLE_BIN = $(EXAMPLE_SRC:.c=.exe)

.PHONY: all clean test examples

all: $(OBJ)
	@echo "Object files built successfully."

%.o: %.c
	$(CC) $(CFLAGS) -c $< -o $@

tests/test_bias_core.exe: tests/test_bias_core.c $(OBJ)
	$(CC) $(CFLAGS) $< $(OBJ) $(LDFLAGS) -o $@

tests/test_stability.exe: tests/test_stability.c $(OBJ)
	$(CC) $(CFLAGS) $< $(OBJ) $(LDFLAGS) -o $@

examples/example_class_a_bias.exe: examples/example_class_a_bias.c $(OBJ)
	$(CC) $(CFLAGS) $< $(OBJ) $(LDFLAGS) -o $@

examples/example_stability_check.exe: examples/example_stability_check.c $(OBJ)
	$(CC) $(CFLAGS) $< $(OBJ) $(LDFLAGS) -o $@

examples/example_thermal_comp.exe: examples/example_thermal_comp.c $(OBJ)
	$(CC) $(CFLAGS) $< $(OBJ) $(LDFLAGS) -o $@

test: $(TEST_BIN)
	@echo "=== Running Tests ==="
	./tests/test_bias_core.exe
	./tests/test_stability.exe
	@echo "=== All Tests Complete ==="

examples: $(EXAMPLE_BIN)
	@echo "=== Running Examples ==="
	./examples/example_class_a_bias.exe
	./examples/example_stability_check.exe
	./examples/example_thermal_comp.exe

clean:
	rm -f src/*.o tests/*.exe examples/*.exe
