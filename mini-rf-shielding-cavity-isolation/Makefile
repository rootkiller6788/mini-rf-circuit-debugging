CC       = gcc
CFLAGS   = -Wall -Wextra -O2 -std=c11 -I./include
LDFLAGS  = -lm
AR       = ar
ARFLAGS  = rcs

SRC_DIR  = src
INC_DIR  = include
TST_DIR  = tests
EXA_DIR  = examples

SRC      = $(wildcard $(SRC_DIR)/*.c)
OBJ      = $(SRC:.c=.o)
LIB      = librfshield.a

TEST_SRC = $(wildcard $(TST_DIR)/*.c)
TEST_BIN = $(TEST_SRC:.c=.test)

EXA_SRC  = $(wildcard $(EXA_DIR)/*.c)
EXA_BIN  = $(EXA_SRC:.c=.exe)

.PHONY: all test examples clean

all: $(LIB)

$(LIB): $(OBJ)
	$(AR) $(ARFLAGS) $@ $^

$(SRC_DIR)/%.o: $(SRC_DIR)/%.c
	$(CC) $(CFLAGS) -c $< -o $@

test: $(TEST_BIN)
	@echo "=== Running Tests ==="
	@passed=0; failed=0; \
	for t in $(TEST_BIN); do \
		echo "--- $$t ---"; \
		if ./$$t; then \
			passed=$$((passed+1)); \
			echo "PASS: $$t"; \
		else \
			failed=$$((failed+1)); \
			echo "FAIL: $$t"; \
		fi; \
	done; \
	echo "=== Results: $$passed passed, $$failed failed ==="; \
	[ $$failed -eq 0 ]

$(TST_DIR)/%.test: $(TST_DIR)/%.c $(LIB)
	$(CC) $(CFLAGS) $< -L. -lrfshield $(LDFLAGS) -o $@

examples: $(EXA_BIN)

$(EXA_DIR)/%.exe: $(EXA_DIR)/%.c $(LIB)
	$(CC) $(CFLAGS) $< -L. -lrfshield $(LDFLAGS) -o $@

clean:
	rm -f $(SRC_DIR)/*.o
	rm -f $(TST_DIR)/*.test
	rm -f $(EXA_DIR)/*.exe
	rm -f $(LIB)
