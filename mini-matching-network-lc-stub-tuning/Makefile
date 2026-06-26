# Makefile -- mini-matching-network-lc-stub-tuning
# LC Lumped-Element and Stub Matching Network Design

CC       = gcc
CFLAGS   = -std=c11 -Wall -Wextra -O2 -g
INCLUDES = -Iinclude
LDFLAGS  = -lm

SRC_DIR  = src
TST_DIR  = tests
EX_DIR   = examples
DM_DIR   = demos
BN_DIR   = benches
BLD_DIR  = build

SRCS = $(SRC_DIR)/match_core.c \
       $(SRC_DIR)/match_math.c \
       $(SRC_DIR)/match_lumped.c \
       $(SRC_DIR)/match_stub.c \
       $(SRC_DIR)/match_analysis.c \
       $(SRC_DIR)/match_advanced.c

OBJS = $(SRCS:$(SRC_DIR)/%.c=$(BLD_DIR)/%.o)
LIB = $(BLD_DIR)/libmatch.a
TEST_SRC = $(TST_DIR)/test_matching.c
TEST_BIN = $(BLD_DIR)/test_matching

EX1_SRC = $(EX_DIR)/ex1_l_network_match.c
EX2_SRC = $(EX_DIR)/ex2_single_stub_match.c
EX3_SRC = $(EX_DIR)/ex3_antenna_match.c
EX4_SRC = $(EX_DIR)/ex4_broadband_match.c
EX1_BIN = $(BLD_DIR)/ex1_l_network_match
EX2_BIN = $(BLD_DIR)/ex2_single_stub_match
EX3_BIN = $(BLD_DIR)/ex3_antenna_match
EX4_BIN = $(BLD_DIR)/ex4_broadband_match
DEMO_SRC = $(DM_DIR)/demo_smith_chart.c
DEMO_BIN = $(BLD_DIR)/demo_smith_chart
BENCH_SRC = $(BN_DIR)/bench_match.c
BENCH_BIN = $(BLD_DIR)/bench_match

.PHONY: all test examples demo bench clean

all: $(LIB) $(TEST_BIN) $(EX1_BIN) $(EX2_BIN) $(EX3_BIN) $(EX4_BIN)

$(BLD_DIR):
	mkdir -p $(BLD_DIR)

$(LIB): $(BLD_DIR) $(OBJS)
	ar rcs $(LIB) $(OBJS)

$(BLD_DIR)/%.o: $(SRC_DIR)/%.c
	$(CC) $(CFLAGS) $(INCLUDES) -c $< -o $@

$(TEST_BIN): $(LIB) $(TEST_SRC)
	$(CC) $(CFLAGS) $(INCLUDES) $(TEST_SRC) -L$(BLD_DIR) -lmatch $(LDFLAGS) -o $(TEST_BIN)

$(EX1_BIN): $(LIB) $(EX1_SRC)
	$(CC) $(CFLAGS) $(INCLUDES) $(EX1_SRC) -L$(BLD_DIR) -lmatch $(LDFLAGS) -o $(EX1_BIN)

$(EX2_BIN): $(LIB) $(EX2_SRC)
	$(CC) $(CFLAGS) $(INCLUDES) $(EX2_SRC) -L$(BLD_DIR) -lmatch $(LDFLAGS) -o $(EX2_BIN)

$(EX3_BIN): $(LIB) $(EX3_SRC)
	$(CC) $(CFLAGS) $(INCLUDES) $(EX3_SRC) -L$(BLD_DIR) -lmatch $(LDFLAGS) -o $(EX3_BIN)

$(EX4_BIN): $(LIB) $(EX4_SRC)
	$(CC) $(CFLAGS) $(INCLUDES) $(EX4_SRC) -L$(BLD_DIR) -lmatch $(LDFLAGS) -o $(EX4_BIN)

$(DEMO_BIN): $(LIB) $(DEMO_SRC)
	$(CC) $(CFLAGS) $(INCLUDES) $(DEMO_SRC) -L$(BLD_DIR) -lmatch $(LDFLAGS) -o $(DEMO_BIN)

$(BENCH_BIN): $(LIB) $(BENCH_SRC)
	$(CC) $(CFLAGS) $(INCLUDES) $(BENCH_SRC) -L$(BLD_DIR) -lmatch $(LDFLAGS) -o $(BENCH_BIN)

test: $(TEST_BIN)
	./$(TEST_BIN)

examples: $(EX1_BIN) $(EX2_BIN) $(EX3_BIN) $(EX4_BIN)

demo: $(DEMO_BIN)

bench: $(BENCH_BIN)

clean:
	rm -rf $(BLD_DIR)
