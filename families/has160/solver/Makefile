CC ?= cc
CFLAGS ?= -O3 -std=c11 -Wall -Wextra -Wpedantic -pthread
LDFLAGS ?= -pthread

TARGETS = has160_n22_1blk_solver has160_n23_unpad_solver has160_n23_2blk_solver has160_n24_unpad_solver

.PHONY: all test clean

all: $(TARGETS)

has160_n22_1blk_solver: has160_n22_1blk_solver.c
	$(CC) $(CFLAGS) -o $@ $< $(LDFLAGS)

has160_n23_unpad_solver: has160_n23_unpad_solver.c
	$(CC) $(CFLAGS) -o $@ $< $(LDFLAGS)

has160_n23_2blk_solver: has160_n23_2blk_solver.c
	$(CC) $(CFLAGS) -o $@ $< $(LDFLAGS)

has160_n24_unpad_solver: has160_n24_unpad_solver.c
	$(CC) $(CFLAGS) -o $@ $< $(LDFLAGS)

test: $(TARGETS)
	./has160_n22_1blk_solver --self-test --threads 3
	./has160_n23_unpad_solver --self-test --threads 3
	./has160_n23_2blk_solver --self-test
	./has160_n24_unpad_solver --self-test --threads 4

clean:
	rm -f $(TARGETS)
