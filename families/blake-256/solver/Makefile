CC ?= cc
CFLAGS ?= -O3 -std=c11 -Wall -Wextra -Wpedantic -pthread

TARGETS = blake256_g8_1blk_solver blake256_g9_2blk_solver

.PHONY: all test clean

all: $(TARGETS)

blake256_g8_1blk_solver: blake256_g8_1blk_solver.c
	$(CC) $(CFLAGS) -o $@ $<

blake256_g9_2blk_solver: blake256_g9_2blk_solver.c
	$(CC) $(CFLAGS) -o $@ $<

test: $(TARGETS)
	./blake256_g8_1blk_solver --self-test --threads 3
	./blake256_g9_2blk_solver --self-test --threads 3

clean:
	rm -f $(TARGETS)
