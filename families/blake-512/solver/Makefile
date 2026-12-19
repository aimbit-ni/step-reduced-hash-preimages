CC ?= cc
CFLAGS ?= -O3 -std=c11 -Wall -Wextra -Wpedantic

.PHONY: all test clean

all: blake512_g8_1blk_solver blake512_g8_2blk_solver

blake512_g8_1blk_solver: blake512_g8_1blk_solver.c
	$(CC) $(CFLAGS) -o $@ $<

blake512_g8_2blk_solver: blake512_g8_2blk_solver.c
	$(CC) $(CFLAGS) -o $@ $<

test: blake512_g8_1blk_solver blake512_g8_2blk_solver
	./blake512_g8_1blk_solver --self-test
	./blake512_g8_2blk_solver --self-test

clean:
	rm -f blake512_g8_1blk_solver blake512_g8_2blk_solver
