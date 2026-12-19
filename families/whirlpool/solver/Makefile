CC ?= cc
CFLAGS ?= -O3 -std=c11 -Wall -Wextra -Wpedantic

.PHONY: all test clean

all: whirlpool_n1_solver

whirlpool_n1_solver: whirlpool_n1_solver.c
	$(CC) $(CFLAGS) -o $@ $<

test: whirlpool_n1_solver
	./whirlpool_n1_solver --self-test

clean:
	rm -f whirlpool_n1_solver
