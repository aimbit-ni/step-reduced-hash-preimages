CC ?= cc
CFLAGS ?= -O3 -std=c11 -Wall -Wextra -Wpedantic

.PHONY: all test clean

all: streebog_n1_solver

streebog_n1_solver: streebog_n1_solver.c
	$(CC) $(CFLAGS) -o $@ $<

test: streebog_n1_solver
	./streebog_n1_solver --self-test

clean:
	rm -f streebog_n1_solver
