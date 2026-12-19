CC ?= cc
CFLAGS ?= -O3 -std=c11 -Wall -Wextra -Wpedantic

.PHONY: all test clean

all: groestl_n1_solver

groestl_n1_solver: groestl_n1_solver.c
	$(CC) $(CFLAGS) -o $@ $<

test: groestl_n1_solver
	./groestl_n1_solver --self-test

clean:
	rm -f groestl_n1_solver
