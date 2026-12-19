CC ?= cc
CFLAGS ?= -O3 -std=c11 -Wall -Wextra -Wpedantic -pthread

.PHONY: all test clean

all: jh256_solver

jh256_solver: jh256_solver.c
	$(CC) $(CFLAGS) -o $@ $<

test: jh256_solver
	./jh256_solver --self-test --threads 3

clean:
	rm -f jh256_solver
