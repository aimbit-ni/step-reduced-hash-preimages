CC ?= cc
CFLAGS ?= -O3 -std=c11 -Wall -Wextra -Wpedantic -pthread

.PHONY: all test clean

all: ripemd160_n13_compress_solver

ripemd160_n13_compress_solver: ripemd160_n13_compress_solver.c
	$(CC) $(CFLAGS) -o $@ $<

test: ripemd160_n13_compress_solver
	./ripemd160_n13_compress_solver --self-test --threads 3

clean:
	rm -f ripemd160_n13_compress_solver
