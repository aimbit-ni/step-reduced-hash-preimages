CC ?= cc
CFLAGS ?= -O3 -std=c11 -Wall -Wextra -Wpedantic -pthread
LDFLAGS ?= -pthread

TARGETS = ripemd320_n11_2blk_solver

.PHONY: all test clean

all: $(TARGETS)

ripemd320_n11_2blk_solver: ripemd320_n11_2blk_solver.c
	$(CC) $(CFLAGS) -o $@ $< $(LDFLAGS)

test: $(TARGETS)
	./ripemd320_n11_2blk_solver --self-test --threads 3

clean:
	rm -f $(TARGETS)
