CC ?= cc
CFLAGS ?= -O3 -std=c11 -Wall -Wextra -Wpedantic -pthread

TARGETS = ripemd128_n16_compress_solver ripemd128_n15_2blk_solver ripemd128_n17_compress_solver

.PHONY: all test clean

all: $(TARGETS)

ripemd128_n16_compress_solver: ripemd128_n16_compress_solver.c
	$(CC) $(CFLAGS) -o $@ $<

ripemd128_n15_2blk_solver: ripemd128_n15_2blk_solver.c
	$(CC) $(CFLAGS) -o $@ $<

ripemd128_n17_compress_solver: ripemd128_n17_compress_solver.c
	$(CC) $(CFLAGS) -o $@ $<

test: $(TARGETS)
	./ripemd128_n16_compress_solver --self-test
	./ripemd128_n15_2blk_solver --self-test --threads 3
	./ripemd128_n17_compress_solver --self-test

clean:
	rm -f $(TARGETS)
