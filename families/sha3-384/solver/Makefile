CC ?= cc
CFLAGS ?= -O3 -std=c11 -Wall -Wextra -Wpedantic -pthread

.PHONY: all test clean

all: sha3_384_n2

sha3_384_n2: sha3_384_n2.c
	$(CC) $(CFLAGS) -o $@ $<

test: sha3_384_n2
	./sha3_384_n2 --self-test --threads 3

clean:
	rm -f sha3_384_n2
