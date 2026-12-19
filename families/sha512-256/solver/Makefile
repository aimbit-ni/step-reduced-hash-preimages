CC ?= cc
CFLAGS ?= -O3 -std=c11 -Wall -Wextra -Wpedantic -pthread

.PHONY: all test clean

all: sha512_256_n19_1block

sha512_256_n19_1block: sha512_256_n19_1block.c
	$(CC) $(CFLAGS) -o $@ $<

test: sha512_256_n19_1block
	./sha512_256_n19_1block --self-test --threads 3

clean:
	rm -f sha512_256_n19_1block
