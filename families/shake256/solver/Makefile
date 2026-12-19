CC ?= cc
CFLAGS ?= -O3 -std=c11 -Wall -Wextra -Wpedantic -pthread

.PHONY: all test clean

all: shake256_n3_128bit

shake256_n3_128bit: shake256_n3_128bit.c
	$(CC) $(CFLAGS) -o $@ $<

test: shake256_n3_128bit
	./shake256_n3_128bit --self-test --threads 3

clean:
	rm -f shake256_n3_128bit
