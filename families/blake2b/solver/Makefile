CC ?= cc
CFLAGS ?= -O3 -std=c11 -Wall -Wextra -Wpedantic -pthread
LDFLAGS ?= -pthread

TARGETS = blake2b_n1

.PHONY: all test clean

all: $(TARGETS)

blake2b_n1: blake2b_n1.c
	$(CC) $(CFLAGS) -o $@ $< $(LDFLAGS)

test: $(TARGETS)
	./blake2b_n1 --self-test

clean:
	rm -f $(TARGETS)
