CC ?= cc
CFLAGS ?= -O3 -std=c11 -Wall -Wextra -Wpedantic -pthread
LDFLAGS ?= -pthread

TARGETS = blake2s_n1 blake2s_g9

.PHONY: all test clean

all: $(TARGETS)

blake2s_n1: blake2s_n1.c
	$(CC) $(CFLAGS) -o $@ $< $(LDFLAGS)

blake2s_g9: blake2s_g9.c
	$(CC) $(CFLAGS) -o $@ $< $(LDFLAGS)

test: $(TARGETS)
	./blake2s_n1 --self-test
	./blake2s_g9 --self-test

clean:
	rm -f $(TARGETS)
