CC ?= cc
CFLAGS ?= -O3 -std=c11 -Wall -Wextra -Wpedantic -pthread
LDFLAGS ?= -pthread

TARGETS = blake3_n1 blake3_g9

.PHONY: all test clean

all: $(TARGETS)

blake3_n1: blake3_n1.c
	$(CC) $(CFLAGS) -o $@ $< $(LDFLAGS)

blake3_g9: blake3_g9.c
	$(CC) $(CFLAGS) -o $@ $< $(LDFLAGS)

test: $(TARGETS)
	./blake3_n1 --self-test
	./blake3_g9 --self-test

clean:
	rm -f $(TARGETS)
