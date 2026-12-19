CC ?= cc
CFLAGS ?= -O3 -std=c11 -Wall -Wextra -Wpedantic -pthread
LDFLAGS ?= -pthread

TARGETS = sha3_256_n2

.PHONY: all test clean

all: $(TARGETS)

sha3_256_n2: sha3_256_n2.c
	$(CC) $(CFLAGS) -o $@ $< $(LDFLAGS)

test: $(TARGETS)
	./sha3_256_n2 --self-test

clean:
	rm -f $(TARGETS)
