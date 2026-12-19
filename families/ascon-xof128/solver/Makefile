CC ?= cc
CFLAGS ?= -O3 -std=c11 -Wall -Wextra -Wpedantic -pthread
LDFLAGS ?= -pthread

TARGETS = ascon_xof64_n2

.PHONY: all test clean

all: $(TARGETS)

ascon_xof64_n2: ascon_xof64_n2.c
	$(CC) $(CFLAGS) -o $@ $< $(LDFLAGS)

test: $(TARGETS)
	./ascon_xof64_n2 --self-test

clean:
	rm -f $(TARGETS)
