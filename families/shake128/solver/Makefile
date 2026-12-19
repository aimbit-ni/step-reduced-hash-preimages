CC ?= cc
CFLAGS ?= -O3 -std=c11 -Wall -Wextra -Wpedantic -pthread
LDFLAGS ?= -pthread

TARGETS = shake128_n3

.PHONY: all test clean

all: $(TARGETS)

shake128_n3: shake128_n3.c
	$(CC) $(CFLAGS) -o $@ $< $(LDFLAGS)

test: $(TARGETS)
	./shake128_n3 --self-test

clean:
	rm -f $(TARGETS)
