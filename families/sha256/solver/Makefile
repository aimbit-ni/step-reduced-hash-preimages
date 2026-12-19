CC ?= cc
CFLAGS ?= -O3 -std=c11 -Wall -Wextra -Wpedantic -pthread
LDFLAGS ?= -pthread

TARGETS = sha256_n18 sha256_n19_1block sha256_n19

.PHONY: all test clean

all: $(TARGETS)

sha256_n18: sha256_n18.c
	$(CC) $(CFLAGS) -o $@ $< $(LDFLAGS)

sha256_n19_1block: sha256_n19_1block.c
	$(CC) $(CFLAGS) -o $@ $< $(LDFLAGS)

sha256_n19: sha256_n19.c
	$(CC) $(CFLAGS) -o $@ $< $(LDFLAGS)

test: $(TARGETS)
	./sha256_n18 --self-test
	./sha256_n19_1block --self-test
	./sha256_n19 --self-test

clean:
	rm -f $(TARGETS)
