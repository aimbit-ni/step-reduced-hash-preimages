CC ?= cc
CFLAGS ?= -O3 -std=c11 -Wall -Wextra -Wpedantic -pthread
LDFLAGS ?= -pthread

TARGETS = sha512_n17_1block sha512_n18_1block sha512_n19_1block sha512_n19_2block

.PHONY: all test-fast test clean

all: $(TARGETS)

sha512_n17_1block: sha512_n17_1block.c
	$(CC) $(CFLAGS) -o $@ $< $(LDFLAGS)

sha512_n18_1block: sha512_n18_1block.c
	$(CC) $(CFLAGS) -o $@ $< $(LDFLAGS)

sha512_n19_1block: sha512_n19_1block.c
	$(CC) $(CFLAGS) -o $@ $< $(LDFLAGS)

sha512_n19_2block: sha512_n19_2block.c
	$(CC) $(CFLAGS) -o $@ $< $(LDFLAGS)

test-fast: sha512_n17_1block sha512_n18_1block sha512_n19_1block
	./sha512_n17_1block --self-test
	./sha512_n18_1block --self-test
	./sha512_n19_1block --self-test

test: $(TARGETS)
	./sha512_n17_1block --self-test
	./sha512_n18_1block --self-test
	./sha512_n19_2block --self-test --threads 3

clean:
	rm -f $(TARGETS)
