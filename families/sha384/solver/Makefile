CC ?= cc
CFLAGS ?= -O3 -std=c11 -Wall -Wextra -Wpedantic -pthread

TARGETS = sha384_n19_2block sha384_n19_1block

.PHONY: all test clean

all: $(TARGETS)

sha384_n19_2block: sha384_n19_2block.c
	$(CC) $(CFLAGS) -o $@ $<

sha384_n19_1block: sha384_n19_1block.c
	$(CC) $(CFLAGS) -o $@ $<

test: $(TARGETS)
	./sha384_n19_2block --self-test --threads 3
	./sha384_n19_1block --self-test

clean:
	rm -f $(TARGETS)
