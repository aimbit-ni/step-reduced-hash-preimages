CC ?= cc
CFLAGS ?= -O3 -std=c11 -Wall -Wextra -Wpedantic -pthread

.PHONY: all test clean

all: sha384_n19_2block

sha384_n19_2block: sha384_n19_2block.c
	$(CC) $(CFLAGS) -o $@ $<

test: sha384_n19_2block
	./sha384_n19_2block --self-test --threads 3

clean:
	rm -f sha384_n19_2block
