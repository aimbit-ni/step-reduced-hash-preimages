CC ?= cc
CFLAGS ?= -O3 -std=c11 -Wall -Wextra -Wpedantic -pthread

.PHONY: all test clean

all: tiger_n9_1block

tiger_n9_1block: tiger_n9_1block.c
	$(CC) $(CFLAGS) -o $@ $<

test: tiger_n9_1block
	./tiger_n9_1block --self-test --threads 3

clean:
	rm -f tiger_n9_1block
