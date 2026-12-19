CC ?= cc
CFLAGS ?= -O3 -std=c11 -Wall -Wextra -Wpedantic -pthread

.PHONY: all test clean

all: haval5_n52_1block

haval5_n52_1block: haval5_n52_1block.c
	$(CC) $(CFLAGS) -o $@ $<

test: haval5_n52_1block
	./haval5_n52_1block --self-test --threads 3

clean:
	rm -f haval5_n52_1block
