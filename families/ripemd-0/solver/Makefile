CC ?= cc
CFLAGS ?= -O3 -std=c11 -Wall -Wextra -Wpedantic -pthread

.PHONY: all test clean

all: rmd0_unpadded_n18

rmd0_unpadded_n18: rmd0_unpadded_n18.c
	$(CC) $(CFLAGS) -o $@ $<

test: rmd0_unpadded_n18
	./rmd0_unpadded_n18 --self-test --threads 3

clean:
	rm -f rmd0_unpadded_n18
