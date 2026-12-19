CC ?= cc
CFLAGS ?= -O3 -std=c11 -Wall -Wextra -Wpedantic

.PHONY: all test clean

all: skein_n3_solver

skein_n3_solver: skein_n3_solver.c
	$(CC) $(CFLAGS) -o $@ $<

test: skein_n3_solver
	./skein_n3_solver --self-test

clean:
	rm -f skein_n3_solver
