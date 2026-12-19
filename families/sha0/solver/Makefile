CC ?= cc
CFLAGS ?= -O3 -std=c11 -Wall -Wextra -Wpedantic -pthread
LDFLAGS ?= -pthread

TARGETS = sha0_n21 sha0_n21_1blk_solver sha0_n22_unpad_solver sha0_n22_resonance_solver

.PHONY: all test clean

all: $(TARGETS)

sha0_n21: sha0_n21.c
	$(CC) $(CFLAGS) -o $@ $< $(LDFLAGS)

sha0_n21_1blk_solver: sha0_n21_1blk_solver.c
	$(CC) $(CFLAGS) -o $@ $< $(LDFLAGS)

sha0_n22_unpad_solver: sha0_n22_unpad_solver.c
	$(CC) $(CFLAGS) -o $@ $< $(LDFLAGS)

sha0_n22_resonance_solver: sha0_n22_resonance_solver.c
	$(CC) $(CFLAGS) -o $@ $< $(LDFLAGS)

test: $(TARGETS)
	./sha0_n21 --self-test
	./sha0_n21_1blk_solver --self-test
	./sha0_n22_unpad_solver --self-test
	./sha0_n22_resonance_solver --self-test

clean:
	rm -f $(TARGETS)
