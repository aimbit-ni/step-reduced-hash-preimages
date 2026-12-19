CC ?= cc
CFLAGS ?= -O3 -std=c11 -Wall -Wextra -Wpedantic -pthread
LDFLAGS ?= -pthread

TARGETS = sha0_n21

.PHONY: all test clean

all: $(TARGETS)

sha0_n21: sha0_n21.c
	$(CC) $(CFLAGS) -o $@ $< $(LDFLAGS)

test: $(TARGETS)
	./sha0_n21 --self-test

clean:
	rm -f $(TARGETS)
