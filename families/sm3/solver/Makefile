CC ?= cc
CFLAGS ?= -O3 -std=c11 -Wall -Wextra -Wpedantic -pthread
LDFLAGS ?= -pthread

TARGETS = sm3_n8

.PHONY: all test clean

all: $(TARGETS)

sm3_n8: sm3_n8.c
	$(CC) $(CFLAGS) -o $@ $< $(LDFLAGS)

test: $(TARGETS)
	./sm3_n8 --self-test

clean:
	rm -f $(TARGETS)
