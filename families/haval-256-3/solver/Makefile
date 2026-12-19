CC ?= cc
CFLAGS ?= -O3 -std=c11 -Wall -Wextra -Wpedantic -pthread
LDFLAGS ?= -pthread

TARGETS = haval3_n53_1block

.PHONY: all test clean

all: $(TARGETS)

haval3_n53_1block: haval3_n53_1block.c
	$(CC) $(CFLAGS) -o $@ $< $(LDFLAGS)

test: $(TARGETS)
	./haval3_n53_1block --mode 256 --self-test --threads 3

clean:
	rm -f $(TARGETS)
