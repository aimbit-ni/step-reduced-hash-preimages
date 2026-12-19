CC ?= cc
CFLAGS ?= -O3 -std=c11 -Wall -Wextra -Wpedantic -pthread

TARGETS = haval5_n52_1block haval5_n53_2block

.PHONY: all test clean

all: $(TARGETS)

haval5_n52_1block: haval5_n52_1block.c
	$(CC) $(CFLAGS) -o $@ $<

haval5_n53_2block: haval5_n53_2block.c
	$(CC) $(CFLAGS) -o $@ $<

test: $(TARGETS)
	./haval5_n52_1block --self-test --threads 3
	./haval5_n53_2block --self-test --threads 3

clean:
	rm -f $(TARGETS)
