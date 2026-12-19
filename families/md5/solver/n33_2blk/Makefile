CC ?= cc
CFLAGS ?= -O3 -std=c11 -Wall -Wextra -pthread
LDFLAGS ?= -lm

UNAME_M := $(shell uname -m)
ARCH_FLAGS :=
ifneq ($(filter x86_64 amd64,$(UNAME_M)),)
ARCH_FLAGS := -msse4.1
endif

all: n33_2blk_bitdp

n33_2blk_bitdp: n33_2blk_bitdp.c
	$(CC) $(CFLAGS) $(ARCH_FLAGS) -o $@ $< $(LDFLAGS)

clean:
	rm -f n33_2blk_bitdp *.o

.PHONY: all clean
