CC ?= cc
CFLAGS ?= -O3 -Wall -Wextra -Werror -std=c11 -pthread
LDFLAGS ?= -lm

UNAME_S := $(shell uname -s)
UNAME_M := $(shell uname -m)
ARCH_FLAGS :=
ifeq ($(UNAME_S),Darwin)
ifeq ($(UNAME_M),arm64)
ARCH_FLAGS := -mcpu=apple-m1
endif
endif
ifneq ($(filter x86_64 amd64,$(UNAME_M)),)
ARCH_FLAGS := -msse4.1
endif

SRCS = n32_2blk.c n32_2blk_m1.c
OBJS = $(SRCS:.c=.o)

all: n32_2blk n32_2blk_bitdp

%.o: %.c n32_2blk_common.h
	$(CC) $(CFLAGS) $(ARCH_FLAGS) -c $< -o $@

n32_2blk: $(OBJS)
	$(CC) $(CFLAGS) $(ARCH_FLAGS) -o $@ $(OBJS) $(LDFLAGS)

n32_2blk_bitdp: n32_2blk_bitdp.o n32_2blk_m1.o
	$(CC) $(CFLAGS) $(ARCH_FLAGS) -o $@ n32_2blk_bitdp.o n32_2blk_m1.o $(LDFLAGS)

test: n32_2blk
	./n32_2blk --threads 3 selftest

clean:
	rm -f n32_2blk n32_2blk_bitdp n32_2blk_bitdp.o $(OBJS)

.PHONY: all test clean
