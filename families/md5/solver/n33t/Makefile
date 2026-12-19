CC ?= cc
CFLAGS ?= -O3 -Wall -Wextra -pthread
LDFLAGS ?= -lm

UNAME_M := $(shell uname -m)
ARCH_FLAGS :=
ifneq ($(filter x86_64 amd64,$(UNAME_M)),)
ARCH_FLAGS := -msse4.1
endif

all: n33t_portable n33t_bitdp

n33t_portable: n33t_portable.c
	$(CC) $(CFLAGS) $(ARCH_FLAGS) -o $@ $< $(LDFLAGS)

n33t_bitdp: n33t_bitdp.c
	$(CC) $(CFLAGS) $(ARCH_FLAGS) -o $@ $< $(LDFLAGS)

test: n33t_portable n33t_bitdp
	./n33t_portable selftest
	./n33t_bitdp --self-test
	STOPP_BEI_TREFFER=1 ./n33t_portable --threads 3 --target c4cea7f7dda504d8b75ea9758e90f2a3 lauf 1002 152350 60 8 16 64 30 30 > z02_test.log
	@blk=$$(awk '/^TREFFER / { for (i=1; i<=NF; i++) if ($$i ~ /^block=/) { sub(/^block=/, "", $$i); print $$i; exit } }' z02_test.log); \
	echo "Recovered block: $$blk"; \
	python3 -B -c "import sys; sys.path.insert(0, '../../../..'); from verifiers.common import check_neg_controls; from verifiers.md5 import md5_compress; ok, _ = check_neg_controls(md5_compress, bytes.fromhex('$$blk'), 33, 64, 'c5f1ec5e6651d2c7b53b640e04e524b4'); assert ok; print('z02 replay PASS (neg controls N+-1 & 1-bit flip verified)')"

clean:
	rm -f n33t_portable n33t_bitdp *.o z02_test.log

.PHONY: all test clean
