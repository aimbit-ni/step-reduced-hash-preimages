PYTHON ?= python3
CC ?= cc

.PHONY: all verify mini-verify selftest demo test-solvers clean

all: verify

verify:
	$(PYTHON) -B verify.py

mini-verify:
	$(PYTHON) -B mini_verify.py

demo:
	$(PYTHON) -B solve.py --demo --random

selftest:
	$(PYTHON) -B verify.py --selftest

test-solvers:
	$(MAKE) -C families/md4/solver test
	$(MAKE) -C families/md5/solver/n33t test
	$(MAKE) -C families/md5/solver/n32_2blk
	./families/md5/solver/n32_2blk/n32_2blk --threads 3 selftest
	$(CC) -O3 -Wall -Wextra -o families/md5/solver/z31 families/md5/solver/z31.c
	$(PYTHON) -B families/md5/solve.py --steps 31 --seed 1 --limit 15
	$(CC) -O3 -std=c11 -Wall -Wextra -Wpedantic -pthread -o families/sha1/solver/sha1_n21 families/sha1/solver/sha1_n21.c
	./families/sha1/solver/sha1_n21 --self-test
	$(CC) -O3 -std=c11 -Wall -Wextra -Wpedantic -pthread -o families/sha1/solver/sha1_n21_1blk_solver families/sha1/solver/sha1_n21_1blk_solver.c
	./families/sha1/solver/sha1_n21_1blk_solver --self-test
	$(CC) -O3 -std=c11 -Wall -Wextra -Wpedantic -pthread -o families/sha1/solver/sha1_n22_unpad_solver families/sha1/solver/sha1_n22_unpad_solver.c
	./families/sha1/solver/sha1_n22_unpad_solver --self-test
	$(CC) -O3 -std=c11 -Wall -Wextra -Wpedantic -pthread -o families/sha1/solver/sha1_n22_resonance_solver families/sha1/solver/sha1_n22_resonance_solver.c
	./families/sha1/solver/sha1_n22_resonance_solver --self-test
	$(MAKE) -C families/sha0/solver test
	$(MAKE) -C families/sm3/solver test
	$(MAKE) -C families/sha512/solver test-fast
	$(MAKE) -C families/sha384/solver test
	$(MAKE) -C families/has160/solver test
	$(MAKE) -C families/blake2s/solver test
	$(MAKE) -C families/blake2b/solver test
	$(MAKE) -C families/blake3/solver test
	$(MAKE) -C families/blake-256/solver test
	$(MAKE) -C families/blake-512/solver test
	$(MAKE) -C families/ripemd-128/solver test
	$(MAKE) -C families/ripemd-0/solver test
	$(MAKE) -C families/streebog-256/solver test
	$(MAKE) -C families/groestl-256/solver test
	$(MAKE) -C families/skein-256/solver test
	$(MAKE) -C families/jh-256/solver test
	$(MAKE) -C families/sha3-256/solver test
	$(MAKE) -C families/sha3-224/solver test
	$(MAKE) -C families/shake128/solver test
	$(MAKE) -C families/shake256/solver test
	$(MAKE) -C families/ripemd-160/solver test
	$(MAKE) -C families/whirlpool/solver test
	$(MAKE) -C families/sha512-256/solver test

clean:
	$(MAKE) -C families/md4/solver clean
	$(MAKE) -C families/md5/solver/n33t clean
	$(MAKE) -C families/md5/solver/n32_2blk clean
	$(MAKE) -C families/md5/solver/n33_2blk clean
	$(MAKE) -C families/sha0/solver clean
	$(MAKE) -C families/sm3/solver clean
	$(MAKE) -C families/sha256/solver clean
	$(MAKE) -C families/sha224/solver clean
	$(MAKE) -C families/sha512/solver clean
	$(MAKE) -C families/sha384/solver clean
	$(MAKE) -C families/sha512-256/solver clean
	$(MAKE) -C families/haval-256-3/solver clean
	$(MAKE) -C families/haval-256-5/solver clean
	$(MAKE) -C families/has160/solver clean
	$(MAKE) -C families/ripemd-320/solver clean
	$(MAKE) -C families/ripemd-160/solver clean
	$(MAKE) -C families/ripemd-128/solver clean
	$(MAKE) -C families/ripemd-0/solver clean
	$(MAKE) -C families/blake2s/solver clean
	$(MAKE) -C families/blake2b/solver clean
	$(MAKE) -C families/blake3/solver clean
	$(MAKE) -C families/blake-256/solver clean
	$(MAKE) -C families/blake-512/solver clean
	$(MAKE) -C families/sha3-256/solver clean
	$(MAKE) -C families/sha3-224/solver clean
	$(MAKE) -C families/sha3-384/solver clean
	$(MAKE) -C families/shake128/solver clean
	$(MAKE) -C families/shake256/solver clean
	$(MAKE) -C families/ascon-xof128/solver clean
	$(MAKE) -C families/whirlpool/solver clean
	$(MAKE) -C families/streebog-256/solver clean
	$(MAKE) -C families/groestl-256/solver clean
	$(MAKE) -C families/skein-256/solver clean
	$(MAKE) -C families/jh-256/solver clean
	$(MAKE) -C families/tiger/solver clean
	rm -f families/md5/solver/z29 families/md5/solver/z30 families/md5/solver/z31
	rm -f families/sha1/solver/sha1_n21 families/sha1/solver/sha1_n21_1blk_solver families/sha1/solver/sha1_n22_unpad_solver families/sha1/solver/sha1_n22_resonance_solver
	rm -f families/md5/solver/n33t/emit_c families/md5/solver/n33t/n33t_laeufer
	find . -type d -name '__pycache__' -exec rm -rf {} +
	find . -type f \( -name '*.pyc' -o -name '*.o' \) -delete
