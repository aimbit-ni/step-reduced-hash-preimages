CC ?= cc
CFLAGS ?= -O3 -Wall -Wextra -Wpedantic -std=c11 -pthread
LDFLAGS ?= -pthread

SRCS = main.c md4_ref.c solver_n32.c solver_n33.c solver_n35.c solver_n36_39.c
OBJS = $(SRCS:.c=.o)
TARGET = md4_solve
N34_TARGET = md4_n34
N40_TARGET = md4_n40
N40_1BLK_TARGET = md4_1blk_padded_n40
N44_TARGET = md4_g44w
N44PAD_TARGET = md4_padded_n44
N45_TARGET = md4_g45w
N45PAD_TARGET = md4_padded_n45

.PHONY: all clean test

all: $(TARGET) $(N34_TARGET) $(N40_TARGET) $(N40_1BLK_TARGET) $(N44_TARGET) $(N44PAD_TARGET) $(N45_TARGET) $(N45PAD_TARGET)

$(TARGET): $(OBJS)
	$(CC) $(CFLAGS) -o $@ $(OBJS) $(LDFLAGS)

$(N34_TARGET): md4_n34.c
	$(CC) $(CFLAGS) -o $@ md4_n34.c $(LDFLAGS)

$(N40_TARGET): md4_n40.c
	$(CC) $(CFLAGS) -o $@ md4_n40.c $(LDFLAGS)

$(N40_1BLK_TARGET): md4_1blk_padded_n40.c
	$(CC) $(CFLAGS) -o $@ md4_1blk_padded_n40.c $(LDFLAGS)

$(N44_TARGET): md4_g44w.c
	$(CC) $(CFLAGS) -o $@ md4_g44w.c $(LDFLAGS)

$(N44PAD_TARGET): md4_padded_n44.c
	$(CC) $(CFLAGS) -o $@ md4_padded_n44.c $(LDFLAGS)

$(N45_TARGET): md4_g45w.c
	$(CC) $(CFLAGS) -o $@ md4_g45w.c $(LDFLAGS)

$(N45PAD_TARGET): md4_padded_n45.c
	$(CC) $(CFLAGS) -o $@ md4_padded_n45.c $(LDFLAGS)

%.o: %.c md4_common.h
	$(CC) $(CFLAGS) -c -o $@ $<

test: $(TARGET) $(N34_TARGET) $(N40_TARGET) $(N40_1BLK_TARGET) $(N44_TARGET) $(N44PAD_TARGET) $(N45_TARGET) $(N45PAD_TARGET)
	./$(TARGET) --self-test
	./$(N34_TARGET) --self-test
	./$(N40_TARGET) --self-test
	./$(N40_1BLK_TARGET) --self-test
	./$(N44_TARGET) --self-test
	./$(N44PAD_TARGET) --self-test
	./$(N45_TARGET) --self-test
	./$(N45PAD_TARGET) --self-test

clean:
	rm -f $(OBJS) $(TARGET) $(N34_TARGET) $(N40_TARGET) $(N40_1BLK_TARGET) $(N44_TARGET) $(N44PAD_TARGET) $(N45_TARGET) $(N45PAD_TARGET)
