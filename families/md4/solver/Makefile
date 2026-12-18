CC ?= cc
CFLAGS ?= -O3 -Wall -Wextra -Wpedantic -std=c11 -pthread
LDFLAGS ?= -pthread

SRCS = main.c md4_ref.c solver_n32.c solver_n33.c solver_n35.c solver_n36_39.c
OBJS = $(SRCS:.c=.o)
TARGET = md4_solve
N40_TARGET = md4_n40

.PHONY: all clean test

all: $(TARGET) $(N40_TARGET)

$(TARGET): $(OBJS)
	$(CC) $(CFLAGS) -o $@ $(OBJS) $(LDFLAGS)

$(N40_TARGET): md4_n40.c
	$(CC) $(CFLAGS) -o $@ md4_n40.c $(LDFLAGS)

%.o: %.c md4_common.h
	$(CC) $(CFLAGS) -c -o $@ $<

test: $(TARGET) $(N40_TARGET)
	./$(TARGET) --self-test
	./$(N40_TARGET) --self-test

clean:
	rm -f $(OBJS) $(TARGET) $(N40_TARGET)
