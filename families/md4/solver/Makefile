CC ?= cc
CFLAGS ?= -O3 -Wall -Wextra -Wpedantic -std=c11 -pthread
LDFLAGS ?= -pthread

SRCS = main.c md4_ref.c solver_n32.c solver_n33.c solver_n35.c solver_n36_39.c
OBJS = $(SRCS:.c=.o)
TARGET = md4_solve

.PHONY: all clean test

all: $(TARGET)

$(TARGET): $(OBJS)
	$(CC) $(CFLAGS) -o $@ $(OBJS) $(LDFLAGS)

%.o: %.c md4_common.h
	$(CC) $(CFLAGS) -c -o $@ $<

test: $(TARGET)
	./$(TARGET) --self-test

clean:
	rm -f $(OBJS) $(TARGET)
