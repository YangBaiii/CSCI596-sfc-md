CC      ?= gcc
CFLAGS  ?= -O3 -march=native -Wall -Wextra -fopenmp
LDLIBS  = -lm

all: md sfc_test

md: src/md.c src/sfc.c
	$(CC) $(CFLAGS) -o $@ $^ $(LDLIBS)

sfc_test: tests/sfc_test.c src/sfc.c
	$(CC) $(CFLAGS) -o $@ $^ $(LDLIBS)

test: sfc_test
	./sfc_test

clean:
	rm -f md sfc_test

.PHONY: all clean test
