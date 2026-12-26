CC      ?= cc
CFLAGS  ?= -std=c11 -O2 -Wall -Wextra -Wpedantic -Werror
LDLIBS  += -lm
PYTHON  ?= python3

MODEL   := src/fourier.c
HEADERS := src/fourier.h

.PHONY: all test check clean
all: test_fourier

test_fourier: $(MODEL) tests/test_fourier.c $(HEADERS) tests/check.h
	$(CC) $(CFLAGS) -o $@ $(MODEL) tests/test_fourier.c $(LDLIBS)

# Unit tests of the models against theory.
test: test_fourier
	./test_fourier

# Build and tests.
check: all test

clean:
	rm -f test_fourier theory_figs
