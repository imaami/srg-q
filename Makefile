CC ?= cc
CFLAGS ?= -O3 -march=native
WARN = -Wall -Wextra -Wpedantic -Wshadow -Wconversion
PROGRAMS = srg16 partitions groups realize census

.PHONY: all clean check check-full
all: $(PROGRAMS)

$(filter-out census,$(PROGRAMS)): %: %.o cli.o
	$(CC) $(LDFLAGS) -pthread -o $@ $^ $(LDLIBS)

census: census.o
	$(CC) $(LDFLAGS) -o $@ $^ $(LDLIBS)

%.o: %.c cli.h
	$(CC) $(CPPFLAGS) $(CFLAGS) $(WARN) -std=c17 -pthread -c -o $@ $<

check: all
	python3 -B tests/check.py

check-full: all
	python3 -B tests/check.py --full

clean:
	rm -f $(PROGRAMS) $(PROGRAMS:=.o) cli.o

.PHONY: verify-results
verify-results: all
	python3 -B tests/verify_results.py
