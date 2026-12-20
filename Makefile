CC ?= cc
CFLAGS ?= -O3 -march=native
WARN = -Wall -Wextra -Wpedantic -Wshadow -Wconversion
PROGRAMS = srg16 partitions groups realize census construct cuts

.PHONY: all clean check check-full check-algebra
all: $(PROGRAMS)

$(filter-out census cuts,$(PROGRAMS)): %: %.o cli.o
	$(CC) $(LDFLAGS) -pthread -o $@ $^ $(LDLIBS)

census cuts: %: %.o
	$(CC) $(LDFLAGS) -o $@ $^ $(LDLIBS)

%.o: %.c cli.h
	$(CC) $(CPPFLAGS) $(CFLAGS) $(WARN) -std=c17 -pthread -c -o $@ $<

check: all check-algebra
	python3 -B tests/check.py

check-full: all check-algebra
	python3 -B tests/check.py --full
	python3 -B tests/deletions.py
	./cuts --full | diff -u tests/cuts.expected -

clean:
	rm -f $(PROGRAMS) $(PROGRAMS:=.o) cli.o

.PHONY: verify-results
verify-results: all
	python3 -B tests/verify_results.py

check-algebra: all
	python3 -B tests/support.py
	python3 -B tests/constructions.py
	python3 -B linear.py
	python3 -B xor.py
