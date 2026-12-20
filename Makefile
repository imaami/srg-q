CC ?= cc
CFLAGS ?= -O3 -march=native
WARN = -Wall -Wextra -Wpedantic -Wshadow -Wconversion
PROGRAMS = srg16 partitions groups realize census construct cuts localcuts pascal exception pairscan residues

.PHONY: all clean check check-full check-algebra check-pairs
all: $(PROGRAMS)

$(filter-out census cuts localcuts pascal exception residues,$(PROGRAMS)): %: %.o cli.o
	$(CC) $(LDFLAGS) -pthread -o $@ $^ $(LDLIBS)

census cuts localcuts pascal exception residues: %: %.o
	$(CC) $(LDFLAGS) -o $@ $^ $(LDLIBS)

%.o: %.c cli.h
	$(CC) $(CPPFLAGS) $(CFLAGS) $(WARN) -std=c17 -pthread -c -o $@ $<

check: all check-algebra
	python3 -B tests/check.py

check-full: all check-algebra check-pairs check-families
	python3 -B tests/check.py --full
	./partitions -n7 -u | diff -u tests/order7.expected -
	./localcuts | diff -u tests/localcuts.expected -
	(./pascal && ./pascal -n 14 && ./pascal -n 15) | diff -u tests/pascal.expected -
	python3 -B tests/deletions.py
	python3 -B tests/central.py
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
	python3 -B tests/nonlinear.py
	python3 -B switches.py
	python3 -B moving.py
	./exception
	python3 -B omit.py | diff -u tests/omit.expected -
	(./pascal -an13 -f10 -f1210 && ./pascal -an6 -f8 && ./pascal -an6 -f7) | diff -u tests/nonlinear.expected -

check-pairs: all
	./pairscan | diff -u results/undirected13.txt -
	python3 -B tests/check13.py

.PHONY: pdf
pdf:
	bash docs/build.sh

.PHONY: check-families
check-families: residues
	./residues | cmp - results/family32785.txt
	python3 -B family.py
	python3 -B quartet.py -p128 | diff -u tests/quartet.expected -
	python3 -B quartet.py -p256 | diff -u tests/quartet256.expected -
	python3 -B template.py --blocks --multiple
