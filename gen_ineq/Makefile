CC      = gcc
CFLAGS  = -Wall -Wextra -O2

all: gen_ineq

gen_ineq: gen_ineq.c
	$(CC) $(CFLAGS) -o $@ $<

clean:
	rm -f gen_ineq

.PHONY: all clean
