CC      = gcc
CFLAGS  = -Wall -Wextra -O2
LDLIBS  = -lflint -lgmp

all: gen_if

gen_if: gen_if.c
	$(CC) $(CFLAGS) -o $@ $< $(LDLIBS)

clean:
	rm -f gen_if

.PHONY: all clean
