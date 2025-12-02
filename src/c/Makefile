CC = cc
CFLAGS = -lm -O3 -Wall -Wextra -Wfloat-equal -Wvla -Wpedantic -std=c99 -D_POSIX_C_SOURCE=200809L

all: $(wildcard *.c)
	$(CC) $(CFLAGS) $(wildcard *.c) -o main 
clean:
	rm -f main 
